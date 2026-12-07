# Plan: a script to manage results databases in SaptACT

Status: all five stages are implemented and pushed as stacked branches on
2026-12-07, see section 12. Written 2026-12-07, revised the same day after
the decisions in section 11.

## 1. Goal

SaptACT keeps no data in git. Finished calculations should be stored in one
SQLite file per data set instead of several small files per calculation, to
save space, reduce the number of files, and make the results easy to query
and to distribute. A new script, `results_db.py`, manages these files: it
reads the Psi4 logs, stores what is correct, and writes molprop files for
ACT straight from the database.

## 2. Requirements

- R1. Create a database with a user-defined name.
- R2. Add calculations from the directory tree made by `run_calcs.py`. Adding
  includes what `generate_json.py` does: read the log file and, if it is
  correct, generate the content of `results.json`.
- R3. Remove entries.
- R4. Query entries and energies without unpacking anything.
- R5. Produce a molprop file from a query, which includes what
  `write_molprop.py` does.
- R6. Extract the log file, the input script and `results.json` of entries.
- R7. Check that a database is intact.
- R8. Work with a data set split over several database files.

## 3. What an entry is

One entry is one calculation directory, for example
`sapt2+-aug-cc-pvdz/dimer-scans/water#ammonia/0261`. Its key has five parts:

| Part | Example | From |
|---|---|---|
| method | `sapt2+` | flag `-method`, as in the other scripts |
| basis set | `aug-cc-pvdz` | flag `-basis`; with frozen core `aug-cc-pvdz-fc`, as `run_calcs.py` names it |
| calculation type | `dimer-scans` | second directory |
| system | `water#ammonia` | third directory |
| index | `0261` | fourth directory |

Method and basis set are not taken apart from the directory name, since both
may contain hyphens (`B3LYP-D3BJ`, `aug-cc-pvtz`). They are given with the
flags, and the script looks in the directory `method-basis`, the way
`generate_json.py` and `write_molprop.py` do.

Files stored per entry:

| Kind | File | Remark |
|---|---|---|
| `input` | `0261.py` | the Psi4 job script |
| `log` | `0261.log` or `0261.log.gz` | stored as the uncompressed text |
| `results` | content of `results.json` | always generated from the log when the entry is added |
| `grid` | `grid.dat` | ESP calculations only |
| `esp` | `grid_esp.dat` | ESP calculations only |

Not stored, since they follow from the files above: `.out`, `.xyz`, and the
`vdW_*` directories and `mymol.pdb` of ESP calculations.

A calculation is added when its log is read without error and gives the
coordinates of all compounds and all the energies expected for the method,
the test of the Psi4_ACT reader (section 7). All other directories are
skipped and listed with the reason.

A `results.json` that is already in a directory is not used: the log is
read again, so that every entry comes from the same reader. If the energies
in the existing file differ from those read from the log, this is reported.

## 4. Layout of the database

```sql
CREATE TABLE meta   (key TEXT PRIMARY KEY, value TEXT);
       -- schema_version, name, description, created, compression level
CREATE TABLE calc   (id INTEGER PRIMARY KEY, method TEXT, basis TEXT,
                     calctype TEXT, system TEXT, idx TEXT, jobtype TEXT,
                     natom INT, added TEXT,
                     UNIQUE (method, basis, calctype, system, idx));
CREATE TABLE term   (id INTEGER PRIMARY KEY, name TEXT UNIQUE);
CREATE TABLE energy (calc_id INT REFERENCES calc ON DELETE CASCADE,
                     term_id INT REFERENCES term, value REAL,
                     PRIMARY KEY (calc_id, term_id)) WITHOUT ROWID;
CREATE TABLE file   (id INTEGER PRIMARY KEY,
                     calc_id INT REFERENCES calc ON DELETE CASCADE,
                     kind TEXT, name TEXT, dict_id INT REFERENCES dict,
                     size INT, sha256 BLOB, data BLOB,
                     UNIQUE (calc_id, kind));
CREATE TABLE dict   (id INTEGER PRIMARY KEY, kind TEXT, created TEXT,
                     nsample INT, data BLOB);
```

- **Queries:** all numbers under `energies` in the results go to the
  `energy` table, so questions about energies need no decompression.
- **Compression:** each file is compressed separately with zstd, level 10 by
  default, and a dictionary trained on files of the same kind. The
  dictionaries are stored in the database, since the files cannot be read
  without them.
- **Dictionaries:** trained on up to 500 files of the first batch that is
  added (none below 20 files). A later dictionary applies to new rows only;
  old rows keep theirs through `dict_id`.
- **Checksums:** `sha256` and `size` are those of the original content, so
  extraction can be checked.
- **Python:** `sqlite3` is in the standard library. zstd is in the standard
  library from Python 3.14 (`compression.zstd`); for older versions the
  script falls back to the `zstandard` package and stops with a clear
  message if neither is there. Only the `molprop` command needs
  ACT-utilities and RDKit.

## 5. Command line

`results_db.py COMMAND DATABASE [options]`, with the single-dash flags used
by the other scripts.

| Command | Does | Requirement |
|---|---|---|
| `create NAME [-desc TEXT]` | Makes `NAME` (adds `.db` if there is no extension). Refuses to overwrite a file. | R1 |
| `add DB -method M -basis B` | Reads the logs below `M-B` and adds the calculations that are correct. Skips entries that are present, unless `-update`. | R2 |
| `remove DB SELECTION` | Shows how many entries match and removes them after confirmation (`-yes` to skip the question). | R3 |
| `list DB [SELECTION]` | One line per entry, or per system with `-count`. | R4 |
| `energies DB [SELECTION] [-term NAME...]` | Table of energies, as text or `-csv FILE`. | R4 |
| `sql DB "SELECT ..."` | Any read-only SQL query. | R4 |
| `molprop DB [SELECTION] -o FILE` | Writes a molprop file for the selected entries, with the flags of `write_molprop.py`. | R5 |
| `extract DB SELECTION -o DIR [-esp]` | Writes the log file, the input script and `results.json` back in the directory layout of `run_calcs.py`; with `-esp` also `grid.dat` and `grid_esp.dat`. | R6 |
| `info DB` | Name, description, number of entries per method, basis set and type, sizes. | R4 |
| `verify DB` | SQLite integrity check, then decompresses every file and compares the checksum. | R7 |

`SELECTION` is any combination of `-method`, `-basis`, `-type`, `-system`
(with wildcards), `-index`, and `-sel FILE` with the selection file format
of `run_calcs.py`.

Options of `add`:

- `-dir DIR`: where the directory `method-basis` is, default the current one;
- `-write_json`: also write `results.json` into each calculation directory,
  as `generate_json.py` does;
- `-update`: replace entries whose log or input changed;
- `-level N`: compression level, default 10;
- `-ncore N`: read logs in parallel, as `generate_json.py` does;
- `-remove_files`: see section 6.

Options of `molprop`: those of `write_molprop.py` (`-dEmax`, `-fmax`,
`-rmax`, `-rmin`, `-dimsel`, `-deltaHF`, `-sf`, `-se`, `-ref`, `-compounds`,
`-g`). The ESP points come from the `grid` and `esp` files in the database.
The reference structures are not in the database: they are read from the
directory given with `-compounds`, as in `write_molprop.py`.
As in `write_molprop.py`, the result goes through `alexandria edit_mp` when
that program is found.

## 6. Rules that keep the data safe

- The script never changes directory and works with absolute paths.
  Symbolic links below a given directory are not followed.
- Each `add` and `remove` is one transaction: it happens completely or not
  at all.
- Nothing on disk is deleted by default. With `-remove_files`, `add` deletes
  only the files it stored, and only after reading each back from the
  database and comparing the checksum.
- `remove` and `create` never act on more than what was shown or named.
- A log that came as `.log.gz` is extracted as `.log.gz` again; the check is
  on the uncompressed content, since gzip output is not reproducible.

## 7. Shared code, no copies

`results_db.py` must not carry a second copy of the log reader or of the
molprop writer. Both existing scripts work on files in the current directory
and change directory as they go, so they are restructured first:

- **Log reader** (`generate_json.py`): the class `Psi4Reader` gets a
  function that takes the paths of the log and input and returns the results
  dictionary and the messages, without changing directory or writing a
  file. `generate_json.py` stays as the command that writes `results.json`,
  on top of that function.
- **Reader version:** the reader in SaptACT is behind that of Psi4_ACT (no
  ESP logs, no frequencies, entropy and heat capacity, fewer SAPT levels).
  Storing ESP calculations needs the Psi4_ACT reader, so it is brought over
  first.
- **Molprop writer** (`psi4files.py`): `Psi4Files.read` takes the results
  dictionary and the ESP points as arguments rather than reading
  `results.json`, `grid.dat` and `grid_esp.dat` from the current directory.
  `write_molprop.py` reads the files and calls it; `results_db.py molprop`
  reads the database and calls the same code.

`write_molprop.py` and `generate_json.py` keep working on directories as
they do now, and must give the same output before and after.

## 8. Measurements with a prototype

2000 randomly chosen SAPT calculations (sapt2+(ccd)dmp2/aug-cc-pvtz) from
Psi4_ACT, tables as in section 4 (no ESP files in this sample):

| | Level 10 | Level 19 |
|---|---|---|
| The 2000 directories on disk | 77.8 MB | 77.8 MB |
| Logs, 138.2 MB uncompressed | 18.7 MB | 13.8 MB |
| Inputs, 6.0 MB uncompressed | 0.67 MB | 0.65 MB |
| Results, 7.0 MB uncompressed | 0.96 MB | 0.85 MB |
| Database file | 25.1 MB | 20.3 MB |
| Compression time per entry | 4 ms | 139 ms |

- The logs take 28.9 MB as `.log.gz` now.
- A query over all interaction energies took 2 ms; extracting one log took
  2 ms and gave the identical file.
- The files must be in an ordinary table: as a `WITHOUT ROWID` table the
  same data took 2.3 MB more.
- At level 10 compression is no longer what limits `add`; reading and
  interpreting the logs is. That time is not measured yet.

## 9. Stages

1. **Reader:** bring `generate_json.py` to the Psi4_ACT version and give it
   the function of section 7. Check: the `results.json` files it writes are
   the same as those of the Psi4_ACT script.
2. **Core:** `create`, `add` (with `-write_json`), `list`, `info`,
   `extract`, `verify`, the tests of section 10, the GitHub workflow and a
   README section.
3. **Queries and removal:** `energies`, `sql`, `remove`, `-update`,
   `-remove_files`.
4. **Molprop:** restructure `psi4files.py` as in section 7 and add the
   `molprop` command. Check: for the same calculations the molprop file from
   the database is identical to that of `write_molprop.py` on directories.
5. **Several files:** every command that reads accepts more than one
   database; `merge` joins databases; `manifest` writes a JSON file with
   name, number of entries and checksum of each database, for incremental
   distribution; a list of withdrawn keys.

Each stage is one pull request.

## 10. Tests

SaptACT has no tests yet. A file `test_results_db.py`, run with pytest and
by a GitHub workflow, makes a small directory tree in a temporary directory
and checks:

- create: the file exists, a second create with the same name is refused;
- add: a correct log gives an entry whose results equal those of
  `generate_json.py`; an incomplete or failed log is skipped and reported;
- add with `-write_json`: `results.json` appears in the directory and equals
  the stored results;
- add in a directory with a `results.json` that has other energies: the
  entry has the energies from the log and the difference is reported;
- add twice: nothing is duplicated; `-update` replaces a changed entry;
- extract: log and input are identical to the originals, for `.log` and
  `.log.gz`, with and without a dictionary; the ESP files are written only
  with `-esp` and are identical too;
- molprop: identical to the file from `write_molprop.py` for the same
  calculations, for a dimer scan and for a monomer with ESP;
- remove: only the selected entries are gone, the rest still verify;
- `-remove_files`: only stored files are deleted, and none if a check fails;
- a symbolic link below the directory is not followed;
- verify detects a damaged file.

The tests need Psi4 log files. A few short real logs (a small dimer at a
cheap level of theory, a monomer with ESP), a few hundred kB in total, go
into a `tests` directory.

## 11. Decisions

Made on 2026-12-07:

| | Question | Decision |
|---|---|---|
| D1 | Functions | As in section 2: `add` reads the log and generates the results, `extract` gives back log, input and `results.json`, a query can produce a molprop file |
| D2 | Which files | ESP files yes, derived files (`.out`, `.xyz`) no |
| D3 | Compression level | 10 |
| D4 | What goes in which database | Free choice of the user |
| D5 | Name of the script | `results_db.py` |
| D6 | GitHub workflow for the tests | Yes |
| D7 | Writing `results.json` to disk when adding | An extra option, `-write_json` |
| D8 | Method and basis set | Separate parts of the key, section 3 |
| E1 | A directory that already has a `results.json` | `add` always reads the log, and reports when the existing file has different energies |
| E2 | Getting the ESP files out | `extract -esp` writes them too |
| E3 | Real Psi4 logs in the repository for the tests | Yes, a handful of small files |
| E4 | Reference structures for `molprop` | Keep the flag `-compounds` for now, nothing stored in the database |

## 12. As built

One branch per stage, each on top of the one before, so the pull requests
are to be opened and merged in this order:

| Stage | Branch | Content |
|---|---|---|
| 1 | `results-db-reader` | `generate_json.py` with the Psi4_ACT reader, function `read_psi4_log` |
| 2 | `results-db-core` | `results_db.py` with `create`, `add`, `list`, `info`, `extract`, `verify`; tests; workflow |
| 3 | `results-db-queries` | `energies`, `sql`, `remove`, `add -update`, `add -remove_files` |
| 4 | `results-db-molprop` | `molprop`; `psi4files.py` and `write_molprop.py` without files and directory changes |
| 5 | `results-db-several` | several databases as one data set, `merge`, `manifest`, `withdraw` |

Where the result differs from the plan above:

- The reader function takes the path of the log only; the input script is
  not needed to read a log.
- `molprop` has no flags `-fmax`, `-sf` and `-json`: they have no effect in
  `write_molprop.py` either.
- `-remove_files` deletes the files of the calculations that were added or
  updated in that run only, not those of calculations that were in the
  database already.
- `remove` needs a selection, and has `-compact` to shrink the file.
- Several databases: the order counts. A calculation in a later database
  replaces the one with the same key in an earlier database. Withdrawn
  calculations are listed in a table of the later database (command
  `withdraw DB -in EARLIER SELECTION`), and hold for the databases before
  it. `merge` always makes a new database. A manifest can be given in place
  of the databases it lists.
- `write_molprop.py` handles systems and indices in sorted order, where it
  used the order of the directory listing.
