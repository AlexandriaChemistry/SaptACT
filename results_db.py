#!/usr/bin/env python3

'''Manage databases with the results of Psi4 calculations.

A database is one SQLite file. For each calculation it holds the Psi4
log file, the input script, the content of results.json, the output files
of run_calcs.py (name.out, or name-output.xyz of an optimization) and, for
ESP calculations, the grid and the potential on it. The files are compressed
with zstd. The energies are stored as numbers as well, such that they
can be queried without unpacking anything.

A data set may be split over several databases. The commands that read
take any number of them, or a manifest that lists them, and treat them
as one: a calculation in a later database replaces the one with the same
key in an earlier database, and a later database may list calculations
of earlier ones as withdrawn.

The script never changes directory, and does not follow symbolic links
below the directories it is given.'''

import argparse, csv, fnmatch, gzip, hashlib, json, os, pathlib, sqlite3, sys, tempfile, time, zlib
from multiprocessing import Pool, cpu_count
# The reader of Psi4 log files
import psi4reader as p4r

schema_version   = 1
default_level    = 10
default_ncore    = 4
# The directories of run_calcs.py are named complex-calc
complexes        = [ "monomer", "dimer" ]
calcs            = [ "opt", "sp", "scans", "sobol", "esp" ]
# Kinds of files of a calculation and the kinds extracted by default
all_kinds        = [ "input", "log", "results", "out", "xyz", "grid", "esp" ]
esp_files        = { "grid": "grid.dat", "esp": "grid_esp.dat" }
# The output files that run_calcs.py checks to see that a calculation
# finished, by the ending after the name of the calculation
out_files        = { "out": ".out", "xyz": "-output.xyz" }
results_json     = "results.json"
# Added to the name of a results.json file of a calculation that did not
# finish, such that nothing takes it for results
failed_ending    = ".failed"
# A dictionary for compression is trained for these kinds of files, on at
# most this number of files and bytes, and not at all for fewer files.
dict_kinds       = [ "input", "log", "results" ]
dict_max_samples = 500
dict_min_samples = 20
dict_max_bytes   = 64000000
dict_max_size    = 112640
dict_min_size    = 1024

schema = '''
CREATE TABLE meta   (key TEXT PRIMARY KEY, value TEXT);
CREATE TABLE calc   (id INTEGER PRIMARY KEY, method TEXT NOT NULL,
                     basis TEXT NOT NULL, calctype TEXT NOT NULL,
                     system TEXT NOT NULL, idx TEXT NOT NULL, jobtype TEXT,
                     natom INT, added TEXT,
                     UNIQUE (method, basis, calctype, system, idx));
CREATE TABLE term   (id INTEGER PRIMARY KEY, name TEXT UNIQUE NOT NULL);
CREATE TABLE energy (calc_id INT NOT NULL REFERENCES calc ON DELETE CASCADE,
                     term_id INT NOT NULL REFERENCES term, value REAL,
                     PRIMARY KEY (calc_id, term_id)) WITHOUT ROWID;
CREATE TABLE dict   (id INTEGER PRIMARY KEY, kind TEXT NOT NULL, created TEXT,
                     nsample INT, data BLOB NOT NULL);
CREATE TABLE file   (id INTEGER PRIMARY KEY,
                     calc_id INT NOT NULL REFERENCES calc ON DELETE CASCADE,
                     kind TEXT NOT NULL, name TEXT NOT NULL,
                     dict_id INT REFERENCES dict,
                     size INT NOT NULL, sha256 BLOB NOT NULL, data BLOB NOT NULL,
                     UNIQUE (calc_id, kind));
'''
# Calculations of earlier databases of a data set that are not to be
# used anymore. Databases made before this table existed do not have it.
withdrawn_schema = '''
CREATE TABLE IF NOT EXISTS withdrawn
                    (method TEXT NOT NULL, basis TEXT NOT NULL,
                     calctype TEXT NOT NULL, system TEXT NOT NULL,
                     idx TEXT NOT NULL, reason TEXT, added TEXT,
                     PRIMARY KEY (method, basis, calctype, system, idx)) WITHOUT ROWID;
'''
calc_key         = [ "method", "basis", "calctype", "system", "idx" ]
# The structure files the command structures writes, by their ending
structure_formats = [ ".sdf", ".pdb", ".xyz" ]
hartree_kjmol    = 2625.499639
manifest_format  = "results_db manifest"
manifest_version = 1

class DBError(Exception):
    '''An error that is reported to the user without a traceback.'''
    pass

def now()->str:
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())

class Zstd:
    '''Compression with zstd, from the standard library of Python 3.14
    and newer, or else from the zstandard package.'''
    def __init__(self):
        self.std = None
        self.ext = None
        # Compressors of the zstandard package by level and dictionary
        self.compressors = {}
        try:
            from compression import zstd
            self.std = zstd
        except ImportError:
            try:
                import zstandard
                self.ext = zstandard
            except ImportError:
                raise DBError("No zstd compression. Please use Python 3.14 or newer, or install the Python package zstandard.")

    def train(self, samples:list, size:int):
        '''Train a dictionary on the samples. Returns the content of the
        dictionary, or None if there is too little to train on.'''
        try:
            if self.std:
                return self.std.train_dict(samples, size).dict_content
            else:
                return self.ext.train_dictionary(size, samples).as_bytes()
        except Exception:
            return None

    def load(self, content:bytes):
        '''Turn the content of a dictionary into a dictionary.'''
        if self.std:
            return self.std.ZstdDict(content)
        else:
            return self.ext.ZstdCompressionDict(content)

    def compress(self, data:bytes, level:int, zdict=None)->bytes:
        if self.std:
            return self.std.compress(data, level=level, zstd_dict=zdict)
        key = ( level, id(zdict) )
        if not key in self.compressors:
            if zdict is None:
                self.compressors[key] = self.ext.ZstdCompressor(level=level)
            else:
                self.compressors[key] = self.ext.ZstdCompressor(level=level, dict_data=zdict)
        return self.compressors[key].compress(data)

    def decompress(self, data:bytes, size:int, zdict=None)->bytes:
        '''Decompress data that has the given size when decompressed.'''
        if self.std:
            return self.std.decompress(data, zstd_dict=zdict)
        if zdict is None:
            dctx = self.ext.ZstdDecompressor()
        else:
            dctx = self.ext.ZstdDecompressor(dict_data=zdict)
        return dctx.decompress(data, max_output_size=max(1, size))

def db_path(name:str)->str:
    '''The file name of a database: .db is added if there is no extension.'''
    if len(os.path.splitext(name)[1]) == 0:
        return name + ".db"
    return name

def create_db(name:str, desc:str="")->str:
    '''Make a new, empty database and return its file name. An existing
    file is never overwritten.'''
    path = db_path(name)
    if os.path.lexists(path):
        raise DBError("%s exists already, it is not overwritten" % path)
    con = sqlite3.connect(path, isolation_level=None)
    try:
        con.executescript("BEGIN;" + schema + withdrawn_schema + "COMMIT;")
        con.execute("BEGIN")
        for key, value in [ ( "schema_version", str(schema_version) ),
                            ( "name", os.path.splitext(os.path.basename(path))[0] ),
                            ( "description", desc ),
                            ( "created", now() ),
                            ( "compression", "zstd" ) ]:
            con.execute("INSERT INTO meta VALUES (?, ?)", ( key, value ))
        con.execute("COMMIT")
    finally:
        con.close()
    return path

def resolve_path(name:str)->str:
    '''The existing file that is meant by the name of a database.'''
    if os.path.isfile(name):
        return name
    if os.path.isfile(db_path(name)):
        return db_path(name)
    raise DBError("No such database %s" % name)

def db_uri(path:str, readonly:bool)->str:
    mode = "ro" if readonly else "rw"
    return pathlib.Path(os.path.abspath(path)).as_uri() + "?mode=" + mode

def open_db(path:str, readonly:bool=True):
    '''Open an existing database and check that it is one of ours.'''
    path = resolve_path(path)
    try:
        con = sqlite3.connect(db_uri(path, readonly), uri=True, isolation_level=None)
        con.execute("PRAGMA foreign_keys = ON")
        row = con.execute("SELECT value FROM meta WHERE key = 'schema_version'").fetchone()
    except sqlite3.Error as err:
        raise DBError("%s is not a results database (%s)" % ( path, str(err) ))
    if row is None:
        raise DBError("%s is not a results database" % path)
    if int(row[0]) > schema_version:
        raise DBError("%s was made by a newer version of this script (layout %s, this script knows %d)" %
                      ( path, row[0], schema_version ))
    return con

def get_meta(con)->dict:
    return { key: value for key, value in con.execute("SELECT key, value FROM meta") }

def has_table(con, name:str, schema:str="main")->bool:
    row = con.execute("SELECT count(*) FROM %s.sqlite_master WHERE type = 'table' AND name = ?" % schema,
                      ( name, )).fetchone()
    return row[0] > 0

class Dictionaries:
    '''The dictionaries in a database, loaded when they are needed.'''
    def __init__(self, con, zs:Zstd):
        self.con    = con
        self.zs     = zs
        self.loaded = { None: None }

    def get(self, dict_id):
        if not dict_id in self.loaded:
            row = self.con.execute("SELECT data FROM dict WHERE id = ?", ( dict_id, )).fetchone()
            if row is None:
                raise DBError("Dictionary %s is missing from the database" % str(dict_id))
            self.loaded[dict_id] = self.zs.load(row[0])
        return self.loaded[dict_id]

    def latest(self, kind:str):
        '''The identifier of the newest dictionary for a kind of file, or None.'''
        row = self.con.execute("SELECT max(id) FROM dict WHERE kind = ?", ( kind, )).fetchone()
        return row[0]

def read_file(con, dicts:Dictionaries, calc_id:int, kind:str):
    '''Returns the name and the content of a file of a calculation, or
    None, None if there is no such file. The checksum is verified.'''
    try:
        row = con.execute("SELECT name, dict_id, size, sha256, data FROM file WHERE calc_id = ? AND kind = ?",
                          ( calc_id, kind )).fetchone()
    except sqlite3.Error as err:
        raise DBError("Cannot read the %s file of calculation %d: %s" % ( kind, calc_id, str(err) ))
    if row is None:
        return None, None
    name, dict_id, size, sha256, data = row
    try:
        if not isinstance(data, bytes):
            raise ValueError("the content is not binary")
        content = dicts.zs.decompress(data, size, dicts.get(dict_id))
    except DBError:
        raise
    except Exception as err:
        raise DBError("Cannot decompress the %s file of calculation %d: %s" % ( kind, calc_id, str(err) ))
    if len(content) != size or hashlib.sha256(content).digest() != sha256:
        raise DBError("The %s file of calculation %d is damaged: the checksum does not match" % ( kind, calc_id ))
    return name, content

# ----------------------------------------------------------------------
# Adding calculations
# ----------------------------------------------------------------------

def real_subdirs(path:str, notes:list)->list:
    '''Sorted names of the directories in path. Symbolic links are not
    followed, but noted.'''
    names = []
    for name in sorted(os.listdir(path)):
        full = os.path.join(path, name)
        if name.startswith("."):
            continue
        if os.path.islink(full):
            notes.append(( "symbolic link, not followed", full ))
        elif os.path.isdir(full):
            names.append(name)
    return names

def read_plain_file(path:str):
    '''The content of a file, or None if it is not there or it is a
    symbolic link.'''
    if os.path.islink(path) or not os.path.isfile(path):
        return None
    with open(path, "rb") as inf:
        return inf.read()

def other_files(job:dict)->dict:
    '''The files of a calculation apart from the log file that are on
    disk, as a dictionary from kind to ( path, content ).'''
    index = job["index"]
    names = { "input": index + ".py" }
    for kind, ending in out_files.items():
        names[kind] = index + ending
    if job["calc"] == "esp":
        names.update(esp_files)
    files = {}
    for kind, name in names.items():
        path = os.path.join(job["dir"], name)
        data = read_plain_file(path)
        if data is not None:
            files[kind] = ( path, data )
    return files

def read_calc(job:dict)->dict:
    '''Read the files of one calculation and interpret the log file.
    Returns the job with the content of the files, or with the reason
    why there are no correct results. This is run in parallel.

    For a calculation that is in the database already the job holds,
    under "stored", the size and checksum of its files there. The log
    file is then interpreted only if a file on disk differs from those,
    otherwise "unchanged" is set. Without a log file on disk the other
    files of such a calculation that are not in the database yet are
    returned under "extra", to be added to the calculation, and files
    that differ from those in the database under "conflicts".'''
    inddir = job["dir"]
    index  = job["index"]
    stored = job.get("stored")
    job["files"]     = {}
    job["paths"]     = {}
    job["reason"]    = None
    job["notes"]     = []
    job["unchanged"] = False
    job["extra"]     = {}
    job["conflicts"] = []
    logfile, msg = p4r.find_log(inddir, index)
    if logfile is None:
        if not msg.startswith("No log file"):
            job["reason"] = "both a .log and a .log.gz file"
        elif stored is not None:
            # The log file of a calculation in the database may be
            # gone, for instance deleted by remove_files, while other
            # files are still there
            job["unchanged"] = True
            for kind, ( path, data ) in other_files(job).items():
                if not kind in stored:
                    job["extra"][kind] = ( os.path.basename(path), data )
                    job["paths"][kind] = path
                elif (stored[kind][0] != len(data) or
                      stored[kind][1] != hashlib.sha256(data).digest()):
                    job["conflicts"].append(path)
        else:
            job["reason"] = "no log file"
        return job
    if os.path.islink(logfile):
        job["reason"] = "symbolic link, not followed"
        return job
    try:
        logdata = p4r.read_log_bytes(logfile)
    except (OSError, EOFError, zlib.error) as err:
        job["reason"] = "log file cannot be read"
        job["notes"].append(str(err))
        return job
    # The files to store as they are on disk
    disk  = { "log": ( logfile, logdata ) }
    disk.update(other_files(job))
    if stored is not None:
        changed = False
        for kind, ( path, data ) in disk.items():
            if (not kind in stored or stored[kind][0] != len(data) or
                stored[kind][1] != hashlib.sha256(data).digest()):
                changed = True
        if not changed:
            job["unchanged"] = True
            return job

    results, msgs = p4r.read_psi4_log(logfile, job["lot"], job["calc"], job["compounds"],
                                     job["monoq"], index, job["system"],
                                     lines=p4r.log_lines(logdata))
    if results is None:
        job["reason"] = "log file not correct or not complete"
        job["notes"]  = msgs
        if p4r.did_not_finish(msgs):
            job["reason"] = "the calculation did not finish"
            # A results.json file that an earlier version wrote for
            # this log file would pass for the results
            resjson = os.path.join(inddir, results_json)
            if job["write_json"] and os.path.isfile(resjson) and not os.path.islink(resjson):
                os.rename(resjson, resjson + failed_ending)
                job["moved_json"] = True
        return job
    text = p4r.json_text(results)
    job["results"] = results
    for kind, ( path, data ) in disk.items():
        job["files"][kind] = ( os.path.basename(path), data )
        job["paths"][kind] = path
    job["files"]["results"] = ( results_json, text.encode("utf-8") )

    # Compare to a results.json file that is there already
    resjson = os.path.join(inddir, results_json)
    oldtext = None
    if os.path.isfile(resjson) and not os.path.islink(resjson):
        try:
            with open(resjson, "r") as inf:
                oldtext = inf.read()
            olden = json.loads(oldtext).get(p4r.energies, {})
            if olden != results[p4r.energies]:
                job["notes"].append("energies in the existing %s differ from those in the log file" % results_json)
        except (OSError, ValueError, AttributeError) as err:
            job["notes"].append("existing %s cannot be read" % results_json)
    if job["write_json"] and oldtext != text and not os.path.islink(resjson):
        # Keep a backup of the existing file
        if oldtext is not None:
            os.rename(resjson, resjson + ".bak")
        with open(resjson, "w") as outf:
            outf.write(text)
        job["wrote_json"] = True
    return job

class Writer:
    '''Stores calculations in the database, compressing the files.
    Dictionaries are trained on the first files when there is none yet.'''
    def __init__(self, con, zs:Zstd, level:int):
        self.con     = con
        self.zs      = zs
        self.level   = level
        self.dicts   = Dictionaries(con, zs)
        self.terms   = { name: tid for tid, name in con.execute("SELECT id, name FROM term") }
        # Per kind of file the dictionary to use, and the files that
        # wait for a dictionary to be trained
        self.dict_id = {}
        self.pending = {}
        self.npbytes = {}
        for kind in all_kinds:
            self.dict_id[kind] = self.dicts.latest(kind)
            if kind in dict_kinds and self.dict_id[kind] is None:
                self.pending[kind] = []
                self.npbytes[kind] = 0

    def term_id(self, name:str)->int:
        if not name in self.terms:
            cur = self.con.execute("INSERT INTO term (name) VALUES (?)", ( name, ))
            self.terms[name] = cur.lastrowid
        return self.terms[name]

    def insert_file(self, calc_id:int, kind:str, name:str, data:bytes):
        dict_id = self.dict_id[kind]
        cdata   = self.zs.compress(data, self.level, self.dicts.get(dict_id))
        self.con.execute("INSERT INTO file (calc_id, kind, name, dict_id, size, sha256, data) VALUES (?, ?, ?, ?, ?, ?, ?)",
                         ( calc_id, kind, name, dict_id, len(data),
                           hashlib.sha256(data).digest(), cdata ))

    def train(self, kind:str):
        '''Train a dictionary for a kind of file on the files that are
        waiting, if there are enough, and store those files.'''
        pending = self.pending.pop(kind)
        if len(pending) >= dict_min_samples:
            size = min(dict_max_size, self.npbytes[kind]//10)
            if size >= dict_min_size:
                content = self.zs.train([ p[2] for p in pending ], size)
                if content is not None:
                    cur = self.con.execute("INSERT INTO dict (kind, created, nsample, data) VALUES (?, ?, ?, ?)",
                                           ( kind, now(), len(pending), content ))
                    self.dict_id[kind] = cur.lastrowid
        for calc_id, name, data in pending:
            self.insert_file(calc_id, kind, name, data)

    def remove(self, method:str, basis:str, job:dict):
        '''Remove the calculation of a job, to replace it.'''
        self.con.execute("DELETE FROM calc WHERE method = ? AND basis = ? AND calctype = ? AND system = ? AND idx = ?",
                         ( method, basis, job["calctype"], job["system"], job["index"] ))

    def add(self, method:str, basis:str, job:dict):
        results = job["results"]
        natom   = sum([ len(mol["atoms"]) for mol in results["mols"] ])
        cur = self.con.execute("INSERT INTO calc (method, basis, calctype, system, idx, jobtype, natom, added) VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
                               ( method, basis, job["calctype"], job["system"], job["index"],
                                 results.get("jobtype"), natom, now() ))
        calc_id = cur.lastrowid
        for name, value in results[p4r.energies].items():
            if isinstance(value, (int, float)) and not isinstance(value, bool):
                self.con.execute("INSERT INTO energy VALUES (?, ?, ?)",
                                 ( calc_id, self.term_id(name), float(value) ))
        self.add_files(calc_id, job["files"])

    def add_files(self, calc_id:int, files:dict):
        '''Add files, a dictionary from kind to ( name, content ), to a
        calculation.'''
        for kind, ( name, data ) in files.items():
            if kind in self.pending:
                self.pending[kind].append(( calc_id, name, data ))
                self.npbytes[kind] += len(data)
                if (len(self.pending[kind]) >= dict_max_samples or
                    self.npbytes[kind] >= dict_max_bytes):
                    self.train(kind)
            else:
                self.insert_file(calc_id, kind, name, data)

    def complete(self, method:str, basis:str, job:dict):
        '''Add the files in job["extra"] to the calculation of the job
        in the database.'''
        row = self.con.execute("SELECT id FROM calc WHERE method = ? AND basis = ? AND calctype = ? AND system = ? AND idx = ?",
                               ( method, basis, job["calctype"], job["system"], job["index"] )).fetchone()
        self.add_files(row[0], job["extra"])

    def waiting(self)->bool:
        '''Whether files wait for a dictionary and are not stored yet.'''
        return len(self.pending) > 0

    def finish(self):
        for kind in list(self.pending.keys()):
            self.train(kind)

def remove_stored_files(con, zs:Zstd, method:str, basis:str, stored:list):
    '''Delete the files on disk of calculations that were stored in the
    database. stored is a list of ( calctype, system, index, paths ),
    with in paths the file for each kind that was stored. Each file is
    read back from the database, which checks its checksum, and compared
    to the file on disk first. Returns the number of files that were
    deleted and a list of problems. Nothing is deleted if any file
    does not pass.'''
    dicts    = Dictionaries(con, zs)
    todo     = []
    problems = []
    for calctype, system, index, paths in stored:
        row = con.execute("SELECT id FROM calc WHERE method = ? AND basis = ? AND calctype = ? AND system = ? AND idx = ?",
                          ( method, basis, calctype, system, index )).fetchone()
        for kind, path in paths.items():
            if row is None:
                problems.append("%s: the calculation is not in the database" % path)
                continue
            try:
                name, content = read_file(con, dicts, row[0], kind)
            except DBError as err:
                problems.append("%s: %s" % ( path, str(err) ))
                continue
            if name is None:
                problems.append("%s: not in the database" % path)
                continue
            if os.path.islink(path):
                problems.append("%s: is a symbolic link now" % path)
                continue
            try:
                if kind == "log":
                    data = p4r.read_log_bytes(path)
                else:
                    with open(path, "rb") as inf:
                        data = inf.read()
            except (OSError, EOFError, zlib.error) as err:
                problems.append("%s: cannot be read again (%s)" % ( path, str(err) ))
                continue
            if data != content:
                problems.append("%s: differs from what is in the database" % path)
                continue
            todo.append(path)
    if len(problems) > 0:
        return 0, problems
    nremoved = 0
    for path in todo:
        try:
            os.remove(path)
            nremoved += 1
        except OSError as err:
            problems.append("%s: cannot be deleted (%s)" % ( path, str(err) ))
    return nremoved, problems

def add_calcs(con, topdir:str, method:str, basis:str, monoq:dict=None,
              level:int=default_level, ncore:int=1, write_json:bool=False,
              update:bool=False, remove_files:bool=False)->dict:
    '''Add the correct calculations below the directory method-basis in
    topdir to the database, in one transaction, or with remove_files in
    one transaction per system.

    monoq holds charge, multiplicity and number of atoms of the
    compounds; by default it is taken from alexandria.json.

    With update, a calculation that is in the database is replaced if
    its log file, input script, output files or ESP files on disk differ
    from those in the database, provided that the log file is correct.
    If its log file is not on disk, for instance since it was deleted
    with remove_files, the other files on disk that are not in the
    database yet are added to the calculation ("completed" counts
    those calculations), and files that differ from those in the
    database are left alone and listed ("conflicts").

    With remove_files the files on disk that were stored (log file,
    input script, output files and ESP files, not results.json) are
    deleted as soon as all calculations of a system (calculation type
    and system) have been stored and committed, see remove_stored_files.
    In a new database the files of the first calculations wait for the
    dictionaries to be trained; the systems of those are committed and
    their files deleted after that. If a file of a system does not pass
    the checks, none of the files of that system is deleted ("kept"
    counts those systems). A run that is interrupted keeps the systems
    that were committed.

    A calculation that did not finish, see psi4reader.py, is skipped
    like the others without correct results. With write_json a
    results.json file in its directory, of an earlier version that took
    the last step of the job for the result, is renamed to
    results.json.failed ("moved_json" counts those).

    Returns a dictionary with the number of calculations that were
    added ("added"), replaced ("updated") and present already
    ("present"), the number of files written with write_json ("json")
    and deleted with remove_files ("removed"), the number of systems of
    which files were kept because of problems ("kept"), and lists of ( reason,
    directory, details ) for calculations that were skipped ("skipped"),
    of ( note, directory ) for remarks on those that were added
    ("notes"), and of the problems that kept remove_files from deleting
    files ("remove_problems").'''
    lot  = method + "-" + basis
    root = os.path.join(os.path.abspath(topdir), lot)
    if not os.path.isdir(root):
        raise DBError("No such directory %s" % root)
    source = { "file": None, "compounds": None }
    if monoq is None:
        try:
            monoq = p4r.get_monoq(source)
        except ImportError as err:
            raise DBError("Adding calculations needs the Python modules of ACT-utilities (%s)" % str(err))
    summary = { "added": 0, "updated": 0, "present": 0, "completed": 0, "json": 0, "moved_json": 0,
                "removed": 0, "kept": 0,
                "conflicts": [], "skipped": [], "notes": [], "remove_problems": [], "compounds": source }
    present = {}
    for calctype, system, index in con.execute("SELECT calctype, system, idx FROM calc WHERE method = ? AND basis = ?",
                                               ( method, basis )):
        present[( calctype, system, index )] = {}
    if update:
        for calctype, system, index, kind, size, sha256 in con.execute(
                "SELECT calctype, system, idx, kind, size, sha256 FROM calc JOIN file ON calc.id = calc_id WHERE method = ? AND basis = ?",
                ( method, basis )):
            present[( calctype, system, index )][kind] = ( size, sha256 )
    # Collect the calculations
    jobs  = []
    links = []
    for cplx in complexes:
        for calc in calcs:
            calctype = cplx + "-" + calc
            typedir  = os.path.join(root, calctype)
            if os.path.islink(typedir):
                links.append(( "symbolic link, not followed", typedir ))
                continue
            if not os.path.isdir(typedir):
                continue
            for system in real_subdirs(typedir, links):
                sysdir    = os.path.join(typedir, system)
                compounds = system.split("#")
                missing   = [ cc for cc in compounds if not cc in monoq ]
                indices   = real_subdirs(sysdir, links)
                if len(missing) > 0:
                    # A compound only matters for calculations with a log
                    # file; directories without one are reported as such
                    withlog = []
                    for index in indices:
                        inddir = os.path.join(sysdir, index)
                        logfile, msg = p4r.find_log(inddir, index)
                        if ( logfile is None and msg.startswith("No log file") and
                             not ( calctype, system, index ) in present ):
                            summary["skipped"].append(( "no log file", inddir, [] ))
                        else:
                            withlog.append(index)
                    if len(withlog) > 0:
                        summary["skipped"].append(( "compound not in %s" % p4r.monoq_data, sysdir,
                                                    [ "%d calculations, compound %s" % ( len(withlog), ", ".join(missing) ) ] ))
                    continue
                mymonoq = { cc: monoq[cc] for cc in compounds }
                for index in indices:
                    job = { "dir": os.path.join(sysdir, index), "lot": lot,
                            "calctype": calctype, "calc": calc, "system": system,
                            "index": index, "compounds": compounds,
                            "monoq": mymonoq, "write_json": write_json }
                    if ( calctype, system, index ) in present:
                        if not update:
                            summary["present"] += 1
                            continue
                        job["stored"] = present[( calctype, system, index )]
                    jobs.append(job)
    for reason, path in links:
        summary["skipped"].append(( reason, path, [] ))

    zs      = Zstd()
    nworker = min(ncore, cpu_count(), len(jobs))
    pool    = None
    # The jobs of a system are next to each other; count down how many
    # of each are still to come
    togo    = {}
    for job in jobs:
        key = ( job["calctype"], job["system"] )
        togo[key] = togo.get(key, 0) + 1
    # The files of the systems that are complete but not committed yet
    stored  = []

    def remove_committed(more:bool):
        '''Commit, delete the files of the complete systems and, if
        more is set, start the next transaction.'''
        con.execute("COMMIT")
        bysystem = {}
        for item in stored:
            bysystem.setdefault(( item[0], item[1] ), []).append(item)
        for items in bysystem.values():
            nremoved, problems = remove_stored_files(con, zs, method, basis, items)
            summary["removed"] += nremoved
            if len(problems) > 0:
                summary["remove_problems"] += problems
                if nremoved == 0:
                    summary["kept"] += 1
        stored.clear()
        if more:
            con.execute("BEGIN IMMEDIATE")

    con.execute("BEGIN IMMEDIATE")
    try:
        writer = Writer(con, zs, level)
        if nworker > 1:
            pool  = Pool(nworker)
            calcs_read = pool.imap(read_calc, jobs, chunksize=4)
        else:
            calcs_read = map(read_calc, jobs)
        # The files of the system that is being read
        system = []
        for job in calcs_read:
            key     = ( job["calctype"], job["system"] )
            replace = job.get("stored") is not None
            togo[key] -= 1
            if job["unchanged"]:
                summary["present"] += 1
                for path in job["conflicts"]:
                    summary["conflicts"].append(( "differs from the file in the database, no log file to tell which is right", path ))
                if len(job["extra"]) > 0:
                    writer.complete(method, basis, job)
                    summary["completed"] += 1
                    system.append(( job["calctype"], job["system"], job["index"], job["paths"] ))
            elif job["reason"] is not None:
                reason = job["reason"]
                if replace:
                    reason += ", the calculation in the database is kept"
                summary["skipped"].append(( reason, job["dir"], job["notes"] ))
                if job.get("moved_json", False):
                    summary["moved_json"] += 1
            else:
                if replace:
                    writer.remove(method, basis, job)
                    summary["updated"] += 1
                else:
                    summary["added"] += 1
                writer.add(method, basis, job)
                system.append(( job["calctype"], job["system"], job["index"], job["paths"] ))
                if job.get("wrote_json", False):
                    summary["json"] += 1
                if not "input" in job["files"]:
                    summary["notes"].append(( "no input script %s.py" % job["index"], job["dir"] ))
                if job["calc"] == "esp":
                    for kind, name in esp_files.items():
                        if not kind in job["files"]:
                            summary["notes"].append(( "no file %s" % name, job["dir"] ))
                for note in job["notes"]:
                    summary["notes"].append(( note, job["dir"] ))
            if togo[key] == 0:
                # All calculations of this system have been read
                stored.extend(system)
                system.clear()
                if remove_files and len(stored) > 0 and not writer.waiting():
                    remove_committed(True)
        writer.finish()
        if remove_files:
            remove_committed(False)
        else:
            con.execute("COMMIT")
    except BaseException:
        # Only the systems that were not committed yet are lost
        if con.in_transaction:
            con.execute("ROLLBACK")
        raise
    finally:
        if pool:
            pool.terminate()
            pool.join()
    return summary

def reread_log(job:dict)->dict:
    '''Interpret the stored log file of a calculation again, see
    reread_calcs. This is run in parallel.'''
    results, msgs = p4r.read_psi4_log(job["name"], job["lot"], job["calc"], job["compounds"],
                                     job["monoq"], job["index"], job["system"],
                                     lines=p4r.log_lines(job.pop("log")))
    job["results"] = results
    job["msgs"]    = msgs
    return job

def stored_logs(con, dicts:Dictionaries, calcs:list, monoq:dict, skipped:list, size:int):
    '''The stored log files of calcs, rows of select_calcs, as batches
    of at most size jobs for reread_log. The job of a calculation holds
    its row under "row". Calculations without a stored log file, or of
    compounds that are not in monoq, are appended to skipped as
    ( calculation, reason ).

    The log files are read from the database here, in the thread that
    asks for the batches: a connection cannot be used by the thread
    that feeds a pool.'''
    batch = []
    for row in calcs:
        calc_id, method, basis, calctype, system, index = row[:6]
        label     = "%s-%s/%s/%s/%s" % ( method, basis, calctype, system, index )
        compounds = system.split("#")
        missing   = [ cc for cc in compounds if not cc in monoq ]
        if len(missing) > 0:
            skipped.append(( label, "compound not in %s: %s" % ( p4r.monoq_data, ", ".join(missing) ) ))
            continue
        name, log = read_file(con, dicts, calc_id, "log")
        if log is None:
            skipped.append(( label, "no log file" ))
            continue
        batch.append({ "id": calc_id, "row": row, "label": label, "name": name, "log": log,
                       "lot": method + "-" + basis, "calc": calctype.split("-")[-1],
                       "system": system, "index": index, "compounds": compounds,
                       "monoq": { cc: monoq[cc] for cc in compounds } })
        if len(batch) == size:
            yield batch
            batch = []
    if len(batch) > 0:
        yield batch

def reread_calcs(con, sel:dict, monoq:dict=None, ncore:int=1, level:int=default_level,
                 dry_run:bool=False)->dict:
    '''Interpret the stored log files of the selected calculations again,
    with the reader of this version, and replace the stored results
    (results.json) that differ, in one transaction. A calculation whose
    energies would change keeps its results; it is listed under
    "energies", since the energies table would then have to change too.
    With dry_run nothing is written.

    Returns a dictionary with the number of calculations that were read
    ("read"), whose results were replaced or, with dry_run, differ
    ("replaced"), and lists of ( calculation, reason ) for those that
    were skipped ("skipped") or kept because of the energies
    ("energies").'''
    if monoq is None:
        try:
            monoq = p4r.get_monoq()
        except ImportError as err:
            raise DBError("Reading log files needs the Python modules of ACT-utilities (%s)" % str(err))
    summary = { "read": 0, "replaced": 0, "skipped": [], "energies": [] }
    zs      = Zstd()
    dicts   = Dictionaries(con, zs)
    calcs   = select_calcs(con, sel)

    nworker = min(ncore, cpu_count(), max(1, len(calcs)))
    pool    = None
    if not dry_run:
        con.execute("BEGIN IMMEDIATE")
    try:
        writer = Writer(con, zs, level)
        if nworker > 1:
            pool = Pool(nworker)
        for batch in stored_logs(con, dicts, calcs, monoq, summary["skipped"], 16*nworker):
            if pool:
                done = pool.map(reread_log, batch, chunksize=4)
            else:
                done = [ reread_log(job) for job in batch ]
            for job in done:
                summary["read"] += 1
                if job["results"] is None:
                    reason = "log file not correct or not complete, the stored results are kept"
                    if len(job["msgs"]) > 0:
                        reason += " (%s)" % job["msgs"][-1]
                    summary["skipped"].append(( job["label"], reason ))
                    continue
                text = p4r.json_text(job["results"]).encode("utf-8")
                name, old = read_file(con, dicts, job["id"], "results")
                if old == text:
                    continue
                if old is not None:
                    oldres = json.loads(old.decode("utf-8"))
                    if oldres.get(p4r.energies) != job["results"].get(p4r.energies):
                        summary["energies"].append(( job["label"], "the energies differ, the stored results are kept" ))
                        continue
                summary["replaced"] += 1
                if not dry_run:
                    con.execute("DELETE FROM file WHERE calc_id = ? AND kind = 'results'", ( job["id"], ))
                    writer.insert_file(job["id"], "results", results_json, text)
        if not dry_run:
            con.execute("COMMIT")
    except BaseException:
        if con.in_transaction:
            con.execute("ROLLBACK")
        raise
    finally:
        if pool:
            pool.terminate()
            pool.join()
    return summary

def failed_calcs(con, sel:dict, monoq:dict=None, ncore:int=1)->dict:
    '''The selected calculations that did not finish according to their
    stored log file, read with the reader of this version, see
    psi4reader.py. Databases made with an earlier version may hold
    such calculations: the last step of a job that stopped halfway was
    taken for its result. Nothing is changed.

    Returns a dictionary with the number of log files that were read
    ("read"), a list of ( row of select_calcs, reason ) for the
    calculations that did not finish ("failed"), and a list of
    ( calculation, reason ) for those that could not be checked or
    whose log file is not correct for another reason ("skipped").'''
    if monoq is None:
        try:
            monoq = p4r.get_monoq()
        except ImportError as err:
            raise DBError("Reading log files needs the Python modules of ACT-utilities (%s)" % str(err))
    summary = { "read": 0, "failed": [], "skipped": [] }
    dicts   = Dictionaries(con, Zstd())
    calcs   = select_calcs(con, sel)
    nworker = min(ncore, cpu_count(), max(1, len(calcs)))
    pool    = None
    try:
        if nworker > 1:
            pool = Pool(nworker)
        for batch in stored_logs(con, dicts, calcs, monoq, summary["skipped"], 16*nworker):
            if pool:
                done = pool.map(reread_log, batch, chunksize=4)
            else:
                done = [ reread_log(job) for job in batch ]
            for job in done:
                summary["read"] += 1
                if job["results"] is not None:
                    continue
                reason = p4r.did_not_finish(job["msgs"])
                if reason is not None:
                    summary["failed"].append(( job["row"], reason ))
                else:
                    reason = "log file not correct"
                    if len(job["msgs"]) > 0:
                        reason += " (%s)" % job["msgs"][-1]
                    summary["skipped"].append(( job["label"], reason ))
    finally:
        if pool:
            pool.terminate()
            pool.join()
    return summary

def set_aside_results(topdir:str, calcs:list)->list:
    '''Rename the results.json files in the directories, below topdir,
    of calcs, rows of select_calcs, to results.json.failed. Returns the
    files that were renamed. Symbolic links are left alone.'''
    moved = []
    for row in calcs:
        method, basis, calctype, system, index = row[1:6]
        path = os.path.join(os.path.abspath(topdir), method + "-" + basis, calctype, system, index, results_json)
        if os.path.isfile(path) and not os.path.islink(path):
            os.rename(path, path + failed_ending)
            moved.append(path)
    return moved

# ----------------------------------------------------------------------
# Selecting calculations
# ----------------------------------------------------------------------

def read_selection_file(filename:str)->list:
    '''The systems in a selection file as used by run_calcs.py: one
    compound, or two compounds separated by #, per line.'''
    systems = []
    with open(filename, "r") as inf:
        for line in inf:
            # ACT selection files have more information after a |
            words = line.split("|")[0].split()
            if len(words) > 0:
                systems.append(words[0])
    return systems

def selection_where(con, sel:dict):
    '''Turn a selection into the WHERE part of a query on the table
    calc, or on the table withdrawn, and its parameters. The selection may have lists under the keys
    method, basis, type, system and index, and a list of systems from a
    selection file under systems. Wildcards (*, ? and [...]) are allowed
    in all but the last.'''
    columns = { "method": "method", "basis": "basis", "type": "calctype",
                "system": "system", "index": "idx" }
    where   = []
    params  = []
    for key, column in columns.items():
        values = sel.get(key)
        if not values:
            continue
        ors = []
        for value in values:
            if any([ c in value for c in "*?[" ]):
                ors.append("%s GLOB ?" % column)
            else:
                ors.append("%s = ?" % column)
            params.append(value)
        where.append("(" + " OR ".join(ors) + ")")
    if sel.get("systems") is not None:
        con.execute("CREATE TEMP TABLE IF NOT EXISTS selsystem (system TEXT PRIMARY KEY)")
        con.execute("DELETE FROM temp.selsystem")
        con.executemany("INSERT OR IGNORE INTO temp.selsystem VALUES (?)",
                        [ ( s, ) for s in sel["systems"] ])
        where.append("system IN (SELECT system FROM temp.selsystem)")
    if len(where) == 0:
        return "", params
    return " WHERE " + " AND ".join(where), params

def select_calcs(con, sel:dict)->list:
    '''The selected calculations in a fixed order, as tuples of
    id, method, basis, calctype, system, index, jobtype, natom, added.'''
    where, params = selection_where(con, sel)
    return con.execute("SELECT id, method, basis, calctype, system, idx, jobtype, natom, added FROM calc" +
                       where + " ORDER BY method, basis, calctype, system, idx", params).fetchall()

def count_calcs(con, sel:dict)->list:
    '''The number of selected calculations per system, as tuples of
    method, basis, calctype, system, number.'''
    where, params = selection_where(con, sel)
    return con.execute("SELECT method, basis, calctype, system, count(*) FROM calc" + where +
                       " GROUP BY method, basis, calctype, system" +
                       " ORDER BY method, basis, calctype, system", params).fetchall()

def selection_misses(con, sel:dict)->list:
    '''Why a selection matches no calculation, as a list of messages:
    for each value of the selection that no calculation in the database
    has, what the database has instead. A wrong word after a flag, like
    an energy term after -type, otherwise gives an empty table and no
    hint. Meant to be called when the selection matches nothing.'''
    if con.execute("SELECT 1 FROM calc LIMIT 1").fetchone() is None:
        return [ "There are no calculations in the database" ]
    names = { "method": ( "method", "QM method", "QM methods" ),
              "basis":  ( "basis", "basis set", "basis sets" ),
              "type":   ( "calctype", "type", "types of calculation" ),
              "system": ( "system", "system", None ),
              "index":  ( "idx", "index", None ) }
    msgs  = []
    for key, ( column, single, plural ) in names.items():
        missing = []
        for value in sel.get(key) or []:
            test = "GLOB" if any([ c in value for c in "*?[" ]) else "="
            if con.execute("SELECT 1 FROM calc WHERE %s %s ? LIMIT 1" % ( column, test ), ( value, )).fetchone() is None:
                missing.append(value)
        if len(missing) == 0:
            continue
        msg = "No calculations with %s %s" % ( single, ", ".join(missing) )
        if plural is not None:
            there = [ row[0] for row in con.execute("SELECT DISTINCT %s FROM calc ORDER BY %s" % ( column, column )) ]
            msg  += ": the %s in the database are %s" % ( plural, ", ".join(there) )
        elif key == "system":
            msg  += ": the command list -count shows the systems in the database"
        msgs.append(msg)
    if sel.get("systems") is not None:
        con.execute("CREATE TEMP TABLE IF NOT EXISTS selsystem (system TEXT PRIMARY KEY)")
        con.execute("DELETE FROM temp.selsystem")
        con.executemany("INSERT OR IGNORE INTO temp.selsystem VALUES (?)", [ ( s, ) for s in sel["systems"] ])
        if con.execute("SELECT 1 FROM calc WHERE system IN (SELECT system FROM temp.selsystem) LIMIT 1").fetchone() is None:
            msgs.append("No calculations of the %d systems in the selection file" % len(sel["systems"]))
    if len(msgs) == 0:
        msgs.append("Each part of the selection matches calculations, but no calculation matches all parts")
    return msgs

def no_match(con, sel:dict)->str:
    '''The message for a selection that matches no calculation.'''
    return "No calculations match the selection. " + ". ".join(selection_misses(con, sel))

# ----------------------------------------------------------------------
# Queries and removal
# ----------------------------------------------------------------------

def energy_table(con, sel:dict, terms:list=None):
    '''The energies of the selected calculations. Returns the names of
    the energy terms and, for each calculation that has at least one of
    them, a tuple of method, basis, calctype, system, index and the list
    of its energies in the order of the terms, with None for a term the
    calculation does not have. terms selects the terms and their order,
    wildcards are allowed; by default all terms of the selection are
    given in the order in which they were first stored.'''
    calcs = select_calcs(con, sel)
    where, params = selection_where(con, sel)
    inner = "(SELECT id FROM calc" + where + ")"
    found = con.execute("SELECT DISTINCT term.id, term.name FROM energy JOIN term ON term.id = term_id " +
                        "WHERE calc_id IN " + inner + " ORDER BY term.id", params).fetchall()
    if terms:
        chosen = []
        for pattern in terms:
            for tid, name in found:
                if fnmatch.fnmatchcase(name, pattern) and not ( tid, name ) in chosen:
                    chosen.append(( tid, name ))
        found = chosen
    column = { tid: i for i, ( tid, name ) in enumerate(found) }
    values = {}
    for calc_id, term_id, value in con.execute("SELECT calc_id, term_id, value FROM energy WHERE calc_id IN " + inner, params):
        if term_id in column:
            if not calc_id in values:
                values[calc_id] = [ None ]*len(found)
            values[calc_id][column[term_id]] = value
    rows = []
    for row in calcs:
        if row[0] in values:
            rows.append(( row[1], row[2], row[3], row[4], row[5], values[row[0]] ))
    return [ name for tid, name in found ], rows

def run_query(con, statement:str):
    '''Run one SQL statement that only reads. Returns the names of
    the columns and the rows. Anything but reading is refused.'''
    allowed = [ sqlite3.SQLITE_SELECT, sqlite3.SQLITE_READ, sqlite3.SQLITE_FUNCTION,
                getattr(sqlite3, "SQLITE_RECURSIVE", 33) ]
    def authorizer(action, arg1, arg2, dbname, source):
        if action in allowed:
            return sqlite3.SQLITE_OK
        return sqlite3.SQLITE_DENY
    con.set_authorizer(authorizer)
    try:
        cur    = con.execute(statement)
        header = []
        if cur.description:
            header = [ d[0] for d in cur.description ]
        rows = cur.fetchall()
    except (sqlite3.Error, sqlite3.Warning, ValueError) as err:
        raise DBError("The query failed or is not allowed: %s" % str(err))
    finally:
        try:
            con.set_authorizer(None)
        except TypeError:
            # Not possible before Python 3.11
            pass
    return header, rows

def remove_calcs(con, ids:list)->int:
    '''Remove the calculations with these identifiers, as select_calcs
    gives them, with their files and energies, in one transaction.
    Returns the number of calculations that were removed.'''
    con.execute("CREATE TEMP TABLE IF NOT EXISTS remid (id INTEGER PRIMARY KEY)")
    con.execute("BEGIN IMMEDIATE")
    try:
        con.execute("DELETE FROM temp.remid")
        con.executemany("INSERT OR IGNORE INTO temp.remid VALUES (?)", [ ( i, ) for i in ids ])
        cur = con.execute("DELETE FROM calc WHERE id IN (SELECT id FROM temp.remid)")
        nremoved = cur.rowcount
        con.execute("COMMIT")
    except BaseException:
        con.execute("ROLLBACK")
        raise
    return nremoved

# ----------------------------------------------------------------------
# Several databases
# ----------------------------------------------------------------------

# What the commands that read see of a data set in several databases.
# The files themselves stay in the databases.
catalog_schema = '''
CREATE TABLE calc   (id INTEGER PRIMARY KEY, method TEXT NOT NULL,
                     basis TEXT NOT NULL, calctype TEXT NOT NULL,
                     system TEXT NOT NULL, idx TEXT NOT NULL, jobtype TEXT,
                     natom INT, added TEXT, db TEXT, db_no INT, db_id INT,
                     UNIQUE (method, basis, calctype, system, idx));
CREATE TABLE term   (id INTEGER PRIMARY KEY, name TEXT UNIQUE NOT NULL);
CREATE TABLE energy (calc_id INT NOT NULL REFERENCES calc ON DELETE CASCADE,
                     term_id INT NOT NULL REFERENCES term, value REAL,
                     PRIMARY KEY (calc_id, term_id)) WITHOUT ROWID;
CREATE TABLE file   (calc_id INT NOT NULL REFERENCES calc ON DELETE CASCADE,
                     kind TEXT NOT NULL, name TEXT NOT NULL,
                     size INT NOT NULL, sha256 BLOB NOT NULL,
                     PRIMARY KEY (calc_id, kind)) WITHOUT ROWID;
'''

def is_database(path:str)->bool:
    '''Whether the file is an SQLite database, from its first bytes.'''
    try:
        with open(path, "rb") as inf:
            return inf.read(16) == b"SQLite format 3\x00"
    except OSError:
        return False

def read_manifest(path:str)->dict:
    '''Read a manifest, the list of the databases of a data set.'''
    try:
        with open(path, "r", encoding="utf-8") as inf:
            manifest = json.load(inf)
    except (OSError, ValueError):
        manifest = None
    if ( not isinstance(manifest, dict) or manifest.get("format") != manifest_format or
         not isinstance(manifest.get("databases"), list) ):
        raise DBError("%s is neither a results database nor a manifest of databases" % path)
    if not isinstance(manifest.get("version"), int) or manifest["version"] > manifest_version:
        raise DBError("Manifest %s was made by a newer version of this script" % path)
    return manifest

def expand_databases(names:list, check:bool=True)->list:
    '''The databases meant by names, each of which is a database or a
    manifest, in the order given. Returns a dictionary for each with its
    path and, for a database from a manifest, its entry there. Unless
    check is off, a database must have the size its manifest gives.'''
    found = []
    for name in names:
        path = resolve_path(name)
        if is_database(path):
            found.append({ "path": path, "entry": None, "manifest": None })
            continue
        manifest = read_manifest(path)
        for entry in manifest["databases"]:
            filename = entry.get("file") if isinstance(entry, dict) else None
            if not isinstance(filename, str) or os.path.isabs(filename):
                raise DBError("Manifest %s has an entry without the name of a file relative to it" % path)
            dbfile = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(path)), filename))
            if not os.path.isfile(dbfile):
                raise DBError("Database %s, listed in manifest %s, is not there" % ( dbfile, path ))
            size = entry.get("size")
            if check and isinstance(size, int) and os.path.getsize(dbfile) != size:
                raise DBError("Database %s has %d bytes, manifest %s says %d. Is the file complete? " %
                              ( dbfile, os.path.getsize(dbfile), path, size ) +
                              "If the database was changed on purpose, please write the manifest again.")
            found.append({ "path": dbfile, "entry": entry, "manifest": path })
    if len(found) == 0:
        raise DBError("No databases in %s" % ", ".join(names))
    seen = set()
    for member in found:
        real = os.path.realpath(member["path"])
        if real in seen:
            raise DBError("Database %s is given more than once" % member["path"])
        seen.add(real)
    return found

def copy_database(con, path:str, catalog:bool=False, number:int=0, label:str="",
                  energies:bool=True, files:bool=True)->dict:
    '''Copy the calculations of the database in path into the database
    of con, in one transaction. What the database of con has from earlier
    ones gives way: the calculations that path lists as withdrawn are
    removed, and so are those with the same key as a calculation of path.
    With catalog, con is the catalog of a data set, that gets no content
    of files, and number and label of the database are noted with each
    calculation. Returns the number of calculations copied and of
    calculations replaced and withdrawn.'''
    keys    = ", ".join(calc_key)
    same    = " AND ".join([ "c.%s = s.%s" % ( k, k ) for k in calc_key ])
    summary = {}
    con.execute("CREATE TEMP TABLE IF NOT EXISTS idmap (src_id INTEGER PRIMARY KEY, id INT NOT NULL)")
    con.execute("CREATE TEMP TABLE IF NOT EXISTS dictmap (src_id INTEGER PRIMARY KEY, id INT NOT NULL)")
    con.execute("ATTACH DATABASE ? AS src", ( db_uri(path, True), ))
    try:
        con.execute("BEGIN")
        try:
            summary["withdrew"] = 0
            if has_table(con, "withdrawn", "src"):
                cur = con.execute("DELETE FROM main.calc WHERE id IN (SELECT c.id FROM src.withdrawn s " +
                                  "JOIN main.calc c ON " + same + ")")
                summary["withdrew"] = cur.rowcount
                if not catalog:
                    con.execute("INSERT OR REPLACE INTO main.withdrawn (%s, reason, added) " % keys +
                                "SELECT %s, reason, added FROM src.withdrawn" % keys)
            cur = con.execute("DELETE FROM main.calc WHERE id IN (SELECT c.id FROM src.calc s " +
                              "JOIN main.calc c ON " + same + ")")
            summary["replaced"] = cur.rowcount
            if catalog:
                cur = con.execute("INSERT INTO main.calc (%s, jobtype, natom, added, db, db_no, db_id) " % keys +
                                  "SELECT %s, jobtype, natom, added, ?, ?, id FROM src.calc ORDER BY id" % keys,
                                  ( label, number ))
            else:
                cur = con.execute("INSERT INTO main.calc (%s, jobtype, natom, added) " % keys +
                                  "SELECT %s, jobtype, natom, added FROM src.calc ORDER BY id" % keys)
            summary["calcs"] = cur.rowcount
            con.execute("DELETE FROM temp.idmap")
            con.execute("INSERT INTO temp.idmap SELECT s.id, c.id FROM src.calc s JOIN main.calc c ON " + same)
            if energies:
                con.execute("INSERT OR IGNORE INTO main.term (name) SELECT name FROM src.term ORDER BY id")
                con.execute("INSERT INTO main.energy (calc_id, term_id, value) SELECT m.id, t.id, e.value " +
                            "FROM src.energy e JOIN temp.idmap m ON m.src_id = e.calc_id " +
                            "JOIN src.term st ON st.id = e.term_id JOIN main.term t ON t.name = st.name")
            if files and catalog:
                con.execute("INSERT INTO main.file (calc_id, kind, name, size, sha256) " +
                            "SELECT m.id, f.kind, f.name, f.size, f.sha256 " +
                            "FROM src.file f JOIN temp.idmap m ON m.src_id = f.calc_id")
            elif files:
                # The files are copied as they are, with their dictionaries
                con.execute("DELETE FROM temp.dictmap")
                for dict_id, kind, created, nsample, data in con.execute(
                        "SELECT id, kind, created, nsample, data FROM src.dict ORDER BY id").fetchall():
                    row = con.execute("SELECT id FROM main.dict WHERE kind = ? AND data = ?", ( kind, data )).fetchone()
                    if row is None:
                        cur = con.execute("INSERT INTO main.dict (kind, created, nsample, data) VALUES (?, ?, ?, ?)",
                                          ( kind, created, nsample, data ))
                        row = ( cur.lastrowid, )
                    con.execute("INSERT INTO temp.dictmap VALUES (?, ?)", ( dict_id, row[0] ))
                con.execute("INSERT INTO main.file (calc_id, kind, name, dict_id, size, sha256, data) " +
                            "SELECT m.id, f.kind, f.name, d.id, f.size, f.sha256, f.data " +
                            "FROM src.file f JOIN temp.idmap m ON m.src_id = f.calc_id " +
                            "LEFT JOIN temp.dictmap d ON d.src_id = f.dict_id ORDER BY f.id")
            con.execute("COMMIT")
        except BaseException:
            con.execute("ROLLBACK")
            raise
    finally:
        con.execute("DETACH DATABASE src")
    return summary

class DataSet:
    '''One or more databases that are read as one data set. names are
    databases or manifests. For one database, con is that database. For
    more, con is a catalog in memory with the tables calc, term, energy
    and file, without the content of the files; energy and file are
    filled on request only. The databases count in the order given: a
    calculation in a later one replaces the one with the same key in an
    earlier one, and the calculations a database lists as withdrawn are
    left out of those of the databases before it.'''
    def __init__(self, names:list=None, energies:bool=False, files:bool=False, con=None, name:str=""):
        self.zs      = None
        self.members = []
        self.con     = con
        self.owner   = con is None
        if con is not None:
            # An open database
            self.members.append({ "path": name, "label": name, "con": con, "entry": None, "manifest": None })
            return
        try:
            for member in expand_databases(names):
                member["con"]   = open_db(member["path"])
                member["label"] = os.path.basename(member["path"])
                self.members.append(member)
            labels = [ member["label"] for member in self.members ]
            for member in self.members:
                if labels.count(member["label"]) > 1:
                    member["label"] = member["path"]
            if len(self.members) == 1:
                self.con = self.members[0]["con"]
            else:
                self.con = sqlite3.connect(":memory:", uri=True, isolation_level=None)
                self.con.executescript("BEGIN;" + catalog_schema + "COMMIT;")
                self.con.execute("PRAGMA foreign_keys = ON")
                for number, member in enumerate(self.members):
                    member.update(copy_database(self.con, member["path"], True, number, member["label"],
                                                energies, files))
        except BaseException:
            self.close()
            raise

    def single(self)->bool:
        return len(self.members) == 1

    def label(self)->str:
        return ", ".join([ member["label"] for member in self.members ])

    def member(self, calc_id:int):
        '''The database that has a calculation and its identifier there.'''
        if self.single():
            return self.members[0], calc_id
        row = self.con.execute("SELECT db_no, db_id FROM calc WHERE id = ?", ( calc_id, )).fetchone()
        if row is None:
            raise DBError("No calculation %s in the data set" % str(calc_id))
        return self.members[row[0]], row[1]

    def read_file(self, calc_id:int, kind:str):
        '''Name and content of a file of a calculation, see read_file.'''
        member, member_id = self.member(calc_id)
        if not "dicts" in member:
            if self.zs is None:
                self.zs = Zstd()
            member["dicts"] = Dictionaries(member["con"], self.zs)
        return read_file(member["con"], member["dicts"], member_id, kind)

    def close(self):
        if not self.owner:
            return
        for member in self.members:
            if member.get("con") is not None:
                if member["con"] is self.con:
                    self.con = None
                member["con"].close()
                member["con"] = None
        if self.con is not None:
            self.con.close()
            self.con = None

def as_dataset(data, name:str="")->DataSet:
    '''A data set for what is either one already or an open database.'''
    if isinstance(data, DataSet):
        return data
    return DataSet(con=data, name=name)

def merge_dbs(name:str, sources:list, desc:str="")->dict:
    '''Make a new database with the calculations of the sources, which
    are databases or manifests, in the order given: a calculation in a
    later one replaces the one with the same key in an earlier one, and
    the calculations a source lists as withdrawn are left out of those of
    the sources before it. The lists of withdrawn calculations are kept.
    The sources are not changed. Returns the path of the new database,
    the number of calculations in it and what came from each source.'''
    members = expand_databases(sources)
    for member in members:
        open_db(member["path"]).close()
    path = create_db(name, desc)
    try:
        con = open_db(path, readonly=False)
        try:
            for member in members:
                member.update(copy_database(con, member["path"]))
            ncalc = con.execute("SELECT count(*) FROM calc").fetchone()[0]
        finally:
            con.close()
    except BaseException:
        # The new file is ours: do not leave half a database
        for leftover in [ path, path + "-journal", path + "-wal", path + "-shm" ]:
            if os.path.lexists(leftover):
                os.remove(leftover)
        raise
    return { "path": path, "calcs": ncalc, "members": members }

def file_sha256(path:str)->str:
    digest = hashlib.sha256()
    with open(path, "rb") as inf:
        while True:
            block = inf.read(1 << 20)
            if len(block) == 0:
                break
            digest.update(block)
    return digest.hexdigest()

def count_withdrawn(con)->int:
    if not has_table(con, "withdrawn"):
        return 0
    return con.execute("SELECT count(*) FROM withdrawn").fetchone()[0]

def manifest_entry(path:str, topdir:str)->dict:
    '''What a manifest in topdir says about a database.'''
    con = open_db(path)
    try:
        meta  = get_meta(con)
        ncalc = con.execute("SELECT count(*) FROM calc").fetchone()[0]
        nwith = count_withdrawn(con)
    finally:
        con.close()
    return { "file": os.path.relpath(os.path.abspath(path), topdir),
             "name": meta.get("name", ""), "description": meta.get("description", ""),
             "calculations": ncalc, "withdrawn": nwith,
             "size": os.path.getsize(path), "sha256": file_sha256(path) }

def write_manifest(output:str, names:list, desc:str="")->dict:
    '''Write a manifest: a JSON file with the name, the number of
    calculations, the size and the checksum of each database of a data
    set, in the order in which they count. The files are given relative
    to the manifest. An existing manifest is replaced, any other
    existing file is not overwritten. Returns the manifest.'''
    output = os.path.abspath(output)
    if os.path.lexists(output):
        if os.path.islink(output) or not os.path.isfile(output) or is_database(output):
            raise DBError("%s exists and is not a manifest, it is not overwritten" % output)
        try:
            read_manifest(output)
        except DBError:
            raise DBError("%s exists and is not a manifest, it is not overwritten" % output)
    members  = expand_databases(names, check=False)
    manifest = { "format": manifest_format, "version": manifest_version,
                 "created": now(), "description": desc,
                 "databases": [ manifest_entry(member["path"], os.path.dirname(output)) for member in members ] }
    fd, temp = tempfile.mkstemp(suffix=".json", prefix="manifest-", dir=os.path.dirname(output))
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as outf:
            json.dump(manifest, outf, indent=2)
            outf.write("\n")
        os.replace(temp, output)
    except BaseException:
        if os.path.exists(temp):
            os.remove(temp)
        raise
    return manifest

def withdrawn_calcs(con, sel:dict=None)->list:
    '''The calculations a database lists as withdrawn, as tuples of
    method, basis, calctype, system, index, reason and date.'''
    if not has_table(con, "withdrawn"):
        return []
    where, params = selection_where(con, sel if sel else {})
    return con.execute("SELECT method, basis, calctype, system, idx, reason, added FROM withdrawn" + where +
                       " ORDER BY method, basis, calctype, system, idx", params).fetchall()

def withdraw_calcs(con, keys:list, reason:str="")->int:
    '''List calculations, given as tuples of method, basis, calctype,
    system and index, as withdrawn in a database, in one transaction.
    This says that the calculations with these keys in the databases
    that come before this one in a data set are not to be used anymore.
    Returns the number of keys that were not listed yet.'''
    con.execute(withdrawn_schema)
    con.execute("BEGIN IMMEDIATE")
    try:
        before = count_withdrawn(con)
        con.executemany("INSERT OR IGNORE INTO withdrawn (%s, reason, added) VALUES (?, ?, ?, ?, ?, ?, ?)" %
                        ", ".join(calc_key), [ tuple(key[:5]) + ( reason, now() ) for key in keys ])
        nadded = count_withdrawn(con) - before
        con.execute("COMMIT")
    except BaseException:
        con.execute("ROLLBACK")
        raise
    return nadded

def restore_calcs(con, keys:list)->int:
    '''Take calculations off the list of withdrawn ones of a database,
    in one transaction. Returns the number that were on it.'''
    if not has_table(con, "withdrawn"):
        return 0
    con.execute("BEGIN IMMEDIATE")
    try:
        before = count_withdrawn(con)
        con.executemany("DELETE FROM withdrawn WHERE " + " AND ".join([ "%s = ?" % k for k in calc_key ]),
                        [ tuple(key[:5]) for key in keys ])
        nrestored = before - count_withdrawn(con)
        con.execute("COMMIT")
    except BaseException:
        con.execute("ROLLBACK")
        raise
    return nrestored

# ----------------------------------------------------------------------
# Molprop files
# ----------------------------------------------------------------------

class DBSource:
    '''Selected calculations at one level of theory in a data set, in
    the form that add_monomers and add_dimers of molprop_writer.py take
    them.'''
    def __init__(self, data:DataSet, method:str, basis:str, rows:list):
        '''rows are calculations as select_calcs gives them.'''
        self.data   = data
        self.con    = data.con
        self.method = method
        self.basis  = basis
        self.calcs  = {}
        for row in rows:
            calc_id, mymethod, mybasis, calctype, system, index = row[:6]
            if mymethod == method and mybasis == basis:
                self.calcs.setdefault(calctype, {}).setdefault(system, {})[index] = calc_id

    def exists(self)->bool:
        return True

    def has_type(self, calctype:str)->bool:
        return calctype in self.calcs

    def systems(self, calctype:str)->list:
        return sorted(self.calcs.get(calctype, {}).keys())

    def indices(self, calctype:str, system:str)->list:
        return sorted(self.calcs.get(calctype, {}).get(system, {}).keys())

    def where(self, calctype:str, system:str, index:str)->str:
        member, member_id = self.data.member(self.calcs[calctype][system][index])
        return "%s: %s-%s/%s/%s/%s" % ( member["label"], self.method, self.basis, calctype, system, index )

    def results(self, calctype:str, system:str, index:str):
        name, content = self.data.read_file(self.calcs[calctype][system][index], "results")
        if content is None:
            return None
        return json.loads(content.decode("utf-8"))

    def interaction_energies(self, calctype:str, system:str)->list:
        # Of all calculations of the complex in the data set, like
        # in the directories
        return [ row[0] for row in self.con.execute(
            "SELECT value FROM energy JOIN term ON term.id = term_id JOIN calc ON calc.id = calc_id " +
            "WHERE term.name = 'InteractionEnergy' AND method = ? AND basis = ? AND calctype = ? AND system = ?",
            ( self.method, self.basis, calctype, system )) ]

    def potential(self, calctype:str, system:str, index:str)->list:
        from molprop_writer import esp_points
        calc_id = self.calcs[calctype][system][index]
        name, grid = self.data.read_file(calc_id, "grid")
        name, esp  = self.data.read_file(calc_id, "esp")
        if grid is None or esp is None:
            return []
        return esp_points(grid.decode("utf-8").splitlines(), esp.decode("utf-8").splitlines(), system)

def molprop_modules():
    '''The modules that writing molprop files needs, which come with
    ACT-utilities and need RDKit.'''
    try:
        import molprop_writer
        import molprops
        from mol_csv_api import Molecules
    except ImportError as err:
        raise DBError("Writing molprop files needs the Python modules of ACT-utilities and RDKit (%s)" % str(err))
    return molprop_writer, molprops, Molecules

def default_compounds()->str:
    '''The directory COMPOUNDS of ACT-utilities, with the reference
    structures of the compounds in alexandria.json.'''
    try:
        from actutils import actdata
    except ImportError as err:
        raise DBError("The reference structures of the compounds are in ACT-utilities, but its Python modules cannot be used (%s)" % str(err))
    return os.path.join(actdata(), "COMPOUNDS")

def write_molprop_sources(sources:list, output:str, logfn:str, options:dict)->bool:
    '''Write a molprop file for the calculations in sources, a list of
    ( method, basis, source ), with the code of molprop_writer.py. The
    options are compounds, deltaEmax, rmax, rmin, deltaHF, skipESP,
    reference, dimerselection and verbose. Without compounds the
    directory COMPOUNDS of ACT-utilities is used; it has to exist.
    Returns whether the file was processed by alexandria edit_mp.'''
    mw, molprops, Molecules = molprop_modules()
    compounds = options.get("compounds")
    if not compounds:
        compounds = default_compounds()
    compounds = os.path.abspath(compounds)
    if not os.path.isdir(compounds):
        # Without the reference structures the bonds of all compounds
        # would be determined from the coordinates, which fails or gives
        # wrong bond orders for some
        raise DBError("No directory %s with the reference structures of the compounds" % compounds)
    args = argparse.Namespace(method=None, basis=None, selection=None, json=False, forceMax=1,
                              dimerselection=options.get("dimerselection"),
                              compounds=compounds,
                              deltaEmax=options.get("deltaEmax", 0.02),
                              rmax=options.get("rmax", 6), rmin=options.get("rmin", 1.5),
                              deltaHF=options.get("deltaHF", False),
                              skipESP=options.get("skipESP", False),
                              reference=options.get("reference", "Spoel2026a"))
    if options.get("verbose", False):
        mw.write_xml_debug = True
        molprops.set_molprops_debug(True)
    act_mols = Molecules()
    act_mols.read_default()
    output = os.path.abspath(output)
    # The temporary file is next to the output and is ours to remove
    fd, tempxml = tempfile.mkstemp(suffix=".xml", prefix="molprop-", dir=os.path.dirname(output))
    os.close(fd)
    try:
        with open(logfn, "w") as logf:
            edited = mw.write_molprops(args, act_mols, sources, tempxml, output, logf)
    finally:
        if os.path.exists(tempxml):
            os.remove(tempxml)
    return edited

def write_molprop_file(data, name:str, sel:dict, output:str, logfn:str, options:dict)->dict:
    '''Write a molprop file for the selected calculations. data is a
    data set with the energies, or an open database with the name to use
    for it in messages. The options are those of write_molprop_sources.
    Returns the number of calculations and whether the file was
    processed by alexandria edit_mp.'''
    molprop_modules()
    data = as_dataset(data, name)
    rows = select_calcs(data.con, sel)
    if len(rows) == 0:
        raise DBError("No calculations match the selection")
    sources = []
    for row in rows:
        lot = ( row[1], row[2] )
        if not lot in [ ( m, b ) for m, b, source in sources ]:
            sources.append(( lot[0], lot[1], DBSource(data, lot[0], lot[1], rows) ))
    edited = write_molprop_sources(sources, output, logfn, options)
    return { "calcs": len(rows), "edit_mp": edited }

# ----------------------------------------------------------------------
# Getting files out and checking
# ----------------------------------------------------------------------

def extract_calcs(data, sel:dict, outdir:str, esp:bool=False)->dict:
    '''Write the log file, the input script, the output files and
    results.json of the selected calculations of a data set or open database below outdir, in the directory layout of
    run_calcs.py, and the ESP files as well if esp is set. Existing files
    are not overwritten. Returns the number of calculations and of files
    written and the list of files that exist already.'''
    outdir  = os.path.abspath(outdir)
    data    = as_dataset(data)
    kinds   = [ "input", "log", "results" ] + list(out_files.keys())
    if esp:
        kinds += list(esp_files.keys())
    summary = { "calcs": 0, "files": 0, "existing": [] }
    for row in select_calcs(data.con, sel):
        calc_id, method, basis, calctype, system, index = row[:6]
        mydir = os.path.join(outdir, method + "-" + basis, calctype, system, index)
        os.makedirs(mydir, exist_ok=True)
        summary["calcs"] += 1
        for kind in kinds:
            name, content = data.read_file(calc_id, kind)
            if name is None:
                continue
            # The name comes from a file, do not let it lead elsewhere
            path = os.path.join(mydir, os.path.basename(name))
            if os.path.lexists(path):
                summary["existing"].append(path)
                continue
            if kind == "log" and name.endswith(".gz"):
                content = gzip.compress(content, mtime=0)
            with open(path, "wb") as outf:
                outf.write(content)
            summary["files"] += 1
    return summary

# ----------------------------------------------------------------------
# Structure files
# ----------------------------------------------------------------------

def calc_structures(data, sel:dict, skipped:list)->list:
    '''The structures of the selected calculations of a data set or open
    database, from the stored results: the final structure of an
    optimization, the structure of other calculations. Each is a
    dictionary with method, basis, type, system, index, the energy
    (None if the results have no total energy, as for SAPT), its unit
    and mols: for each compound its name, elements and coordinates
    (Angstrom). Calculations without a structure are appended to
    skipped as ( calculation, reason ).'''
    data  = as_dataset(data)
    found = []
    for row in select_calcs(data.con, sel):
        calc_id, method, basis, calctype, system, index = row[:6]
        label = "%s-%s/%s/%s/%s" % ( method, basis, calctype, system, index )
        name, content = data.read_file(calc_id, "results")
        if content is None:
            skipped.append(( label, "no stored results" ))
            continue
        mols   = []
        energy = None
        unit   = None
        try:
            results = json.loads(content.decode("utf-8"))
            for mol in results["mols"]:
                elem   = [ str(atom["elem"]).capitalize() for atom in mol["atoms"] ]
                coords = [ [ float(atom["coords"][m]) for m in range(3) ] for atom in mol["atoms"] ]
                if len(elem) > 0:
                    mols.append({ "compound": str(mol.get("compound", "")), "elem": elem, "coords": coords })
            if "energy" in results.get(p4r.energies, {}):
                energy = float(results[p4r.energies]["energy"])
                unit   = str(results[p4r.energies].get("unit", "Hartree"))
        except (ValueError, KeyError, IndexError, TypeError, AttributeError):
            mols = []
        if len(mols) == 0:
            skipped.append(( label, "no structure in the stored results" ))
            continue
        found.append({ "method": method, "basis": basis, "type": calctype, "system": system, "index": index,
                       "label": label, "energy": energy, "unit": unit, "mols": mols })
    return found

def read_sdf_bonds(path:str):
    '''The elements, the bonds as ( atom, atom, order ) and the formal
    charges by atom, counted from 0, of the first structure in a V2000
    sdf file, or None if the file cannot be read as such.'''
    try:
        with open(path, "r", errors="replace") as inf:
            lines = inf.read().splitlines()
        if not "V2000" in lines[3]:
            return None
        natom   = int(lines[3][0:3])
        nbond   = int(lines[3][3:6])
        elem    = []
        charges = {}
        # The charge in the atom block: 1 to 3 for +3 to +1, 5 to 7 for -1 to -3
        code    = { 1: 3, 2: 2, 3: 1, 5: -1, 6: -2, 7: -3 }
        for i in range(natom):
            line = lines[4+i]
            elem.append(line[31:34].strip().capitalize())
            field = line[36:39].strip()
            if field and int(field) in code:
                charges[i] = code[int(field)]
        bonds = []
        for line in lines[4+natom:4+natom+nbond]:
            i, j, order = int(line[0:3]) - 1, int(line[3:6]) - 1, int(line[6:9])
            if not ( 0 <= i < natom and 0 <= j < natom ) or i == j:
                return None
            bonds.append(( min(i, j), max(i, j), order ))
        first = True
        for line in lines[4+natom+nbond:]:
            if line.startswith("M  END") or line.startswith("$$$$"):
                break
            if line.startswith("M  CHG"):
                # These lines replace the charges of the atom block
                if first:
                    charges = {}
                    first   = False
                for k in range(int(line[6:9])):
                    charges[int(line[10+8*k:13+8*k]) - 1] = int(line[14+8*k:17+8*k])
    except (OSError, IndexError, ValueError):
        return None
    if natom == 0 or len(elem) != natom or len(bonds) != nbond:
        return None
    return elem, bonds, charges

def structure_bonds(structure:dict, compounds:str, source:dict):
    '''The bonds, as ( atom, atom, order ), and the formal charges by
    atom of a structure, with the atoms of all its compounds counted
    on from 0. For each compound they come from the file compound.sdf
    in the directory compounds, if there is one with the same elements
    in the same order. Otherwise atoms are bonded, by a single bond,
    if they are closer than 1.3 times the sum of their covalent radii.
    The name of each compound is added to source["file"] or to
    source["distance"].'''
    from update_compounds import bond_changes
    bonds   = []
    charges = {}
    offset  = 0
    for mol in structure["mols"]:
        table = None
        if compounds and mol["compound"]:
            table = read_sdf_bonds(os.path.join(compounds, mol["compound"] + ".sdf"))
            if table is not None and table[0] != mol["elem"]:
                table = None
        if table is not None:
            bonds += [ ( offset + i, offset + j, order ) for i, j, order in table[1] ]
            charges.update({ offset + i: q for i, q in table[2].items() })
            source["file"].add(mol["compound"])
        else:
            broken, formed = bond_changes(mol["elem"], mol["coords"], set())
            bonds += [ ( offset + i, offset + j, 1 ) for i, j in sorted(formed) ]
            source["distance"].add(mol["compound"])
        offset += len(mol["elem"])
    return sorted(bonds), charges

def structure_atoms(structure:dict)->tuple:
    '''Elements, coordinates and number of the compound, counted from 0,
    of all atoms of a structure.'''
    elem, coords, molno = [], [], []
    for k, mol in enumerate(structure["mols"]):
        elem   += mol["elem"]
        coords += mol["coords"]
        molno  += [ k ]*len(mol["elem"])
    return elem, coords, molno

def energy_text(structure:dict)->str:
    '''The energy of a structure and how far it is above the lowest
    one, or nothing if the calculation has no total energy.'''
    if structure["energy"] is None:
        return ""
    text = "energy %.10f %s" % ( structure["energy"], structure["unit"] )
    if structure.get("relative") is not None:
        text += ", %.2f kJ/mol above the lowest" % structure["relative"]
    return text

def sdf_text(structures:list)->str:
    '''The structures as records of a V2000 sdf file.'''
    out = []
    for st in structures:
        elem, coords, molno = structure_atoms(st)
        bonds, charges      = st["bonds"]
        if len(elem) > 999 or len(bonds) > 999:
            raise DBError("%s has too many atoms or bonds for an sdf file, please use another format" % st["label"])
        out.append(st["system"])
        # Initials, program, date and the code for three dimensions, in fixed columns
        out.append("  %-8s%10s3D" % ( "SaptACT", "" ))
        out.append(" ".join([ "%s/%s %s %s" % ( st["method"], st["basis"], st["type"], st["index"] ),
                              energy_text(st) ]).rstrip())
        out.append("%3d%3d  0  0  0  0  0  0  0  0999 V2000" % ( len(elem), len(bonds) ))
        for i in range(len(elem)):
            out.append("%10.4f%10.4f%10.4f %-3s 0  0  0  0  0  0  0  0  0  0  0  0" %
                       ( coords[i][0], coords[i][1], coords[i][2], elem[i] ))
        for i, j, order in bonds:
            out.append("%3d%3d%3d  0  0  0  0" % ( i+1, j+1, order ))
        charged = sorted(charges.items())
        for k in range(0, len(charged), 8):
            part = charged[k:k+8]
            out.append("M  CHG%3d" % len(part) + "".join([ " %3d %3d" % ( i+1, q ) for i, q in part ]))
        out.append("M  END")
        items = [ ( "system", st["system"] ), ( "method", st["method"] ), ( "basis", st["basis"] ),
                  ( "type", st["type"] ), ( "index", st["index"] ) ]
        if st["energy"] is not None:
            items += [ ( "energy", "%.10f" % st["energy"] ), ( "energy_unit", st["unit"] ) ]
        if st.get("relative") is not None:
            items += [ ( "relative_energy", "%.4f" % st["relative"] ), ( "relative_energy_unit", "kJ/mol" ) ]
        for name, value in items:
            out += [ ">  <%s>" % name, value, "" ]
        out.append("$$$$")
    return "\n".join(out) + "\n"

def pdb_text(structures:list)->str:
    '''The structures as the models of a pdb file. The bonds are given
    once for all models, therefore the structures have to be those of
    one system with the atoms in the same order.'''
    first = structures[0]
    atoms = structure_atoms(first)[0]
    for st in structures:
        if st["system"] != first["system"]:
            raise DBError("A pdb file takes the structures of one system, the selection has %s and %s. Please select one system or write an sdf file" %
                          ( first["system"], st["system"] ))
        if structure_atoms(st)[0] != atoms:
            raise DBError("The atoms of %s and %s differ or are in another order, which the models of a pdb file do not allow. Please write an sdf file" %
                          ( first["label"], st["label"] ))
    if len(atoms) > 99999:
        raise DBError("Too many atoms for a pdb file, please use another format")
    out = [ "TITLE     %s" % first["system"] ]
    for number, st in enumerate(structures):
        elem, coords, molno = structure_atoms(st)
        out.append("MODEL     %4d" % (( number + 1 ) % 10000))
        out.append(("REMARK   1 %s/%s %s %s %s" % ( st["method"], st["basis"], st["type"], st["index"],
                                                   energy_text(st) )).rstrip())
        count = {}
        for i in range(len(elem)):
            count[elem[i]] = count.get(elem[i], 0) + 1
            name = ( elem[i].upper() + str(count[elem[i]]) )[:4]
            if len(elem[i]) == 1 and len(name) < 4:
                # The symbol of an element is right-justified in the first two columns
                name = " " + name
            out.append("HETATM%5d %-4s UNL %s%4d    %8.3f%8.3f%8.3f  1.00  0.00          %2s" %
                       ( i+1, name, "ABCDEFGHIJKLMNOPQRSTUVWXYZ"[molno[i] % 26], ( molno[i] + 1 ) % 10000,
                         coords[i][0], coords[i][1], coords[i][2], elem[i].upper() ))
        out.append("ENDMDL")
    partners = {}
    for i, j, order in first["bonds"][0]:
        partners.setdefault(i, []).append(j)
        partners.setdefault(j, []).append(i)
    for i in sorted(partners):
        mine = sorted(partners[i])
        for k in range(0, len(mine), 4):
            out.append("CONECT%5d" % ( i+1 ) + "".join([ "%5d" % ( j+1 ) for j in mine[k:k+4] ]))
    out.append("END")
    return "\n".join(out) + "\n"

def xyz_text(structures:list)->str:
    '''The structures as the frames of an xyz file, with the energy, if
    there is one, as the first word of the comment line.'''
    out = []
    for st in structures:
        elem, coords, molno = structure_atoms(st)
        out.append("%d" % len(elem))
        out.append(( "%.10f " % st["energy"] if st["energy"] is not None else "" ) + st["label"])
        for i in range(len(elem)):
            out.append("%-2s %15.9f %15.9f %15.9f" % ( elem[i], coords[i][0], coords[i][1], coords[i][2] ))
    return "\n".join(out) + "\n"

def write_structures(data, sel:dict, output:str, compounds:str=None)->dict:
    '''Write the structures of the selected calculations of a data set
    or open database to the file output, in the order of the command
    list: an sdf file, a pdb file with a model per structure or an xyz
    file, by the ending of the name. An existing file is replaced. See
    calc_structures for the structures. Each structure comes with the
    energy of its calculation and, in kJ/mol, how far that is above the
    lowest energy of the structures of the same system and level of
    theory in the file. For the bonds, in sdf and pdb files, see
    structure_bonds; they are determined once for a system, from the
    structure with the lowest energy, such that all its structures have
    the same bonds.

    Returns the number of structures ("written") and of systems
    ("systems"), the compounds whose bonds are from a file ("file") and
    from distances ("distance"), and the calculations without a
    structure ("skipped").'''
    ending = os.path.splitext(output)[1].lower()
    if not ending in structure_formats:
        raise DBError("Cannot tell the format of %s, the name of a structure file ends in %s" %
                      ( output, ", ".join(structure_formats[:-1]) + " or " + structure_formats[-1] ))
    data    = as_dataset(data)
    summary = { "written": 0, "systems": 0, "file": set(), "distance": set(), "skipped": [] }
    structures = calc_structures(data, sel, summary["skipped"])
    if len(structures) == 0:
        if len(summary["skipped"]) == 0:
            raise DBError(no_match(data.con, sel))
        raise DBError("None of the %d selected calculations has a structure in its stored results" % len(summary["skipped"]))
    # The lowest energy per system and level of theory, and the
    # structure that has it: the one of which the bonds are used
    lowest = {}
    for st in structures:
        key = ( st["method"], st["basis"], st["system"] )
        if st["energy"] is not None and ( not key in lowest or st["energy"] < lowest[key] ):
            lowest[key] = st["energy"]
    reference = {}
    for st in structures:
        key = ( st["method"], st["basis"], st["system"] )
        st["relative"] = None
        if key in lowest and st["energy"] is not None and st["unit"].lower() == "hartree":
            st["relative"] = ( st["energy"] - lowest[key] )*hartree_kjmol
        # Structures of a system with other atoms, or another order, get their own bonds
        atoms = ( st["system"], tuple(structure_atoms(st)[0]) )
        if ( not atoms in reference or
             ( st["energy"] is not None and
               ( reference[atoms]["energy"] is None or st["energy"] < reference[atoms]["energy"] ) ) ):
            reference[atoms] = st
    if ending != ".xyz":
        if compounds is None:
            try:
                compounds = default_compounds()
            except DBError:
                # Without ACT-utilities the bonds follow from the distances
                compounds = None
        elif not os.path.isdir(compounds):
            raise DBError("No directory %s with the reference structures of the compounds" % compounds)
        source = { "file": summary["file"], "distance": summary["distance"] }
        bonds  = { atoms: structure_bonds(st, compounds, source) for atoms, st in reference.items() }
        # A compound of which one structure matched its file and another did not
        summary["file"] -= summary["distance"]
        for st in structures:
            st["bonds"] = bonds[( st["system"], tuple(structure_atoms(st)[0]) )]
    text = { ".sdf": sdf_text, ".pdb": pdb_text, ".xyz": xyz_text }[ending](structures)
    with open(output, "w") as outf:
        outf.write(text)
    summary["written"] = len(structures)
    summary["systems"] = len(set([ st["system"] for st in structures ]))
    return summary

def verify_db(con)->list:
    '''Check the database and all the files in it. Returns a list of
    problems, that is empty if all is well.'''
    problems = []
    for row in con.execute("PRAGMA integrity_check"):
        if row[0] != "ok":
            problems.append("SQLite: %s" % row[0])
    for row in con.execute("PRAGMA foreign_key_check"):
        problems.append("Row %s of table %s refers to a row that is missing from table %s" %
                        ( str(row[1]), row[0], row[2] ))
    if len(problems) > 0:
        return problems
    dicts = Dictionaries(con, Zstd())
    terms = { tid: name for tid, name in con.execute("SELECT id, name FROM term") }
    for calc_id, method, basis, calctype, system, index in con.execute("SELECT id, method, basis, calctype, system, idx FROM calc ORDER BY id").fetchall():
        label = "%s %s %s %s %s" % ( method, basis, calctype, system, index )
        kinds = [ row[0] for row in con.execute("SELECT kind FROM file WHERE calc_id = ?", ( calc_id, )) ]
        for kind in [ "log", "results" ]:
            if not kind in kinds:
                problems.append("%s: no %s file" % ( label, kind ))
        for kind in kinds:
            try:
                name, content = read_file(con, dicts, calc_id, kind)
            except DBError as err:
                problems.append("%s: %s" % ( label, str(err) ))
                continue
            if kind == "results":
                # The energies in the table must be those in the results
                stored = { terms[tid]: value for tid, value in
                           con.execute("SELECT term_id, value FROM energy WHERE calc_id = ?", ( calc_id, )) }
                try:
                    results  = json.loads(content.decode("utf-8"))
                    expected = { name: float(value) for name, value in results[p4r.energies].items()
                                 if isinstance(value, (int, float)) and not isinstance(value, bool) }
                    if stored != expected:
                        problems.append("%s: the energies in the table differ from those in the results" % label)
                except (ValueError, KeyError, AttributeError) as err:
                    problems.append("%s: the results cannot be interpreted" % label)
    return problems

def verify_member(member:dict)->list:
    '''Check a database of a data set as verify_db does and, if it comes
    from a manifest, against what the manifest says about it. Returns a
    list of problems.'''
    problems = verify_db(member["con"])
    entry    = member.get("entry")
    if entry:
        ncalc = member["con"].execute("SELECT count(*) FROM calc").fetchone()[0]
        if "calculations" in entry and entry["calculations"] != ncalc:
            problems.append("%d calculations, the manifest says %s" % ( ncalc, str(entry["calculations"]) ))
        if "sha256" in entry and entry["sha256"] != file_sha256(member["path"]):
            problems.append("The checksum of the file is not the one in the manifest")
    return problems

def db_info(con, path:str)->dict:
    '''Summary of the content of a database.'''
    info = { "meta": get_meta(con), "path": path, "size": os.path.getsize(path) }
    info["nwithdrawn"] = count_withdrawn(con)
    info["ncalc"]  = con.execute("SELECT count(*) FROM calc").fetchone()[0]
    info["groups"] = con.execute("SELECT method, basis, calctype, count(DISTINCT system), count(*) FROM calc " +
                                 "GROUP BY method, basis, calctype ORDER BY method, basis, calctype").fetchall()
    info["files"]  = con.execute("SELECT kind, count(*), sum(size), sum(length(data)) FROM file " +
                                 "GROUP BY kind ORDER BY kind").fetchall()
    info["dicts"]  = con.execute("SELECT kind, count(*), sum(length(data)) FROM dict " +
                                 "GROUP BY kind ORDER BY kind").fetchall()
    info["nterm"]  = con.execute("SELECT count(*) FROM term").fetchone()[0]
    return info

# ----------------------------------------------------------------------
# Command line
# ----------------------------------------------------------------------

def megabyte(size)->str:
    if size is None:
        size = 0
    return "%.2f MB" % ( size/1e6 )

def print_table(rows:list, header:list):
    '''Print rows in columns, the last column is not padded.'''
    rows   = [ [ str(c) if c is not None else "-" for c in row ] for row in rows ]
    widths = [ len(h) for h in header ]
    for row in rows:
        for i in range(len(row)):
            widths[i] = max(widths[i], len(row[i]))
    for row in [ header ] + rows:
        line = "  ".join([ row[i].ljust(widths[i]) for i in range(len(row)) ])
        print(line.rstrip())

def get_selection(args)->dict:
    sel = { "method": args.method, "basis": args.basis, "type": args.type,
            "system": args.system, "index": args.index, "systems": None }
    if args.sel:
        sel["systems"] = read_selection_file(args.sel)
    return sel

def cmd_create(args):
    path = create_db(args.database, args.desc)
    print("Created the empty database %s" % path)

def cmd_add(args):
    con = open_db(args.database, readonly=False)
    try:
        summary = add_calcs(con, args.dir, args.method, args.basis, level=args.level,
                            ncore=args.ncore, write_json=args.write_json,
                            update=args.update, remove_files=args.remove_files)
    finally:
        con.close()
    source = summary["compounds"]
    if source["file"] is not None:
        print("Compounds from %s (%d compounds)" % ( source["file"], source["compounds"] ))
    print("Added %d calculations from %s" % ( summary["added"],
                                             os.path.join(os.path.abspath(args.dir), args.method + "-" + args.basis) ))
    if args.update:
        print("Replaced %d calculations of which the files had changed" % summary["updated"])
    if summary["present"] > 0:
        print("%d calculations were in the database already" % summary["present"])
    if summary["completed"] > 0:
        print("Added files to %d of those of which the log file is gone" % summary["completed"])
    if args.write_json:
        print("Wrote %d %s files" % ( summary["json"], results_json ))
        if summary["moved_json"] > 0:
            print("Renamed %d %s files of calculations that did not finish to %s%s" %
                  ( summary["moved_json"], results_json, results_json, failed_ending ))
    if args.remove_files:
        if len(summary["remove_problems"]) == 0:
            print("Deleted %d files that are in the database now" % summary["removed"])
        else:
            print("Deleted %d files that are in the database now; %d files did not pass the checks or could not be deleted, all files of %d systems were kept" %
                  ( summary["removed"], len(summary["remove_problems"]), summary["kept"] ))
    for key, title in [ ( "skipped", "Skipped" ), ( "notes", "Remarks on calculations that were added" ),
                        ( "conflicts", "Files that were left alone" ) ]:
        count = {}
        for item in summary[key]:
            count[item[0]] = count.get(item[0], 0) + 1
        if len(count) > 0:
            print("%s:" % title)
            for reason in sorted(count.keys()):
                print("  %6d  %s" % ( count[reason], reason ))
    if len(summary["skipped"]) + len(summary["notes"]) + len(summary["conflicts"]) + len(summary["remove_problems"]) > 0:
        with open(args.log, "w") as outf:
            if source["file"] is not None:
                outf.write("Compounds from %s (%d compounds)\n" % ( source["file"], source["compounds"] ))
            for problem in summary["remove_problems"]:
                outf.write("Not deleted %s\n" % problem)
            for reason, path, details in summary["skipped"]:
                outf.write("Skipped %s: %s\n" % ( path, reason ))
                for detail in details:
                    outf.write("    %s\n" % detail.strip())
            for note, path in summary["notes"]:
                outf.write("Added %s: %s\n" % ( path, note ))
            for conflict, path in summary["conflicts"]:
                outf.write("Left alone %s: %s\n" % ( path, conflict ))
        print("Please check %s for the details" % args.log)

def cmd_list(args):
    data = DataSet(args.database)
    try:
        sel = get_selection(args)
        if args.withdrawn:
            # These lists are a property of each database
            rows = []
            for member in data.members:
                rows += [ ( member["label"], ) + row[:6] for row in withdrawn_calcs(member["con"], sel) ]
            print_table(rows, [ "database", "method", "basis", "type", "system", "index", "reason" ])
        elif args.count:
            print_table(count_calcs(data.con, sel), [ "method", "basis", "type", "system", "number" ])
        elif data.single():
            print_table([ row[1:8] for row in select_calcs(data.con, sel) ],
                        [ "method", "basis", "type", "system", "index", "jobtype", "natom" ])
        else:
            where = { calc_id: db for calc_id, db in data.con.execute("SELECT id, db FROM calc") }
            print_table([ row[1:8] + ( where[row[0]], ) for row in select_calcs(data.con, sel) ],
                        [ "method", "basis", "type", "system", "index", "jobtype", "natom", "database" ])
        if not args.withdrawn and len(select_calcs(data.con, sel)) == 0:
            # After the empty table, and not in what a pipe reads
            print(no_match(data.con, sel), file=sys.stderr)
    finally:
        data.close()

def format_value(value)->str:
    if value is None:
        return "-"
    elif isinstance(value, float):
        return "%.12g" % value
    elif isinstance(value, bytes):
        return "<%d bytes>" % len(value)
    return str(value)

def write_csv(filename:str, header:list, rows:list):
    with open(filename, "w", newline="") as outf:
        writer = csv.writer(outf)
        writer.writerow(header)
        for row in rows:
            out = []
            for value in row:
                if value is None:
                    out.append("")
                elif isinstance(value, float):
                    # The shortest text that gives back the same number
                    out.append(repr(value))
                elif isinstance(value, bytes):
                    out.append("<%d bytes>" % len(value))
                else:
                    out.append(value)
            writer.writerow(out)

def cmd_energies(args):
    data = DataSet(args.database, energies=True)
    hint = None
    try:
        sel = get_selection(args)
        terms, rows = energy_table(data.con, sel, args.term)
        if len(rows) == 0:
            ncalc = len(select_calcs(data.con, sel))
            if ncalc == 0:
                hint = no_match(data.con, sel)
            elif args.term:
                hint = ( "None of the %d selected calculations has an energy term %s: their terms are %s" %
                         ( ncalc, ", ".join(args.term), ", ".join(energy_table(data.con, sel)[0]) ) )
    finally:
        data.close()
    header = [ "method", "basis", "type", "system", "index" ] + terms
    rows   = [ list(row[:5]) + row[5] for row in rows ]
    if args.csv:
        write_csv(args.csv, header, rows)
        print("Wrote the energies of %d calculations to %s" % ( len(rows), args.csv ))
    else:
        print_table([ [ format_value(value) for value in row ] for row in rows ], header)
    if hint is not None:
        print(hint, file=sys.stderr)

def cmd_sql(args):
    data = DataSet(args.database, energies=True, files=True)
    try:
        header, rows = run_query(data.con, args.query)
    finally:
        data.close()
    if args.csv:
        write_csv(args.csv, header, rows)
        print("Wrote %d rows to %s" % ( len(rows), args.csv ))
    else:
        print_table([ [ format_value(value) for value in row ] for row in rows ], header)

def cmd_remove(args):
    sel = get_selection(args)
    if not args.failed and not any([ sel[key] is not None for key in sel ]):
        raise DBError("Please select what to remove, with -method, -basis, -type, -system, -index or -sel. To remove all calculations use -system '*', to remove those that did not finish -failed.")
    if args.dir is not None and not args.failed:
        raise DBError("The flag -dir goes with -failed")
    if args.dry_run and not args.failed:
        raise DBError("The flag -dry_run goes with -failed. Without -failed the script shows what the selection matches and asks before it removes anything.")
    con = open_db(args.database, readonly=args.dry_run)
    try:
        if args.failed:
            summary = failed_calcs(con, sel, ncore=args.ncore)
            calcs   = [ row for row, reason in summary["failed"] ]
            print("Read %d log files, %d calculations did not finish" % ( summary["read"], len(calcs) ))
            if len(summary["skipped"]) > 0:
                print("%d calculations could not be checked or have a log file that is not correct for another reason, they are kept" %
                      len(summary["skipped"]))
            if len(summary["failed"]) + len(summary["skipped"]) > 0:
                with open(args.log, "w") as outf:
                    for row, reason in summary["failed"]:
                        outf.write("%s-%s/%s/%s/%s: %s\n" % ( row[1:6] + ( reason, ) ))
                    for label, reason in summary["skipped"]:
                        outf.write("%s: kept, %s\n" % ( label, reason ))
                print("Please check %s for the details" % args.log)
        else:
            calcs = select_calcs(con, sel)
        if len(calcs) == 0:
            if args.failed:
                print("Nothing is removed")
            else:
                print("No calculations match the selection, nothing is removed")
                print(". ".join(selection_misses(con, sel)), file=sys.stderr)
            return
        print_counts([ row[1:5] for row in calcs ])
        if args.dry_run:
            print("These %d calculations would be removed from %s, nothing was changed" % ( len(calcs), args.database ))
            return
        # With -failed there is no question: what is removed does not
        # depend on what the user typed, -dry_run shows it beforehand,
        # and reading all the log files is typically done in a batch
        # job, where nobody can answer
        if not args.failed and not args.yes and not confirm("Remove these %d calculations from %s?" % ( len(calcs), args.database )):
            print("Nothing is removed")
            return
        nremoved = remove_calcs(con, [ row[0] for row in calcs ])
        print("Removed %d calculations from %s" % ( nremoved, args.database ))
        if args.dir is not None:
            moved = set_aside_results(args.dir, calcs)
            print("Renamed %d %s files of these calculations below %s to %s%s" %
                  ( len(moved), results_json, os.path.abspath(args.dir), results_json, failed_ending ))
        if args.compact:
            con.execute("VACUUM")
            print("Compacted the database")
    finally:
        con.close()

def cmd_reread(args):
    con = open_db(args.database, readonly=args.dry_run)
    try:
        summary = reread_calcs(con, get_selection(args), ncore=args.ncore, level=args.level,
                               dry_run=args.dry_run)
    finally:
        con.close()
    if args.dry_run:
        print("Read %d log files, the results of %d differ from those in %s, nothing was changed" %
              ( summary["read"], summary["replaced"], args.database ))
    else:
        print("Read %d log files and replaced the results of %d calculations in %s" %
              ( summary["read"], summary["replaced"], args.database ))
    problems = summary["skipped"] + summary["energies"]
    if len(problems) > 0:
        count = {}
        for label, reason in problems:
            # Counted without the message of the reader, if any
            reason = reason.split(" (")[0]
            count[reason] = count.get(reason, 0) + 1
        print("Kept the stored results of:")
        for reason in sorted(count.keys()):
            print("  %6d  %s" % ( count[reason], reason ))
        with open(args.log, "w") as outf:
            for label, reason in problems:
                outf.write("%s: %s\n" % ( label, reason ))
        print("Please check %s for the details" % args.log)

def cmd_molprop(args):
    data = DataSet(args.database, energies=True)
    try:
        summary = write_molprop_file(data, "", get_selection(args), args.output, args.logfn,
                                     { "compounds": args.compounds, "deltaEmax": args.deltaEmax,
                                       "rmax": args.rmax, "rmin": args.rmin, "deltaHF": args.deltaHF,
                                       "skipESP": args.skipESP, "reference": args.reference,
                                       "dimerselection": args.dimerselection, "verbose": args.verbose })
        label = data.label()
    finally:
        data.close()
    print("Wrote %s from %d calculations in %s" % ( args.output, summary["calcs"], label ))
    print("Please check %s for more information" % args.logfn)

def cmd_info_set(data:DataSet):
    '''Summary of a data set in more than one database.'''
    rows  = []
    size  = 0
    total = 0
    for member in data.members:
        info   = db_info(member["con"], member["path"])
        size  += info["size"]
        total += info["ncalc"]
        rows.append(( member["label"], info["meta"].get("name", ""), info["ncalc"], megabyte(info["size"]),
                      member["replaced"], member["withdrew"], info["nwithdrawn"] ))
    ncalc  = data.con.execute("SELECT count(*) FROM calc").fetchone()[0]
    groups = data.con.execute("SELECT method, basis, calctype, count(DISTINCT system), count(*) FROM calc " +
                              "GROUP BY method, basis, calctype ORDER BY method, basis, calctype").fetchall()
    print("Databases    %d" % len(data.members))
    print("Size         %s" % megabyte(size))
    print("Calculations %d" % ncalc)
    if total != ncalc:
        print("             %d calculations of earlier databases are replaced or withdrawn by later ones" %
              ( total - ncalc ))
    print()
    print_table(rows, [ "database", "name", "calculations", "size", "replaces", "withdraws", "listed as withdrawn" ])
    if len(groups) > 0:
        print()
        print_table(groups, [ "method", "basis", "type", "systems", "calculations" ])

def cmd_info(args):
    data = DataSet(args.database)
    try:
        if not data.single():
            cmd_info_set(data)
            return
        info = db_info(data.con, data.members[0]["path"])
    finally:
        data.close()
    meta = info["meta"]
    print("Database     %s" % info["path"])
    print("Name         %s" % meta.get("name", ""))
    print("Description  %s" % meta.get("description", ""))
    print("Created      %s" % meta.get("created", ""))
    print("Size         %s" % megabyte(info["size"]))
    print("Calculations %d" % info["ncalc"])
    print("Energy terms %d" % info["nterm"])
    if info["nwithdrawn"] > 0:
        print("Withdrawn    %d calculations of earlier databases, see list -withdrawn" % info["nwithdrawn"])
    if len(info["groups"]) > 0:
        print()
        print_table(info["groups"], [ "method", "basis", "type", "systems", "calculations" ])
    if len(info["files"]) > 0:
        print()
        print_table([ ( kind, number, megabyte(size), megabyte(stored) )
                      for kind, number, size, stored in info["files"] ],
                    [ "files", "number", "size", "stored" ])
    if len(info["dicts"]) > 0:
        print()
        print_table([ ( kind, number, megabyte(size) ) for kind, number, size in info["dicts"] ],
                    [ "dictionaries", "number", "size" ])

def cmd_extract(args):
    data = DataSet(args.database)
    hint = None
    try:
        sel     = get_selection(args)
        summary = extract_calcs(data, sel, args.output, args.esp)
        if summary["calcs"] == 0:
            hint = no_match(data.con, sel)
    finally:
        data.close()
    if hint is not None:
        print(hint, file=sys.stderr)
    print("Wrote %d files of %d calculations below %s" %
          ( summary["files"], summary["calcs"], os.path.abspath(args.output) ))
    if len(summary["existing"]) > 0:
        print("%d files exist already and were not overwritten:" % len(summary["existing"]))
        for path in summary["existing"][:10]:
            print("  %s" % path)
        if len(summary["existing"]) > 10:
            print("  ...")

def cmd_structures(args):
    data = DataSet(args.database)
    try:
        summary = write_structures(data, get_selection(args), args.output, args.compounds)
    finally:
        data.close()
    print("Wrote the structures of %d calculations of %d systems to %s" %
          ( summary["written"], summary["systems"], args.output ))
    def names(compounds:set)->str:
        some = sorted(compounds)
        return ", ".join(some[:10]) + ( ", ..." if len(some) > 10 else "" )
    if len(summary["file"]) > 0:
        print("The bonds of %d compounds are those of the reference structures" % len(summary["file"]))
    if len(summary["distance"]) > 0:
        print("The bonds of %d compounds follow from the distances between the atoms, as single bonds, since there is no reference structure with the same atoms: %s" %
              ( len(summary["distance"]), names(summary["distance"]) ))
    if len(summary["skipped"]) > 0:
        print("%d calculations have no structure in their stored results and were left out:" % len(summary["skipped"]))
        for label, reason in summary["skipped"][:10]:
            print("  %s: %s" % ( label, reason ))
        if len(summary["skipped"]) > 10:
            print("  ...")

def cmd_verify(args):
    # Each database is checked on its own
    failed  = []
    members = expand_databases(args.database, check=False)
    for member in members:
        member["con"] = open_db(member["path"])
        try:
            problems = verify_member(member)
            ncalc = member["con"].execute("SELECT count(*) FROM calc").fetchone()[0]
            nfile = member["con"].execute("SELECT count(*) FROM file").fetchone()[0]
        finally:
            member["con"].close()
        if len(problems) > 0:
            for problem in problems:
                print(problem)
            print("%s: %d problems" % ( member["path"], len(problems) ))
            failed.append(member["path"])
        else:
            print("%s is intact: %d calculations, %d files" % ( member["path"], ncalc, nfile ))
    if len(failed) > 0:
        sys.exit("Problems in %s" % ", ".join(failed))

def confirm(question:str)->bool:
    try:
        answer = input(question + " (yes/no) ")
    except EOFError:
        # No terminal, for instance in a batch job
        print("\nThere is nobody to answer this question here, please use -yes to go on without it")
        answer = ""
    return answer.strip().lower() == "yes"

def print_counts(keys:list):
    '''Table of the number of systems and calculations per level of
    theory and type, for tuples that start with method, basis, type and
    system.'''
    count = {}
    for row in keys:
        key = ( row[0], row[1], row[2] )
        if not key in count:
            count[key] = [ set(), 0 ]
        count[key][0].add(row[3])
        count[key][1] += 1
    print_table([ key + ( len(count[key][0]), count[key][1] ) for key in sorted(count.keys()) ],
                [ "method", "basis", "type", "systems", "calculations" ])

def cmd_merge(args):
    summary = merge_dbs(args.database, args.source, args.desc)
    print_table([ ( member["path"], member["calcs"], member["replaced"], member["withdrew"] )
                  for member in summary["members"] ],
                [ "database", "calculations", "replaces", "withdraws" ])
    print("Created the database %s with %d calculations" % ( summary["path"], summary["calcs"] ))

def cmd_manifest(args):
    manifest = write_manifest(args.output, args.database, args.desc)
    print_table([ ( entry["file"], entry["name"], entry["calculations"], entry["withdrawn"], megabyte(entry["size"]) )
                  for entry in manifest["databases"] ],
                [ "database", "name", "calculations", "listed as withdrawn", "size" ])
    print("Wrote the manifest %s for %d databases" % ( args.output, len(manifest["databases"]) ))

def cmd_withdraw(args):
    sel = get_selection(args)
    if not any([ sel[key] is not None for key in sel ]):
        raise DBError("Please select what to withdraw, with -method, -basis, -type, -system, -index or -sel.")
    path = resolve_path(args.database)
    if args.undo:
        con = open_db(path, readonly=False)
        try:
            keys = withdrawn_calcs(con, sel)
            if len(keys) == 0:
                print("No withdrawn calculations in %s match the selection, nothing is changed" % path)
                return
            print_counts(keys)
            if not args.yes and not confirm("Take these %d calculations off the list of withdrawn calculations of %s?" %
                                            ( len(keys), path )):
                print("Nothing is changed")
                return
            print("Took %d calculations off the list of withdrawn calculations of %s" %
                  ( restore_calcs(con, keys), path ))
        finally:
            con.close()
        return
    if not args.earlier:
        raise DBError("Please give the earlier database(s) that have the calculations to withdraw with -in")
    for member in expand_databases(args.earlier):
        if os.path.realpath(member["path"]) == os.path.realpath(path):
            raise DBError("%s cannot withdraw its own calculations, use the command remove for that" % path)
    data = DataSet(args.earlier)
    try:
        keys = [ row[1:6] for row in select_calcs(data.con, sel) ]
        label = data.label()
    finally:
        data.close()
    if len(keys) == 0:
        print("No calculations in %s match the selection, nothing is withdrawn" % label)
        return
    print_counts(keys)
    if not args.yes and not confirm("List these %d calculations of %s as withdrawn in %s?" % ( len(keys), label, path )):
        print("Nothing is withdrawn")
        return
    con = open_db(path, readonly=False)
    try:
        nadded = withdraw_calcs(con, keys, args.reason)
    finally:
        con.close()
    print("Listed %d calculations as withdrawn in %s" % ( nadded, path ))
    if nadded < len(keys):
        print("%d were listed already" % ( len(keys) - nadded ))

def add_selection_args(parser):
    parser.add_argument("-method", "--method", nargs="+", help="Select these QM method(s)", type=str, default=None)
    parser.add_argument("-basis", "--basis", nargs="+", help="Select these basis set(s)", type=str, default=None)
    parser.add_argument("-type", "--type", nargs="+", help="Select these type(s) of calculation, e.g. dimer-scans, dimer-sobol or monomer-esp", type=str, default=None)
    parser.add_argument("-system", "--system", nargs="+", help="Select these system(s), e.g. water#ammonia. Wildcards are allowed if you quote them, e.g. 'water#*'", type=str, default=None)
    parser.add_argument("-index", "--index", nargs="+", help="Select these index(es) of calculations, e.g. 0261", type=str, default=None)
    parser.add_argument("-sel", "--sel", help="Select the systems in this selection file, in the format used by run_calcs.py", type=str, default=None)

class Parser(argparse.ArgumentParser):
    '''A parser that explains the error of a missing database: a flag
    that takes several values, like -type, takes all the words up to the
    next flag, and so the name of a database that comes right after it.'''
    def error(self, message):
        if ( message.find("required") >= 0 and message.find("DATABASE") >= 0 and
             any([ arg.startswith("-") for arg in sys.argv[2:] ]) ):
            message += ( ". Please put the database before the flags: a flag that takes several values, like -type or -system, " +
                         "takes all the words up to the next flag, the name of the database too" )
        super().error(message)

def parse_args():
    desc = '''Manage databases with the results of Psi4 calculations. A database is a
    single file that holds, for each calculation, the Psi4 log file, the input script,
    the content of results.json and the files of ESP calculations, in compressed form.'''
    parser = Parser(description=desc)
    sub    = parser.add_subparsers(dest="command", metavar="COMMAND")
    sub.required = True

    p = sub.add_parser("create", help="Make a new, empty database")
    p.add_argument("database", metavar="NAME", help="Name of the database. The extension .db is added if there is none. An existing file is not overwritten.")
    p.add_argument("-desc", "--desc", help="Description of the content", type=str, default="")
    p.set_defaults(func=cmd_create)

    p = sub.add_parser("add", help="Read Psi4 log files and add the correct calculations",
                       description="Read the Psi4 log files below the directory METHOD-BASIS and add the calculations that are correct and complete to the database. A calculation that did not finish, of which the log file ends before the result, is not added. Calculations that are in the database already are skipped, unless -update is given. No file on disk is changed, unless -write_json or -remove_files is given.")
    p.add_argument("database", metavar="DATABASE", help="The database")
    p.add_argument("-method", "--method", help="QM method", type=str, required=True)
    p.add_argument("-basis", "--basis", help="Basis set, including -fc for frozen core calculations", type=str, required=True)
    p.add_argument("-dir", "--dir", help="Directory in which the directory METHOD-BASIS is, default the current directory", type=str, default=".")
    p.add_argument("-write_json", "--write_json", help="Write %s in the directory of each calculation that is added as well, for scripts that read it, like json2curve.py. A %s of an earlier version in the directory of a calculation that did not finish is renamed to %s%s." % ( results_json, results_json, results_json, failed_ending ), action="store_true")
    p.add_argument("-update", "--update", help="Replace a calculation that is in the database if its log file, input script, output file (.out or -output.xyz) or ESP files on disk differ from those in the database, provided that the log file is correct. Without a log file on disk, the input script, output file and ESP files that are not in the database yet are added to the calculation, and files that differ from those in the database are left alone", action="store_true")
    p.add_argument("-remove_files", "--remove_files", help="Delete the log file, the input script, the output file (.out or -output.xyz) and the ESP files of the calculations that were added from disk. Only run_calcs.py -conf -db then sees that these calculations finished. The files are deleted per system, as soon as all its calculations are stored and committed. Each file is first read back from the database and compared to the file on disk, and no file of a system is deleted if any of them differs. Other files, like %s, and the directories are left." % results_json, action="store_true")
    p.add_argument("-level", "--level", help="Compression level of zstd, default %d" % default_level, type=int, default=default_level)
    p.add_argument("-ncore", "--ncore", help="Number of cores to read log files with, default %d" % default_ncore, type=int, default=default_ncore)
    deflog = "results_db.log"
    p.add_argument("-log", "--log", help="File for the details on calculations that were skipped, default "+deflog, type=str, default=deflog)
    p.set_defaults(func=cmd_add)

    p = sub.add_parser("list", help="List calculations")
    p.add_argument("database", metavar="DATABASE", nargs="+", help="The database, or several databases or a manifest of them to read as one data set")
    add_selection_args(p)
    p.add_argument("-count", "--count", help="Print the number of calculations per system", action="store_true")
    p.add_argument("-withdrawn", "--withdrawn", help="Print the calculations of earlier databases that each database lists as withdrawn instead", action="store_true")
    p.set_defaults(func=cmd_list)

    p = sub.add_parser("energies", help="Table of energies of calculations",
                       description="Print the energies of the selected calculations, one line per calculation and one column per energy term. They are as in %s: Hartree in Psi4 calculations." % results_json)
    p.add_argument("database", metavar="DATABASE", nargs="+", help="The database, or several databases or a manifest of them to read as one data set")
    add_selection_args(p)
    p.add_argument("-term", "--term", nargs="+", help="Energy term(s) to print, e.g. InteractionEnergy, in this order. Wildcards are allowed if you quote them. Default all terms.", type=str, default=None)
    p.add_argument("-csv", "--csv", help="Write the table to this file in csv format instead of to the screen", type=str, default=None)
    p.set_defaults(func=cmd_energies)

    p = sub.add_parser("sql", help="Run an SQL query that reads from the database",
                       description="Run one SQL SELECT statement on the database. The tables are calc (id, method, basis, calctype, system, idx, jobtype, natom, added), energy (calc_id, term_id, value), term (id, name), file (calc_id, kind, name, size, ...), dict and meta. Statements that change anything are refused. With more than one database the query sees the tables calc, energy, term and file of the whole data set, and calc has a column db with the file name of the database of each calculation.")
    p.add_argument("database", metavar="DATABASE", nargs="+", help="The database, or several databases or a manifest of them to read as one data set")
    p.add_argument("query", metavar="QUERY", help="The query, in quotes")
    p.add_argument("-csv", "--csv", help="Write the result to this file in csv format instead of to the screen", type=str, default=None)
    p.set_defaults(func=cmd_sql)

    p = sub.add_parser("remove", help="Remove calculations from a database",
                       description="Remove the selected calculations with their files and energies from the database, after showing how many there are and asking for confirmation. With -failed the calculations that did not finish are removed, without a question: use -dry_run to see them first. Files on disk are not touched, unless -dir is given.")
    p.add_argument("database", metavar="DATABASE", help="The database")
    add_selection_args(p)
    p.add_argument("-failed", "--failed", help="Remove only the calculations, of the selection or else of the whole database, that did not finish: those of which the stored log file does not show the end of the calculation. An earlier version added such calculations with the energy and structure of the last step of the job. The log files are read again for this, which needs the Python modules of ACT-utilities. There is no question before they are removed, such that this works in a batch job; -dry_run shows them first.", action="store_true")
    p.add_argument("-dir", "--dir", help="With -failed: rename %s of the calculations that are removed, in their directories below the directory METHOD-BASIS in this directory, to %s%s. As long as that file is there run_calcs.py takes the calculation for finished and does not run it again." % ( results_json, results_json, failed_ending ), type=str, default=None)
    p.add_argument("-dry_run", "--dry_run", help="With -failed: only show and list what would be removed", action="store_true")
    p.add_argument("-ncore", "--ncore", help="Number of cores to read log files with for -failed, default %d" % default_ncore, type=int, default=default_ncore)
    defflog = "failed.log"
    p.add_argument("-log", "--log", help="File for the list of calculations that did not finish, with the reason for each, default "+defflog, type=str, default=defflog)
    p.add_argument("-yes", "--yes", help="Do not ask for confirmation, for instance in a batch job. Not needed with -failed", action="store_true")
    p.add_argument("-compact", "--compact", help="Rewrite the database file afterwards to make it smaller. Without this the space is reused by calculations that are added later.", action="store_true")
    p.set_defaults(func=cmd_remove)

    p = sub.add_parser("reread", help="Interpret the stored log files again",
                       description="Interpret the stored log files of the selected calculations again with the reader of this version and replace the stored results (results.json) that differ, for instance after a fix of the reader. The molprop command uses the stored results. A calculation whose log file cannot be interpreted, or whose energies would change, keeps its results; those are listed. Files on disk are not touched.")
    p.add_argument("database", metavar="DATABASE", help="The database")
    add_selection_args(p)
    p.add_argument("-dry_run", "--dry_run", help="Only count the calculations whose results would change", action="store_true")
    p.add_argument("-level", "--level", help="Compression level of zstd, default %d" % default_level, type=int, default=default_level)
    p.add_argument("-ncore", "--ncore", help="Number of cores to read log files with, default %d" % default_ncore, type=int, default=default_ncore)
    defrlog = "reread.log"
    p.add_argument("-log", "--log", help="File for the details on calculations whose results were kept, default "+defrlog, type=str, default=defrlog)
    p.set_defaults(func=cmd_reread)

    p = sub.add_parser("molprop", help="Write a molprop file for ACT",
                       description="Write an ACT molprop file for the selected calculations. Several levels of theory may be selected at once. The file is processed by alexandria edit_mp if that program is found.")
    p.add_argument("database", metavar="DATABASE", nargs="+", help="The database, or several databases or a manifest of them to read as one data set")
    add_selection_args(p)
    defname = "molprop.xml"
    p.add_argument("-o", "--output", help="Name of the output molprop file, default "+defname, type=str, default=defname)
    deltaEmax = 0.02
    p.add_argument("-dEmax", "--deltaEmax", help="Highest energy above the minimum to include. For SAPT calcs the Exchange energy will be used. If one or both of the compounds in a dimer is charged, the value provided here will be multiplied by (1+sum q) to allow for higher energies. Default "+str(deltaEmax)+" Hartree", type=float, default=deltaEmax)
    rmax = 6
    p.add_argument("-rmax", "--rmax", help="Largest distance in Angstrom between the compounds in a dimer to include. Default "+str(rmax), type=float, default=rmax)
    rmin = 1.5
    p.add_argument("-rmin", "--rmin", help="Shortest distance in Angstrom between the compounds in a dimer to include. Default "+str(rmin), type=float, default=rmin)
    p.add_argument("-dimsel", "--dimerselection", help="Extract dimer interactions based on particular calculations of compounds in a file, according to 'dimer 0xxx'. Please provide file name with this flag", type=str, default=None)
    p.add_argument("-compounds", "--compounds", help="Directory with reference structures, name.sdf for each compound, from which the bonds are taken. For compounds without a file there the bonds are determined from the coordinates of the calculations, which fails or gives wrong bond orders for some, like strained rings and hypervalent compounds. Default the directory COMPOUNDS of ACT-utilities", type=str, default=None)
    p.add_argument("-deltaHF", "--deltaHF", help="Move the HF and MP2 correction from Induction to a specific InductionCorrrection", action="store_true")
    p.add_argument("-se", "--skipESP", help="Do not write ESP data to make smaller files", action="store_true")
    ref = "Spoel2026a"
    p.add_argument("-ref", "--reference", help="Reference to insert in molprop file, default  "+ref, type=str, default=ref)
    logfn = "molprop.log"
    p.add_argument("-g", "--logfn", help="Debugging output file, default "+logfn, type=str, default=logfn)
    p.add_argument("-v", "--verbose", help="Write debugging output", action="store_true")
    p.set_defaults(func=cmd_molprop)

    p = sub.add_parser("info", help="Summary of the content of a database")
    p.add_argument("database", metavar="DATABASE", nargs="+", help="The database, or several databases or a manifest of them to read as one data set")
    p.set_defaults(func=cmd_info)

    p = sub.add_parser("extract", help="Write the files of calculations to a directory",
                       description="Write the log file, the input script, the output files and %s of the selected calculations in the directory layout of run_calcs.py. Existing files are not overwritten." % results_json)
    p.add_argument("database", metavar="DATABASE", nargs="+", help="The database, or several databases or a manifest of them to read as one data set")
    add_selection_args(p)
    p.add_argument("-o", "--output", help="Directory to write to", type=str, required=True)
    p.add_argument("-esp", "--esp", help="Write the files %s of ESP calculations as well" % " and ".join(esp_files.values()), action="store_true")
    p.set_defaults(func=cmd_extract)

    p = sub.add_parser("structures", help="Write the structures of calculations to an sdf, pdb or xyz file",
                       description="Write the three-dimensional structures of the selected calculations to one file, for instance those of the optimization and the single point calculations of a compound to look at its conformations: the final structure of an optimization and the structure of other calculations. The ending of the name of the file gives the format: an sdf file with a record per structure, a pdb file with a model per structure, which takes one system only, or an xyz file with a frame per structure. The structures are in the order of the command list. The energy of each calculation is given with its structure and, in kJ/mol, how far it is above the lowest energy of the system in the file. An existing file is replaced.")
    p.add_argument("database", metavar="DATABASE", nargs="+", help="The database, or several databases or a manifest of them to read as one data set")
    add_selection_args(p)
    p.add_argument("-o", "--output", help="Name of the structure file, ending in %s" % ( ", ".join(structure_formats[:-1]) + " or " + structure_formats[-1] ), type=str, required=True)
    p.add_argument("-compounds", "--compounds", help="Directory with reference structures, name.sdf for each compound, from which the bonds, their orders and the formal charges are taken for sdf and pdb files. For a compound without a file there, or with other atoms than the file has, atoms are bonded by a single bond if they are close. The bonds are the same in all structures of a system. Default the directory COMPOUNDS of ACT-utilities", type=str, default=None)
    p.set_defaults(func=cmd_structures)

    p = sub.add_parser("verify", help="Check that a database and all files in it are intact",
                       description="Check each database and all the files in it. For the databases of a manifest the number of calculations and the checksum are compared to the manifest as well.")
    p.add_argument("database", metavar="DATABASE", nargs="+", help="The database, or several databases or a manifest of them to read as one data set")
    p.set_defaults(func=cmd_verify)

    p = sub.add_parser("merge", help="Make a new database from several databases",
                       description="Make the new database NAME with the calculations of the given databases, which are not changed. The order matters: a calculation in a later database replaces the one with the same key (method, basis set, type, system and index) in an earlier database, and the calculations that a database lists as withdrawn are left out of those of the databases before it.")
    p.add_argument("database", metavar="NAME", help="Name of the new database. The extension .db is added if there is none. An existing file is not overwritten.")
    p.add_argument("source", metavar="DATABASE", nargs="+", help="The databases to merge, or a manifest of them, the earliest first")
    p.add_argument("-desc", "--desc", help="Description of the content", type=str, default="")
    p.set_defaults(func=cmd_merge)

    p = sub.add_parser("manifest", help="Write the list of the databases of a data set",
                       description="Write a manifest: a JSON file with the name, the number of calculations, the size and the SHA-256 checksum of each of the databases, in the order given, which is the order in which they count. The commands that read take the manifest instead of the databases, that have to stay where they are relative to it. An existing manifest is replaced.")
    p.add_argument("database", metavar="DATABASE", nargs="+", help="The databases, the earliest first. A manifest stands for the databases in it.")
    defman = "manifest.json"
    p.add_argument("-o", "--output", help="Name of the manifest, default "+defman, type=str, default=defman)
    p.add_argument("-desc", "--desc", help="Description of the data set", type=str, default="")
    p.set_defaults(func=cmd_manifest)

    p = sub.add_parser("withdraw", help="List calculations of earlier databases as withdrawn",
                       description="For a data set in several databases: note in DATABASE that the selected calculations of the earlier databases given with -in are not to be used anymore. The earlier databases are not changed. When the databases are read as one data set, with DATABASE after the earlier ones, the withdrawn calculations are left out. To remove calculations from a database itself use the command remove.")
    p.add_argument("database", metavar="DATABASE", help="The database that gets the list")
    p.add_argument("-in", "--in", dest="earlier", metavar="EARLIER", nargs="+", help="The earlier database(s) or manifest in which the calculations are", type=str, default=None)
    add_selection_args(p)
    p.add_argument("-reason", "--reason", help="Why the calculations are withdrawn", type=str, default="")
    p.add_argument("-undo", "--undo", help="Take the selected calculations off the list of DATABASE instead", action="store_true")
    p.add_argument("-yes", "--yes", help="Do not ask for confirmation", action="store_true")
    p.set_defaults(func=cmd_withdraw)

    return parser.parse_args()

def main():
    args = parse_args()
    try:
        args.func(args)
        # Write what is left now, such that a closed pipe shows up here
        sys.stdout.flush()
    except BrokenPipeError:
        # The output went to a program that stopped reading, like less or
        # head. Stop quietly, as other command line tools do, without
        # Python complaining once more when it flushes the output at exit.
        devnull = os.open(os.devnull, os.O_WRONLY)
        os.dup2(devnull, sys.stdout.fileno())
        sys.exit(141)
    except DBError as err:
        sys.exit("Error: %s" % str(err))
    except sqlite3.Error as err:
        sys.exit("Database error: %s" % str(err))

if __name__ == "__main__":
    main()
