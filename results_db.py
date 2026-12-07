#!/usr/bin/env python3

'''Manage databases with the results of Psi4 calculations.

A database is one SQLite file. For each calculation it holds the Psi4
log file, the input script, the content of results.json and, for ESP
calculations, the grid and the potential on it. The files are compressed
with zstd. The energies are stored as numbers as well, such that they
can be queried without unpacking anything.

The script never changes directory, and does not follow symbolic links
below the directories it is given.'''

import argparse, csv, fnmatch, gzip, hashlib, json, os, pathlib, sqlite3, sys, tempfile, time, zlib
from multiprocessing import Pool, cpu_count
# The reader of Psi4 log files
import generate_json as gj

schema_version   = 1
default_level    = 10
default_ncore    = 4
# The directories of run_calcs.py are named complex-calc
complexes        = [ "monomer", "dimer" ]
calcs            = [ "opt", "sp", "scans", "esp" ]
# Kinds of files of a calculation and the kinds extracted by default
all_kinds        = [ "input", "log", "results", "grid", "esp" ]
esp_files        = { "grid": "grid.dat", "esp": "grid_esp.dat" }
results_json     = "results.json"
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
        con.executescript("BEGIN;" + schema + "COMMIT;")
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

def open_db(path:str, readonly:bool=True):
    '''Open an existing database and check that it is one of ours.'''
    if not os.path.isfile(path):
        if os.path.isfile(db_path(path)):
            path = db_path(path)
        else:
            raise DBError("No such database %s" % path)
    try:
        if readonly:
            uri = pathlib.Path(os.path.abspath(path)).as_uri() + "?mode=ro"
            con = sqlite3.connect(uri, uri=True, isolation_level=None)
        else:
            con = sqlite3.connect(path, isolation_level=None)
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

def read_calc(job:dict)->dict:
    '''Read the files of one calculation and interpret the log file.
    Returns the job with the content of the files, or with the reason
    why there are no correct results. This is run in parallel.

    For a calculation that is in the database already the job holds,
    under "stored", the size and checksum of its files there. The log
    file is then interpreted only if a file on disk differs from those,
    otherwise "unchanged" is set.'''
    inddir = job["dir"]
    index  = job["index"]
    stored = job.get("stored")
    job["files"]     = {}
    job["paths"]     = {}
    job["reason"]    = None
    job["notes"]     = []
    job["unchanged"] = False
    logfile, msg = gj.find_log(inddir, index)
    if logfile is None:
        if not msg.startswith("No log file"):
            job["reason"] = "both a .log and a .log.gz file"
        elif stored is not None:
            # The files of a calculation in the database may be gone
            job["unchanged"] = True
        else:
            job["reason"] = "no log file"
        return job
    if os.path.islink(logfile):
        job["reason"] = "symbolic link, not followed"
        return job
    try:
        logdata = gj.read_log_bytes(logfile)
    except (OSError, EOFError, zlib.error) as err:
        job["reason"] = "log file cannot be read"
        job["notes"].append(str(err))
        return job
    # The files to store as they are on disk
    disk  = { "log": ( logfile, logdata ) }
    names = { "input": index + ".py" }
    if job["calc"] == "esp":
        names.update(esp_files)
    for kind, name in names.items():
        path = os.path.join(inddir, name)
        data = read_plain_file(path)
        if data is not None:
            disk[kind] = ( path, data )
    if stored is not None:
        changed = False
        for kind, ( path, data ) in disk.items():
            if (not kind in stored or stored[kind][0] != len(data) or
                stored[kind][1] != hashlib.sha256(data).digest()):
                changed = True
        if not changed:
            job["unchanged"] = True
            return job

    results, msgs = gj.read_psi4_log(logfile, job["lot"], job["calc"], job["compounds"],
                                     job["monoq"], index, job["system"],
                                     lines=gj.log_lines(logdata))
    if results is None:
        job["reason"] = "log file not correct or not complete"
        job["notes"]  = msgs
        return job
    text = gj.json_text(results)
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
            olden = json.loads(oldtext).get(gj.energies, {})
            if olden != results[gj.energies]:
                job["notes"].append("energies in the existing %s differ from those in the log file" % results_json)
        except (OSError, ValueError, AttributeError) as err:
            job["notes"].append("existing %s cannot be read" % results_json)
    if job["write_json"] and oldtext != text and not os.path.islink(resjson):
        # As generate_json.py does, keep a backup of the existing file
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
        for name, value in results[gj.energies].items():
            if isinstance(value, (int, float)) and not isinstance(value, bool):
                self.con.execute("INSERT INTO energy VALUES (?, ?, ?)",
                                 ( calc_id, self.term_id(name), float(value) ))
        for kind, ( name, data ) in job["files"].items():
            if kind in self.pending:
                self.pending[kind].append(( calc_id, name, data ))
                self.npbytes[kind] += len(data)
                if (len(self.pending[kind]) >= dict_max_samples or
                    self.npbytes[kind] >= dict_max_bytes):
                    self.train(kind)
            else:
                self.insert_file(calc_id, kind, name, data)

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
                    data = gj.read_log_bytes(path)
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
    topdir to the database, in one transaction.

    monoq holds charge, multiplicity and number of atoms of the
    compounds; by default it is taken from alexandria.json.

    With update, a calculation that is in the database is replaced if
    its log file, input script or ESP files on disk differ from those in
    the database, provided that the log file is correct.

    With remove_files the files on disk that were stored (log file,
    input script and ESP files, not results.json) are deleted afterwards,
    see remove_stored_files.

    Returns a dictionary with the number of calculations that were
    added ("added"), replaced ("updated") and present already
    ("present"), the number of files written with write_json ("json")
    and deleted with remove_files ("removed"), and lists of ( reason,
    directory, details ) for calculations that were skipped ("skipped"),
    of ( note, directory ) for remarks on those that were added
    ("notes"), and of the problems that kept remove_files from deleting
    files ("remove_problems").'''
    lot  = method + "-" + basis
    root = os.path.join(os.path.abspath(topdir), lot)
    if not os.path.isdir(root):
        raise DBError("No such directory %s" % root)
    if monoq is None:
        try:
            monoq = gj.get_monoq()
        except ImportError as err:
            raise DBError("Adding calculations needs the Python modules of ACT-utilities (%s)" % str(err))
    summary = { "added": 0, "updated": 0, "present": 0, "json": 0, "removed": 0,
                "skipped": [], "notes": [], "remove_problems": [] }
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
                    if len(indices) > 0:
                        summary["skipped"].append(( "compound not in %s" % gj.monoq_data, sysdir,
                                                    [ "%d calculations, compound %s" % ( len(indices), ", ".join(missing) ) ] ))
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
    stored  = []
    con.execute("BEGIN IMMEDIATE")
    try:
        writer = Writer(con, zs, level)
        if nworker > 1:
            pool  = Pool(nworker)
            calcs_read = pool.imap(read_calc, jobs, chunksize=4)
        else:
            calcs_read = map(read_calc, jobs)
        for job in calcs_read:
            replace = job.get("stored") is not None
            if job["unchanged"]:
                summary["present"] += 1
                continue
            if job["reason"] is not None:
                reason = job["reason"]
                if replace:
                    reason += ", the calculation in the database is kept"
                summary["skipped"].append(( reason, job["dir"], job["notes"] ))
                continue
            if replace:
                writer.remove(method, basis, job)
                summary["updated"] += 1
            else:
                summary["added"] += 1
            writer.add(method, basis, job)
            stored.append(( job["calctype"], job["system"], job["index"], job["paths"] ))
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
        writer.finish()
        con.execute("COMMIT")
    except BaseException:
        con.execute("ROLLBACK")
        raise
    finally:
        if pool:
            pool.terminate()
            pool.join()
    if remove_files:
        summary["removed"], summary["remove_problems"] = remove_stored_files(con, zs, method, basis, stored)
    return summary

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
    calc and its parameters. The selection may have lists under the keys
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
# Molprop files
# ----------------------------------------------------------------------

class DBSource:
    '''Selected calculations at one level of theory in a database, in
    the form that add_monomers and add_dimers of write_molprop.py take
    them. It is the counterpart of DirectorySource there.'''
    def __init__(self, con, dicts:Dictionaries, name:str, method:str, basis:str, rows:list):
        '''rows are calculations as select_calcs gives them, name is
        used in messages.'''
        self.con    = con
        self.dicts  = dicts
        self.name   = name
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
        return "%s: %s-%s/%s/%s/%s" % ( self.name, self.method, self.basis, calctype, system, index )

    def results(self, calctype:str, system:str, index:str):
        name, content = read_file(self.con, self.dicts, self.calcs[calctype][system][index], "results")
        if content is None:
            return None
        return json.loads(content.decode("utf-8"))

    def interaction_energies(self, calctype:str, system:str)->list:
        # Of all calculations of the complex in the database, like
        # write_molprop.py takes all of those in the directory
        return [ row[0] for row in self.con.execute(
            "SELECT value FROM energy JOIN term ON term.id = term_id JOIN calc ON calc.id = calc_id " +
            "WHERE term.name = 'InteractionEnergy' AND method = ? AND basis = ? AND calctype = ? AND system = ?",
            ( self.method, self.basis, calctype, system )) ]

    def potential(self, calctype:str, system:str, index:str)->list:
        from write_molprop import esp_points
        calc_id = self.calcs[calctype][system][index]
        name, grid = read_file(self.con, self.dicts, calc_id, "grid")
        name, esp  = read_file(self.con, self.dicts, calc_id, "esp")
        if grid is None or esp is None:
            return []
        return esp_points(grid.decode("utf-8").splitlines(), esp.decode("utf-8").splitlines(), system)

def write_molprop_file(con, name:str, sel:dict, output:str, logfn:str, options:dict)->dict:
    '''Write a molprop file for the selected calculations with the
    code of write_molprop.py. The options are those of that script:
    compounds, deltaEmax, rmax, rmin, deltaHF, skipESP, reference,
    dimerselection and verbose. Returns the number of calculations and
    whether the file was processed by alexandria edit_mp.'''
    try:
        import write_molprop as wm
        import molprops
        from mol_csv_api import Molecules
    except ImportError as err:
        raise DBError("Writing molprop files needs the Python modules of ACT-utilities and RDKit (%s)" % str(err))
    rows = select_calcs(con, sel)
    if len(rows) == 0:
        raise DBError("No calculations match the selection")
    dicts   = Dictionaries(con, Zstd())
    sources = []
    for row in rows:
        lot = ( row[1], row[2] )
        if not lot in [ ( m, b ) for m, b, source in sources ]:
            sources.append(( lot[0], lot[1], DBSource(con, dicts, name, lot[0], lot[1], rows) ))
    args = argparse.Namespace(method=None, basis=None, selection=None, json=False, forceMax=1,
                              dimerselection=options.get("dimerselection"),
                              compounds=os.path.abspath(options.get("compounds", "COMPOUNDS")),
                              deltaEmax=options.get("deltaEmax", 0.02),
                              rmax=options.get("rmax", 6), rmin=options.get("rmin", 1.5),
                              deltaHF=options.get("deltaHF", False),
                              skipESP=options.get("skipESP", False),
                              reference=options.get("reference", "Spoel2026a"))
    if options.get("verbose", False):
        wm.write_xml_debug = True
        molprops.set_molprops_debug(True)
    act_mols = Molecules()
    act_mols.read_default()
    output = os.path.abspath(output)
    # The temporary file is next to the output and is ours to remove
    fd, tempxml = tempfile.mkstemp(suffix=".xml", prefix="molprop-", dir=os.path.dirname(output))
    os.close(fd)
    try:
        with open(logfn, "w") as logf:
            edited = wm.write_molprops(args, act_mols, sources, tempxml, output, logf)
    finally:
        if os.path.exists(tempxml):
            os.remove(tempxml)
    return { "calcs": len(rows), "edit_mp": edited }

# ----------------------------------------------------------------------
# Getting files out and checking
# ----------------------------------------------------------------------

def extract_calcs(con, sel:dict, outdir:str, esp:bool=False)->dict:
    '''Write the log file, the input script and results.json of the
    selected calculations below outdir, in the directory layout of
    run_calcs.py, and the ESP files as well if esp is set. Existing files
    are not overwritten. Returns the number of calculations and of files
    written and the list of files that exist already.'''
    outdir  = os.path.abspath(outdir)
    dicts   = Dictionaries(con, Zstd())
    kinds   = [ "input", "log", "results" ]
    if esp:
        kinds += list(esp_files.keys())
    summary = { "calcs": 0, "files": 0, "existing": [] }
    for row in select_calcs(con, sel):
        calc_id, method, basis, calctype, system, index = row[:6]
        mydir = os.path.join(outdir, method + "-" + basis, calctype, system, index)
        os.makedirs(mydir, exist_ok=True)
        summary["calcs"] += 1
        for kind in kinds:
            name, content = read_file(con, dicts, calc_id, kind)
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
                    expected = { name: float(value) for name, value in results[gj.energies].items()
                                 if isinstance(value, (int, float)) and not isinstance(value, bool) }
                    if stored != expected:
                        problems.append("%s: the energies in the table differ from those in the results" % label)
                except (ValueError, KeyError, AttributeError) as err:
                    problems.append("%s: the results cannot be interpreted" % label)
    return problems

def db_info(con, path:str)->dict:
    '''Summary of the content of a database.'''
    info = { "meta": get_meta(con), "path": path, "size": os.path.getsize(path) }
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
    print("Added %d calculations from %s" % ( summary["added"],
                                             os.path.join(os.path.abspath(args.dir), args.method + "-" + args.basis) ))
    if args.update:
        print("Replaced %d calculations of which the files had changed" % summary["updated"])
    if summary["present"] > 0:
        print("%d calculations were in the database already" % summary["present"])
    if args.write_json:
        print("Wrote %d %s files" % ( summary["json"], results_json ))
    if args.remove_files:
        if len(summary["remove_problems"]) == 0:
            print("Deleted %d files that are in the database now" % summary["removed"])
        elif summary["removed"] == 0:
            print("No files were deleted, since %d of them could not be checked against the database" %
                  len(summary["remove_problems"]))
        else:
            print("Deleted %d files that are in the database now, %d could not be deleted" %
                  ( summary["removed"], len(summary["remove_problems"]) ))
    for key, title in [ ( "skipped", "Skipped" ), ( "notes", "Remarks on calculations that were added" ) ]:
        count = {}
        for item in summary[key]:
            count[item[0]] = count.get(item[0], 0) + 1
        if len(count) > 0:
            print("%s:" % title)
            for reason in sorted(count.keys()):
                print("  %6d  %s" % ( count[reason], reason ))
    if len(summary["skipped"]) + len(summary["notes"]) + len(summary["remove_problems"]) > 0:
        with open(args.log, "w") as outf:
            for problem in summary["remove_problems"]:
                outf.write("Not deleted %s\n" % problem)
            for reason, path, details in summary["skipped"]:
                outf.write("Skipped %s: %s\n" % ( path, reason ))
                for detail in details:
                    outf.write("    %s\n" % detail.strip())
            for note, path in summary["notes"]:
                outf.write("Added %s: %s\n" % ( path, note ))
        print("Please check %s for the details" % args.log)

def cmd_list(args):
    con = open_db(args.database)
    sel = get_selection(args)
    if args.count:
        print_table(count_calcs(con, sel), [ "method", "basis", "type", "system", "number" ])
    else:
        print_table([ row[1:8] for row in select_calcs(con, sel) ],
                    [ "method", "basis", "type", "system", "index", "jobtype", "natom" ])
    con.close()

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
    con = open_db(args.database)
    terms, rows = energy_table(con, get_selection(args), args.term)
    con.close()
    header = [ "method", "basis", "type", "system", "index" ] + terms
    rows   = [ list(row[:5]) + row[5] for row in rows ]
    if args.csv:
        write_csv(args.csv, header, rows)
        print("Wrote the energies of %d calculations to %s" % ( len(rows), args.csv ))
    else:
        print_table([ [ format_value(value) for value in row ] for row in rows ], header)

def cmd_sql(args):
    con = open_db(args.database)
    header, rows = run_query(con, args.query)
    con.close()
    if args.csv:
        write_csv(args.csv, header, rows)
        print("Wrote %d rows to %s" % ( len(rows), args.csv ))
    else:
        print_table([ [ format_value(value) for value in row ] for row in rows ], header)

def cmd_remove(args):
    sel = get_selection(args)
    if not any([ sel[key] is not None for key in sel ]):
        raise DBError("Please select what to remove, with -method, -basis, -type, -system, -index or -sel. To remove all calculations use -system '*'.")
    con = open_db(args.database, readonly=False)
    try:
        calcs = select_calcs(con, sel)
        if len(calcs) == 0:
            print("No calculations match the selection, nothing is removed")
            return
        count = {}
        for row in calcs:
            key = ( row[1], row[2], row[3] )
            if not key in count:
                count[key] = [ set(), 0 ]
            count[key][0].add(row[4])
            count[key][1] += 1
        print_table([ key + ( len(count[key][0]), count[key][1] ) for key in sorted(count.keys()) ],
                    [ "method", "basis", "type", "systems", "calculations" ])
        if not args.yes:
            try:
                answer = input("Remove these %d calculations from %s? (yes/no) " % ( len(calcs), args.database ))
            except EOFError:
                answer = ""
            if answer.strip().lower() != "yes":
                print("Nothing is removed")
                return
        nremoved = remove_calcs(con, [ row[0] for row in calcs ])
        print("Removed %d calculations from %s" % ( nremoved, args.database ))
        if args.compact:
            con.execute("VACUUM")
            print("Compacted the database")
    finally:
        con.close()

def cmd_molprop(args):
    con = open_db(args.database)
    try:
        summary = write_molprop_file(con, args.database, get_selection(args), args.output, args.logfn,
                                     { "compounds": args.compounds, "deltaEmax": args.deltaEmax,
                                       "rmax": args.rmax, "rmin": args.rmin, "deltaHF": args.deltaHF,
                                       "skipESP": args.skipESP, "reference": args.reference,
                                       "dimerselection": args.dimerselection, "verbose": args.verbose })
    finally:
        con.close()
    print("Wrote %s from %d calculations in %s" % ( args.output, summary["calcs"], args.database ))
    print("Please check %s for more information" % args.logfn)

def cmd_info(args):
    con  = open_db(args.database)
    path = args.database if os.path.isfile(args.database) else db_path(args.database)
    info = db_info(con, path)
    con.close()
    meta = info["meta"]
    print("Database     %s" % info["path"])
    print("Name         %s" % meta.get("name", ""))
    print("Description  %s" % meta.get("description", ""))
    print("Created      %s" % meta.get("created", ""))
    print("Size         %s" % megabyte(info["size"]))
    print("Calculations %d" % info["ncalc"])
    print("Energy terms %d" % info["nterm"])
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
    con = open_db(args.database)
    summary = extract_calcs(con, get_selection(args), args.output, args.esp)
    con.close()
    print("Wrote %d files of %d calculations below %s" %
          ( summary["files"], summary["calcs"], os.path.abspath(args.output) ))
    if len(summary["existing"]) > 0:
        print("%d files exist already and were not overwritten:" % len(summary["existing"]))
        for path in summary["existing"][:10]:
            print("  %s" % path)
        if len(summary["existing"]) > 10:
            print("  ...")

def cmd_verify(args):
    con = open_db(args.database)
    problems = verify_db(con)
    ncalc = con.execute("SELECT count(*) FROM calc").fetchone()[0]
    nfile = con.execute("SELECT count(*) FROM file").fetchone()[0]
    con.close()
    if len(problems) > 0:
        for problem in problems:
            print(problem)
        sys.exit("%s: %d problems" % ( args.database, len(problems) ))
    print("%s is intact: %d calculations, %d files" % ( args.database, ncalc, nfile ))

def add_selection_args(parser):
    parser.add_argument("-method", "--method", nargs="+", help="Select these QM method(s)", type=str, default=None)
    parser.add_argument("-basis", "--basis", nargs="+", help="Select these basis set(s)", type=str, default=None)
    parser.add_argument("-type", "--type", nargs="+", help="Select these type(s) of calculation, e.g. dimer-scans or monomer-esp", type=str, default=None)
    parser.add_argument("-system", "--system", nargs="+", help="Select these system(s), e.g. water#ammonia. Wildcards are allowed if you quote them, e.g. 'water#*'", type=str, default=None)
    parser.add_argument("-index", "--index", nargs="+", help="Select these index(es) of calculations, e.g. 0261", type=str, default=None)
    parser.add_argument("-sel", "--sel", help="Select the systems in this selection file, in the format used by run_calcs.py", type=str, default=None)

def parse_args():
    desc = '''Manage databases with the results of Psi4 calculations. A database is a
    single file that holds, for each calculation, the Psi4 log file, the input script,
    the content of results.json and the files of ESP calculations, in compressed form.'''
    parser = argparse.ArgumentParser(description=desc)
    sub    = parser.add_subparsers(dest="command", metavar="COMMAND")
    sub.required = True

    p = sub.add_parser("create", help="Make a new, empty database")
    p.add_argument("database", metavar="NAME", help="Name of the database. The extension .db is added if there is none. An existing file is not overwritten.")
    p.add_argument("-desc", "--desc", help="Description of the content", type=str, default="")
    p.set_defaults(func=cmd_create)

    p = sub.add_parser("add", help="Read Psi4 log files and add the correct calculations",
                       description="Read the Psi4 log files below the directory METHOD-BASIS and add the calculations that are correct and complete to the database. Calculations that are in the database already are skipped, unless -update is given. No file on disk is changed, unless -write_json or -remove_files is given.")
    p.add_argument("database", metavar="DATABASE", help="The database")
    p.add_argument("-method", "--method", help="QM method", type=str, required=True)
    p.add_argument("-basis", "--basis", help="Basis set, including -fc for frozen core calculations", type=str, required=True)
    p.add_argument("-dir", "--dir", help="Directory in which the directory METHOD-BASIS is, default the current directory", type=str, default=".")
    p.add_argument("-write_json", "--write_json", help="Write %s in the directory of each calculation that is added as well, as generate_json.py does" % results_json, action="store_true")
    p.add_argument("-update", "--update", help="Replace a calculation that is in the database if its log file, input script or ESP files on disk differ from those in the database, provided that the log file is correct", action="store_true")
    p.add_argument("-remove_files", "--remove_files", help="Delete the log file, the input script and the ESP files of the calculations that were added from disk. Each file is first read back from the database and compared to the file on disk, and nothing is deleted if any of them differs. Other files, like %s, and the directories are left." % results_json, action="store_true")
    p.add_argument("-level", "--level", help="Compression level of zstd, default %d" % default_level, type=int, default=default_level)
    p.add_argument("-ncore", "--ncore", help="Number of cores to read log files with, default %d" % default_ncore, type=int, default=default_ncore)
    deflog = "results_db.log"
    p.add_argument("-log", "--log", help="File for the details on calculations that were skipped, default "+deflog, type=str, default=deflog)
    p.set_defaults(func=cmd_add)

    p = sub.add_parser("list", help="List calculations")
    p.add_argument("database", metavar="DATABASE", help="The database")
    add_selection_args(p)
    p.add_argument("-count", "--count", help="Print the number of calculations per system", action="store_true")
    p.set_defaults(func=cmd_list)

    p = sub.add_parser("energies", help="Table of energies of calculations",
                       description="Print the energies of the selected calculations, one line per calculation and one column per energy term. They are as in %s: Hartree in Psi4 calculations." % results_json)
    p.add_argument("database", metavar="DATABASE", help="The database")
    add_selection_args(p)
    p.add_argument("-term", "--term", nargs="+", help="Energy term(s) to print, e.g. InteractionEnergy, in this order. Wildcards are allowed if you quote them. Default all terms.", type=str, default=None)
    p.add_argument("-csv", "--csv", help="Write the table to this file in csv format instead of to the screen", type=str, default=None)
    p.set_defaults(func=cmd_energies)

    p = sub.add_parser("sql", help="Run an SQL query that reads from the database",
                       description="Run one SQL SELECT statement on the database. The tables are calc (id, method, basis, calctype, system, idx, jobtype, natom, added), energy (calc_id, term_id, value), term (id, name), file (calc_id, kind, name, size, ...), dict and meta. Statements that change anything are refused.")
    p.add_argument("database", metavar="DATABASE", help="The database")
    p.add_argument("query", metavar="QUERY", help="The query, in quotes")
    p.add_argument("-csv", "--csv", help="Write the result to this file in csv format instead of to the screen", type=str, default=None)
    p.set_defaults(func=cmd_sql)

    p = sub.add_parser("remove", help="Remove calculations from a database",
                       description="Remove the selected calculations with their files and energies from the database, after showing how many there are and asking for confirmation. Files on disk are not touched.")
    p.add_argument("database", metavar="DATABASE", help="The database")
    add_selection_args(p)
    p.add_argument("-yes", "--yes", help="Do not ask for confirmation", action="store_true")
    p.add_argument("-compact", "--compact", help="Rewrite the database file afterwards to make it smaller. Without this the space is reused by calculations that are added later.", action="store_true")
    p.set_defaults(func=cmd_remove)

    p = sub.add_parser("molprop", help="Write a molprop file for ACT",
                       description="Write an ACT molprop file for the selected calculations, like write_molprop.py does for directories with %s files, and with the same options. Several levels of theory may be selected at once." % results_json)
    p.add_argument("database", metavar="DATABASE", help="The database")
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
    compounds = "COMPOUNDS"
    p.add_argument("-compounds", "--compounds", help="Directory with reference structures, name.sdf for each compound, from which the bonds are taken. For compounds without a file there the bonds are determined from the coordinates of the calculations. Default "+compounds, type=str, default=compounds)
    p.add_argument("-deltaHF", "--deltaHF", help="Move the HF and MP2 correction from Induction to a specific InductionCorrrection", action="store_true")
    p.add_argument("-se", "--skipESP", help="Do not write ESP data to make smaller files", action="store_true")
    ref = "Spoel2026a"
    p.add_argument("-ref", "--reference", help="Reference to insert in molprop file, default  "+ref, type=str, default=ref)
    logfn = "write_molprop.log"
    p.add_argument("-g", "--logfn", help="Debugging output file, default "+logfn, type=str, default=logfn)
    p.add_argument("-v", "--verbose", help="Write debugging output", action="store_true")
    p.set_defaults(func=cmd_molprop)

    p = sub.add_parser("info", help="Summary of the content of a database")
    p.add_argument("database", metavar="DATABASE", help="The database")
    p.set_defaults(func=cmd_info)

    p = sub.add_parser("extract", help="Write the files of calculations to a directory",
                       description="Write the log file, the input script and %s of the selected calculations in the directory layout of run_calcs.py. Existing files are not overwritten." % results_json)
    p.add_argument("database", metavar="DATABASE", help="The database")
    add_selection_args(p)
    p.add_argument("-o", "--output", help="Directory to write to", type=str, required=True)
    p.add_argument("-esp", "--esp", help="Write the files %s of ESP calculations as well" % " and ".join(esp_files.values()), action="store_true")
    p.set_defaults(func=cmd_extract)

    p = sub.add_parser("verify", help="Check that a database and all files in it are intact")
    p.add_argument("database", metavar="DATABASE", help="The database")
    p.set_defaults(func=cmd_verify)

    return parser.parse_args()

def main():
    args = parse_args()
    try:
        args.func(args)
    except DBError as err:
        sys.exit("Error: %s" % str(err))
    except sqlite3.Error as err:
        sys.exit("Database error: %s" % str(err))

if __name__ == "__main__":
    main()
