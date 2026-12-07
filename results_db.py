#!/usr/bin/env python3

'''Manage databases with the results of Psi4 calculations.

A database is one SQLite file. For each calculation it holds the Psi4
log file, the input script, the content of results.json and, for ESP
calculations, the grid and the potential on it. The files are compressed
with zstd. The energies are stored as numbers as well, such that they
can be queried without unpacking anything.

The script never changes directory, and does not follow symbolic links
below the directories it is given.'''

import argparse, gzip, hashlib, json, os, pathlib, sqlite3, sys, time, zlib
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
    why there are no correct results. This is run in parallel.'''
    inddir = job["dir"]
    index  = job["index"]
    job["files"]  = {}
    job["reason"] = None
    job["notes"]  = []
    logfile, msg = gj.find_log(inddir, index)
    if logfile is None:
        if msg.startswith("No log file"):
            job["reason"] = "no log file"
        else:
            job["reason"] = "both a .log and a .log.gz file"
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
    results, msgs = gj.read_psi4_log(logfile, job["lot"], job["calc"], job["compounds"],
                                     job["monoq"], index, job["system"],
                                     lines=gj.log_lines(logdata))
    if results is None:
        job["reason"] = "log file not correct or not complete"
        job["notes"]  = msgs
        return job
    text = gj.json_text(results)
    job["results"] = results
    job["files"]["log"]     = ( os.path.basename(logfile), logdata )
    job["files"]["results"] = ( results_json, text.encode("utf-8") )
    inpname = index + ".py"
    inpdata = read_plain_file(os.path.join(inddir, inpname))
    if inpdata is not None:
        job["files"]["input"] = ( inpname, inpdata )
    if job["calc"] == "esp":
        for kind, name in esp_files.items():
            data = read_plain_file(os.path.join(inddir, name))
            if data is not None:
                job["files"][kind] = ( name, data )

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

def add_calcs(con, topdir:str, method:str, basis:str, monoq:dict=None,
              level:int=default_level, ncore:int=1, write_json:bool=False)->dict:
    '''Add the correct calculations below the directory method-basis in
    topdir to the database, in one transaction.

    monoq holds charge, multiplicity and number of atoms of the
    compounds; by default it is taken from alexandria.json.

    Returns a dictionary with the number of calculations that were
    added ("added") and present already ("present"), the number of files
    written with write_json ("json"), and lists of ( reason, directory,
    details ) for calculations that were skipped ("skipped") and of
    ( note, directory ) for remarks on those that were added ("notes").'''
    lot  = method + "-" + basis
    root = os.path.join(os.path.abspath(topdir), lot)
    if not os.path.isdir(root):
        raise DBError("No such directory %s" % root)
    if monoq is None:
        try:
            monoq = gj.get_monoq()
        except ImportError as err:
            raise DBError("Adding calculations needs the Python modules of ACT-utilities (%s)" % str(err))
    summary = { "added": 0, "present": 0, "json": 0, "skipped": [], "notes": [] }
    present = set(con.execute("SELECT calctype, system, idx FROM calc WHERE method = ? AND basis = ?",
                              ( method, basis )))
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
                    if ( calctype, system, index ) in present:
                        summary["present"] += 1
                        continue
                    jobs.append({ "dir": os.path.join(sysdir, index), "lot": lot,
                                  "calctype": calctype, "calc": calc, "system": system,
                                  "index": index, "compounds": compounds,
                                  "monoq": mymonoq, "write_json": write_json })
    for reason, path in links:
        summary["skipped"].append(( reason, path, [] ))

    zs      = Zstd()
    nworker = min(ncore, cpu_count(), len(jobs))
    pool    = None
    con.execute("BEGIN IMMEDIATE")
    try:
        writer = Writer(con, zs, level)
        if nworker > 1:
            pool  = Pool(nworker)
            calcs_read = pool.imap(read_calc, jobs, chunksize=4)
        else:
            calcs_read = map(read_calc, jobs)
        for job in calcs_read:
            if job["reason"] is not None:
                summary["skipped"].append(( job["reason"], job["dir"], job["notes"] ))
                continue
            writer.add(method, basis, job)
            summary["added"] += 1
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
                            ncore=args.ncore, write_json=args.write_json)
    finally:
        con.close()
    print("Added %d calculations from %s" % ( summary["added"],
                                             os.path.join(os.path.abspath(args.dir), args.method + "-" + args.basis) ))
    if summary["present"] > 0:
        print("%d calculations were in the database already" % summary["present"])
    if args.write_json:
        print("Wrote %d %s files" % ( summary["json"], results_json ))
    for key, title in [ ( "skipped", "Skipped" ), ( "notes", "Remarks on calculations that were added" ) ]:
        count = {}
        for item in summary[key]:
            count[item[0]] = count.get(item[0], 0) + 1
        if len(count) > 0:
            print("%s:" % title)
            for reason in sorted(count.keys()):
                print("  %6d  %s" % ( count[reason], reason ))
    if len(summary["skipped"]) + len(summary["notes"]) > 0:
        with open(args.log, "w") as outf:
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
                       description="Read the Psi4 log files below the directory METHOD-BASIS and add the calculations that are correct and complete to the database. Calculations that are in the database already are skipped. No file on disk is changed, unless -write_json is given.")
    p.add_argument("database", metavar="DATABASE", help="The database")
    p.add_argument("-method", "--method", help="QM method", type=str, required=True)
    p.add_argument("-basis", "--basis", help="Basis set, including -fc for frozen core calculations", type=str, required=True)
    p.add_argument("-dir", "--dir", help="Directory in which the directory METHOD-BASIS is, default the current directory", type=str, default=".")
    p.add_argument("-write_json", "--write_json", help="Write %s in the directory of each calculation that is added as well, as generate_json.py does" % results_json, action="store_true")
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
