'''Tests of results_db.py and of the reader of Psi4 log files in
psi4reader.py. Run them with

    pytest tests

The tests work on copies, in a temporary directory, of the calculations
in tests/data. Those are real Psi4 calculations, in which the paths of
the basis set files were replaced by /home/user. The results.json files
next to them are the reference for the reader.'''

import gzip, json, os, shutil, sqlite3, subprocess, sys
import pytest

here = os.path.dirname(os.path.abspath(__file__))
top  = os.path.dirname(here)
sys.path.insert(0, top)
import psi4reader as p4r
import results_db as rdb

data  = os.path.join(here, "data")
# What alexandria.json has for the compounds in the test calculations
monoq = { "water":    { "charge": 0, "mult": 1, "natom": 3 },
          "methanol": { "charge": 0, "mult": 1, "natom": 6 },
          "helium":   { "charge": 0, "mult": 1, "natom": 1 },
          "neon":     { "charge": 0, "mult": 1, "natom": 1 } }
lots  = [ ( "HF", "aug-cc-pvtz" ), ( "MP2", "aug-cc-pvtz" ),
          ( "sapt2+", "aug-cc-pvdz" ), ( "sapt2+(ccd)dmp2", "aug-cc-pvtz" ) ]
ncalc = 7
sapt  = os.path.join("sapt2+-aug-cc-pvdz", "dimer-scans", "methanol#water")

def calc_dirs(tree:str)->list:
    '''( directory relative to tree, method-basis, calc, system, index )
    for all calculations below tree.'''
    found = []
    for lot in sorted(os.listdir(tree)):
        for calctype in sorted(os.listdir(os.path.join(tree, lot))):
            for system in sorted(os.listdir(os.path.join(tree, lot, calctype))):
                for index in sorted(os.listdir(os.path.join(tree, lot, calctype, system))):
                    found.append(( os.path.join(lot, calctype, system, index), lot,
                                   calctype.split("-")[1], system, index ))
    return found

def snapshot(tree:str)->dict:
    '''The content of all files below tree.'''
    files = {}
    for dp, dn, fn in os.walk(tree):
        for f in fn:
            path = os.path.join(dp, f)
            with open(path, "rb") as inf:
                files[os.path.relpath(path, tree)] = inf.read()
    return files

def read_bytes(path:str)->bytes:
    with open(path, "rb") as inf:
        return inf.read()

def reference(reldir:str)->dict:
    with open(os.path.join(data, reldir, "results.json"), "r") as inf:
        return json.load(inf)

def copy_calc(tree:str, reldir:str, newindex:str)->str:
    '''Copy a calculation to a new index in the same system.'''
    olddir   = os.path.join(tree, reldir)
    oldindex = os.path.basename(reldir)
    newdir   = os.path.join(os.path.dirname(olddir), newindex)
    os.makedirs(newdir)
    for f in os.listdir(olddir):
        shutil.copyfile(os.path.join(olddir, f),
                        os.path.join(newdir, f.replace(oldindex, newindex)))
    return newdir

def add_all(path:str, tree:str, **kwargs)->dict:
    '''Add all the levels of theory below tree to the database.'''
    total = {}
    con   = rdb.open_db(path, readonly=False)
    try:
        for method, basis in lots:
            summary = rdb.add_calcs(con, tree, method, basis, monoq=monoq, **kwargs)
            for key in summary:
                if key == "compounds":
                    # Where the compounds came from, not a count
                    total[key] = summary[key]
                elif key in total:
                    total[key] += summary[key]
                else:
                    total[key] = summary[key]
    finally:
        con.close()
    return total

@pytest.fixture
def tree(tmp_path):
    '''A copy of the test calculations without the results.json files.'''
    dst = str(tmp_path / "calcs")
    shutil.copytree(data, dst)
    for reldir, lot, calc, system, index in calc_dirs(dst):
        os.remove(os.path.join(dst, reldir, "results.json"))
    return dst

@pytest.fixture
def db(tmp_path):
    '''An empty database.'''
    return rdb.create_db(str(tmp_path / "test"))

# ----------------------------------------------------------------------
# The reader
# ----------------------------------------------------------------------

def test_reader_gives_reference_results(tree):
    cwd    = os.getcwd()
    before = snapshot(tree)
    found  = calc_dirs(tree)
    assert len(found) == ncalc
    for reldir, lot, calc, system, index in found:
        logfile = os.path.join(tree, reldir, index + ".log.gz")
        results, msgs = p4r.read_psi4_log(logfile, lot, calc, system.split("#"),
                                         monoq, index, system)
        assert results == reference(reldir), reldir
        assert p4r.json_text(results).encode() == read_bytes(os.path.join(data, reldir, "results.json"))
    # The reader leaves everything as it was
    assert os.getcwd() == cwd
    assert snapshot(tree) == before

def test_reader_rejects_what_is_not_correct(tree):
    reldir  = os.path.join(sapt, "0201")
    logfile = os.path.join(tree, reldir, "0201.log.gz")
    lines   = p4r.read_log_lines(logfile)
    comps   = [ "methanol", "water" ]
    # Half a log file
    results, msgs = p4r.read_psi4_log(logfile, "sapt2+-aug-cc-pvdz", "scans", comps, monoq,
                                     "0201", "methanol#water", lines=lines[:len(lines)//2])
    assert results is None and len(msgs) > 0
    # A compound that is not known
    results, msgs = p4r.read_psi4_log(logfile, "sapt2+-aug-cc-pvdz", "scans", [ "methanol", "nonsense" ],
                                     monoq, "0201", "methanol#nonsense")
    assert results is None and "nonsense" in msgs[0]
    # Compounds with another number of atoms than in the log file
    results, msgs = p4r.read_psi4_log(logfile, "sapt2+-aug-cc-pvdz", "scans", [ "water", "water" ],
                                     monoq, "0201", "water#water")
    assert results is None
    # An unknown SAPT level, and no file at all
    results, msgs = p4r.read_psi4_log(logfile, "sapt9-aug-cc-pvdz", "scans", comps, monoq,
                                     "0201", "methanol#water")
    assert results is None
    results, msgs = p4r.read_psi4_log(os.path.join(tree, "none.log"), "MP2-aug-cc-pvtz", "sp",
                                     [ "water" ], monoq, "none", "water")
    assert results is None

def test_reader_stops_in_truncated_geometry(tree):
    # A calculation that is killed, for instance for lack of memory, may
    # leave a log file that ends in the table of the geometry, even
    # halfway an atom. The reader used to loop forever on those.
    import signal
    def too_long(signum, frame):
        raise TimeoutError("the reader does not stop")
    previous = signal.signal(signal.SIGALRM, too_long)
    try:
        for reldir, lot, calc, system, index in calc_dirs(tree):
            logfile = os.path.join(tree, reldir, index + ".log.gz")
            lines   = p4r.read_log_lines(logfile)
            start   = [ i for i, line in enumerate(lines) if "Geometry (in " in line ][0]
            for end in range(start, start + 12):
                for last in [ None, lines[end].split()[0] if lines[end].split() else "" ]:
                    cut = lines[:end] + ([] if last is None else [ last ])
                    signal.alarm(10)
                    results, msgs = p4r.read_psi4_log(logfile, lot, calc, system.split("#"), monoq,
                                                     index, system, lines=cut)
                    signal.alarm(0)
                    assert results is None, ( reldir, end, last )
    finally:
        signal.alarm(0)
        signal.signal(signal.SIGALRM, previous)

def test_read_geometry_stops_at_end(tree):
    # Only the lines before end count, also for the atoms
    reldir  = os.path.join("MP2-aug-cc-pvtz", "monomer-sp", "water", "0401")
    logfile = os.path.join(tree, reldir, "0401.log.gz")
    reader  = p4r.Psi4Reader("MP2-aug-cc-pvtz", "0401", "water")
    reader.set_log(p4r.read_log_lines(logfile), logfile)
    start   = [ i for i, line in enumerate(reader.logLines) if "Geometry (in " in line ][0]
    index, coords = reader.read_geometry(start)
    assert len(coords) == 3
    index, coords = reader.read_geometry(start, index - 1)
    assert len(coords) == 2

def test_sapt_level_for_any_basis_set(tree):
    logfile = os.path.join(tree, sapt, "0201", "0201.log.gz")
    results, msgs = p4r.read_psi4_log(logfile, "sapt2+-aug-cc-pvtz", "scans", [ "methanol", "water" ],
                                     monoq, "0201", "methanol#water")
    assert results is not None
    assert results["energies"] == reference(os.path.join(sapt, "0201"))["energies"]

def test_multipoles_of_the_last_block():
    # Formaldehyde, from MP2-aug-cc-pvtz/monomer-esp/formaldehyde/0001 on
    # dardel: of the components with a nuclear part of exactly zero the
    # electronic part is not, the MP2 block follows the SCF one
    lines = """Properties computed using the SCF density matrix
 Multipole Moments:
     Multipole            Electronic (a.u.)      Nuclear  (a.u.)        Total (a.u.)
 Dipole X            :          1.0784143           -2.2104277           -1.1320134
 Dipole Y            :         -0.0000218            0.0000993            0.0000775
 Dipole Z            :         -0.0000067            0.0000000           -0.0000067
Properties computed using the MP2 density matrix
 Multipole Moments:
     Multipole            Electronic (a.u.)      Nuclear  (a.u.)        Total (a.u.)
 Dipole X            :          1.2698978           -2.2104277           -0.9405299
 Dipole Y            :         -0.0000374            0.0000993            0.0000619
 Dipole Z            :         -0.0000054            0.0000000           -0.0000054
 Quadrupole XX       :        -37.1411968           28.2411519           -8.9000449
 Quadrupole XY       :          0.0019707           -0.0019465            0.0000242
 Quadrupole XZ       :          0.0000429            0.0000000            0.0000429
 Quadrupole YY       :         -9.1852662            0.4203485           -8.7649177
 Quadrupole YZ       :          1.5477868           -1.5595859           -0.0117991
 Quadrupole ZZ       :        -14.5107313            5.7864107           -8.7243206
 Traceless XX        :        -16.8621321           16.7585149           -0.1036172
 Traceless YY        :         11.0937986          -11.0622886            0.0315100
 Traceless ZZ        :          5.7683335           -5.6962263            0.0721071
 Dipole X : not a number here
""".split("\n")
    reader = p4r.Psi4Reader("MP2-aug-cc-pvtz", "0001", "formaldehyde")
    reader.set_log(lines, "formaldehyde.log")
    reader.read_electrostatics()
    dipole = reader.mydict["Dipole"]
    assert dipole.pop("unit") == "Debye"
    assert dipole == pytest.approx({ "X": -0.9405299*p4r.au2Debye, "Y": 0.0000619*p4r.au2Debye,
                                     "Z": -0.0000054*p4r.au2Debye }, rel=1e-12)
    quad   = reader.mydict["Quadrupole"]
    factor = 1.5*p4r.au2DebAng
    assert quad.pop("unit") == "Debye-Angstrom"
    assert quad == pytest.approx({ "XX": -0.1036172*factor, "YY": 0.0315100*factor, "ZZ": 0.0721071*factor,
                                   "XY": 0.0000242*factor, "XZ": 0.0000429*factor, "YZ": -0.0117991*factor },
                                 rel=1e-12)
    # Only the SCF block: its dipole, no quadrupole
    reader = p4r.Psi4Reader("MP2-aug-cc-pvtz", "0001", "formaldehyde")
    reader.set_log(lines[:6], "formaldehyde.log")
    reader.read_electrostatics()
    assert reader.mydict["Dipole"]["Z"] == pytest.approx(-0.0000067*p4r.au2Debye, rel=1e-12)
    assert not "Quadrupole" in reader.mydict
    # Lines outside a block of multipole moments do not count
    reader = p4r.Psi4Reader("MP2-aug-cc-pvtz", "0001", "formaldehyde")
    reader.set_log(lines[3:6], "formaldehyde.log")
    reader.read_electrostatics()
    assert not "Dipole" in reader.mydict

# ----------------------------------------------------------------------
# create
# ----------------------------------------------------------------------

def test_create(tmp_path):
    path = rdb.create_db(str(tmp_path / "mydata"), "A test")
    assert path == str(tmp_path / "mydata.db")
    assert os.path.isfile(path)
    con = rdb.open_db(path)
    meta = rdb.get_meta(con)
    con.close()
    assert meta["name"] == "mydata" and meta["description"] == "A test"
    # No file is overwritten
    with pytest.raises(rdb.DBError):
        rdb.create_db(str(tmp_path / "mydata"))
    with pytest.raises(rdb.DBError):
        rdb.create_db(path)
    other = str(tmp_path / "notes.txt")
    with open(other, "w") as outf:
        outf.write("precious\n")
    with pytest.raises(rdb.DBError):
        rdb.create_db(other)
    assert read_bytes(other) == b"precious\n"
    # A name with an extension is kept
    assert rdb.create_db(str(tmp_path / "other.sqlite")) == str(tmp_path / "other.sqlite")

def test_open_refuses_other_files(tmp_path):
    with pytest.raises(rdb.DBError):
        rdb.open_db(str(tmp_path / "missing.db"))
    other = str(tmp_path / "notes.db")
    with open(other, "w") as outf:
        outf.write("this is not a database\n")
    with pytest.raises(rdb.DBError):
        rdb.open_db(other)
    empty = str(tmp_path / "empty.db")
    sqlite3.connect(empty).close()
    with pytest.raises(rdb.DBError):
        rdb.open_db(empty)

# ----------------------------------------------------------------------
# add
# ----------------------------------------------------------------------

def test_add(tree, db):
    cwd     = os.getcwd()
    before  = snapshot(tree)
    summary = add_all(db, tree)
    assert summary["added"] == ncalc and summary["present"] == 0
    assert summary["skipped"] == [] and summary["notes"] == []
    # Nothing changes on disk
    assert snapshot(tree) == before and os.getcwd() == cwd

    con   = rdb.open_db(db)
    dicts = rdb.Dictionaries(con, rdb.Zstd())
    rows  = rdb.select_calcs(con, {})
    assert len(rows) == ncalc
    for calc_id, method, basis, calctype, system, index, jobtype, natom, added in rows:
        reldir = os.path.join(method + "-" + basis, calctype, system, index)
        ref    = reference(reldir)
        # The results are those of the reader
        name, content = rdb.read_file(con, dicts, calc_id, "results")
        assert name == "results.json"
        assert content == read_bytes(os.path.join(data, reldir, "results.json"))
        assert jobtype == ref["jobtype"]
        assert natom == sum([ len(mol["atoms"]) for mol in ref["mols"] ])
        # The energies can be queried
        energies = dict(con.execute("SELECT term.name, energy.value FROM energy JOIN term ON term.id = energy.term_id WHERE calc_id = ?", ( calc_id, )))
        assert energies == { key: value for key, value in ref["energies"].items() if key != "unit" }
        # Log and input are stored as they are
        name, content = rdb.read_file(con, dicts, calc_id, "log")
        assert name == index + ".log.gz"
        assert content == gzip.decompress(before[os.path.join(reldir, name)])
        name, content = rdb.read_file(con, dicts, calc_id, "input")
        assert content == before[os.path.join(reldir, index + ".py")]
        for kind, fname in rdb.esp_files.items():
            name, content = rdb.read_file(con, dicts, calc_id, kind)
            if calctype == "monomer-esp":
                assert content == before[os.path.join(reldir, fname)]
            else:
                assert name is None
    value = con.execute("SELECT value FROM energy JOIN term ON term.id = term_id JOIN calc ON calc.id = calc_id WHERE term.name = 'InteractionEnergy' AND system = 'helium#neon'").fetchone()[0]
    assert value == reference(os.path.join("sapt2+(ccd)dmp2-aug-cc-pvtz", "dimer-scans", "helium#neon", "0200"))["energies"]["InteractionEnergy"]
    # Too few files to train a dictionary on
    assert con.execute("SELECT count(*) FROM dict").fetchone()[0] == 0
    assert rdb.verify_db(con) == []
    con.close()

def test_add_twice(tree, db):
    add_all(db, tree)
    size    = os.path.getsize(db)
    summary = add_all(db, tree)
    assert summary["added"] == 0 and summary["present"] == ncalc
    con = rdb.open_db(db)
    assert len(rdb.select_calcs(con, {})) == ncalc
    assert con.execute("SELECT count(*) FROM file").fetchone()[0] == 3*ncalc + 2
    con.close()
    assert os.path.getsize(db) == size
    # A new calculation is added to the ones that are there
    copy_calc(tree, os.path.join(sapt, "0201"), "0301")
    summary = add_all(db, tree)
    assert summary["added"] == 1 and summary["present"] == ncalc

def test_add_skips_what_is_not_correct(tree, db):
    # Half a log file
    logfile = os.path.join(tree, sapt, "0201", "0201.log.gz")
    content = gzip.decompress(read_bytes(logfile))
    with open(logfile, "wb") as outf:
        outf.write(gzip.compress(content[:len(content)//2]))
    # A log file that is not a gzip file
    with open(os.path.join(tree, sapt, "0202", "0202.log.gz"), "wb") as outf:
        outf.write(b"this is not gzip")
    # Both kinds of log file
    with open(os.path.join(tree, sapt, "0203", "0203.log"), "wb") as outf:
        outf.write(content)
    # No log file
    os.makedirs(os.path.join(tree, sapt, "0204"))
    shutil.copyfile(os.path.join(tree, sapt, "0203", "0203.py"), os.path.join(tree, sapt, "0204", "0204.py"))
    # A compound that is not known, and a type of calculation without reader
    shutil.copytree(os.path.join(tree, sapt), os.path.join(tree, "sapt2+-aug-cc-pvdz", "dimer-scans", "methanol#nonsense"))
    shutil.copytree(os.path.join(tree, "MP2-aug-cc-pvtz", "monomer-sp"), os.path.join(tree, "MP2-aug-cc-pvtz", "monomer-scans"))
    # What is left of a compound that was renamed: no log files
    gone = os.path.join(tree, "sapt2+-aug-cc-pvdz", "dimer-scans", "gone#water", "0201")
    os.makedirs(gone)
    shutil.copyfile(os.path.join(data, sapt, "0201", "results.json"), os.path.join(gone, "results.json.bak"))

    before  = snapshot(tree)
    summary = add_all(db, tree)
    assert snapshot(tree) == before
    assert summary["added"] == ncalc - 3
    reasons = {}
    for reason, path, details in summary["skipped"]:
        reasons[os.path.relpath(path, tree)] = reason
        if "nonsense" in path and reason.startswith("compound"):
            # Only those with a log file count
            assert details == [ "3 calculations, compound nonsense" ]
    assert reasons == { os.path.join(sapt, "0201"): "log file not correct or not complete",
                        os.path.join(sapt, "0202"): "log file cannot be read",
                        os.path.join(sapt, "0203"): "both a .log and a .log.gz file",
                        os.path.join(sapt, "0204"): "no log file",
                        os.path.join("sapt2+-aug-cc-pvdz", "dimer-scans", "methanol#nonsense"): "compound not in alexandria.json",
                        os.path.join("sapt2+-aug-cc-pvdz", "dimer-scans", "methanol#nonsense", "0204"): "no log file",
                        os.path.join("sapt2+-aug-cc-pvdz", "dimer-scans", "gone#water", "0201"): "no log file",
                        os.path.join("MP2-aug-cc-pvtz", "monomer-scans", "water", "0401"): "log file not correct or not complete" }
    con = rdb.open_db(db)
    assert rdb.select_calcs(con, { "system": [ "methanol#*" ] }) == []
    assert rdb.verify_db(con) == []
    con.close()

def test_add_plain_log_and_missing_files(tree, db):
    # A log file that is not gzipped
    spdir   = os.path.join(tree, "MP2-aug-cc-pvtz", "monomer-sp", "water", "0401")
    content = gzip.decompress(read_bytes(os.path.join(spdir, "0401.log.gz")))
    os.remove(os.path.join(spdir, "0401.log.gz"))
    with open(os.path.join(spdir, "0401.log"), "wb") as outf:
        outf.write(content)
    # No input script, and no potential for the ESP calculation
    os.remove(os.path.join(tree, sapt, "0202", "0202.py"))
    os.remove(os.path.join(tree, "HF-aug-cc-pvtz", "monomer-esp", "water", "0000", "grid_esp.dat"))
    summary = add_all(db, tree)
    assert summary["added"] == ncalc
    assert sorted([ note for note, path in summary["notes"] ]) == [ "no file grid_esp.dat", "no input script 0202.py" ]
    con   = rdb.open_db(db)
    dicts = rdb.Dictionaries(con, rdb.Zstd())
    row   = rdb.select_calcs(con, { "type": [ "monomer-sp" ] })[0]
    name, stored = rdb.read_file(con, dicts, row[0], "log")
    assert name == "0401.log" and stored == content
    name, stored = rdb.read_file(con, dicts, row[0], "results")
    assert json.loads(stored)["logFile"] == "0401.log"
    con.close()

def test_add_write_json(tree, db):
    summary = add_all(db, tree, write_json=True)
    assert summary["added"] == ncalc and summary["json"] == ncalc
    for reldir, lot, calc, system, index in calc_dirs(tree):
        assert read_bytes(os.path.join(tree, reldir, "results.json")) == read_bytes(os.path.join(data, reldir, "results.json"))
        assert not os.path.exists(os.path.join(tree, reldir, "results.json.bak"))

def test_add_with_existing_json(tree, db):
    # One file that is correct and one with another energy
    same  = os.path.join(sapt, "0201")
    other = os.path.join(sapt, "0202")
    shutil.copyfile(os.path.join(data, same, "results.json"), os.path.join(tree, same, "results.json"))
    changed = reference(other)
    changed["energies"]["InteractionEnergy"] += 0.001
    with open(os.path.join(tree, other, "results.json"), "w") as outf:
        json.dump(changed, outf)
    before  = snapshot(tree)
    summary = add_all(db, tree)
    assert snapshot(tree) == before
    assert summary["added"] == ncalc
    assert [ ( note, os.path.relpath(path, tree) ) for note, path in summary["notes"] ] == \
        [ ( "energies in the existing results.json differ from those in the log file", other ) ]
    # The database has the energy from the log file
    con   = rdb.open_db(db)
    value = con.execute("SELECT value FROM energy JOIN term ON term.id = term_id JOIN calc ON calc.id = calc_id WHERE term.name = 'InteractionEnergy' AND idx = '0202'").fetchone()[0]
    con.close()
    assert value == reference(other)["energies"]["InteractionEnergy"]

def test_write_json_keeps_a_backup(tree, db):
    same  = os.path.join(sapt, "0201")
    other = os.path.join(sapt, "0202")
    shutil.copyfile(os.path.join(data, same, "results.json"), os.path.join(tree, same, "results.json"))
    with open(os.path.join(tree, other, "results.json"), "w") as outf:
        outf.write("{}")
    summary = add_all(db, tree, write_json=True)
    assert summary["json"] == ncalc - 1
    assert not os.path.exists(os.path.join(tree, same, "results.json.bak"))
    assert read_bytes(os.path.join(tree, other, "results.json.bak")) == b"{}"
    assert read_bytes(os.path.join(tree, other, "results.json")) == read_bytes(os.path.join(data, other, "results.json"))

def test_add_in_parallel(tree, db, tmp_path):
    for i in range(10):
        copy_calc(tree, os.path.join(sapt, "0201"), "%04d" % ( 300 + i ))
    add_all(db, tree, ncore=2)
    serial = rdb.create_db(str(tmp_path / "serial"))
    add_all(serial, tree, ncore=1)
    content = []
    for path in [ db, serial ]:
        con = rdb.open_db(path)
        content.append(con.execute("SELECT method, basis, calctype, system, idx, kind, name, size, sha256 FROM calc JOIN file ON calc.id = calc_id ORDER BY 1, 2, 3, 4, 5, 6").fetchall())
        assert rdb.verify_db(con) == []
        con.close()
    assert len(content[0]) == 3*( ncalc + 10 ) + 2
    assert content[0] == content[1]

def test_add_is_one_transaction(tree, db, monkeypatch):
    original = rdb.Writer.add
    count    = { "n": 0 }
    def failing_add(self, method, basis, job):
        count["n"] += 1
        if count["n"] == 3:
            raise RuntimeError("stop")
        original(self, method, basis, job)
    monkeypatch.setattr(rdb.Writer, "add", failing_add)
    con = rdb.open_db(db, readonly=False)
    with pytest.raises(RuntimeError):
        rdb.add_calcs(con, tree, "sapt2+", "aug-cc-pvdz", monoq=monoq)
    # Nothing was added
    assert con.execute("SELECT count(*) FROM calc").fetchone()[0] == 0
    assert con.execute("SELECT count(*) FROM file").fetchone()[0] == 0
    assert con.execute("SELECT count(*) FROM energy").fetchone()[0] == 0
    monkeypatch.setattr(rdb.Writer, "add", original)
    assert rdb.add_calcs(con, tree, "sapt2+", "aug-cc-pvdz", monoq=monoq)["added"] == 3
    con.close()

def test_add_needs_the_directory(tree, db):
    con = rdb.open_db(db, readonly=False)
    with pytest.raises(rdb.DBError):
        rdb.add_calcs(con, tree, "MP2", "aug-cc-pvqz", monoq=monoq)
    con.close()

def test_symbolic_links_are_not_followed(tree, db, tmp_path):
    # A correct calculation outside the directory tree
    outside = str(tmp_path / "outside")
    os.makedirs(outside)
    for f in os.listdir(os.path.join(tree, sapt, "0201")):
        shutil.copyfile(os.path.join(tree, sapt, "0201", f), os.path.join(outside, f.replace("0201", "0301")))
    try:
        # A link to the directory of a calculation
        os.symlink(outside, os.path.join(tree, sapt, "0301"))
    except (OSError, NotImplementedError):
        pytest.skip("No symbolic links here")
    # A link to a log file
    os.makedirs(os.path.join(tree, sapt, "0302"))
    os.symlink(os.path.join(outside, "0301.log.gz"), os.path.join(tree, sapt, "0302", "0302.log.gz"))
    # A link to a system and to a type of calculation
    os.symlink(os.path.join(tree, sapt), os.path.join(tree, "sapt2+-aug-cc-pvdz", "dimer-scans", "water#methanol"))
    os.symlink(os.path.join(tree, "MP2-aug-cc-pvtz", "monomer-sp"), os.path.join(tree, "MP2-aug-cc-pvtz", "monomer-opt2"))
    os.symlink(os.path.join(tree, "sapt2+-aug-cc-pvdz", "dimer-scans"), os.path.join(tree, "sapt2+-aug-cc-pvdz", "dimer-opt"))
    before  = snapshot(outside)
    summary = add_all(db, tree, write_json=True)
    assert summary["added"] == ncalc
    assert snapshot(outside) == before
    skipped = sorted([ ( os.path.relpath(path, tree), reason ) for reason, path, details in summary["skipped"] ])
    link    = "symbolic link, not followed"
    assert skipped == [ ( os.path.join("sapt2+-aug-cc-pvdz", "dimer-opt"), link ),
                        ( os.path.join(sapt, "0301"), link ),
                        ( os.path.join(sapt, "0302"), link ),
                        ( os.path.join("sapt2+-aug-cc-pvdz", "dimer-scans", "water#methanol"), link ) ]

# ----------------------------------------------------------------------
# list, info
# ----------------------------------------------------------------------

def test_selection(tree, db, tmp_path):
    add_all(db, tree)
    con = rdb.open_db(db)
    def number(sel):
        return len(rdb.select_calcs(con, sel))
    assert number({}) == ncalc
    assert number({ "method": [ "MP2" ] }) == 2
    assert number({ "method": [ "MP2", "HF" ] }) == 3
    assert number({ "method": [ "sapt*" ] }) == 4
    assert number({ "method": [ "sapt2+" ] }) == 3
    assert number({ "basis": [ "aug-cc-pvtz" ] }) == 4
    assert number({ "type": [ "monomer-*" ] }) == 3
    assert number({ "type": [ "monomer-esp", "dimer-scans" ] }) == 5
    assert number({ "system": [ "water" ] }) == 3
    assert number({ "system": [ "*#water" ] }) == 3
    assert number({ "system": [ "*water" ] }) == 6
    assert number({ "system": [ "helium#neon", "water" ] }) == 4
    assert number({ "index": [ "0000" ] }) == 2
    assert number({ "index": [ "020?" ] }) == 4
    assert number({ "system": [ "water" ], "method": [ "MP2" ], "type": [ "monomer-opt" ] }) == 1
    assert number({ "system": [ "argon" ] }) == 0
    # A selection file as for run_calcs.py, and one as for ACT
    selfile = str(tmp_path / "sel.dat")
    with open(selfile, "w") as outf:
        outf.write("methanol#water\n\nhelium#neon|Train\nargon#argon\n")
    systems = rdb.read_selection_file(selfile)
    assert systems == [ "methanol#water", "helium#neon", "argon#argon" ]
    assert number({ "systems": systems }) == 4
    assert number({ "systems": systems, "method": [ "sapt2+" ] }) == 3
    assert number({ "systems": [] }) == 0
    rows = rdb.select_calcs(con, { "method": [ "sapt2+" ] })
    assert [ row[1:8] for row in rows ] == [ ( "sapt2+", "aug-cc-pvdz", "dimer-scans", "methanol#water", index, "SP", 9 )
                                             for index in [ "0201", "0202", "0203" ] ]
    assert rdb.count_calcs(con, { "type": [ "dimer-scans" ] }) == \
        [ ( "sapt2+", "aug-cc-pvdz", "dimer-scans", "methanol#water", 3 ),
          ( "sapt2+(ccd)dmp2", "aug-cc-pvtz", "dimer-scans", "helium#neon", 1 ) ]
    con.close()

def test_info(tree, db):
    add_all(db, tree)
    con  = rdb.open_db(db)
    info = rdb.db_info(con, db)
    con.close()
    assert info["ncalc"] == ncalc and info["nterm"] > 26
    assert ( "sapt2+", "aug-cc-pvdz", "dimer-scans", 1, 3 ) in info["groups"]
    assert len(info["groups"]) == 5
    assert [ ( kind, number ) for kind, number, size, stored in info["files"] ] == \
        [ ( "esp", 1 ), ( "grid", 1 ), ( "input", ncalc ), ( "log", ncalc ), ( "results", ncalc ) ]
    for kind, number, size, stored in info["files"]:
        assert stored < size

# ----------------------------------------------------------------------
# extract, verify
# ----------------------------------------------------------------------

def check_extracted(outdir:str, tree:str, esp:bool):
    '''What was extracted is identical to the files in tree. Returns
    the number of calculations found.'''
    found = calc_dirs(outdir)
    for reldir, lot, calc, system, index in found:
        names = sorted(os.listdir(os.path.join(outdir, reldir)))
        logs  = [ name for name in names if name.startswith(index + ".log") ]
        assert len(logs) == 1
        expected = [ index + ".py", logs[0], "results.json" ]
        if esp and calc == "esp":
            expected += [ "grid.dat", "grid_esp.dat" ]
        assert names == sorted(expected)
        for name in names:
            mine   = read_bytes(os.path.join(outdir, reldir, name))
            theirs = read_bytes(os.path.join(tree, reldir, name))
            if name.endswith(".gz"):
                # gzip files of the same content need not be the same
                mine   = gzip.decompress(mine)
                theirs = gzip.decompress(theirs)
            assert mine == theirs, os.path.join(reldir, name)
    return len(found)

def test_extract(tree, db, tmp_path):
    # One log file that is not gzipped
    spdir   = os.path.join(tree, "MP2-aug-cc-pvtz", "monomer-sp", "water", "0401")
    content = gzip.decompress(read_bytes(os.path.join(spdir, "0401.log.gz")))
    os.remove(os.path.join(spdir, "0401.log.gz"))
    with open(os.path.join(spdir, "0401.log"), "wb") as outf:
        outf.write(content)
    add_all(db, tree, write_json=True)
    con = rdb.open_db(db)
    # Everything, without and with the ESP files
    out1    = str(tmp_path / "out1")
    summary = rdb.extract_calcs(con, {}, out1)
    assert summary == { "calcs": ncalc, "files": 3*ncalc, "existing": [] }
    assert check_extracted(out1, tree, False) == ncalc
    out2    = str(tmp_path / "out2")
    summary = rdb.extract_calcs(con, {}, out2, esp=True)
    assert summary == { "calcs": ncalc, "files": 3*ncalc + 2, "existing": [] }
    assert check_extracted(out2, tree, True) == ncalc
    # A selection
    out3    = str(tmp_path / "out3")
    summary = rdb.extract_calcs(con, { "system": [ "methanol#water" ], "index": [ "0202", "0203" ] }, out3)
    assert summary["calcs"] == 2 and summary["files"] == 6
    assert check_extracted(out3, tree, False) == 2
    # Existing files are not overwritten
    target = os.path.join(out3, sapt, "0202", "0202.py")
    with open(target, "w") as outf:
        outf.write("mine\n")
    before  = snapshot(out3)
    summary = rdb.extract_calcs(con, { "system": [ "methanol#water" ] }, out3)
    assert summary["calcs"] == 3 and summary["files"] == 3 and len(summary["existing"]) == 6
    assert read_bytes(target) == b"mine\n"
    for name, content in before.items():
        assert read_bytes(os.path.join(out3, name)) == content
    con.close()

def test_extract_with_dictionaries(tree, db, tmp_path):
    # Enough calculations to train dictionaries on
    for i in range(30):
        copy_calc(tree, os.path.join(sapt, "0201"), "%04d" % ( 300 + i ))
    summary = add_all(db, tree, write_json=True)
    assert summary["added"] == ncalc + 30
    con = rdb.open_db(db)
    assert [ row[0] for row in con.execute("SELECT kind FROM dict ORDER BY kind") ] == [ "input", "log", "results" ]
    # The SAPT calculations were compressed with the dictionaries. The
    # three calculations that were added before those and the ESP files
    # were not.
    assert con.execute("SELECT count(*) FROM file JOIN calc ON calc.id = calc_id WHERE dict_id IS NULL AND method LIKE 'sapt%'").fetchone()[0] == 0
    assert con.execute("SELECT kind, count(*) FROM file WHERE dict_id IS NULL GROUP BY kind ORDER BY kind").fetchall() == \
        [ ( "esp", 1 ), ( "grid", 1 ), ( "input", 3 ), ( "log", 3 ), ( "results", 3 ) ]
    assert rdb.verify_db(con) == []
    outdir = str(tmp_path / "out")
    rdb.extract_calcs(con, {}, outdir, esp=True)
    assert check_extracted(outdir, tree, True) == ncalc + 30
    con.close()
    # Calculations that are added later use the dictionaries that are there
    copy_calc(tree, os.path.join(sapt, "0202"), "0400")
    assert add_all(db, tree)["added"] == 1
    con = rdb.open_db(db)
    assert con.execute("SELECT count(*) FROM dict").fetchone()[0] == 3
    assert con.execute("SELECT count(*) FROM file JOIN calc ON calc.id = calc_id WHERE idx = '0400' AND dict_id IS NOT NULL").fetchone()[0] == 3
    assert rdb.verify_db(con) == []
    con.close()

def test_verify_detects_damage(tree, db):
    add_all(db, tree)
    con = rdb.open_db(db)
    assert rdb.verify_db(con) == []
    con.close()

    def damage(statement:str)->list:
        '''The problems that verify finds after a change, which is undone.'''
        con = rdb.open_db(db, readonly=False)
        con.execute("PRAGMA foreign_keys = OFF")
        con.execute("BEGIN")
        con.execute(statement)
        problems = rdb.verify_db(con)
        con.execute("ROLLBACK")
        assert rdb.verify_db(con) == []
        con.close()
        return problems

    # The content of a file was changed
    problems = damage("UPDATE file SET data = CAST(substr(data, 1, 100) || x'00112233' || substr(data, 105) AS BLOB) WHERE kind = 'log' AND calc_id = 1")
    assert len(problems) == 1
    problems = damage("UPDATE file SET data = 'text' WHERE kind = 'results' AND calc_id = 1")
    assert len(problems) == 1
    problems = damage("UPDATE file SET data = (SELECT data FROM file WHERE kind = 'input' AND calc_id = 2) WHERE kind = 'input' AND calc_id = 1")
    assert len(problems) == 1 and "checksum" in problems[0]
    # A file is gone, and an energy was changed
    problems = damage("DELETE FROM file WHERE kind = 'log' AND calc_id = 3")
    assert len(problems) == 1 and "no log file" in problems[0]
    problems = damage("UPDATE energy SET value = value + 1e-6 WHERE calc_id = 4 AND term_id = (SELECT min(term_id) FROM energy WHERE calc_id = 4)")
    assert len(problems) == 1 and "energies" in problems[0]
    # A calculation is gone but its files are not
    problems = damage("DELETE FROM calc WHERE id = 5")
    assert len(problems) > 0

def replace_stored_results(path:str, calc_id:int, results:dict):
    '''Store other results for a calculation, as an older reader made.'''
    con = rdb.open_db(path, readonly=False)
    try:
        con.execute("BEGIN IMMEDIATE")
        con.execute("DELETE FROM file WHERE calc_id = ? AND kind = 'results'", ( calc_id, ))
        rdb.Writer(con, rdb.Zstd(), rdb.default_level).insert_file(calc_id, "results", rdb.results_json,
                                                                    p4r.json_text(results).encode("utf-8"))
        con.execute("COMMIT")
    finally:
        con.close()

def stored_results(path:str, calc_id:int)->dict:
    con = rdb.open_db(path)
    try:
        name, content = rdb.read_file(con, rdb.Dictionaries(con, rdb.Zstd()), calc_id, "results")
    finally:
        con.close()
    return json.loads(content.decode("utf-8"))

def test_reread(tree, db):
    add_all(db, tree)
    reldir = os.path.join("HF-aug-cc-pvtz", "monomer-esp", "water", "0000")
    con    = rdb.open_db(db)
    calc_id = con.execute("SELECT id FROM calc WHERE calctype = 'monomer-esp' AND system = 'water'").fetchone()[0]
    con.close()
    # What the reader made before the multipoles were read correctly
    old = reference(reldir)
    del old["Dipole"]
    del old["Quadrupole"]["XZ"]
    replace_stored_results(db, calc_id, old)
    sel = { "method": None, "basis": None, "type": None, "system": None, "index": None, "systems": None }

    def reread(dry_run:bool=False, ncore:int=1)->dict:
        con = rdb.open_db(db, readonly=dry_run)
        try:
            return rdb.reread_calcs(con, sel, monoq=monoq, ncore=ncore, dry_run=dry_run)
        finally:
            con.close()

    summary = reread(dry_run=True)
    assert summary["read"] == ncalc and summary["replaced"] == 1
    assert summary["skipped"] == [] and summary["energies"] == []
    assert stored_results(db, calc_id) == old
    summary = reread(ncore=2)
    assert summary["read"] == ncalc and summary["replaced"] == 1
    assert stored_results(db, calc_id) == reference(reldir)
    con = rdb.open_db(db)
    assert rdb.verify_db(con) == []
    con.close()
    assert reread()["replaced"] == 0
    # Results whose energies differ are kept
    other = reference(reldir)
    other["energies"]["energy"] += 1.0
    replace_stored_results(db, calc_id, other)
    summary = reread()
    assert summary["replaced"] == 0
    assert len(summary["energies"]) == 1 and "monomer-esp/water/0000" in summary["energies"][0][0]
    assert stored_results(db, calc_id) == other
    # Without a log file
    con = rdb.open_db(db, readonly=False)
    con.execute("DELETE FROM file WHERE calc_id = ? AND kind = 'log'", ( calc_id, ))
    con.close()
    summary = reread()
    assert summary["read"] == ncalc - 1
    assert len(summary["skipped"]) == 1 and summary["skipped"][0][1] == "no log file"

def test_command_line_reread(tree, db, tmp_path):
    # The compounds come from alexandria.json of ACT-utilities
    pytest.importorskip("mol_csv_api")
    add_all(db, tree)
    out = run_script([ "reread", db, "-type", "monomer-esp", "-dry_run" ], str(tmp_path))
    assert "Read 1 log files, the results of 0 differ" in out.stdout

# ----------------------------------------------------------------------
# The command line
# ----------------------------------------------------------------------

def run_script(args:list, cwd:str):
    return subprocess.run([ sys.executable, os.path.join(top, "results_db.py") ] + args,
                          cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)

def test_command_line(tree, db, tmp_path):
    add_all(db, tree)
    cwd = str(tmp_path)
    run = run_script([ "list", "test" ], cwd)
    assert run.returncode == 0, run.stderr
    assert len(run.stdout.splitlines()) == ncalc + 1
    run = run_script([ "list", "test.db", "-system", "*#water", "-count" ], cwd)
    assert run.stdout.splitlines()[1].split() == [ "sapt2+", "aug-cc-pvdz", "dimer-scans", "methanol#water", "3" ]
    run = run_script([ "info", "test.db" ], cwd)
    assert run.returncode == 0 and "Calculations %d" % ncalc in run.stdout
    run = run_script([ "verify", "test.db" ], cwd)
    assert run.returncode == 0 and "intact" in run.stdout
    run = run_script([ "extract", "test.db", "-type", "monomer-esp", "-esp", "-o", "out" ], cwd)
    assert run.returncode == 0, run.stderr
    assert sorted(os.listdir(os.path.join(cwd, "out", "HF-aug-cc-pvtz", "monomer-esp", "water", "0000"))) == \
        [ "0000.log.gz", "0000.py", "grid.dat", "grid_esp.dat", "results.json" ]
    # Errors come without a traceback
    run = run_script([ "create", "test" ], cwd)
    assert run.returncode != 0 and "not overwritten" in run.stderr and not "Traceback" in run.stderr
    run = run_script([ "list", "nosuch.db" ], cwd)
    assert run.returncode != 0 and not "Traceback" in run.stderr
    # verify fails for a damaged database
    con = sqlite3.connect(db)
    con.execute("DELETE FROM file WHERE kind = 'log' AND calc_id = 1")
    con.commit()
    con.close()
    run = run_script([ "verify", "test.db" ], cwd)
    assert run.returncode != 0 and "no log file" in run.stdout

def test_command_line_add(tree, tmp_path):
    # The charges and multiplicities come from alexandria.json here
    pytest.importorskip("mol_csv_api")
    cwd = str(tmp_path)
    run = run_script([ "create", "mine", "-desc", "My calculations" ], cwd)
    assert run.returncode == 0, run.stderr
    assert os.path.isfile(os.path.join(cwd, "mine.db"))
    before = snapshot(tree)
    run = run_script([ "add", "mine", "-dir", tree, "-method", "sapt2+", "-basis", "aug-cc-pvdz" ], cwd)
    assert run.returncode == 0, run.stderr
    assert "Added 3 calculations" in run.stdout
    # Which alexandria.json was used
    assert "Compounds from " in run.stdout and "alexandria.json (" in run.stdout
    assert snapshot(tree) == before
    assert not os.path.exists(os.path.join(cwd, "results_db.log"))
    # From the directory with the calculations, with results.json
    run = run_script([ "add", os.path.join(cwd, "mine.db"), "-method", "MP2", "-basis", "aug-cc-pvtz",
                       "-write_json", "-ncore", "1" ], tree)
    assert run.returncode == 0, run.stderr
    assert "Added 2 calculations" in run.stdout and "Wrote 2 results.json files" in run.stdout
    reldir = os.path.join("MP2-aug-cc-pvtz", "monomer-opt", "water", "0000")
    assert read_bytes(os.path.join(tree, reldir, "results.json")) == read_bytes(os.path.join(data, reldir, "results.json"))
    run = run_script([ "add", "mine", "-dir", tree, "-method", "sapt2+", "-basis", "aug-cc-pvdz" ], cwd)
    assert "Added 0 calculations" in run.stdout and "3 calculations were in the database already" in run.stdout
    run = run_script([ "verify", "mine" ], cwd)
    assert run.returncode == 0 and "5 calculations" in run.stdout

# ----------------------------------------------------------------------
# add -update and -remove_files
# ----------------------------------------------------------------------

def rewrite_log(logfile:str, change):
    '''Apply a change to the content of a gzipped log file.'''
    content = gzip.decompress(read_bytes(logfile))
    with open(logfile, "wb") as outf:
        outf.write(gzip.compress(change(content)))

def test_add_update(tree, db):
    add_all(db, tree)
    con   = rdb.open_db(db)
    dicts = rdb.Dictionaries(con, rdb.Zstd())
    old   = {}
    for row in rdb.select_calcs(con, { "method": [ "sapt2+" ] }):
        old[row[5]] = rdb.read_file(con, dicts, row[0], "log")[1]
    con.close()
    # A log file with a line more, an input script with a line more, and
    # a log file that is not correct anymore
    rewrite_log(os.path.join(tree, sapt, "0201", "0201.log.gz"), lambda content: content + b"\nOne more line\n")
    with open(os.path.join(tree, sapt, "0202", "0202.py"), "ab") as outf:
        outf.write(b"# One more line\n")
    rewrite_log(os.path.join(tree, sapt, "0203", "0203.log.gz"), lambda content: content[:len(content)//2])
    # Without -update nothing happens
    summary = add_all(db, tree)
    assert summary["added"] == 0 and summary["updated"] == 0 and summary["present"] == ncalc
    assert summary["skipped"] == []
    before  = snapshot(tree)
    summary = add_all(db, tree, update=True)
    assert snapshot(tree) == before
    assert summary["added"] == 0 and summary["updated"] == 2 and summary["present"] == ncalc - 3
    assert [ ( os.path.relpath(path, tree), reason ) for reason, path, details in summary["skipped"] ] == \
        [ ( os.path.join(sapt, "0203"), "log file not correct or not complete, the calculation in the database is kept" ) ]
    con   = rdb.open_db(db)
    dicts = rdb.Dictionaries(con, rdb.Zstd())
    rows  = rdb.select_calcs(con, {})
    assert len(rows) == ncalc
    assert con.execute("SELECT count(*) FROM file").fetchone()[0] == 3*ncalc + 2
    for row in rdb.select_calcs(con, { "method": [ "sapt2+" ] }):
        log = rdb.read_file(con, dicts, row[0], "log")[1]
        inp = rdb.read_file(con, dicts, row[0], "input")[1]
        if row[5] == "0201":
            assert log == old["0201"] + b"\nOne more line\n"
        else:
            assert log == old[row[5]]
        assert inp == before[os.path.join(sapt, row[5], row[5] + ".py")]
    assert rdb.verify_db(con) == []
    con.close()
    # Now all is the same, apart from the log file that is not correct
    summary = add_all(db, tree, update=True)
    assert summary["updated"] == 0 and summary["present"] == ncalc - 1 and len(summary["skipped"]) == 1
    # Files that are gone are no reason to change the database
    os.remove(os.path.join(tree, sapt, "0203", "0203.log.gz"))
    os.remove(os.path.join(tree, sapt, "0202", "0202.py"))
    summary = add_all(db, tree, update=True)
    assert summary["updated"] == 0 and summary["present"] == ncalc and summary["skipped"] == []

def write_output_files(tree:str)->str:
    '''Write the output files of run_calcs.py for two calculations and
    a file that is not stored. Returns the path of the latter.'''
    with open(os.path.join(tree, sapt, "0201", "0201.out"), "w") as outf:
        outf.write("Energy 1.0\n")
    with open(os.path.join(tree, sapt, "0202", "0202-output.xyz"), "w") as outf:
        outf.write("    1\n-1.0\n   He  0.0  0.0  0.0\n")
    extra = os.path.join(tree, sapt, "0201", "slurm-1.out")
    with open(extra, "w") as outf:
        outf.write("Not a result\n")
    return extra

def test_remove_files(tree, db, tmp_path):
    extra   = write_output_files(tree)
    before  = snapshot(tree)
    summary = add_all(db, tree, write_json=True, remove_files=True)
    assert summary["added"] == ncalc and summary["remove_problems"] == []
    # Log files and input scripts of all calculations, two output files
    # and two ESP files
    assert summary["removed"] == 2*ncalc + 4
    after = snapshot(tree)
    left  = [ os.path.basename(name) for name in after ]
    assert sorted(left) == sorted([ "results.json" ]*ncalc + [ "slurm-1.out" ])
    assert after[os.path.relpath(extra, tree)] == before[os.path.relpath(extra, tree)]
    # All that was deleted comes back out of the database
    con    = rdb.open_db(db)
    assert rdb.verify_db(con) == []
    outdir = str(tmp_path / "out")
    rdb.extract_calcs(con, {}, outdir, esp=True)
    con.close()
    restored = snapshot(outdir)
    for name, content in before.items():
        if name.endswith("slurm-1.out"):
            assert not name in restored
            continue
        if name.endswith(".gz"):
            assert gzip.decompress(restored[name]) == gzip.decompress(content)
        else:
            assert restored[name] == content
    # The directories without log file are not a problem later on
    summary = add_all(db, tree, remove_files=True)
    assert summary["added"] == 0 and summary["present"] == ncalc and summary["removed"] == 0
    assert summary["skipped"] == []
    assert snapshot(tree) == after

def test_update_adds_output_files(tree, db):
    # Calculations stored before their output files were
    summary = add_all(db, tree)
    assert summary["added"] == ncalc
    write_output_files(tree)
    summary = add_all(db, tree)
    assert summary["present"] == ncalc
    summary = add_all(db, tree, update=True, remove_files=True)
    assert summary["updated"] == 2 and summary["present"] == ncalc - 2
    assert summary["remove_problems"] == []
    con  = rdb.open_db(db)
    rows = con.execute("SELECT idx, kind, name FROM calc JOIN file ON calc.id = calc_id WHERE kind IN ('out', 'xyz') ORDER BY idx").fetchall()
    assert rows == [ ( "0201", "out", "0201.out" ), ( "0202", "xyz", "0202-output.xyz" ) ]
    assert rdb.verify_db(con) == []
    con.close()
    assert not os.path.exists(os.path.join(tree, sapt, "0201", "0201.out"))
    assert not os.path.exists(os.path.join(tree, sapt, "0202", "0202-output.xyz"))

def content_of(con)->list:
    '''The files of all calculations, by size and checksum.'''
    return con.execute("SELECT method, basis, calctype, system, idx, kind, name, size, sha256 FROM calc JOIN file ON calc.id = calc_id ORDER BY 1, 2, 3, 4, 5, 6").fetchall()

def test_update_without_log_file(tree, db, tmp_path):
    # Calculations stored and removed by an older version, that left the
    # output files on disk
    summary = add_all(db, tree, remove_files=True)
    assert summary["added"] == ncalc and summary["remove_problems"] == []
    write_output_files(tree)
    out = os.path.join(tree, sapt, "0201", "0201.out")
    xyz = os.path.join(tree, sapt, "0202", "0202-output.xyz")
    content = { out: read_bytes(out), xyz: read_bytes(xyz) }
    # Without -update nothing happens
    summary = add_all(db, tree, remove_files=True)
    assert summary["present"] == ncalc and summary["completed"] == 0 and summary["removed"] == 0
    summary = add_all(db, tree, update=True, remove_files=True)
    assert summary["present"] == ncalc and summary["completed"] == 2 and summary["updated"] == 0
    assert summary["removed"] == 2 and summary["remove_problems"] == [] and summary["conflicts"] == []
    assert not os.path.exists(out) and not os.path.exists(xyz)
    assert os.path.exists(os.path.join(tree, sapt, "0201", "slurm-1.out"))
    con = rdb.open_db(db)
    assert rdb.verify_db(con) == []
    outdir = str(tmp_path / "out")
    rdb.extract_calcs(con, {}, outdir)
    con.close()
    for path, data in content.items():
        assert read_bytes(os.path.join(outdir, os.path.relpath(path, tree))) == data
    # Again, nothing is left to add
    summary = add_all(db, tree, update=True, remove_files=True)
    assert summary["present"] == ncalc and summary["completed"] == 0 and summary["removed"] == 0

def test_update_without_log_file_conflict(tree, db):
    add_all(db, tree)
    con    = rdb.open_db(db)
    stored = content_of(con)
    con.close()
    # The log file is gone and the input script changed
    os.remove(os.path.join(tree, sapt, "0202", "0202.log.gz"))
    script = os.path.join(tree, sapt, "0202", "0202.py")
    with open(script, "ab") as outf:
        outf.write(b"# changed\n")
    before  = snapshot(tree)
    summary = add_all(db, tree, update=True, remove_files=True)
    assert summary["present"] == ncalc and summary["completed"] == 0 and summary["updated"] == 0
    assert summary["conflicts"] == [ ( "differs from the file in the database, no log file to tell which is right", script ) ]
    assert snapshot(tree) == before
    con = rdb.open_db(db)
    assert content_of(con) == stored
    con.close()

def test_remove_files_only_of_what_was_added(tree, db):
    add_all(db, tree)
    copy_calc(tree, os.path.join(sapt, "0201"), "0301")
    summary = add_all(db, tree, remove_files=True)
    assert summary["added"] == 1 and summary["removed"] == 2
    assert os.listdir(os.path.join(tree, sapt, "0301")) == []
    assert sorted(os.listdir(os.path.join(tree, sapt, "0201"))) == [ "0201.log.gz", "0201.py" ]

def test_remove_files_none_if_a_check_fails(tree, db, monkeypatch):
    original = rdb.read_file
    def other_file(con, dicts, calc_id, kind):
        name, content = original(con, dicts, calc_id, kind)
        if kind == "input" and name == "0202.py":
            content += b"x"
        return name, content
    monkeypatch.setattr(rdb, "read_file", other_file)
    before  = snapshot(tree)
    con     = rdb.open_db(db, readonly=False)
    summary = rdb.add_calcs(con, tree, "sapt2+", "aug-cc-pvdz", monoq=monoq, remove_files=True)
    # The calculations are in the database, and all files still on disk
    assert summary["added"] == 3 and summary["removed"] == 0
    assert len(summary["remove_problems"]) == 1 and "0202.py" in summary["remove_problems"][0]
    assert snapshot(tree) == before
    assert len(rdb.select_calcs(con, {})) == 3
    con.close()

def test_remove_files_checks_the_file_on_disk(tree, db, monkeypatch):
    # A file that changes between storing and deleting
    original = rdb.remove_stored_files
    def change_first(con, zs, method, basis, stored):
        for calctype, system, index, paths in stored:
            if index == "0203":
                with open(paths["input"], "ab") as outf:
                    outf.write(b"# changed\n")
        return original(con, zs, method, basis, stored)
    monkeypatch.setattr(rdb, "remove_stored_files", change_first)
    con     = rdb.open_db(db, readonly=False)
    summary = rdb.add_calcs(con, tree, "sapt2+", "aug-cc-pvdz", monoq=monoq, remove_files=True)
    con.close()
    assert summary["added"] == 3 and summary["removed"] == 0 and len(summary["remove_problems"]) == 1
    assert len(os.listdir(os.path.join(tree, sapt, "0201"))) == 2
    assert len(os.listdir(os.path.join(tree, sapt, "0203"))) == 2

mp2_opt = os.path.join("MP2-aug-cc-pvtz", "monomer-opt", "water", "0000")
mp2_sp  = os.path.join("MP2-aug-cc-pvtz", "monomer-sp", "water", "0401")

@pytest.mark.parametrize("dictionaries", [ False, True ])
def test_remove_files_per_system(tree, db, monkeypatch, dictionaries):
    # The two MP2 calculations are two systems, monomer-opt and monomer-sp
    if not dictionaries:
        # No files wait for a dictionary to be trained
        monkeypatch.setattr(rdb, "dict_kinds", [])
    original = rdb.remove_stored_files
    calls    = []
    def record(con, zs, method, basis, stored):
        other = sqlite3.connect(db)
        ncommitted = other.execute("SELECT count(*) FROM calc").fetchone()[0]
        other.close()
        calls.append(( [ item[2] for item in stored ], ncommitted,
                       os.path.exists(os.path.join(tree, mp2_sp, "0401.py")) ))
        return original(con, zs, method, basis, stored)
    monkeypatch.setattr(rdb, "remove_stored_files", record)
    con     = rdb.open_db(db, readonly=False)
    summary = rdb.add_calcs(con, tree, "MP2", "aug-cc-pvtz", monoq=monoq, remove_files=True)
    con.close()
    assert summary["added"] == 2 and summary["removed"] == 4 and summary["kept"] == 0
    if dictionaries:
        # Both systems wait for the dictionaries, made at the end
        assert calls == [ ( [ "0000" ], 2, True ), ( [ "0401" ], 2, True ) ]
    else:
        # The first system is committed and deleted before the second
        assert calls == [ ( [ "0000" ], 1, True ), ( [ "0401" ], 2, True ) ]
    assert sorted(os.listdir(os.path.join(tree, mp2_opt))) == [ ]
    assert sorted(os.listdir(os.path.join(tree, mp2_sp))) == [ ]

def test_remove_files_keeps_the_system_that_fails(tree, db, monkeypatch):
    monkeypatch.setattr(rdb, "dict_kinds", [])
    original = rdb.read_file
    def other_file(con, dicts, calc_id, kind):
        name, content = original(con, dicts, calc_id, kind)
        if kind == "input" and name == "0401.py":
            content += b"x"
        return name, content
    monkeypatch.setattr(rdb, "read_file", other_file)
    before  = snapshot(os.path.join(tree, mp2_sp))
    con     = rdb.open_db(db, readonly=False)
    summary = rdb.add_calcs(con, tree, "MP2", "aug-cc-pvtz", monoq=monoq, remove_files=True)
    con.close()
    assert summary["added"] == 2 and summary["removed"] == 2 and summary["kept"] == 1
    assert len(summary["remove_problems"]) == 1 and "0401.py" in summary["remove_problems"][0]
    assert os.listdir(os.path.join(tree, mp2_opt)) == []
    assert snapshot(os.path.join(tree, mp2_sp)) == before

def test_remove_files_interrupted(tree, db, monkeypatch):
    # The systems that were done stay done
    monkeypatch.setattr(rdb, "dict_kinds", [])
    original = rdb.read_calc
    def interrupt(job):
        if job["index"] == "0401":
            raise KeyboardInterrupt()
        return original(job)
    monkeypatch.setattr(rdb, "read_calc", interrupt)
    before = snapshot(os.path.join(tree, mp2_sp))
    con    = rdb.open_db(db, readonly=False)
    with pytest.raises(KeyboardInterrupt):
        rdb.add_calcs(con, tree, "MP2", "aug-cc-pvtz", monoq=monoq, remove_files=True)
    assert [ row[3] for row in rdb.select_calcs(con, {}) ] == [ "monomer-opt" ]
    assert rdb.verify_db(con) == []
    con.close()
    assert os.listdir(os.path.join(tree, mp2_opt)) == []
    assert snapshot(os.path.join(tree, mp2_sp)) == before
    # The rest is added later
    monkeypatch.setattr(rdb, "read_calc", original)
    summary = add_all(db, tree, remove_files=True)
    assert summary["added"] == ncalc - 1 and summary["present"] == 1 and summary["remove_problems"] == []

# ----------------------------------------------------------------------
# energies, sql, remove
# ----------------------------------------------------------------------

def test_energies(tree, db):
    add_all(db, tree)
    con = rdb.open_db(db)
    terms, rows = rdb.energy_table(con, { "method": [ "sapt2+" ] })
    assert len(terms) == 22 and len(rows) == 3
    for method, basis, calctype, system, index, values in rows:
        ref = reference(os.path.join(sapt, index))["energies"]
        assert ( method, basis, calctype, system ) == ( "sapt2+", "aug-cc-pvdz", "dimer-scans", "methanol#water" )
        assert dict(zip(terms, values)) == ref
    # Terms in the order asked for, with wildcards
    terms, rows = rdb.energy_table(con, { "type": [ "dimer-scans" ] }, [ "InteractionEnergy", "Disp2*", "Nonsense" ])
    assert terms[0] == "InteractionEnergy" and len(terms) > 3
    assert all([ term.startswith("Disp2") for term in terms[1:] ])
    assert len(rows) == 4
    # helium#neon was done at another SAPT level, with other terms
    ccd = terms.index("Disp2 (CCD)")
    assert [ row[5][ccd] is None for row in rows ] == [ True, True, True, False ]
    # Calculations without the term are left out
    terms, rows = rdb.energy_table(con, {}, [ "InteractionEnergy" ])
    assert len(rows) == 4
    terms, rows = rdb.energy_table(con, { "type": [ "monomer-opt" ] })
    assert terms == [ "energy", "ZPVE" ] or terms == [ "ZPVE", "energy" ]
    assert len(rows) == 1
    terms, rows = rdb.energy_table(con, { "system": [ "argon" ] })
    assert terms == [] and rows == []
    con.close()

def test_sql(tree, db):
    add_all(db, tree)
    con = rdb.open_db(db)
    header, rows = rdb.run_query(con, "SELECT system, count(*) AS number FROM calc GROUP BY system ORDER BY system")
    assert header == [ "system", "number" ]
    assert rows == [ ( "helium#neon", 1 ), ( "methanol#water", 3 ), ( "water", 3 ) ]
    header, rows = rdb.run_query(con, "SELECT value FROM calc JOIN energy ON calc.id = calc_id JOIN term ON term.id = term_id WHERE term.name = 'InteractionEnergy' AND idx = '0201'")
    assert rows == [ ( reference(os.path.join(sapt, "0201"))["energies"]["InteractionEnergy"], ) ]
    con.close()
    # Nothing but reading, also on a connection that could write
    for readonly in [ True, False ]:
        con = rdb.open_db(db, readonly=readonly)
        for statement in [ "DELETE FROM calc", "UPDATE energy SET value = 0", "DROP TABLE file",
                           "INSERT INTO meta VALUES ('a', 'b')", "CREATE TABLE mine (a INT)",
                           "ATTACH DATABASE 'other.db' AS other", "PRAGMA foreign_keys = OFF",
                           "SELECT 1; DELETE FROM calc", "VACUUM", "this is not SQL" ]:
            with pytest.raises(rdb.DBError):
                rdb.run_query(con, statement)
        assert rdb.verify_db(con) == []
        assert len(rdb.select_calcs(con, {})) == ncalc
        con.close()

def test_remove(tree, db):
    add_all(db, tree)
    con = rdb.open_db(db, readonly=False)
    ids = [ row[0] for row in rdb.select_calcs(con, { "system": [ "methanol#water" ], "index": [ "0201", "0203" ] }) ]
    assert rdb.remove_calcs(con, ids) == 2
    # Only those are gone, with their files and energies
    assert [ row[1:6] for row in rdb.select_calcs(con, { "type": [ "dimer-scans" ] }) ] == \
        [ ( "sapt2+", "aug-cc-pvdz", "dimer-scans", "methanol#water", "0202" ),
          ( "sapt2+(ccd)dmp2", "aug-cc-pvtz", "dimer-scans", "helium#neon", "0200" ) ]
    assert len(rdb.select_calcs(con, {})) == ncalc - 2
    assert con.execute("SELECT count(*) FROM file").fetchone()[0] == 3*( ncalc - 2 ) + 2
    assert con.execute("SELECT count(*) FROM file WHERE calc_id NOT IN (SELECT id FROM calc)").fetchone()[0] == 0
    assert con.execute("SELECT count(*) FROM energy WHERE calc_id NOT IN (SELECT id FROM calc)").fetchone()[0] == 0
    assert rdb.verify_db(con) == []
    # Removing them again, or nothing, changes nothing
    assert rdb.remove_calcs(con, ids) == 0
    assert rdb.remove_calcs(con, []) == 0
    assert len(rdb.select_calcs(con, {})) == ncalc - 2
    con.close()
    # What was removed can be added again
    summary = add_all(db, tree)
    assert summary["added"] == 2 and summary["present"] == ncalc - 2

def test_command_line_queries(tree, db, tmp_path):
    add_all(db, tree)
    cwd = str(tmp_path)
    run = run_script([ "energies", "test.db", "-method", "sapt2+", "-term", "InteractionEnergy", "Exchange" ], cwd)
    assert run.returncode == 0, run.stderr
    lines = run.stdout.splitlines()
    assert lines[0].split() == [ "method", "basis", "type", "system", "index", "InteractionEnergy", "Exchange" ]
    assert len(lines) == 4
    # The csv file gives the numbers back exactly
    run = run_script([ "energies", "test.db", "-type", "dimer-scans", "-csv", "energies.csv" ], cwd)
    assert run.returncode == 0, run.stderr
    import csv
    with open(os.path.join(cwd, "energies.csv"), newline="") as inf:
        table = list(csv.DictReader(inf))
    assert len(table) == 4
    for row in table:
        ref = reference(os.path.join(row["method"] + "-" + row["basis"], row["type"], row["system"], row["index"]))["energies"]
        for term, value in ref.items():
            assert float(row[term]) == value
        assert row["Disp2 (CCD)"] == "" or "Disp2 (CCD)" in ref
    run = run_script([ "sql", "test.db", "SELECT count(*) AS number FROM calc WHERE natom > 3" ], cwd)
    assert run.returncode == 0 and run.stdout.split() == [ "number", "3" ]
    run = run_script([ "sql", "test.db", "DELETE FROM calc" ], cwd)
    assert run.returncode != 0 and "not allowed" in run.stderr and not "Traceback" in run.stderr

def test_command_line_remove(tree, db, tmp_path):
    add_all(db, tree)
    cwd = str(tmp_path)
    # A selection is needed, and a confirmation
    run = run_script([ "remove", "test.db" ], cwd)
    assert run.returncode != 0 and "select" in run.stderr
    run = subprocess.run([ sys.executable, os.path.join(top, "results_db.py"), "remove", "test.db", "-system", "water" ],
                         cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, input="no\n")
    assert run.returncode == 0 and "Nothing is removed" in run.stdout
    run = subprocess.run([ sys.executable, os.path.join(top, "results_db.py"), "remove", "test.db", "-system", "water" ],
                         cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, stdin=subprocess.DEVNULL)
    assert run.returncode == 0 and "Nothing is removed" in run.stdout and "-yes" in run.stdout
    con = rdb.open_db(db)
    assert len(rdb.select_calcs(con, {})) == ncalc
    con.close()
    run = run_script([ "remove", "test.db", "-system", "argon", "-yes" ], cwd)
    assert run.returncode == 0 and "nothing is removed" in run.stdout
    size = os.path.getsize(db)
    run = subprocess.run([ sys.executable, os.path.join(top, "results_db.py"), "remove", "test.db", "-system", "water" ],
                         cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, input="yes\n")
    assert run.returncode == 0 and "Removed 3 calculations" in run.stdout
    run = run_script([ "remove", "test.db", "-method", "sapt2+", "-index", "0201", "-yes", "-compact" ], cwd)
    assert run.returncode == 0 and "Removed 1 calculations" in run.stdout
    assert os.path.getsize(db) < size
    con = rdb.open_db(db)
    assert len(rdb.select_calcs(con, {})) == ncalc - 4
    assert rdb.verify_db(con) == []
    con.close()

# ----------------------------------------------------------------------
# Molprop files
# ----------------------------------------------------------------------

compounds = os.path.join(here, "compounds")

def need_molprop_modules():
    # What molprop_writer.py uses, from ACT-utilities and RDKit
    for module in [ "mol_csv_api", "molprops", "rdkit" ]:
        pytest.importorskip(module)

def directory_molprop(topdir:str, method:str, basis:str, output:str, logfn:str, options:dict):
    '''Write a molprop file from the directories with results.json
    files below topdir, with the same code as from a database.'''
    from directory_source import DirectorySource
    source = DirectorySource(os.path.join(topdir, method + "-" + basis))
    rdb.write_molprop_sources([ ( method, basis, source ) ], output, logfn, options)

# The flags of the molprop command and the options they set
molprop_flags = { "-se": ( "skipESP", True ), "-deltaHF": ( "deltaHF", True ) }

def test_molprop_same_as_directories(tree, db, tmp_path, monkeypatch):
    need_molprop_modules()
    # The directories with results.json files
    full = str(tmp_path / "full")
    shutil.copytree(data, full)
    work = str(tmp_path / "work")
    os.makedirs(work)
    # The alexandria program writes its log file here
    monkeypatch.chdir(work)
    add_all(db, tree)
    before = read_bytes(db)
    # There is a reference structure for water only, the bonds of
    # methanol are determined from the coordinates.
    for method, basis, extra, expect in [
            ( "HF", "aug-cc-pvtz", [], [ "water", "<potential" ] ),
            ( "HF", "aug-cc-pvtz", [ "-se" ], [ "water" ] ),
            ( "MP2", "aug-cc-pvtz", [], [ "water", "<bond" ] ),
            ( "sapt2+", "aug-cc-pvdz", [], [ "methanol#water", "InteractionEnergy", "<bond" ] ),
            ( "sapt2+", "aug-cc-pvdz", [ "-deltaHF" ], [ "methanol#water" ] ),
            ( "sapt2+(ccd)dmp2", "aug-cc-pvtz", [ "-dEmax", "0.05" ], [ "helium#neon" ] ) ]:
        tag  = method + "".join(extra)
        mine = os.path.join(work, "db-" + tag + ".xml")
        ref  = os.path.join(work, "dir-" + tag + ".xml")
        args = [ "-method", method, "-basis", basis, "-compounds", compounds ] + extra
        opts = { "compounds": compounds }
        for flag in extra:
            if flag in molprop_flags:
                opts[molprop_flags[flag][0]] = molprop_flags[flag][1]
        if "-dEmax" in extra:
            opts["deltaEmax"] = float(extra[extra.index("-dEmax")+1])
        directory_molprop(full, method, basis, ref, os.path.join(work, "dir.log"), opts)
        run  = run_script([ "molprop", db ] + args + [ "-o", mine, "-g", os.path.join(work, "db.log") ], work)
        assert run.returncode == 0, run.stderr
        assert "Wrote" in run.stdout
        content = read_bytes(mine)
        assert content == read_bytes(ref), tag
        for text in expect:
            assert text.encode() in content, ( tag, text )
        if "-se" in extra:
            assert b"<potential" not in content
    # Nothing but the output and the log files was written
    assert read_bytes(db) == before
    assert [ f for f in os.listdir(work) if f.startswith("molprop-") ] == []

def test_molprop_selection(tree, db, tmp_path, monkeypatch):
    need_molprop_modules()
    add_all(db, tree)
    work = str(tmp_path / "work")
    os.makedirs(work)
    # The alexandria program writes its log file here
    monkeypatch.chdir(work)
    output = os.path.join(work, "out.xml")
    logfn  = os.path.join(work, "out.log")
    opts   = { "compounds": compounds }
    con    = rdb.open_db(db)
    try:
        # All levels of theory in one file
        summary = rdb.write_molprop_file(con, "test", {}, output, logfn, opts)
        assert summary["calcs"] == ncalc
        content = read_bytes(output)
        for text in [ b"methanol#water", b"sapt2+", b"MP2", b"HF", b"<potential" ]:
            assert text in content
        # One system
        summary = rdb.write_molprop_file(con, "test", { "system": [ "water" ] }, output, logfn, opts)
        assert summary["calcs"] == 3
        content = read_bytes(output)
        assert b"methanol" not in content and b"water" in content
        with open(logfn, "r") as inf:
            assert "No reference structure" not in inf.read()
        # Particular calculations of a dimer
        dimsel = os.path.join(work, "dimsel.dat")
        with open(dimsel, "w") as outf:
            outf.write("methanol#water 0202\n")
        for sel, nexp in [ ( None, 3 ), ( dimsel, 1 ) ]:
            myopts = dict(opts)
            myopts["dimerselection"] = sel
            rdb.write_molprop_file(con, "test", { "method": [ "sapt2+" ] }, output, logfn, myopts)
            assert read_bytes(output).count(b"<experiment") == nexp
        # Nothing selected
        with pytest.raises(rdb.DBError):
            rdb.write_molprop_file(con, "test", { "system": [ "nonsense" ] }, output, logfn, opts)
    finally:
        con.close()
    assert [ f for f in os.listdir(work) if f.startswith("molprop-") ] == []

def test_molprop_compounds_directory(tree, db, tmp_path, monkeypatch):
    need_molprop_modules()
    add_all(db, tree)
    work = str(tmp_path / "work")
    os.makedirs(work)
    monkeypatch.chdir(work)
    output = os.path.join(work, "out.xml")
    logfn  = os.path.join(work, "out.log")
    sel    = { "system": [ "water" ] }
    con    = rdb.open_db(db)
    try:
        # A directory that is not there is an error, not a reason to
        # determine all bonds from the coordinates
        with pytest.raises(rdb.DBError, match="No directory"):
            rdb.write_molprop_file(con, "test", sel, output, logfn,
                                   { "compounds": os.path.join(work, "COMPOUNDS") })
        assert not os.path.exists(output)
        # Without a directory that of ACT-utilities
        import actutils
        assert rdb.default_compounds() == os.path.join(actutils.actdata(), "COMPOUNDS")
        # Here the one of the tests
        monkeypatch.setattr(rdb, "default_compounds", lambda: compounds)
        summary = rdb.write_molprop_file(con, "test", sel, output, logfn, {})
        assert summary["calcs"] == 3
        with open(logfn, "r") as inf:
            assert "No reference structure" not in inf.read()
    finally:
        con.close()

def test_molprop_incomplete_dipole(tree, db, tmp_path, monkeypatch):
    need_molprop_modules()
    # The reader leaves a component of the dipole out in rare cases
    full   = str(tmp_path / "full")
    reldir = os.path.join("MP2-aug-cc-pvtz", "monomer-sp", "water", "0401")
    shutil.copytree(data, full)
    path   = os.path.join(full, reldir, "results.json")
    with open(path, "r") as inf:
        results = json.load(inf)
    results["Dipole"] = { "X": 0.0, "Z": 1.9, "unit": "Debye" }
    with open(path, "w") as outf:
        json.dump(results, outf)
    work = str(tmp_path / "work")
    os.makedirs(work)
    monkeypatch.chdir(work)
    directory_molprop(full, "MP2", "aug-cc-pvtz", os.path.join(work, "out.xml"), os.path.join(work, "out.log"),
                      { "compounds": compounds })
    with open(os.path.join(work, "out.log"), "r") as inf:
        assert "Incomplete dipole" in inf.read()
    assert b"water" in read_bytes(os.path.join(work, "out.xml"))

def test_molprop_quadrupole(tree, db, tmp_path, monkeypatch):
    need_molprop_modules()
    # All elements of the quadrupole are written, a quadrupole without
    # off-diagonal elements, as the reader left them out before, not at all
    reldir = os.path.join("MP2-aug-cc-pvtz", "monomer-sp", "water", "0401")
    work   = str(tmp_path / "work")
    os.makedirs(work)
    monkeypatch.chdir(work)
    quad   = { "XX": -2.0, "YY": 2.5, "ZZ": -0.5, "XY": 0.25, "XZ": -0.125, "YZ": 0.75, "unit": "Debye-Angstrom" }
    for change, written in [ ( lambda q: q, True ),
                             ( lambda q: { k: v for k, v in q.items() if k != "XZ" }, False ) ]:
        full = str(tmp_path / "full")
        shutil.rmtree(full, ignore_errors=True)
        shutil.copytree(data, full)
        path = os.path.join(full, reldir, "results.json")
        with open(path, "r") as inf:
            results = json.load(inf)
        results["Quadrupole"] = change(dict(quad))
        with open(path, "w") as outf:
            json.dump(results, outf)
        output = os.path.join(work, "out.xml")
        logfn  = os.path.join(work, "out.log")
        directory_molprop(full, "MP2", "aug-cc-pvtz", output, logfn, { "compounds": compounds })
        xml = read_bytes(output).decode()
        with open(logfn, "r") as inf:
            log = inf.read()
        if written:
            assert "Incomplete quadrupole" not in log
            block = xml[xml.index("<quadrupole"):xml.index("</quadrupole>")]
            for elem, value in [ ( "xx", -2.0 ), ( "yy", 2.5 ), ( "zz", -0.5 ),
                                 ( "xy", 0.25 ), ( "xz", -0.125 ), ( "yz", 0.75 ) ]:
                start = block.index("<%s>" % elem) + len(elem) + 2
                assert float(block[start:block.index("</%s>" % elem)]) == pytest.approx(value), elem
        else:
            assert "Incomplete quadrupole" in log
            assert "<quadrupole" not in xml

def test_molprop_reference_mismatch(tree, db, tmp_path, monkeypatch):
    need_molprop_modules()
    # The atoms of a calculation that do not fit the reference structure
    # are not reordered, the log file says why the calculation is left out.
    work = str(tmp_path / "work")
    os.makedirs(work)
    monkeypatch.chdir(work)
    reldir = os.path.join("MP2-aug-cc-pvtz", "monomer-sp", "water", "0401")
    for change, expect, error in [
            ( lambda atoms: atoms[1:] + atoms[:1],
              "the atom order differs, atom 1 is H in the calculation but O in the reference structure (calculation H H O, reference O H H)",
              "Coordinates incorrect" ),
            ( lambda atoms: atoms[:2],
              "the calculation has 2 atoms, the reference structure 3",
              "Inconsistent number of atoms" ),
            ( lambda atoms: [ dict(a, elem="F") if a["elem"] == "O" else a for a in atoms ],
              "the elements differ, atom 1 is F in the calculation but O in the reference structure",
              "Coordinates incorrect" ) ]:
        full = str(tmp_path / "full")
        shutil.rmtree(full, ignore_errors=True)
        shutil.copytree(data, full)
        path = os.path.join(full, reldir, "results.json")
        with open(path, "r") as inf:
            results = json.load(inf)
        results["mols"][0]["atoms"] = change(results["mols"][0]["atoms"])
        with open(path, "w") as outf:
            json.dump(results, outf)
        logfn = os.path.join(work, "out.log")
        directory_molprop(full, "MP2", "aug-cc-pvtz", os.path.join(work, "out.xml"), logfn,
                          { "compounds": compounds })
        with open(logfn, "r") as inf:
            log = inf.read()
        refsdf = os.path.join(compounds, "water.sdf")
        assert ("Cannot use the reference structure %s for water: %s" % ( refsdf, expect )) in log, log
        assert ("Psi4Error: %s" % error) in log, log
        assert "using RDKit" not in log

# ----------------------------------------------------------------------
# A data set in several databases
# ----------------------------------------------------------------------

mark = b"\n# A second version of this calculation\n"

def add_lot(path:str, tree:str, method:str, basis:str)->dict:
    con = rdb.open_db(path, readonly=False)
    try:
        return rdb.add_calcs(con, tree, method, basis, monoq=monoq)
    finally:
        con.close()

def remove_indices(path:str, indices:list):
    con = rdb.open_db(path, readonly=False)
    try:
        rdb.remove_calcs(con, [ row[0] for row in rdb.select_calcs(con, { "index": indices }) ])
    finally:
        con.close()

def withdraw(path:str, keys:list, reason:str="")->int:
    con = rdb.open_db(path, readonly=False)
    try:
        return rdb.withdraw_calcs(con, keys, reason)
    finally:
        con.close()

def set_keys(names:list, sel:dict={})->list:
    data = rdb.DataSet(names)
    try:
        return [ row[1:6] for row in rdb.select_calcs(data.con, sel) ]
    finally:
        data.close()

def extracted_log(names:list, outdir:str)->bytes:
    '''The log file of the second SAPT calculation in a data set.'''
    data = rdb.DataSet(names)
    try:
        rdb.extract_calcs(data, { "index": [ "0202" ] }, outdir)
    finally:
        data.close()
    return gzip.decompress(read_bytes(os.path.join(outdir, sapt, "0202", "0202.log.gz")))

key3 = ( "sapt2+", "aug-cc-pvdz", "dimer-scans", "methanol#water", "0203" )

@pytest.fixture
def two(tree, tmp_path):
    '''Two databases: the first with the HF and the three SAPT2+
    calculations, the second with the MP2 calculations and another
    version of the second SAPT2+ calculation. Returns their paths and the
    content of the two versions of that log file.'''
    first  = rdb.create_db(str(tmp_path / "first"), "The first")
    second = rdb.create_db(str(tmp_path / "second"), "The second")
    assert add_lot(first, tree, "HF", "aug-cc-pvtz")["added"] == 1
    assert add_lot(first, tree, "sapt2+", "aug-cc-pvdz")["added"] == 3
    logfile = os.path.join(tree, sapt, "0202", "0202.log.gz")
    old     = gzip.decompress(read_bytes(logfile))
    rewrite_log(logfile, lambda content: content + mark)
    assert add_lot(second, tree, "MP2", "aug-cc-pvtz")["added"] == 2
    assert add_lot(second, tree, "sapt2+", "aug-cc-pvdz")["added"] == 3
    remove_indices(second, [ "0201", "0203" ])
    return first, second, old, old + mark

def test_several_databases_are_one_data_set(two, tmp_path):
    first, second, old, new = two
    before = read_bytes(first), read_bytes(second)
    # Each calculation is there once
    keys = set_keys([ first, second ])
    assert len(keys) == 6 and len(set(keys)) == 6
    assert keys == set_keys([ second, first ])
    assert set_keys([ first, second ], { "method": [ "MP2" ] }) == \
        [ ( "MP2", "aug-cc-pvtz", "monomer-opt", "water", "0000" ),
          ( "MP2", "aug-cc-pvtz", "monomer-sp", "water", "0401" ) ]
    # The one that is in both comes from the later database
    assert extracted_log([ first ], str(tmp_path / "o1")) == old
    assert extracted_log([ second ], str(tmp_path / "o2")) == new
    assert extracted_log([ first, second ], str(tmp_path / "o3")) == new
    assert extracted_log([ second, first ], str(tmp_path / "o4")) == old
    # Where each calculation is, and how many gave way
    data = rdb.DataSet([ first, second ], energies=True, files=True)
    try:
        assert not data.single()
        assert data.con.execute("SELECT db, count(*) FROM calc GROUP BY db ORDER BY db").fetchall() == \
            [ ( "first.db", 3 ), ( "second.db", 3 ) ]
        assert [ ( m["calcs"], m["replaced"], m["withdrew"] ) for m in data.members ] == [ ( 4, 0, 0 ), ( 3, 1, 0 ) ]
        # Energies of the whole set, the same as in the databases
        terms, rows = rdb.energy_table(data.con, { "type": [ "dimer-scans" ] }, [ "InteractionEnergy" ])
        assert terms == [ "InteractionEnergy" ] and [ row[4] for row in rows ] == [ "0201", "0202", "0203" ]
        for row in rows:
            assert row[5][0] == reference(os.path.join(sapt, row[4]))["energies"]["InteractionEnergy"]
        assert data.con.execute("SELECT count(*) FROM energy WHERE calc_id NOT IN (SELECT id FROM calc)").fetchone()[0] == 0
        # Queries see the set, without the content of the files
        header, rows = rdb.run_query(data.con, "SELECT kind, count(*) FROM file GROUP BY kind ORDER BY kind")
        assert rows == [ ( "esp", 1 ), ( "grid", 1 ), ( "input", 6 ), ( "log", 6 ), ( "results", 6 ) ]
        with pytest.raises(rdb.DBError):
            rdb.run_query(data.con, "DELETE FROM calc")
        with pytest.raises(rdb.DBError):
            rdb.run_query(data.con, "ATTACH DATABASE 'other.db' AS other")
        # All files of all calculations
        outdir = str(tmp_path / "all")
        summary = rdb.extract_calcs(data, {}, outdir, esp=True)
        assert summary["calcs"] == 6 and summary["files"] == 20
    finally:
        data.close()
    # One database is read as before
    data = rdb.DataSet([ first ])
    assert data.single() and len(rdb.select_calcs(data.con, {})) == 4
    data.close()
    # The same database twice makes no sense
    with pytest.raises(rdb.DBError):
        rdb.DataSet([ first, second, first ])
    with pytest.raises(rdb.DBError):
        rdb.DataSet([ first, str(tmp_path / "nothing.db") ])
    # Reading changes nothing
    assert ( read_bytes(first), read_bytes(second) ) == before

def test_withdrawn_calculations(two, tmp_path):
    first, second, old, new = two
    before = read_bytes(first)
    assert withdraw(second, [ key3 ], "wrong geometry") == 1
    assert withdraw(second, [ key3 ], "again") == 0
    con = rdb.open_db(second)
    assert rdb.withdrawn_calcs(con)[0][:6] == key3 + ( "wrong geometry", )
    assert rdb.withdrawn_calcs(con, { "index": [ "0201" ] }) == []
    assert rdb.db_info(con, second)["nwithdrawn"] == 1
    assert rdb.verify_db(con) == []
    con.close()
    # The earlier database is not changed, but its calculation is left
    # out when the later one is read after it
    assert read_bytes(first) == before
    assert key3 in set_keys([ first ])
    assert not key3 in set_keys([ first, second ])
    assert len(set_keys([ first, second ])) == 5
    # It only holds for the databases that come before
    assert key3 in set_keys([ second, first ])
    data = rdb.DataSet([ first, second ])
    assert [ ( m["calcs"], m["replaced"], m["withdrew"] ) for m in data.members ] == [ ( 4, 0, 0 ), ( 3, 1, 1 ) ]
    data.close()
    # Taking it off the list
    con = rdb.open_db(second, readonly=False)
    assert rdb.restore_calcs(con, [ key3 ]) == 1
    assert rdb.restore_calcs(con, [ key3 ]) == 0
    con.close()
    assert key3 in set_keys([ first, second ])

def test_database_without_list_of_withdrawn(two):
    # As made by the first version of this script
    first, second, old, new = two
    for path in [ first, second ]:
        con = sqlite3.connect(path)
        con.execute("DROP TABLE withdrawn")
        con.commit()
        con.close()
    con = rdb.open_db(first)
    assert rdb.withdrawn_calcs(con) == [] and rdb.db_info(con, first)["nwithdrawn"] == 0
    con.close()
    assert len(set_keys([ first, second ])) == 6
    assert withdraw(second, [ key3 ]) == 1
    assert len(set_keys([ first, second ])) == 5

def test_merge(two, tree, tmp_path):
    first, second, old, new = two
    withdraw(second, [ key3 ], "wrong geometry")
    before = read_bytes(first), read_bytes(second)
    summary = rdb.merge_dbs(str(tmp_path / "merged"), [ first, second ], "Both")
    merged  = summary["path"]
    assert merged == str(tmp_path / "merged.db") and summary["calcs"] == 5
    assert [ ( m["calcs"], m["replaced"], m["withdrew"] ) for m in summary["members"] ] == [ ( 4, 0, 0 ), ( 3, 1, 1 ) ]
    assert ( read_bytes(first), read_bytes(second) ) == before
    # The new database is a complete one, with what the set has
    con = rdb.open_db(merged)
    assert rdb.verify_db(con) == []
    assert rdb.get_meta(con)["description"] == "Both"
    assert [ row[1:6] for row in rdb.select_calcs(con, {}) ] == set_keys([ first, second ])
    assert [ row[:6] for row in rdb.withdrawn_calcs(con) ] == [ key3 + ( "wrong geometry", ) ]
    for sel in [ {}, { "type": [ "dimer-scans" ] } ]:
        data = rdb.DataSet([ first, second ], energies=True)
        assert rdb.energy_table(con, sel) == rdb.energy_table(data.con, sel)
        data.close()
    con.close()
    assert extracted_log([ merged ], str(tmp_path / "out")) == new
    # And with the same files
    for names, outdir in [ ( [ merged ], "out1" ), ( [ first, second ], "out2" ) ]:
        data = rdb.DataSet(names)
        summary = rdb.extract_calcs(data, {}, str(tmp_path / outdir), esp=True)
        assert summary["calcs"] == 5 and summary["files"] == 17
        data.close()
    assert snapshot(str(tmp_path / "out1")) == snapshot(str(tmp_path / "out2"))
    # In the other order the other version stays and nothing is withdrawn
    other = rdb.merge_dbs(str(tmp_path / "other"), [ second, first ])
    assert other["calcs"] == 6
    assert extracted_log([ other["path"] ], str(tmp_path / "out3")) == old
    # Calculations can be added to the new database
    copy_calc(tree, os.path.join(sapt, "0201"), "0300")
    assert add_lot(merged, tree, "sapt2+", "aug-cc-pvdz")["added"] == 2
    # An existing file is not overwritten
    with pytest.raises(rdb.DBError):
        rdb.merge_dbs(str(tmp_path / "merged"), [ first ])
    # Nothing is left behind when a source is not a database
    notdb = str(tmp_path / "notes.db")
    with open(notdb, "w") as outf:
        outf.write("Not a database\n")
    with pytest.raises(rdb.DBError):
        rdb.merge_dbs(str(tmp_path / "failed"), [ first, notdb ])
    assert not os.path.exists(str(tmp_path / "failed.db"))

def test_merge_is_all_or_nothing(two, tmp_path, monkeypatch):
    first, second, old, new = two
    real = rdb.copy_database
    def failing(con, path, *args, **kwargs):
        if path == second:
            raise RuntimeError("interrupted")
        return real(con, path, *args, **kwargs)
    monkeypatch.setattr(rdb, "copy_database", failing)
    with pytest.raises(RuntimeError):
        rdb.merge_dbs(str(tmp_path / "merged"), [ first, second ])
    assert [ f for f in os.listdir(str(tmp_path)) if f.startswith("merged") ] == []

def test_merge_with_dictionaries(tree, tmp_path):
    # Two databases with dictionaries of their own
    paths = []
    for name, index in [ ( "one", "0201" ), ( "two", "0202" ) ]:
        mytree = str(tmp_path / ( "calcs-" + name ))
        shutil.copytree(os.path.join(tree, "sapt2+-aug-cc-pvdz"), os.path.join(mytree, "sapt2+-aug-cc-pvdz"))
        for i in range(25):
            copy_calc(mytree, os.path.join(sapt, index), "%s%02d" % ( index[:2], 40 + 30*len(paths) + i ))
        path = rdb.create_db(str(tmp_path / name))
        assert add_lot(path, mytree, "sapt2+", "aug-cc-pvdz")["added"] == 28
        paths.append(path)
    con = rdb.open_db(paths[0])
    assert con.execute("SELECT count(*) FROM dict").fetchone()[0] == 3
    con.close()
    merged = rdb.merge_dbs(str(tmp_path / "merged"), paths)["path"]
    con = rdb.open_db(merged)
    assert con.execute("SELECT count(*) FROM calc").fetchone()[0] == 53
    assert con.execute("SELECT count(*) FROM dict").fetchone()[0] == 6
    assert con.execute("SELECT count(DISTINCT dict_id) FROM file").fetchone()[0] == 6
    assert rdb.verify_db(con) == []
    con.close()
    # The files are the same as from the two databases
    for names, outdir in [ ( [ merged ], "out1" ), ( paths, "out2" ) ]:
        data = rdb.DataSet(names)
        assert rdb.extract_calcs(data, {}, str(tmp_path / outdir))["calcs"] == 53
        data.close()
    assert snapshot(str(tmp_path / "out1")) == snapshot(str(tmp_path / "out2"))
    # A dictionary that is there already is not stored again
    copy = str(tmp_path / "copy.db")
    shutil.copyfile(paths[0], copy)
    again = rdb.merge_dbs(str(tmp_path / "again"), [ paths[0], copy ])
    assert again["calcs"] == 28 and again["members"][1]["replaced"] == 28
    con = rdb.open_db(again["path"])
    assert con.execute("SELECT count(*) FROM dict").fetchone()[0] == 3
    assert rdb.verify_db(con) == []
    con.close()

def test_manifest(two, tmp_path):
    first, second, old, new = two
    withdraw(second, [ key3 ])
    output   = str(tmp_path / "set.json")
    manifest = rdb.write_manifest(output, [ first, second ], "My data set")
    with open(output, "r") as inf:
        assert json.load(inf) == manifest
    assert manifest["description"] == "My data set"
    assert [ ( e["file"], e["name"], e["description"], e["calculations"], e["withdrawn"] )
             for e in manifest["databases"] ] == \
        [ ( "first.db", "first", "The first", 4, 0 ), ( "second.db", "second", "The second", 3, 1 ) ]
    for entry, path in zip(manifest["databases"], [ first, second ]):
        assert entry["size"] == os.path.getsize(path)
        assert entry["sha256"] == rdb.hashlib.sha256(read_bytes(path)).hexdigest()
    # The manifest stands for the databases, in its order
    assert set_keys([ output ]) == set_keys([ first, second ]) and len(set_keys([ output ])) == 5
    for member in rdb.expand_databases([ output ]):
        member["con"] = rdb.open_db(member["path"])
        assert rdb.verify_member(member) == []
        member["con"].close()
    # Also when all of it is moved
    moved = str(tmp_path / "moved")
    os.makedirs(moved)
    for f in [ "set.json", "first.db", "second.db" ]:
        shutil.copyfile(str(tmp_path / f), os.path.join(moved, f))
    assert len(set_keys([ os.path.join(moved, "set.json") ])) == 5
    # A manifest of a manifest and one more database
    os.makedirs(str(tmp_path / "sub"))
    third = rdb.create_db(str(tmp_path / "sub" / "third"))
    again = rdb.write_manifest(output, [ output, third ])
    assert [ e["file"] for e in again["databases"] ] == [ "first.db", "second.db", os.path.join("sub", "third.db") ]
    # A database that changed, or that is not there
    remove_indices(os.path.join(moved, "second.db"), [ "0202" ])
    con = sqlite3.connect(os.path.join(moved, "second.db"))
    con.execute("VACUUM")
    con.close()
    members = rdb.expand_databases([ os.path.join(moved, "set.json") ], check=False)
    members[1]["con"] = rdb.open_db(members[1]["path"])
    problems = rdb.verify_member(members[1])
    members[1]["con"].close()
    assert len(problems) == 2 and "manifest" in problems[0] and "checksum" in problems[1]
    if os.path.getsize(os.path.join(moved, "second.db")) != os.path.getsize(second):
        with pytest.raises(rdb.DBError):
            rdb.DataSet([ os.path.join(moved, "set.json") ])
    os.remove(os.path.join(moved, "first.db"))
    with pytest.raises(rdb.DBError):
        rdb.DataSet([ os.path.join(moved, "set.json") ])
    # Only a manifest is replaced
    for path in [ first, str(tmp_path / "notes.json") ]:
        if not os.path.exists(path):
            with open(path, "w") as outf:
                outf.write("{ \"my\": \"notes\" }\n")
        content = read_bytes(path)
        with pytest.raises(rdb.DBError):
            rdb.write_manifest(path, [ first, second ])
        assert read_bytes(path) == content
    with pytest.raises(rdb.DBError):
        rdb.DataSet([ str(tmp_path / "notes.json") ])
    assert sorted(os.listdir(str(tmp_path))) == sorted([ "calcs", "first.db", "second.db", "set.json",
                                                         "moved", "sub", "notes.json" ])

def test_command_line_several(two, tmp_path):
    first, second, old, new = two
    cwd = str(tmp_path)
    run = run_script([ "list", "first", "second" ], cwd)
    assert run.returncode == 0, run.stderr
    assert len(run.stdout.splitlines()) == 7 and "database" in run.stdout.splitlines()[0]
    assert run.stdout.count("first.db") == 3 and run.stdout.count("second.db") == 3
    # Withdrawing asks first, and needs to know where the calculations are
    args = [ "withdraw", "second", "-index", "0203", "-reason", "wrong geometry" ]
    run = run_script(args + [ "-yes" ], cwd)
    assert run.returncode != 0 and "-in" in run.stderr
    run = run_script(args + [ "-in", "second", "-yes" ], cwd)
    assert run.returncode != 0 and "remove" in run.stderr
    run = subprocess.run([ sys.executable, os.path.join(top, "results_db.py") ] + args + [ "-in", "first" ],
                         cwd=cwd, input="no\n", capture_output=True, text=True)
    assert run.returncode == 0 and "Nothing is withdrawn" in run.stdout
    run = run_script([ "list", "second", "-withdrawn" ], cwd)
    assert run.returncode == 0 and len(run.stdout.splitlines()) == 1
    run = run_script(args + [ "-in", "first", "-yes" ], cwd)
    assert run.returncode == 0 and "Listed 1 calculations as withdrawn" in run.stdout, run.stderr
    run = run_script([ "list", "first", "second", "-withdrawn" ], cwd)
    assert "second.db" in run.stdout and "wrong geometry" in run.stdout and len(run.stdout.splitlines()) == 2
    run = run_script([ "list", "first", "second", "-count", "-type", "dimer-scans" ], cwd)
    assert run.stdout.splitlines()[1].split() == [ "sapt2+", "aug-cc-pvdz", "dimer-scans", "methanol#water", "2" ]
    # The other commands that read
    run = run_script([ "info", "first", "second" ], cwd)
    assert run.returncode == 0, run.stderr
    assert "Databases    2" in run.stdout and "Calculations 5" in run.stdout
    run = run_script([ "energies", "first", "second", "-term", "InteractionEnergy" ], cwd)
    assert run.returncode == 0 and len(run.stdout.splitlines()) == 3
    run = run_script([ "sql", "first", "second", "SELECT db, count(*) FROM calc GROUP BY db ORDER BY db" ], cwd)
    assert run.returncode == 0, run.stderr
    assert [ line.split() for line in run.stdout.splitlines()[1:] ] == [ [ "first.db", "2" ], [ "second.db", "3" ] ]
    run = run_script([ "manifest", "first", "second", "-o", "set.json", "-desc", "All of it" ], cwd)
    assert run.returncode == 0 and "2 databases" in run.stdout, run.stderr
    run = run_script([ "verify", "set.json" ], cwd)
    assert run.returncode == 0 and run.stdout.count("is intact") == 2, run.stdout + run.stderr
    run = run_script([ "extract", "set.json", "-o", "out", "-type", "dimer-scans" ], cwd)
    assert run.returncode == 0 and "6 files of 2 calculations" in run.stdout
    run = run_script([ "merge", "all", "set.json", "-desc", "Merged" ], cwd)
    assert run.returncode == 0 and "with 5 calculations" in run.stdout, run.stderr
    run = run_script([ "info", "all" ], cwd)
    assert "Calculations 5" in run.stdout and "Withdrawn    1" in run.stdout
    run = run_script([ "verify", "all", "first" ], cwd)
    assert run.returncode == 0 and run.stdout.count("is intact") == 2
    # A database that is not what the manifest says
    run = run_script([ "remove", "second", "-index", "0401", "-yes" ], cwd)
    assert run.returncode == 0
    run = run_script([ "verify", "set.json" ], cwd)
    assert run.returncode != 0 and "manifest" in run.stdout
    # Taking a calculation off the list again
    run = run_script([ "withdraw", "second", "-index", "0203", "-undo", "-yes" ], cwd)
    assert run.returncode == 0 and "Took 1 calculations off" in run.stdout, run.stderr
    run = run_script([ "list", "second", "-withdrawn" ], cwd)
    assert len(run.stdout.splitlines()) == 1
    # Commands that write take one database
    run = run_script([ "remove", "set.json", "-index", "0201", "-yes" ], cwd)
    assert run.returncode != 0

def test_molprop_of_several_databases(two, tmp_path, monkeypatch):
    need_molprop_modules()
    first, second, old, new = two
    withdraw(second, [ key3 ])
    merged = rdb.merge_dbs(str(tmp_path / "merged"), [ first, second ])["path"]
    work   = str(tmp_path / "work")
    os.makedirs(work)
    monkeypatch.chdir(work)
    files = []
    for names in [ [ first, second ], [ merged ] ]:
        data   = rdb.DataSet(names, energies=True)
        output = os.path.join(work, "out%d.xml" % len(files))
        try:
            summary = rdb.write_molprop_file(data, "", {}, output, os.path.join(work, "out.log"),
                                             { "compounds": compounds })
        finally:
            data.close()
        assert summary["calcs"] == 5
        files.append(read_bytes(output))
    assert files[0] == files[1]
    assert files[0].count(b"<experiment") >= 4 and b"methanol#water" in files[0]

# ----------------------------------------------------------------------
# Gradients from finite differences of energies
# ----------------------------------------------------------------------

findif  = os.path.join(here, "data-findif")
hi_dir  = os.path.join("MP2-aug-cc-pvtz", "monomer-sp", "hydrogen-iodide", "0000")
hi_q    = { "hydrogen-iodide": { "charge": 0, "mult": 1, "natom": 2 } }

def read_hi(logfile:str, lines:list=None):
    return p4r.read_psi4_log(logfile, "MP2-aug-cc-pvtz", "sp", [ "hydrogen-iodide" ], hi_q,
                            "0000", "hydrogen-iodide", lines=lines)

def test_reader_finite_differences():
    # With an ECP basis set Psi4 computes the MP2 gradient from the
    # energies at displaced geometries, all printed in Bohr. Only the
    # first calculation, at the reference geometry, counts.
    logfile = os.path.join(findif, hi_dir, "0000.log.gz")
    results, msgs = read_hi(logfile)
    assert msgs == []
    with open(os.path.join(findif, hi_dir, "results.json"), "r") as inf:
        assert results == json.load(inf)
    atoms = results["mols"][0]["atoms"]
    assert [ atom["elem"] for atom in atoms ] == [ "I", "H" ]
    # The reference geometry, converted from Bohr
    assert atoms[1]["coords"][2] == pytest.approx(2.675392275651*p4r.Bohr, abs=1e-9)
    # The MP2 energy of the reference calculation, as Psi4 prints it at the end
    assert results["energies"]["energy"] == pytest.approx(-295.4856849574, abs=1e-9)
    lines = p4r.read_log_lines(logfile)
    # A job that stopped before the finite differences were done
    stop = [ i for i, line in enumerate(lines) if line.find("FiniteDifference Results") >= 0 ][0]
    results, msgs = read_hi(logfile, lines[:stop])
    assert results is None and "without displacement" in msgs[0]
    # A log in which the first calculation is not at the reference geometry
    changed = [ line.replace("Energy without displacement: -295.4856849574",
                             "Energy without displacement: -295.4856849000") for line in lines ]
    results, msgs = read_hi(logfile, changed)
    assert results is None and "reference geometry" in msgs[0]

def test_add_finite_differences(tmp_path):
    tree = str(tmp_path / "calcs")
    shutil.copytree(findif, tree)
    os.remove(os.path.join(tree, hi_dir, "results.json"))
    path = rdb.create_db(str(tmp_path / "findif"))
    con  = rdb.open_db(path, readonly=False)
    summary = rdb.add_calcs(con, tree, "MP2", "aug-cc-pvtz", monoq=hi_q)
    assert summary["added"] == 1 and summary["skipped"] == []
    data = rdb.DataSet(con=con, name="findif")
    name, content = data.read_file(rdb.select_calcs(con, {})[0][0], "results")
    assert content == read_bytes(os.path.join(findif, hi_dir, "results.json"))
    con.close()

def test_output_to_a_closed_pipe(db, tmp_path):
    # Like quitting less or head before all output is read: much more
    # output than fits in the pipe, of which one line is read
    query = "WITH RECURSIVE c(x) AS (SELECT 1 UNION ALL SELECT x+1 FROM c WHERE x < 200000) SELECT x FROM c"
    proc  = subprocess.Popen([ sys.executable, os.path.join(top, "results_db.py"), "sql", db, query ],
                             cwd=str(tmp_path), stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    proc.stdout.readline()
    proc.stdout.close()
    stderr = proc.stderr.read()
    proc.stderr.close()
    assert proc.wait() == 141
    assert stderr == b""

# ----------------------------------------------------------------------
# Dimer structures from a Sobol sequence (run_calcs.py -sobol)
# ----------------------------------------------------------------------

def sobol_tree(tree:str, tmp_path)->str:
    '''A copy of the calculations in tree with the scan of
    methanol#water in dimer-sobol, with the files run_calcs.py -sobol
    puts next to the calculations.'''
    dst = str(tmp_path / "sobol")
    shutil.copytree(tree, dst)
    typedir = os.path.join(dst, "sapt2+-aug-cc-pvdz", "dimer-sobol")
    os.makedirs(typedir)
    sysdir  = os.path.join(typedir, "methanol#water")
    os.rename(os.path.join(dst, sapt), sysdir)
    for name in [ "sobol.json", "sobol.csv", "methanol#water-series.py" ]:
        with open(os.path.join(sysdir, name), "w") as outf:
            outf.write("{}\n")
    return dst

def test_add_sobol(tree, db, tmp_path):
    summary = add_all(db, sobol_tree(tree, tmp_path))
    assert summary["added"] == ncalc and summary["skipped"] == [] and summary["notes"] == []
    con  = rdb.open_db(db)
    rows = rdb.select_calcs(con, { "type": [ "dimer-sobol" ] })
    assert [ row[1:6] for row in rows ] == [ ( "sapt2+", "aug-cc-pvdz", "dimer-sobol", "methanol#water", index )
                                             for index in sorted(os.listdir(os.path.join(data, sapt))) ]
    # The same results as for the scan
    terms, rows = rdb.energy_table(con, { "type": [ "dimer-sobol" ] })
    for method, basis, calctype, system, index, values in rows:
        assert dict(zip(terms, values)) == reference(os.path.join(sapt, index))["energies"]
    assert rdb.select_calcs(con, { "method": [ "sapt2+" ], "type": [ "dimer-scans" ] }) == []
    assert rdb.verify_db(con) == []
    con.close()

def test_molprop_sobol(tree, db, tmp_path, monkeypatch):
    need_molprop_modules()
    work = str(tmp_path / "work")
    os.makedirs(work)
    monkeypatch.chdir(work)
    # The molprop file of the dimers does not depend on the directory
    # the calculations are in
    files = {}
    for name, src in [ ( "scans", tree ), ( "sobol", sobol_tree(tree, tmp_path) ) ]:
        path = rdb.create_db(str(tmp_path / name))
        add_all(path, src)
        files[name] = os.path.join(work, name + ".xml")
        run = run_script([ "molprop", path, "-method", "sapt2+", "-basis", "aug-cc-pvdz", "-compounds", compounds,
                           "-o", files[name], "-g", os.path.join(work, name + ".log") ], work)
        assert run.returncode == 0, run.stderr
    content = read_bytes(files["sobol"])
    assert b"methanol#water" in content and b"InteractionEnergy" in content
    assert content == read_bytes(files["scans"])

# ----------------------------------------------------------------------
# Calculations that did not finish
# ----------------------------------------------------------------------

# The test calculations without SAPT: ( directory, method-basis, calc )
esp_calc = ( os.path.join("HF-aug-cc-pvtz", "monomer-esp", "water", "0000"), "HF-aug-cc-pvtz", "esp" )
sp_calc  = ( os.path.join("MP2-aug-cc-pvtz", "monomer-sp", "water", "0401"), "MP2-aug-cc-pvtz", "sp" )
opt_calc = ( os.path.join("MP2-aug-cc-pvtz", "monomer-opt", "water", "0000"), "MP2-aug-cc-pvtz", "opt" )
not_converged = "PsiException: Could not converge SCF iterations in 200 iterations.\n"

def log_of(tree:str, calc:tuple)->tuple:
    '''The path and the lines of the log file of a test calculation.'''
    index   = os.path.basename(calc[0])
    logfile = os.path.join(tree, calc[0], index + ".log.gz")
    return logfile, p4r.read_log_lines(logfile)

def read_lines(tree:str, calc:tuple, lines:list):
    index = os.path.basename(calc[0])
    return p4r.read_psi4_log(os.path.join(tree, calc[0], index + ".log.gz"), calc[1], calc[2],
                            [ "water" ], monoq, index, "water", lines=lines)

def first_line(lines:list, text:str)->int:
    return [ i for i, line in enumerate(lines) if line.find(text) >= 0 ][0]

def last_line(lines:list, text:str, end:int=None)->int:
    return [ i for i, line in enumerate(lines[:end]) if line.find(text) >= 0 ][-1]

def assert_did_not_finish(results, msgs:list, what:str):
    assert results is None
    assert p4r.did_not_finish(msgs) is not None and what in p4r.did_not_finish(msgs)

def test_reader_optimization_that_did_not_finish(tree):
    logfile, lines = log_of(tree, opt_calc)
    results, msgs  = read_lines(tree, opt_calc, lines)
    assert results == reference(opt_calc[0]) and p4r.did_not_finish(msgs) is None
    final = first_line(lines, "Final optimized geometry and variables")
    # A job that stopped during the optimization has printed energies
    # and geometries of the steps it made
    cut = lines[:final]
    assert any([ line.find("Step    Total Energy") >= 0 for line in cut ])
    assert any([ line.find("Geometry (in Angstrom)") >= 0 for line in cut ])
    results, msgs = read_lines(tree, opt_calc, cut)
    assert_did_not_finish(results, msgs, "no final optimized geometry")
    # Psi4 went on with the energy of SCF iterations that did not
    # converge: at the last step that is not a result,
    scf = last_line(lines, "Energy and wave function converged", final)
    results, msgs = read_lines(tree, opt_calc, lines[:scf+1] + [ not_converged ] + lines[scf+1:])
    assert_did_not_finish(results, msgs, "did not converge")
    # at an earlier step, or in what follows the optimization, it is
    first = first_line(lines, "Energy and wave function converged")
    assert first < scf
    results, msgs = read_lines(tree, opt_calc, lines[:first+1] + [ not_converged ] + lines[first+1:])
    assert results == reference(opt_calc[0])
    results, msgs = read_lines(tree, opt_calc, lines + [ not_converged ])
    assert results == reference(opt_calc[0])

def test_reader_potential_that_did_not_finish(tree):
    logfile, lines = log_of(tree, esp_calc)
    variables      = first_line(lines, "Variable Map:")
    energy         = last_line(lines, "Total Energy =")
    assert energy < variables
    # The job stopped before the potential was done: the last energy
    # in the log file is not that of the final structure
    results, msgs = read_lines(tree, esp_calc, lines[:variables])
    assert_did_not_finish(results, msgs, "variables of Psi4")
    results, msgs = read_lines(tree, esp_calc, lines[:energy+1])
    assert_did_not_finish(results, msgs, "variables of Psi4")
    # SCF iterations that did not converge
    scf = last_line(lines, "Energy and wave function converged", variables)
    results, msgs = read_lines(tree, esp_calc, lines[:scf+1] + [ not_converged ] + lines[scf+1:])
    assert_did_not_finish(results, msgs, "did not converge")
    # What the job does after the potential is not read: calculations
    # in an electric field for the polarizability print energies and
    # multipoles too
    block = first_line(lines, "Multipole Moments:")
    extra = [ line.replace("-76.0", "-77.0") for line in lines[energy:energy+1] ]
    extra += [ line.replace("0.", "1.") for line in lines[block:block+12] ]
    assert extra != lines[energy:energy+1] + lines[block:block+12]
    results, msgs = read_lines(tree, esp_calc, lines + extra)
    assert results == reference(esp_calc[0])

def test_reader_single_point_that_did_not_finish(tree):
    logfile, lines = log_of(tree, sp_calc)
    results, msgs  = read_lines(tree, sp_calc, lines)
    assert results == reference(sp_calc[0])
    assert all([ "forces" in atom for atom in results["mols"][0]["atoms"] ])
    gradient = first_line(lines, "-Total Gradient:")
    energy   = last_line(lines, "Total Energy", gradient)
    # The job stopped after the energy, before or in the gradient
    for end in [ energy + 1, gradient, gradient + 1, gradient + 5 ]:
        results, msgs = read_lines(tree, sp_calc, lines[:end])
        assert_did_not_finish(results, msgs, "no gradient")
    results, msgs = read_lines(tree, sp_calc, lines[:gradient + 6])
    assert results == reference(sp_calc[0])

def test_reader_finite_differences_that_did_not_finish():
    logfile = os.path.join(findif, hi_dir, "0000.log.gz")
    lines   = p4r.read_log_lines(logfile)
    # A log file of which the beginning is gone and that ends in the
    # displaced geometries: its first energy is not the result
    start = first_line(lines, "FiniteDifference Computations") + 1
    stop  = first_line(lines, "FiniteDifference Results")
    results, msgs = read_hi(logfile, lines[start:stop])
    assert_did_not_finish(results, msgs, "no gradient")
    # With the end it is seen that the first calculation is not the
    # one at the reference geometry, or that it is
    second = [ i for i, line in enumerate(lines) if line.find("Geometry (in ") >= 0 ][1]
    results, msgs = read_hi(logfile, lines[second-5:])
    assert results is None and "reference geometry" in msgs[-1]
    results, msgs = read_hi(logfile, lines[start:])
    with open(os.path.join(findif, hi_dir, "results.json"), "r") as inf:
        assert results == json.load(inf)

def truncate_potential(tree:str):
    '''Make the log file of the ESP calculation end before the
    potential, as that of a job that stopped in the optimization.'''
    index = os.path.basename(esp_calc[0])
    rewrite_log(os.path.join(tree, esp_calc[0], index + ".log.gz"),
                lambda content: content[:content.index(b"Variable Map:")])

def test_add_skips_what_did_not_finish(tree, db):
    truncate_potential(tree)
    # The results of an earlier version, that took the last energy
    resjson = os.path.join(tree, esp_calc[0], "results.json")
    shutil.copyfile(os.path.join(data, esp_calc[0], "results.json"), resjson)
    before  = snapshot(tree)
    summary = add_all(db, tree)
    assert summary["added"] == ncalc - 1 and summary["moved_json"] == 0
    assert [ ( reason, os.path.relpath(path, tree) ) for reason, path, details in summary["skipped"] ] == \
        [ ( "the calculation did not finish", esp_calc[0] ) ]
    assert p4r.did_not_finish(summary["skipped"][0][2]) is not None
    # No file is changed without write_json
    assert snapshot(tree) == before
    con = rdb.open_db(db)
    assert rdb.select_calcs(con, { "type": [ "monomer-esp" ] }) == []
    con.close()

def test_write_json_not_for_what_did_not_finish(tree, db):
    truncate_potential(tree)
    resjson = os.path.join(tree, esp_calc[0], "results.json")
    summary = add_all(db, tree, write_json=True)
    assert summary["added"] == ncalc - 1 and summary["json"] == ncalc - 1 and summary["moved_json"] == 0
    assert not os.path.exists(resjson) and not os.path.exists(resjson + rdb.failed_ending)
    # A file of an earlier version is set aside
    old = read_bytes(os.path.join(data, esp_calc[0], "results.json"))
    with open(resjson, "wb") as outf:
        outf.write(old)
    summary = add_all(db, tree, write_json=True)
    assert summary["added"] == 0 and summary["json"] == 0 and summary["moved_json"] == 1
    assert not os.path.exists(resjson)
    assert read_bytes(resjson + rdb.failed_ending) == old
    # That of the other calculations stays
    for reldir, lot, calc, system, index in calc_dirs(tree):
        assert os.path.exists(os.path.join(tree, reldir, "results.json")) == ( reldir != esp_calc[0] )

def replace_stored_log(path:str, calc_id:int, change):
    '''Apply a change to the log file of a calculation in the database.'''
    con = rdb.open_db(path, readonly=False)
    try:
        zs = rdb.Zstd()
        name, content = rdb.read_file(con, rdb.Dictionaries(con, zs), calc_id, "log")
        con.execute("BEGIN IMMEDIATE")
        con.execute("DELETE FROM file WHERE calc_id = ? AND kind = 'log'", ( calc_id, ))
        if change is not None:
            # The log file is stored as it is without gzip
            rdb.Writer(con, zs, rdb.default_level).insert_file(calc_id, "log", name, change(content))
        con.execute("COMMIT")
    finally:
        con.close()

def with_failed(path:str, tree:str)->dict:
    '''Fill the database as an earlier version did: with an ESP
    calculation and a single point calculation that did not finish,
    and a calculation of which the log file is not there. Returns the
    identifiers of those.'''
    add_all(path, tree)
    con = rdb.open_db(path)
    ids = { calc[2]: rdb.select_calcs(con, { "type": [ "monomer-" + calc[2] ] })[0][0]
            for calc in [ esp_calc, sp_calc, opt_calc ] }
    con.close()
    replace_stored_log(path, ids["esp"], lambda content: content[:content.index(b"Variable Map:")])
    replace_stored_log(path, ids["sp"], lambda content: content[:content.index(b"-Total Gradient:")])
    replace_stored_log(path, ids["opt"], None)
    return ids

def test_failed_calcs(tree, db):
    ids = with_failed(db, tree)
    con = rdb.open_db(db)
    before  = content_of(con)
    summary = rdb.failed_calcs(con, {}, monoq=monoq)
    assert summary["read"] == ncalc - 1
    assert sorted([ row[0] for row, reason in summary["failed"] ]) == sorted([ ids["esp"], ids["sp"] ])
    for row, reason in summary["failed"]:
        assert reason.startswith(p4r.not_finished)
        assert ( "variables of Psi4" in reason ) == ( row[0] == ids["esp"] )
        assert ( "no gradient" in reason ) == ( row[0] == ids["sp"] )
    # A calculation without log file cannot be checked
    assert summary["skipped"] == [ ( "MP2-aug-cc-pvtz/monomer-opt/water/0000", "no log file" ) ]
    # Within a selection, and in parallel
    summary = rdb.failed_calcs(con, { "method": [ "MP2" ] }, monoq=monoq, ncore=2)
    assert [ row[0] for row, reason in summary["failed"] ] == [ ids["sp"] ]
    summary = rdb.failed_calcs(con, { "method": [ "sapt*" ] }, monoq=monoq)
    assert summary["read"] == 4 and summary["failed"] == [] and summary["skipped"] == []
    # Nothing is changed
    assert content_of(con) == before
    con.close()

def test_set_aside_results(tree, db, tmp_path):
    add_all(db, tree, write_json=True)
    con   = rdb.open_db(db)
    calcs = rdb.select_calcs(con, { "type": [ "monomer-esp", "monomer-sp" ] })
    con.close()
    # A link is left alone, and a directory that is gone is no problem
    spjson = os.path.join(tree, sp_calc[0], "results.json")
    target = str(tmp_path / "elsewhere.json")
    os.rename(spjson, target)
    os.symlink(target, spjson)
    moved = rdb.set_aside_results(tree, calcs)
    assert moved == [ os.path.join(tree, esp_calc[0], "results.json") ]
    assert not os.path.exists(moved[0]) and os.path.isfile(moved[0] + rdb.failed_ending)
    assert os.path.islink(spjson) and os.path.isfile(target)
    assert rdb.set_aside_results(str(tmp_path / "nothing"), calcs) == []

def test_command_line_remove_failed(tree, db, tmp_path):
    # The reader takes the compounds from ACT-utilities
    pytest.importorskip("mol_csv_api")
    ids = with_failed(db, tree)
    cwd = str(tmp_path)
    for reldir in [ esp_calc[0], sp_calc[0], opt_calc[0] ]:
        shutil.copyfile(os.path.join(data, reldir, "results.json"), os.path.join(tree, reldir, "results.json"))
    before = snapshot(tree)
    size   = os.path.getsize(db)
    # First only a look
    run = run_script([ "remove", "test.db", "-failed", "-dry_run", "-dir", tree ], cwd)
    assert run.returncode == 0, run.stderr
    assert "2 calculations did not finish" in run.stdout and "would be removed" in run.stdout
    assert "1 calculations could not be checked" in run.stdout
    with open(os.path.join(cwd, "failed.log"), "r") as inf:
        log = inf.read().splitlines()
    assert len(log) == 3
    assert log[0].startswith("HF-aug-cc-pvtz/monomer-esp/water/0000: " + p4r.not_finished)
    assert log[1].startswith("MP2-aug-cc-pvtz/monomer-sp/water/0401: " + p4r.not_finished)
    assert log[2] == "MP2-aug-cc-pvtz/monomer-opt/water/0000: kept, no log file"
    con = rdb.open_db(db)
    assert len(rdb.select_calcs(con, {})) == ncalc
    con.close()
    assert snapshot(tree) == before
    # -dir and -dry_run are for -failed only
    run = run_script([ "remove", "test.db", "-system", "water", "-dir", tree, "-yes" ], cwd)
    assert run.returncode != 0 and "-failed" in run.stderr
    run = run_script([ "remove", "test.db", "-system", "water", "-dry_run", "-yes" ], cwd)
    assert run.returncode != 0 and "-failed" in run.stderr
    con = rdb.open_db(db)
    assert len(rdb.select_calcs(con, {})) == ncalc
    con.close()
    # Within a selection. There is no question with -failed, the look
    # before is what -dry_run gives, such that this works without a
    # terminal as in a batch job
    run = subprocess.run([ sys.executable, os.path.join(top, "results_db.py"), "remove", "test.db", "-failed",
                           "-method", "MP2", "-log", "mp2.log" ],
                         cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, stdin=subprocess.DEVNULL)
    assert run.returncode == 0, run.stderr
    assert "Removed 1 calculations" in run.stdout and not "yes/no" in run.stdout
    assert snapshot(tree) == before
    # The rest, with the results.json files in the directories
    run = run_script([ "remove", "test.db", "-failed", "-dir", tree, "-compact" ], cwd)
    assert run.returncode == 0, run.stderr
    assert "Removed 1 calculations" in run.stdout and "Renamed 1 results.json files" in run.stdout
    assert os.path.getsize(db) < size
    con = rdb.open_db(db)
    left = [ row[0] for row in rdb.select_calcs(con, {}) ]
    assert len(left) == ncalc - 2 and ids["opt"] in left and not ids["esp"] in left and not ids["sp"] in left
    # Only the log file that this test took away is missed
    problems = rdb.verify_db(con)
    assert len(problems) == 1 and "no log file" in problems[0]
    con.close()
    after = snapshot(tree)
    moved = os.path.join(esp_calc[0], "results.json")
    assert after.pop(moved + rdb.failed_ending) == before.pop(moved)
    assert after == before
    # Nothing is left to remove
    run = run_script([ "remove", "test.db", "-failed" ], cwd)
    assert run.returncode == 0 and "0 calculations did not finish" in run.stdout and "Nothing is removed" in run.stdout

# ----------------------------------------------------------------------
# Structure files
# ----------------------------------------------------------------------

water_sdf = '''water
  test                3D
reference structure
  3  2  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.1173 O   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000    0.7572   -0.4692 H   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000   -0.7572   -0.4692 H   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
  3  1  1  0  0  0  0
M  END
$$$$
'''
# Not a real compound: charges in the atom block and bond orders
charged_sdf = '''charged
  test                3D

  4  3  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 N   0  3  0  0  0  0  0  0  0  0  0  0
    1.2000    0.0000    0.0000 O   0  5  0  0  0  0  0  0  0  0  0  0
   -0.6000    1.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
   -0.6000   -1.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
  1  3  2  0  0  0  0
  1  4  1  0  0  0  0
M  END
$$$$
'''

def compounds_dir(tmp_path, files:dict)->str:
    '''A directory with reference structures.'''
    cdir = str(tmp_path / "compounds")
    os.makedirs(cdir, exist_ok=True)
    for name, text in files.items():
        with open(os.path.join(cdir, name + ".sdf"), "w") as outf:
            outf.write(text)
    return cdir

def sdf_records(path:str)->list:
    '''The records of an sdf file as dictionaries with the title, the
    comment, the atoms as ( element, x, y, z ), the bonds as
    ( atom, atom, order ) counted from 1, the charge lines and the
    data items.'''
    with open(path, "r") as inf:
        text = inf.read()
    assert text.endswith("$$$$\n")
    records = []
    for part in text.split("$$$$\n")[:-1]:
        lines = part.splitlines()
        natom, nbond = int(lines[3][0:3]), int(lines[3][3:6])
        assert lines[3].endswith("V2000") and lines[1][20:22] == "3D"
        rec = { "title": lines[0], "comment": lines[2], "atoms": [], "bonds": [], "charges": [], "items": {} }
        for line in lines[4:4+natom]:
            rec["atoms"].append(( line[31:34].strip(), float(line[0:10]), float(line[10:20]), float(line[20:30]) ))
        for line in lines[4+natom:4+natom+nbond]:
            rec["bonds"].append(( int(line[0:3]), int(line[3:6]), int(line[6:9]) ))
        rest = lines[4+natom+nbond:]
        end  = rest.index("M  END")
        rec["charges"] = rest[:end]
        for i, line in enumerate(rest):
            if line.startswith(">  <"):
                rec["items"][line[4:-1]] = rest[i+1]
        records.append(rec)
    return records

def test_read_sdf_bonds(tmp_path):
    cdir = compounds_dir(tmp_path, { "water": water_sdf, "charged": charged_sdf,
                                     "lines": charged_sdf.replace("M  END", "M  CHG  2   1   1   3  -1\nM  END"),
                                     "v3000": water_sdf.replace("V2000", "V3000"),
                                     "short": "\n".join(water_sdf.splitlines()[:6]) + "\n",
                                     "wrong": water_sdf.replace("  3  1  1  0", "  3  7  1  0") })
    elem, bonds, charges = rdb.read_sdf_bonds(os.path.join(cdir, "water.sdf"))
    assert elem == [ "O", "H", "H" ] and bonds == [ ( 0, 1, 1 ), ( 0, 2, 1 ) ] and charges == {}
    elem, bonds, charges = rdb.read_sdf_bonds(os.path.join(cdir, "charged.sdf"))
    assert elem == [ "N", "O", "O", "Cl" ]
    assert bonds == [ ( 0, 1, 1 ), ( 0, 2, 2 ), ( 0, 3, 1 ) ]
    assert charges == { 0: 1, 1: -1 }
    # The charge lines replace the charges of the atom block
    assert rdb.read_sdf_bonds(os.path.join(cdir, "lines.sdf"))[2] == { 0: 1, 2: -1 }
    for name in [ "v3000", "short", "wrong", "absent" ]:
        assert rdb.read_sdf_bonds(os.path.join(cdir, name + ".sdf")) is None

def test_structures_sdf(tree, db, tmp_path):
    add_all(db, tree)
    con  = rdb.open_db(db)
    cdir = compounds_dir(tmp_path, { "water": water_sdf })
    out  = str(tmp_path / "water.sdf")
    summary = rdb.write_structures(con, { "method": [ "MP2" ] }, out, cdir)
    assert summary["written"] == 2 and summary["systems"] == 1 and summary["skipped"] == []
    assert summary["file"] == { "water" } and summary["distance"] == set()
    records = sdf_records(out)
    assert len(records) == 2
    refs = [ reference(os.path.join("MP2-aug-cc-pvtz", "monomer-opt", "water", "0000")),
             reference(os.path.join("MP2-aug-cc-pvtz", "monomer-sp", "water", "0401")) ]
    low  = min([ ref["energies"]["energy"] for ref in refs ])
    for rec, ref, calctype, index in zip(records, refs, [ "monomer-opt", "monomer-sp" ], [ "0000", "0401" ]):
        atoms = ref["mols"][0]["atoms"]
        assert rec["title"] == "water" and len(rec["atoms"]) == len(atoms) == 3
        for mine, theirs in zip(rec["atoms"], atoms):
            assert mine[0] == theirs["elem"]
            assert mine[1:] == pytest.approx(theirs["coords"], abs=5.1e-5)
        # The bonds of the reference structure, in all structures
        assert rec["bonds"] == [ ( 1, 2, 1 ), ( 1, 3, 1 ) ] and rec["charges"] == []
        items = rec["items"]
        assert ( items["system"], items["method"], items["basis"], items["type"], items["index"] ) == \
               ( "water", "MP2", "aug-cc-pvtz", calctype, index )
        assert float(items["energy"]) == pytest.approx(ref["energies"]["energy"], abs=1e-9)
        assert items["energy_unit"] == "Hartree" and items["relative_energy_unit"] == "kJ/mol"
        assert float(items["relative_energy"]) == pytest.approx(( ref["energies"]["energy"] - low )*2625.499639, abs=1e-3)
        assert calctype in rec["comment"] and index in rec["comment"]
    assert sorted([ float(rec["items"]["relative_energy"]) for rec in records ])[0] == 0
    # Without a reference structure the bonds follow from the distances
    empty = str(tmp_path / "empty")
    os.makedirs(empty)
    summary = rdb.write_structures(con, { "method": [ "MP2" ] }, out, empty)
    assert summary["file"] == set() and summary["distance"] == { "water" }
    assert [ rec["bonds"] for rec in sdf_records(out) ] == [ [ ( 1, 2, 1 ), ( 1, 3, 1 ) ] ]*2
    # As with a reference structure of other atoms
    other = compounds_dir(tmp_path / "other", { "water": charged_sdf })
    summary = rdb.write_structures(con, { "method": [ "MP2" ] }, out, other)
    assert summary["file"] == set() and summary["distance"] == { "water" }
    with pytest.raises(rdb.DBError, match="reference structures"):
        rdb.write_structures(con, { "method": [ "MP2" ] }, out, str(tmp_path / "nothing"))
    con.close()

def test_structures_dimers(tree, db, tmp_path):
    add_all(db, tree)
    con  = rdb.open_db(db)
    cdir = compounds_dir(tmp_path, { "water": water_sdf })
    out  = str(tmp_path / "dimers.sdf")
    summary = rdb.write_structures(con, { "type": [ "dimer-scans" ] }, out, cdir)
    assert summary["written"] == 4 and summary["systems"] == 2
    assert summary["file"] == { "water" } and summary["distance"] == { "methanol", "helium", "neon" }
    records = sdf_records(out)
    # In the order of the command list: by method first
    assert [ rec["title"] for rec in records ] == [ "methanol#water" ]*3 + [ "helium#neon" ]
    assert len(records[3]["atoms"]) == 2 and records[3]["bonds"] == []
    for rec, index in zip(records[:3], [ "0201", "0202", "0203" ]):
        ref   = reference(os.path.join(sapt, index))
        atoms = [ atom for mol in ref["mols"] for atom in mol["atoms"] ]
        assert [ atom[0] for atom in rec["atoms"] ] == [ atom["elem"] for atom in atoms ]
        for mine, theirs in zip(rec["atoms"], atoms):
            assert mine[1:] == pytest.approx(theirs["coords"], abs=5.1e-5)
        # Methanol O H C H H H from the distances, water after it from its file
        assert rec["bonds"] == [ ( 1, 2, 1 ), ( 1, 3, 1 ), ( 3, 4, 1 ), ( 3, 5, 1 ), ( 3, 6, 1 ),
                                 ( 7, 8, 1 ), ( 7, 9, 1 ) ]
        # No total energy in a SAPT calculation
        assert not "energy" in rec["items"] and not "relative_energy" in rec["items"]
        assert rec["items"]["index"] == index
    # A pdb file has the models of one system
    out = str(tmp_path / "dimers.pdb")
    with pytest.raises(rdb.DBError, match="one system"):
        rdb.write_structures(con, { "type": [ "dimer-scans" ] }, out, cdir)
    assert not os.path.exists(out)
    summary = rdb.write_structures(con, { "system": [ "methanol#water" ] }, out, cdir)
    assert summary["written"] == 3
    with open(out, "r") as inf:
        lines = inf.read().splitlines()
    assert lines[0] == "TITLE     methanol#water" and lines[-1] == "END"
    assert [ line for line in lines if line.startswith("MODEL") ] == [ "MODEL        1", "MODEL        2", "MODEL        3" ]
    assert len([ line for line in lines if line == "ENDMDL" ]) == 3
    atoms = [ line for line in lines if line.startswith("HETATM") ]
    assert len(atoms) == 27 and all([ len(line) == 78 for line in atoms ])
    ref = reference(os.path.join(sapt, "0201"))
    ref = [ atom for mol in ref["mols"] for atom in mol["atoms"] ]
    for i, line in enumerate(atoms[:9]):
        assert int(line[6:11]) == i + 1 and line[76:78].strip() == ref[i]["elem"]
        assert [ float(line[30:38]), float(line[38:46]), float(line[46:54]) ] == pytest.approx(ref[i]["coords"], abs=5.1e-4)
        # Methanol is chain A, water chain B
        assert ( line[21], int(line[22:26]) ) == (( "A", 1 ) if i < 6 else ( "B", 2 ))
    assert [ line[12:16] for line in atoms[:9] ] == [ " O1 ", " H1 ", " C1 ", " H2 ", " H3 ", " H4 ", " O2 ", " H5 ", " H6 " ]
    conect = [ line for line in lines if line.startswith("CONECT") ]
    assert conect[0] == "CONECT    1    2    3" and conect[2] == "CONECT    3    1    4    5    6"
    assert conect[-1] == "CONECT    9    7" and len(conect) == 9
    con.close()

def test_structures_xyz_and_errors(tree, db, tmp_path):
    add_all(db, tree)
    con = rdb.open_db(db)
    out = str(tmp_path / "all.xyz")
    # No bonds, and so no reference structures, in an xyz file
    summary = rdb.write_structures(con, {}, out, str(tmp_path / "nothing"))
    assert summary["written"] == ncalc and summary["systems"] == 3
    assert summary["file"] == set() and summary["distance"] == set()
    with open(out, "r") as inf:
        lines = inf.read().splitlines()
    frames = []
    while len(lines) > 0:
        natom = int(lines[0])
        frames.append(lines[1:2+natom])
        lines = lines[2+natom:]
    assert len(frames) == ncalc
    assert sorted([ len(frame) - 1 for frame in frames ]) == [ 2, 3, 3, 3, 9, 9, 9 ]
    ref = reference(os.path.join("MP2-aug-cc-pvtz", "monomer-opt", "water", "0000"))
    opt = [ frame for frame in frames if frame[0].endswith("MP2-aug-cc-pvtz/monomer-opt/water/0000") ]
    assert len(opt) == 1
    # The energy first, as in the file an optimization writes
    assert float(opt[0][0].split()[0]) == pytest.approx(ref["energies"]["energy"], abs=1e-9)
    for line, atom in zip(opt[0][1:], ref["mols"][0]["atoms"]):
        words = line.split()
        assert words[0] == atom["elem"]
        assert [ float(w) for w in words[1:] ] == pytest.approx(atom["coords"], abs=1e-9)
    # A SAPT calculation has no total energy
    assert [ frame[0] for frame in frames if frame[0].find("helium#neon") >= 0 ] == \
           [ "sapt2+(ccd)dmp2-aug-cc-pvtz/dimer-scans/helium#neon/0200" ]
    # The format follows from the name of the file
    with pytest.raises(rdb.DBError, match="format"):
        rdb.write_structures(con, {}, str(tmp_path / "all.mol2"))
    # Nothing selected: say why
    with pytest.raises(rdb.DBError, match="No calculations with type EPOT.*monomer-opt"):
        rdb.write_structures(con, { "type": [ "EPOT" ] }, out)
    con.close()
    # A calculation without stored results is left out
    con = rdb.open_db(db, readonly=False)
    con.execute("DELETE FROM file WHERE kind = 'results' AND calc_id IN (SELECT id FROM calc WHERE calctype = 'monomer-sp')")
    con.commit()
    summary = rdb.write_structures(con, { "method": [ "MP2" ] }, out)
    assert summary["written"] == 1 and len(summary["skipped"]) == 1
    assert summary["skipped"][0][0] == "MP2-aug-cc-pvtz/monomer-sp/water/0401"
    with pytest.raises(rdb.DBError, match="has a structure"):
        rdb.write_structures(con, { "type": [ "monomer-sp" ] }, out)
    con.close()

def test_command_line_structures(tree, db, tmp_path):
    add_all(db, tree)
    cwd  = str(tmp_path)
    cdir = compounds_dir(tmp_path, { "water": water_sdf })
    run  = run_script([ "structures", "test.db", "-system", "water", "-type", "monomer-opt", "monomer-sp",
                        "-o", "water.pdb", "-compounds", cdir ], cwd)
    assert run.returncode == 0, run.stderr
    assert "Wrote the structures of 2 calculations of 1 systems to water.pdb" in run.stdout
    assert "The bonds of 1 compounds are those of the reference structures" in run.stdout
    with open(os.path.join(cwd, "water.pdb"), "r") as inf:
        text = inf.read()
    assert text.count("MODEL") == 2 and text.count("HETATM") == 6 and text.count("CONECT") == 3
    assert "monomer-opt 0000 energy" in text and "kJ/mol above the lowest" in text
    run  = run_script([ "structures", "test.db", "-method", "sapt2+", "-o", "dimer.sdf", "-compounds", cdir ], cwd)
    assert run.returncode == 0, run.stderr
    assert "follow from the distances between the atoms" in run.stdout and "methanol" in run.stdout
    assert len(sdf_records(os.path.join(cwd, "dimer.sdf"))) == 3
    # Errors: no output file, another format, nothing selected
    run  = run_script([ "structures", "test.db", "-system", "water" ], cwd)
    assert run.returncode != 0
    run  = run_script([ "structures", "test.db", "-system", "water", "-o", "water.gro" ], cwd)
    assert run.returncode != 0 and ".sdf, .pdb or .xyz" in run.stderr and not "Traceback" in run.stderr
    run  = run_script([ "structures", "test.db", "-system", "argon", "-o", "argon.sdf" ], cwd)
    assert run.returncode != 0 and "No calculations with system argon" in run.stderr
    assert not os.path.exists(os.path.join(cwd, "water.gro")) and not os.path.exists(os.path.join(cwd, "argon.sdf"))

# ----------------------------------------------------------------------
# Messages for a selection that matches nothing
# ----------------------------------------------------------------------

def test_selection_misses(tree, db):
    con = rdb.open_db(db)
    assert rdb.selection_misses(con, { "type": [ "monomer-sp" ] }) == [ "There are no calculations in the database" ]
    con.close()
    add_all(db, tree)
    con  = rdb.open_db(db)
    msgs = rdb.selection_misses(con, { "type": [ "EPOT", "monomer-sp" ], "system": [ "water" ] })
    assert msgs == [ "No calculations with type EPOT: the types of calculation in the database are dimer-scans, monomer-esp, monomer-opt, monomer-sp" ]
    msgs = rdb.selection_misses(con, { "method": [ "CCSD" ], "basis": [ "aug-cc-pvqz", "aug-*" ], "system": [ "argon", "wat*" ],
                                       "index": [ "9999" ] })
    assert len(msgs) == 4
    assert msgs[0].startswith("No calculations with QM method CCSD: the QM methods in the database are HF, MP2, sapt2+")
    assert msgs[1].startswith("No calculations with basis set aug-cc-pvqz: the basis sets in the database are aug-cc-pvdz, aug-cc-pvtz")
    assert msgs[2].startswith("No calculations with system argon")
    assert msgs[3] == "No calculations with index 9999"
    # Each part is there, but not together
    msgs = rdb.selection_misses(con, { "method": [ "MP2" ], "type": [ "dimer-scans" ] })
    assert len(msgs) == 1 and "all parts" in msgs[0]
    msgs = rdb.selection_misses(con, { "systems": [ "argon", "krypton" ] })
    assert msgs == [ "No calculations of the 2 systems in the selection file" ]
    assert "all parts" in rdb.selection_misses(con, { "systems": [ "water" ], "method": [ "sapt2+" ] })[0]
    con.close()

def test_command_line_hints(tree, db, tmp_path):
    add_all(db, tree)
    cwd = str(tmp_path)
    # A flag with several values takes the name of the database too
    run = run_script([ "energies", "-system", "water", "-type", "monomer-sp", "test.db" ], cwd)
    assert run.returncode != 0 and "put the database before the flags" in run.stderr
    run = run_script([ "structures", "-o", "water.sdf", "-system", "water", "test.db" ], cwd)
    assert run.returncode != 0 and "put the database before the flags" in run.stderr
    # Not when there is nothing but the command
    run = run_script([ "energies" ], cwd)
    assert run.returncode != 0 and "DATABASE" in run.stderr and not "before the flags" in run.stderr
    # A word that is not a type of calculation
    run = run_script([ "energies", "test.db", "-system", "water", "-type", "EPOT" ], cwd)
    assert run.returncode == 0
    assert "No calculations with type EPOT: the types of calculation in the database are dimer-scans, monomer-esp" in run.stderr
    assert not "EPOT" in run.stdout
    # An energy term that the calculations do not have
    run = run_script([ "energies", "test.db", "-system", "water", "-method", "MP2", "-term", "EPOT" ], cwd)
    assert run.returncode == 0
    assert "None of the 2 selected calculations has an energy term EPOT: their terms are" in run.stderr
    assert "energy" in run.stderr.split("their terms are")[1]
    # No message when there is something
    for args in [ [ "energies", "test.db", "-system", "water" ], [ "list", "test.db", "-type", "monomer-sp" ],
                  [ "list", "test.db", "-withdrawn", "-type", "EPOT" ] ]:
        run = run_script(args, cwd)
        assert run.returncode == 0 and run.stderr == ""
    run = run_script([ "list", "test.db", "-system", "wat" ], cwd)
    assert run.returncode == 0 and "No calculations with system wat" in run.stderr
    run = run_script([ "list", "test.db", "-count", "-method", "MP2", "-type", "dimer-scans" ], cwd)
    assert run.returncode == 0 and "no calculation matches all parts" in run.stderr
    run = run_script([ "extract", "test.db", "-type", "sp", "-o", "out" ], cwd)
    assert run.returncode == 0 and "Wrote 0 files" in run.stdout and "No calculations with type sp" in run.stderr
    run = run_script([ "remove", "test.db", "-type", "sp", "-yes" ], cwd)
    assert run.returncode == 0 and "nothing is removed" in run.stdout and "No calculations with type sp" in run.stderr

def test_structures_of_data_set(two, tmp_path):
    # The MP2 calculations are in the second database, two of the
    # SAPT2+ ones in the first and the newer version of 0202 in the second
    first, second, old, new = two
    out  = str(tmp_path / "set.xyz")
    data = rdb.DataSet([ first, second ])
    try:
        summary = rdb.write_structures(data, { "method": [ "MP2", "sapt2+" ] }, out)
    finally:
        data.close()
    assert summary["written"] == 5 and summary["systems"] == 2 and summary["skipped"] == []
    with open(out, "r") as inf:
        text = inf.read()
    for label in [ "MP2-aug-cc-pvtz/monomer-opt/water/0000", "MP2-aug-cc-pvtz/monomer-sp/water/0401",
                   "sapt2+-aug-cc-pvdz/dimer-scans/methanol#water/0201", "sapt2+-aug-cc-pvdz/dimer-scans/methanol#water/0202",
                   "sapt2+-aug-cc-pvdz/dimer-scans/methanol#water/0203" ]:
        assert text.count(label) == 1
    run = run_script([ "structures", first, second, "-system", "methanol#water", "-o", "set.sdf",
                       "-compounds", compounds_dir(tmp_path, { "water": water_sdf }) ], str(tmp_path))
    assert run.returncode == 0, run.stderr
    assert "Wrote the structures of 3 calculations of 1 systems" in run.stdout
