#!/usr/bin/env python3
'''Tests of the series of monomer calculations of run_calcs.py, which
are written with -dryrun: there is no Psi4 here.'''

import os, shutil, subprocess, sys
import pytest

here    = os.path.dirname(os.path.abspath(__file__))
saptact = os.path.dirname(here)
script  = os.path.join(saptact, "run_calcs.py")
monomer = "water"
lot     = "MP2-aug-cc-pvtz"

def water_sdf(name:str, shift:float)->str:
    # One structure in the format of RDKit
    atoms = [ ( "O", 0.0, 0.117 ), ( "H", 0.763, -0.468 ), ( "H", -0.763, -0.468 ) ]
    text  = "%s\n     RDKit          3D\n\n  3  2  0  0  0  0  0  0  0  0999 V2000\n" % name
    for elem, y, z in atoms:
        text += "%10.4f%10.4f%10.4f %-3s 0  0  0  0  0  0  0  0  0  0  0  0\n" % ( shift, y, z, elem )
    text += "  1  2  1  0\n  1  3  1  0\nM  END\n$$$$\n"
    return text

def write_conformations(root, nconf:int):
    confdir = root / "conf" / "monomer"
    os.makedirs(confdir, exist_ok=True)
    with open(confdir / (monomer + ".sdf"), "w") as outf:
        for i in range(nconf):
            outf.write(water_sdf("%s_%04d" % ( monomer, i ), 0.01*(i+1)))

@pytest.fixture
def root(tmp_path):
    # run_calcs.py needs alexandria.json of ACT-utilities
    pytest.importorskip("mol_csv_api")
    root = tmp_path / "root"
    os.makedirs(root)
    shutil.copytree(os.path.join(saptact, "data"), root / "data")
    write_conformations(root, 3)
    with open(root / "sel.dat", "w") as outf:
        outf.write(monomer + "\n")
    return root

def run_calcs(root, conf:list=[ "-conf" ]):
    run = subprocess.run([ sys.executable, script, "-dryrun", "-monomers", "sel.dat",
                           "-method", "MP2", "-basis", "aug-cc-pvtz" ] + conf,
                         cwd=root, capture_output=True, text=True)
    assert run.returncode == 0, run.stderr
    return run.stdout

def series_names(path)->list:
    # The calculations in the series script
    names = []
    with open(path, "r") as inf:
        lines = inf.read().splitlines()
    i = lines.index("names      = [") + 1
    while lines[i] != "]":
        names.append(lines[i].strip().strip(",'"))
        i += 1
    return names

def test_monomer_series(root):
    mydir  = root / lot / "monomer-sp" / monomer
    series = mydir / (monomer + "-series.py")
    out = run_calcs(root)
    assert "3 conformations, 0 finished before, 3 to run" in out
    assert sorted(os.listdir(mydir)) == [ "0000", "0001", "0002", monomer + "-series.py" ]
    assert series_names(series) == [ "0000", "0001", "0002" ]
    with open(series, "r") as inf:
        assert ("#SBATCH -J %s-monomer-sp-%s\n" % ( lot, monomer )) in inf.read()
    # Conformation 1 in directory 0001, the center of mass at the origin
    with open(mydir / "0001" / "0001.py", "r") as inf:
        content = inf.read()
    assert "geometry= \"\"\"\n 0 1\n O 0.0 " in content
    # A finished calculation is skipped, the series is extended with
    # new conformations
    with open(mydir / "0000" / "0000.out", "w") as outf:
        outf.write("    3\nEnergy -76.3\n")
    write_conformations(root, 5)
    out = run_calcs(root)
    assert "5 conformations, 1 finished before, 4 to run" in out
    assert series_names(series) == [ "0001", "0002", "0003", "0004" ]
    # A directory with another structure is left alone
    other = mydir / "0003" / "0003.py"
    with open(other, "r") as inf:
        content = inf.read()
    content = content.replace("\n O ", "\n O 9.0 9.0 9.0 #", 1)
    with open(other, "w") as outf:
        outf.write(content)
    out = run_calcs(root, [ "-conf", os.path.join("conf", "monomer") ])
    assert "holds another structure" in out
    assert "5 conformations, 1 finished before, 3 to run, 1 directories with another structure" in out
    assert series_names(series) == [ "0001", "0002", "0004" ]
    with open(other, "r") as inf:
        assert inf.read() == content

def test_series_script(root, tmp_path):
    mydir  = root / lot / "monomer-sp" / monomer
    run_calcs(root)
    # Stubs for the calculations: the first and the last finish
    for name, finish in [ ( "0000", True ), ( "0001", False ), ( "0002", True ) ]:
        with open(mydir / name / (name + ".py"), "w") as outf:
            if finish:
                outf.write("import os\n")
                outf.write("open('%s.out', 'w').write('Energy -1.0\\n' + os.environ['SLURM_SUBMIT_DIR'])\n" % name)
            else:
                outf.write("import sys\nsys.exit(1)\n")
    # Under Slurm the script runs from a copy in another directory
    spool = tmp_path / "spool"
    os.makedirs(spool)
    shutil.copy(mydir / (monomer + "-series.py"), spool)
    env = dict(os.environ)
    env["SLURM_SUBMIT_DIR"] = str(mydir)
    run = subprocess.run([ sys.executable, str(spool / (monomer + "-series.py")) ],
                         cwd=tmp_path, env=env, capture_output=True, text=True)
    assert run.returncode == 0, run.stderr
    assert "2 calculations finished, 1 did not finish, 0 had finished before" in run.stdout
    # Each calculation ran in its own directory, which it takes as submit directory
    with open(mydir / "0002" / "0002.out", "r") as inf:
        assert inf.read().endswith(os.path.join(str(mydir), "0002"))
    # Again, without Slurm: only the one that did not finish runs
    env.pop("SLURM_SUBMIT_DIR")
    run = subprocess.run([ sys.executable, str(mydir / (monomer + "-series.py")) ],
                         cwd=tmp_path, env=env, capture_output=True, text=True)
    assert run.returncode == 0, run.stderr
    assert "0 calculations finished, 1 did not finish, 2 had finished before" in run.stdout

def test_no_conformations(root):
    # A compound without a file with conformations is reported
    out = run_calcs(root, [ "-conf", "nowhere" ])
    assert "No conformations for water: there is no file" in out
    mydir = root / lot / "monomer-sp" / monomer
    assert not os.path.isdir(mydir) or os.listdir(mydir) == []

def test_read_sdf_structures(tmp_path):
    pytest.importorskip("mol_csv_api")
    sys.path.insert(0, saptact)
    import run_calcs as rc
    path = tmp_path / "w.sdf"
    with open(path, "w") as outf:
        second = water_sdf("w_0001", -1234.5678).replace("    0.7630", "-9999.9999")
        outf.write(water_sdf("w_0000", 0.0) + second)
    structures = rc.read_sdf_structures(str(path))
    assert [ s[0] for s in structures ] == [ "w_0000", "w_0001" ]
    assert structures[0][1] == [ "O", "H", "H" ]
    # Coordinates that run into each other
    assert structures[1][2][1] == [ -1234.5678, -9999.9999, -0.468 ]

@pytest.mark.parametrize("given, missing", [ ( [], "-method and -basis" ),
                                             ( [ "-method", "MP2" ], "-basis" ),
                                             ( [ "-basis", "aug-cc-pvtz" ], "-method" ) ])
def test_level_of_theory_required(root, given, missing):
    run = subprocess.run([ sys.executable, script, "-dryrun", "-monomers", "sel.dat" ] + given,
                         cwd=root, capture_output=True, text=True)
    assert run.returncode == 2
    assert ("error: please give %s" % missing) in run.stderr
    assert not os.path.isdir(root / lot)

def scratch_setup(root, tmp_path, flags:list)->str:
    # The part of a job script that picks the scratch directory, which
    # runs without Psi4. It prints the directory it works in.
    run_calcs(root, flags)
    job = root / lot / "monomer-sp" / monomer / "0000" / "0000.py"
    with open(job, "r") as inf:
        content = inf.read()
    setup = "import atexit, os, shutil, sys, tempfile\nfrom pathlib import Path\n"
    setup += content[content.index("submit_dir = "):content.index("import numpy")]
    setup += "print('WORKDIR', workdir)\n"
    # In place of the job script, whose name gives that of the scratch directory
    with open(job, "w") as outf:
        outf.write(setup)
    return str(job.parent)

def run_setup(confdir:str, env_extra:dict)->tuple:
    env = { k: v for k, v in os.environ.items()
            if not k in [ "SLURM_TMPDIR", "LOCAL_SCRATCH", "SCRATCH", "PDC_TMP", "TMPDIR", "TMP", "TEMP",
                          "SLURM_JOB_ID", "SLURM_SUBMIT_DIR" ] }
    env.update(env_extra)
    run = subprocess.run([ sys.executable, "0000.py" ], cwd=confdir, env=env, capture_output=True, text=True)
    assert run.returncode == 0, run.stderr
    workdir = [ line.split()[1] for line in run.stdout.splitlines() if line.startswith("WORKDIR") ][0]
    return workdir, run.stderr

@pytest.mark.parametrize("flag, env, expect", [
        # The scratch directory of the environment, with the job ID
        ( False, { "SCRATCH": "env" }, "env" ),
        # Nothing in the environment: in the directory of the calculation
        ( False, {}, None ),
        # Only the directory asked for
        ( True, { "SCRATCH": "env" }, "asked" ) ])
def test_scratch_directory(root, tmp_path, flag, env, expect):
    asked = tmp_path / "asked"
    os.makedirs(asked)
    os.makedirs(tmp_path / "env")
    flags = [ "-conf" ]
    if flag:
        flags += [ "-scratch", str(asked) ]
    confdir = scratch_setup(root, tmp_path, flags)
    env = { k: str(tmp_path / v) for k, v in env.items() }
    env["SLURM_JOB_ID"] = "4711"
    workdir, err = run_setup(confdir, env)
    if expect is None:
        assert os.path.realpath(workdir) == os.path.realpath(confdir)
        assert "No scratch directory" in err
    else:
        parent = os.path.realpath(str(tmp_path / expect / "psi4_act"))
        assert os.path.dirname(os.path.realpath(workdir)) == parent
        assert os.path.basename(workdir).startswith("0000-job4711-")
        # Removed at the end of the job
        assert not os.path.exists(workdir)

def test_scratch_not_usable(root, tmp_path):
    # A directory asked for that cannot be used: no other one is tried
    blocked = tmp_path / "blocked"
    with open(blocked, "w") as outf:
        outf.write("a file, not a directory\n")
    os.makedirs(tmp_path / "env")
    confdir = scratch_setup(root, tmp_path, [ "-conf", "-scratch", str(blocked) ])
    workdir, err = run_setup(confdir, { "SCRATCH": str(tmp_path / "env") })
    assert os.path.realpath(workdir) == os.path.realpath(confdir)
    assert ("Cannot use scratch directory %s" % blocked) in err
    assert not os.path.exists(tmp_path / "env" / "psi4_act")

# ----------------------------------------------------------------------
# The memory for Psi4, determined by the job script when it starts
# ----------------------------------------------------------------------

def memory_code(root, flags:list=[ "-conf" ])->str:
    '''The memory check of the job script of the first conformation.'''
    run_calcs(root, flags)
    job = root / lot / "monomer-sp" / monomer / "0000" / "0000.py"
    with open(job, "r") as inf:
        content = inf.read()
    assert "psi4.set_memory(int(psi4_mem))\n" in content
    return content[content.index("memory_fraction = "):content.index("psi4_mem = psi4_memory()")]

def memory_functions(root, flags:list=[ "-conf" ])->dict:
    space = {}
    exec("import os\nfrom pathlib import Path\n" + memory_code(root, flags), space)
    return space

def write_file(path, text:str):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as outf:
        outf.write(text)

def test_cgroup_version_2(root, tmp_path):
    mem   = memory_functions(root)
    group = "system.slice/slurmstepd.scope/job_4711/step_batch/user/task_0"
    cg    = tmp_path / "cgroup"
    write_file(tmp_path / "self", "0::/%s\n" % group)
    # The job has a limit, the step and the task below it do not
    write_file(cg / group / "memory.max", "max\n")
    write_file(cg / "system.slice/slurmstepd.scope/job_4711/step_batch/memory.max", "max\n")
    write_file(cg / "system.slice/slurmstepd.scope/job_4711/memory.max", "7449083904\n")
    assert mem["cgroup_memory_limits"](str(tmp_path / "self"), str(cg)) == [ 7449083904 ]
    # A lower limit further down counts too
    write_file(cg / group / "memory.max", "1000000\n")
    assert sorted(mem["cgroup_memory_limits"](str(tmp_path / "self"), str(cg))) == [ 1000000, 7449083904 ]
    # Nothing outside the cgroup directory, and no file at all
    write_file(tmp_path / "self", "0::/../../etc\n")
    assert mem["cgroup_memory_limits"](str(tmp_path / "self"), str(cg)) == []
    assert mem["cgroup_memory_limits"](str(tmp_path / "nosuch"), str(cg)) == []

def test_cgroup_version_1(root, tmp_path):
    mem = memory_functions(root)
    cg  = tmp_path / "cgroup"
    write_file(tmp_path / "self", "12:cpuset:/slurm/uid_1/job_4711\n4:memory:/slurm/uid_1/job_4711/step_batch\n")
    write_file(cg / "memory/slurm/uid_1/job_4711/step_batch/memory.limit_in_bytes", "9223372036854771712\n")
    write_file(cg / "memory/slurm/uid_1/job_4711/memory.limit_in_bytes", "8000000000\n")
    write_file(cg / "memory/memory.limit_in_bytes", "9223372036854771712\n")
    assert mem["cgroup_memory_limits"](str(tmp_path / "self"), str(cg)) == [ 8000000000 ]

def test_slurm_memory(root):
    mem = memory_functions(root)
    assert mem["slurm_memory_limits"]({}) == []
    assert mem["slurm_memory_limits"]({ "SLURM_MEM_PER_NODE": "7104" }) == [ 7104*1024**2 ]
    assert mem["slurm_memory_limits"]({ "SLURM_MEM_PER_CPU": "888", "SLURM_CPUS_PER_TASK": "8" }) == [ 8*888*1024**2 ]
    assert mem["slurm_memory_limits"]({ "SLURM_MEM_PER_CPU": "888" }) == [ 888*1024**2 ]
    assert mem["slurm_memory_limits"]({ "SLURM_MEM_PER_NODE": "lots" }) == []

def test_machine_memory(root, tmp_path):
    mem = memory_functions(root)
    write_file(tmp_path / "meminfo", "MemTotal:       16000000 kB\nMemFree:  100 kB\nMemAvailable:    8000000 kB\n")
    assert mem["machine_memory"](str(tmp_path / "meminfo")) == [ 8000000*1024 ]
    # Without /proc all memory of the machine
    total = mem["machine_memory"](str(tmp_path / "nosuch"))
    assert len(total) == 1 and total[0] > 1e8

def test_psi4_memory(root):
    mem = memory_functions(root)
    assert mem["memory_fraction"] == 0.8 and mem["memory_limit"] is None
    mem["cgroup_memory_limits"] = lambda: [ 7104*1024**2 ]
    mem["slurm_memory_limits"]  = lambda: [ 8000*1024**2 ]
    mem["machine_memory"]       = lambda: [ 200e9 ]
    assert mem["psi4_memory"]() == pytest.approx(0.8*7104*1024**2)
    # Nothing known
    for name in [ "cgroup_memory_limits", "slurm_memory_limits", "machine_memory" ]:
        mem[name] = lambda: []
    assert mem["psi4_memory"]() == 1.0e9
    # With -mem the memory per core is the most Psi4 gets, -memfrac
    # changes the fraction
    mem = memory_functions(root, [ "-conf", "-mem", "500", "-ncores", "4", "-memfrac", "0.5" ])
    assert mem["memory_fraction"] == 0.5 and mem["memory_limit"] == 2.0e9
    mem["cgroup_memory_limits"] = lambda: [ 100e9 ]
    assert mem["psi4_memory"]() == pytest.approx(2.0e9)
    mem["cgroup_memory_limits"] = lambda: [ 3e9 ]
    assert mem["psi4_memory"]() == pytest.approx(1.5e9)

def test_job_reports_memory(root, tmp_path):
    confdir = scratch_setup(root, tmp_path, [ "-conf" ])
    with open(os.path.join(confdir, "0000.py"), "r") as inf:
        assert "psi4_mem = psi4_memory()" in inf.read()
    run = subprocess.run([ sys.executable, "0000.py" ], cwd=confdir, capture_output=True, text=True)
    assert run.returncode == 0, run.stderr
    assert "Memory for Psi4 " in run.stdout

@pytest.mark.parametrize("flags", [ [ "-memfrac", "0" ], [ "-memfrac", "1.5" ], [ "-mem", "-1" ] ])
def test_memory_flags(root, flags):
    run = subprocess.run([ sys.executable, script, "-dryrun", "-monomers", "sel.dat",
                           "-method", "MP2", "-basis", "aug-cc-pvtz", "-conf" ] + flags,
                         cwd=root, capture_output=True, text=True)
    assert run.returncode != 0 and "Traceback" not in run.stderr

# ----------------------------------------------------------------------
# Calculations in a results database count as finished (-db)
# ----------------------------------------------------------------------

def store_calcs(root, names:list)->str:
    '''Put a Psi4 log file of water from the tests of results_db.py in
    the directories names of the series and add them to a new results
    database, removing the files that were stored. Returns its path.'''
    sys.path.insert(0, saptact)
    import results_db as rdb
    mydir = root / lot / "monomer-sp" / monomer
    log   = os.path.join(here, "data", lot, "monomer-sp", "water", "0401", "0401.log.gz")
    for name in names:
        shutil.copyfile(log, mydir / name / (name + ".log.gz"))
    path = rdb.create_db(str(root / "results"))
    con  = rdb.open_db(path, readonly=False)
    try:
        summary = rdb.add_calcs(con, str(root), "MP2", "aug-cc-pvtz",
                                monoq={ monomer: { "charge": 0, "mult": 1, "natom": 3 } },
                                remove_files=True)
    finally:
        con.close()
    assert summary["added"] == len(names) and summary["remove_problems"] == []
    for name in names:
        # The log file and the input script are gone
        assert not os.path.exists(mydir / name / (name + ".log.gz"))
        assert not os.path.exists(mydir / name / (name + ".py"))
    return path

def test_finished_in_database(root):
    mydir  = root / lot / "monomer-sp" / monomer
    series = mydir / (monomer + "-series.py")
    run_calcs(root)
    # The second conformation is in the database, the third too, but
    # with another structure than now in the file of conformations
    third = mydir / "0002" / "0002.py"
    with open(third, "r") as inf:
        content = inf.read()
    with open(third, "w") as outf:
        outf.write(content.replace("\n O ", "\n O 9.0 9.0 9.0 #", 1))
    path = store_calcs(root, [ "0001", "0002" ])
    # Without the files, nothing shows that they finished
    out = run_calcs(root)
    assert "3 conformations, 0 finished before, 3 to run" in out
    # With the database they did, even without their directories
    shutil.rmtree(mydir / "0001")
    shutil.rmtree(mydir / "0002")
    out = run_calcs(root, [ "-conf", "-db", path ])
    assert "The calculation water/0002 in the database holds another structure than water_0002" in out
    assert "3 conformations, 1 finished before (1 in the database), 1 to run, 1 directories with another structure" in out
    assert series_names(series) == [ "0000" ]
    assert not os.path.exists(mydir / "0001") and not os.path.exists(mydir / "0002")
    # Another method or basis set is not in the database
    run = subprocess.run([ sys.executable, script, "-dryrun", "-monomers", "sel.dat", "-method", "MP2",
                           "-basis", "aug-cc-pvdz", "-conf", "-db", path ],
                         cwd=root, capture_output=True, text=True)
    assert run.returncode == 0, run.stderr
    assert "3 conformations, 0 finished before (0 in the database), 3 to run" in run.stdout

def test_database_errors(root):
    with open(root / "notadb.db", "w") as outf:
        outf.write("not a database\n")
    for flags in [ [ "-db", "notadb.db" ], [ "-db", "nosuch.db" ] ]:
        run = subprocess.run([ sys.executable, script, "-dryrun", "-monomers", "sel.dat", "-method", "MP2",
                               "-basis", "aug-cc-pvtz", "-conf" ] + flags,
                             cwd=root, capture_output=True, text=True)
        assert run.returncode != 0 and "Traceback" not in run.stderr
        assert "Cannot use the database" in run.stderr
    # Only with -monomers
    run = subprocess.run([ sys.executable, script, "-dryrun", "-dimers", "sel.dat", "-method", "MP2",
                           "-basis", "aug-cc-pvtz", "-db", "notadb.db" ],
                         cwd=root, capture_output=True, text=True)
    assert run.returncode == 2 and "-db works with -monomers only" in run.stderr

# ----------------------------------------------------------------------
# One calculation per monomer, without -conf
# ----------------------------------------------------------------------

def fake_queue(root, accept:bool=True, queued:list=[]):
    '''Commands sbatch and squeue in root/bin. sbatch writes the
    scripts it gets to root/submitted and fails unless accept is set,
    squeue lists the names in queued.'''
    bindir = root / "bin"
    os.makedirs(bindir, exist_ok=True)
    with open(bindir / "sbatch", "w") as outf:
        outf.write("#!/bin/sh\necho \"$PWD/$1\" >> %s\n" % ( root / "submitted" ))
        outf.write("exit %d\n" % ( 0 if accept else 1 ))
    with open(bindir / "squeue", "w") as outf:
        outf.write("#!/bin/sh\n")
        for name in queued:
            outf.write("echo %s\n" % name)
    # The script only looks whether Psi4 is there
    with open(bindir / "psi4", "w") as outf:
        outf.write("#!/bin/sh\nexit 1\n")
    for name in [ "sbatch", "squeue", "psi4" ]:
        os.chmod(bindir / name, 0o755)

def submitted(root)->list:
    path = root / "submitted"
    if not os.path.exists(path):
        return []
    with open(path, "r") as inf:
        return [ os.path.relpath(line.strip(), root) for line in inf ]

def run_single(root, monomers:list, flags:list=[ "-opt" ], structures:bool=True):
    '''Run run_calcs.py for monomers without -conf, with the fake queue
    and, if structures is set, their structures in root/compounds.'''
    compounds = root / "compounds"
    os.makedirs(compounds, exist_ok=True)
    for mon in monomers:
        if structures:
            with open(compounds / (mon + ".sdf"), "w") as outf:
                outf.write(water_sdf(mon, 0.0))
    if not "-compounds" in flags:
        flags = flags + [ "-compounds", "compounds" ]
    with open(root / "single.dat", "w") as outf:
        for mon in monomers:
            outf.write(mon + "\n")
    env = dict(os.environ)
    env["PATH"] = str(root / "bin") + os.pathsep + env["PATH"]
    env["USER"] = "someone"
    run = subprocess.run([ sys.executable, script, "-monomers", "single.dat", "-submit", "sbatch",
                           "-method", "MP2", "-basis", "aug-cc-pvtz" ] + flags,
                         cwd=root, capture_output=True, text=True, env=env)
    assert run.returncode == 0, run.stderr
    return run.stdout

def test_single_monomer_not_again(root):
    fake_queue(root)
    mydir = root / lot / "monomer-opt" / monomer
    out   = run_single(root, [ monomer ])
    assert "water: submitted 0000" in out
    assert submitted(root) == [ os.path.join(lot, "monomer-opt", monomer, "0000", "0000.py") ]
    with open(mydir / "0000" / "0000.py", "r") as inf:
        assert "#SBATCH -J %s-monomer-opt-water\n" % lot in inf.read()
    # In the queue: nothing happens
    fake_queue(root, queued=[ "%s-monomer-opt-water" % lot ])
    out = run_single(root, [ monomer ])
    assert "job %s-monomer-opt-water is in the queue already" % lot in out
    assert len(submitted(root)) == 1
    # Started and stopped: run again
    fake_queue(root)
    with open(mydir / "0000" / "slurm-1.out", "w") as outf:
        outf.write("Killed\n")
    out = run_single(root, [ monomer ])
    assert "stopped without results, its files are kept as attempt 1" in out and len(submitted(root)) == 2
    assert os.path.isfile(mydir / "0000" / "slurm-1.out.1")
    # Finished
    with open(mydir / "0000" / "0000-output.xyz", "w") as outf:
        outf.write("    3\n-76.0\n")
    out = run_single(root, [ monomer ])
    assert "water: finished before in 0000" in out and len(submitted(root)) == 2
    assert sorted(os.listdir(mydir)) == [ "0000" ]
    # Another structure goes in a new directory
    with open(mydir / "0000" / "0000.py", "r") as inf:
        content = inf.read()
    with open(mydir / "0000" / "0000.py", "w") as outf:
        outf.write(content.replace("\n O ", "\n O 9.0 9.0 9.0 #", 1))
    out = run_single(root, [ monomer ])
    assert "water: submitted 0001" in out and len(submitted(root)) == 3

def stop_job(calcdir, number:int, message:str):
    # The files of a job that stopped without results
    with open(calcdir / "0000.log", "w") as outf:
        outf.write("Psi4 started\n")
    with open(calcdir / ("slurm-%d.out" % number), "w") as outf:
        outf.write(message)

def test_single_monomer_retries(root):
    fake_queue(root)
    calcdir = root / lot / "monomer-opt" / monomer / "0000"
    run_single(root, [ monomer ])
    for attempt in [ 1, 2 ]:
        stop_job(calcdir, attempt, "Segmentation fault\n")
        out = run_single(root, [ monomer ])
        assert "kept as attempt %d and it is run again" % attempt in out
        assert len(submitted(root)) == attempt + 1
        assert os.path.isfile(calcdir / ("0000.log.%d" % attempt))
        assert os.path.isfile(calcdir / ("slurm-%d.out.%d" % ( attempt, attempt )))
        assert not os.path.exists(calcdir / "0000.log")
    # The third time it is left alone
    stop_job(calcdir, 3, "Segmentation fault\n")
    out = run_single(root, [ monomer ])
    assert "stopped without results, 3 times" in out and len(submitted(root)) == 3
    assert os.path.isfile(calcdir / "0000.log")
    # Unless more retries are allowed
    out = run_single(root, [ monomer, ], [ "-opt", "-retries", "3" ])
    assert "kept as attempt 3" in out and len(submitted(root)) == 4

def test_single_monomer_time_limit(root):
    fake_queue(root)
    calcdir = root / lot / "monomer-opt" / monomer / "0000"
    run_single(root, [ monomer ], [ "-opt", "-hours", "24" ])
    stop_job(calcdir, 1, "slurmstepd: error: *** JOB 1 ON n1 CANCELLED AT 2026-12-10T10:00:00 DUE TO TIME LIMIT ***\n")
    out = run_single(root, [ monomer ], [ "-opt", "-hours", "24" ])
    assert "stopped at the time limit of 24 hours, give -hours more than 24" in out
    assert len(submitted(root)) == 1 and os.path.isfile(calcdir / "0000.log")
    out = run_single(root, [ monomer ], [ "-opt", "-hours", "48" ])
    assert "stopped at the time limit, its files are kept as attempt 1" in out
    assert len(submitted(root)) == 2
    with open(calcdir / "0000.py", "r") as inf:
        assert "#SBATCH -t 48:00:00\n" in inf.read()

def test_single_monomer_out_of_memory(root):
    fake_queue(root)
    calcdir = root / lot / "monomer-opt" / monomer / "0000"
    run_single(root, [ monomer ], [ "-opt", "-ncores", "4" ])
    stop_job(calcdir, 1, "slurmstepd: error: Detected 1 oom_kill event in StepId=1.batch.\n")
    out = run_single(root, [ monomer ], [ "-opt", "-ncores", "4" ])
    assert "ran out of memory with 4 cores, give -ncores more than 4" in out and len(submitted(root)) == 1
    out = run_single(root, [ monomer ], [ "-opt", "-ncores", "8" ])
    assert "stopped out of memory, its files are kept as attempt 1" in out and len(submitted(root)) == 2

def test_single_monomer_queue_full(root):
    # The queue takes no more jobs: the first is tried, the second not
    fake_queue(root, accept=False)
    monomers = [ monomer, "methanol" ]
    out = run_single(root, monomers, [ "-esp" ])
    assert "did not accept" in out and "no more jobs are submitted" in out
    assert len(submitted(root)) == 1
    for mon in monomers:
        assert os.path.isfile(root / lot / "monomer-esp" / mon / "0000" / "0000.py")
    # Later the jobs that never started are submitted, in the same place
    os.remove(root / "submitted")
    fake_queue(root)
    out = run_single(root, monomers, [ "-esp" ])
    assert submitted(root) == [ os.path.join(lot, "monomer-esp", mon, "0000", "0000.py") for mon in monomers ]
    assert "submitted 0000 again" in out
    # An ESP calculation has finished when its .out has the energy
    with open(root / lot / "monomer-esp" / monomer / "0000" / "0000.out", "w") as outf:
        outf.write("    3\nEnergy -76.0\n")
    os.remove(root / "submitted")
    out = run_single(root, monomers, [ "-esp" ])
    assert "water: finished before in 0000" in out
    assert submitted(root) == [ os.path.join(lot, "monomer-esp", "methanol", "0000", "0000.py") ]
    for mon in monomers:
        assert sorted(os.listdir(root / lot / "monomer-esp" / mon)) == [ "0000" ]

def test_single_monomer_in_database(root):
    fake_queue(root)
    mydir = root / lot / "monomer-sp" / monomer
    run_single(root, [ monomer ], [])
    path = store_calcs(root, [ "0000" ])
    out  = run_single(root, [ monomer ], [ "-db", path ])
    assert "water: finished before, 0000 is in the database" in out
    assert len(submitted(root)) == 1
    # The directory is gone too
    shutil.rmtree(mydir / "0000")
    out = run_single(root, [ monomer ], [ "-db", path ])
    assert "is in the database" in out and len(submitted(root)) == 1
    assert not os.path.exists(mydir / "0000")
    # Without the database it cannot be known
    os.makedirs(mydir / "0000")
    out = run_single(root, [ monomer ], [])
    assert "directory 0000 has no input script" in out and "water: submitted 0001" in out

def write_structure_sdf(path, elem:list, coords:list):
    # A structure in an sdf file without bonds, rotated by 90 degrees
    # around z and moved, as update_compounds.py may get it from Psi4
    with open(path, "w") as outf:
        outf.write("water\n     RDKit          3D\n\n%3d  0  0  0  0  0  0  0  0  0999 V2000\n" % len(elem))
        for e, ( x, y, z ) in zip(elem, coords):
            outf.write("%10.4f%10.4f%10.4f %-3s 0  0  0  0  0  0  0  0  0  0  0  0\n" % ( -y + 1.0, x - 2.0, z + 0.5, e ))
        outf.write("M  END\n$$$$\n")

def test_single_monomer_optimized(root):
    # After update_compounds.py the structure in the compounds directory
    # is the result of the optimization, which is not run again
    fake_queue(root)
    mydir = root / lot / "monomer-opt" / monomer
    run_single(root, [ monomer ])
    elem   = [ "O", "H", "H" ]
    coords = [ [ 0.0, 0.0, 0.1173 ], [ 0.0, 0.7572, -0.4692 ], [ 0.0, -0.7572, -0.4692 ] ]
    with open(mydir / "0000" / "0000-output.xyz", "w") as outf:
        outf.write("3\n-76.3 Hartree\n")
        for e, c in zip(elem, coords):
            outf.write("%s %.10f %.10f %.10f\n" % ( e, c[0], c[1], c[2] ))
    write_structure_sdf(root / "compounds" / (monomer + ".sdf"), elem, coords)
    out = run_single(root, [ monomer ], structures=False)
    assert "water: finished before, the structure is the result of the optimization 0000" in out
    assert len(submitted(root)) == 1 and sorted(os.listdir(mydir)) == [ "0000" ]
    # Not for another calculation type
    out = run_single(root, [ monomer ], [ "-esp" ], structures=False)
    assert "water: submitted 0000" in out
    # Another structure is optimized
    coords[1][1] += 0.01
    write_structure_sdf(root / "compounds" / (monomer + ".sdf"), elem, coords)
    out = run_single(root, [ monomer ], structures=False)
    assert "water: submitted 0001" in out

def test_single_monomer_optimized_in_database(root):
    # The optimized structure is also found in a results database, when
    # the files of the optimization are gone
    sys.path.insert(0, saptact)
    import results_db as rdb
    import update_compounds as uc
    fake_queue(root)
    mydir = root / lot / "monomer-opt" / monomer
    os.makedirs(mydir)
    shutil.copytree(os.path.join(here, "data", lot, "monomer-opt", monomer, "0000"), mydir / "0000")
    with open(mydir / "0000" / "results.json", "r") as inf:
        energy, elem, coords = uc.read_results(inf.read())
    path = rdb.create_db(str(root / "results"))
    con  = rdb.open_db(path, readonly=False)
    try:
        summary = rdb.add_calcs(con, str(root), "MP2", "aug-cc-pvtz",
                                monoq={ monomer: { "charge": 0, "mult": 1, "natom": 3 } })
    finally:
        con.close()
    assert summary["added"] == 1
    shutil.rmtree(mydir / "0000")
    os.makedirs(root / "compounds")
    write_structure_sdf(root / "compounds" / (monomer + ".sdf"), elem, coords)
    out = run_single(root, [ monomer ], [ "-opt", "-db", path ], structures=False)
    assert "water: finished before, the structure is the result of the optimization 0000 in the database" in out
    assert submitted(root) == [] and not os.path.exists(mydir / "0000")

def test_same_structure():
    # run_calcs.py needs the modules of ACT-utilities
    pytest.importorskip("mol_csv_api")
    sys.path.insert(0, saptact)
    import run_calcs as rc
    a = [ [ 0.0, 0.0, 0.0 ], [ 1.0, 0.0, 0.0 ], [ 0.0, 1.0, 0.0 ] ]
    b = [ [ 5.0, 5.0, 5.0 ], [ 5.0, 6.0, 5.0 ], [ 4.0, 5.0, 5.0 ] ]
    assert rc.same_structure([ "O", "H", "H" ], a, [ "O", "H", "H" ], b)
    assert rc.same_structure([ "O", "H", "H" ], a, [ "o", "h", "h" ], b)
    assert not rc.same_structure([ "O", "H", "H" ], a, [ "H", "O", "H" ], b)
    assert not rc.same_structure([ "O", "H" ], a[:2], [ "O", "H", "H" ], b)
    b[1][1] += 0.002
    assert not rc.same_structure([ "O", "H", "H" ], a, [ "O", "H", "H" ], b)

def test_single_monomer_structure(root):
    # The structure comes from the sdf file, with the center of mass at
    # the origin
    fake_queue(root)
    run_single(root, [ monomer ])
    script = root / lot / "monomer-opt" / monomer / "0000" / "0000.py"
    sys.path.insert(0, saptact)
    import run_calcs as rc
    geometry = rc.script_geometry(str(script))
    assert [ line.split()[0] for line in geometry[1:] ] == [ "O", "H", "H" ]
    zcom = (15.999*float(geometry[1].split()[3]) + 2*1.008*float(geometry[2].split()[3]))/18.015
    assert abs(zcom) < 1e-3
    # A compound without a file is reported
    os.remove(root / "compounds" / (monomer + ".sdf"))
    out = run_single(root, [ monomer ], [ "-esp" ], structures=False)
    assert "Cannot find the structure of water: there is no file" in out
    assert not os.path.exists(root / lot / "monomer-esp" / monomer / "0000")

def test_default_compounds(root):
    # By default the structures are those of ACT-utilities
    actutils = pytest.importorskip("actutils")
    sys.path.insert(0, saptact)
    import run_calcs as rc
    assert rc.default_compounds() == os.path.join(actutils.actdata(), "COMPOUNDS")
    # A file as in that directory
    elem, coords = rc.get_compound(os.path.join(here, "compounds"), "water",
                                   { "O": { "mass": 16.0 }, "H": { "mass": 1.0 } })
    assert elem == [ "O", "H", "H" ]
    com = [ sum([ { "O": 16.0, "H": 1.0 }[elem[i]]*coords[i][m] for i in range(3) ])/18.0 for m in range(3) ]
    assert max([ abs(c) for c in com ]) < 1e-9
