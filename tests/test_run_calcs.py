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

def water_xyz(shift:float)->str:
    return ("3\nwater\nO %.3f 0.000 0.117\nH %.3f 0.763 -0.468\nH %.3f -0.763 -0.468\n" %
            ( shift, shift, shift ))

@pytest.fixture
def root(tmp_path):
    # run_calcs.py needs alexandria.json of ACT-utilities
    pytest.importorskip("mol_csv_api")
    root = tmp_path / "root"
    os.makedirs(root)
    shutil.copytree(os.path.join(saptact, "data"), root / "data")
    for i in range(1, 6):
        index  = "%04d" % i
        confdir = root / "gromacs" / monomer / index
        os.makedirs(confdir)
        with open(confdir / (index + ".xyz"), "w") as outf:
            outf.write(water_xyz(0.01*i))
    with open(root / "sel.dat", "w") as outf:
        outf.write(monomer + "\n")
    return root

def run_calcs(root, nconf:int):
    run = subprocess.run([ sys.executable, script, "-dryrun", "-monomers", "sel.dat",
                           "-method", "MP2", "-basis", "aug-cc-pvtz", "-nconf", str(nconf) ],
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
    out = run_calcs(root, 3)
    assert "3 conformations, 0 finished before, 3 to run" in out
    assert sorted(os.listdir(mydir)) == [ "0000", "0001", "0002", monomer + "-series.py" ]
    assert series_names(series) == [ "0000", "0001", "0002" ]
    with open(series, "r") as inf:
        assert ("#SBATCH -J %s-monomer-sp-%s\n" % ( lot, monomer )) in inf.read()
    # Conformations in the order of the gromacs directory
    with open(mydir / "0001" / "0001.py", "r") as inf:
        content = inf.read()
    assert "geometry= \"\"\"\n 0 1\n O " in content
    # A finished calculation is skipped, the series is extended
    with open(mydir / "0000" / "0000.out", "w") as outf:
        outf.write("    3\nEnergy -76.3\n")
    out = run_calcs(root, 5)
    assert "5 conformations, 1 finished before, 4 to run" in out
    assert series_names(series) == [ "0001", "0002", "0003", "0004" ]
    # A directory with another structure is left alone
    other = mydir / "0003" / "0003.py"
    with open(other, "r") as inf:
        content = inf.read()
    content = content.replace("\n O ", "\n O 9.0 9.0 9.0 #", 1)
    with open(other, "w") as outf:
        outf.write(content)
    out = run_calcs(root, 0)
    assert "holds another structure" in out
    assert "5 conformations, 1 finished before, 3 to run, 1 directories with another structure" in out
    assert series_names(series) == [ "0001", "0002", "0004" ]
    with open(other, "r") as inf:
        assert inf.read() == content

def test_series_script(root, tmp_path):
    mydir  = root / lot / "monomer-sp" / monomer
    run_calcs(root, 3)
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
