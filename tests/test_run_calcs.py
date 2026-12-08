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
