#!/usr/bin/env python3

import argparse, copy, csv, hashlib, json, os, glob, inspect, math, re, shutil, sqlite3, subprocess, sys
import random as rnd
from pathlib import Path
# From ACT-utilities
from get_csv_rows import *
import elements as elements
from mol_csv_api import Molecules
# Local code
from diatomics import get_diatomics
from generate_vdw_surface_grid import (
    DEFAULT_MIN_POINT_DISTANCE,
    DEFAULT_POINT_DENSITY,
    estimate_shell_area_angstrom2,
    generate_shell_points,
    get_vdw_radii as get_vdw_radii_angstrom,
    write_area_xvg,
    write_combined_grid,
    write_molecule_pdb,
    write_scaled_vdwradii,
    write_surface_pdb,
    write_xyz_points,
)

BOHR    = 0.529177
psi4ACT = os.getcwd()
VDW_RADII_FILES = {
    "gromacs": "vdwradii.dat",
    "gaussian": "vdwradii_gauss.dat",
}

special_basis = { "aug-cc-pvtz": { "K": "def2-TZVPP", "Ca": "def2-TZVPP", "Rb": "def2-TZVPP", "Cs": "def2-TZVPP",
                                   "I": "aug-cc-pvtz-pp", "Kr": "aug-cc-pwcvtz-pp", "Xe": "aug-cc-pwcvtz-pp" },
#                                   "I": "aug-cc-pwcvtz-pp", "Kr": "aug-cc-pwcvtz-pp", "Xe": "aug-cc-pwcvtz-pp" },
                  "aug-cc-pvqz": { "K": "def2-QZVPP", "Ca": "def2-QZVPP", "Rb": "def2-QZVPP", "Cs": "def2-QZVPP",
                                   "I": "aug-cc-pwcvqz-pp", "Kr": "aug-cc-pwcvqz-pp", "Xe": "aug-cc-pwcvqz-pp" },
                  "aug-cc-pv5z": { "I": "aug-cc-pwcv5z-pp", "Kr": "aug-cc-pwcv5z-pp", "Xe": "aug-cc-pwcv5z-pp" },
                  "aug-cc-pvtz-pp": { "I": "aug-cc-pvtz-pp", "Kr": "aug-cc-pvtz-pp", "Xe": "aug-cc-pvtz-pp" },
                  "6-311G": { "I": "koko" }
              }

basis_aliases = {
    "aug-cc-pvtz_gauss": "aug-cc-pvtz",
}

for alias, canonical in basis_aliases.items():
    if canonical in special_basis and alias not in special_basis:
        special_basis[alias] = special_basis[canonical]


def canonical_basis_name(basis:str)->str:
    if basis is None:
        return basis
    return basis_aliases.get(basis.lower(), basis)


def atomization_lot(method:str, basis:str, elem:str)->str:
    basis_name = canonical_basis_name(basis)
    if basis_name in special_basis and elem in special_basis[basis_name]:
        basis_name = special_basis[basis_name][elem]
    return f"{method}/{basis_name}"

def make_form(elem:str, charge:int)->str:
    form = elem
    if 0 > charge:
        form += str(charge) + "-"
    elif 0 < charge:
        form += str(charge) + "+"
    return form

def get_vdwradii(vdwr = "data/vdwradii.dat")->dict:
    vdwdict = {}
    if os.path.exists(vdwr):
        with open(vdwr, "r") as inf:
            for line in inf:
                words = line.strip().split()
                if len(words) == 3:
                    try:
                        # Input is in nanometer, but DO NOT move to Angstrom here
                        # since this is used in GROMACS tools as well.
                        vdwdict[words[1]] = float(words[2])
                    except ValueError:
                        print("Invalid line '%s' in %s" % ( line.strip(), vdwr ))
    return vdwdict


def get_vdwradii_path(root:str, radii_set:str="gromacs")->Path:
    if radii_set not in VDW_RADII_FILES:
        raise ValueError("Unknown vdW radii set '%s'" % radii_set)
    return Path(root) / "data" / VDW_RADII_FILES[radii_set]

def get_dimer_selection(selection:str, act_mols:Molecules)->list:
    dimers = []
    for line in get_csv_rows(selection, 2, delim="#"):
        mon1 = line[0]
        mon2 = line[1]
        # Check for ACT formatted files
        if mon2.find("|") > 0:
            mon2 = mon2.split("|")[0]
        mq1 = act_mols.find_mol(mon1)
        if not mq1:
            print(f"'{mon1}' not found in alexandria.json")
        mq2 = act_mols.find_mol(mon2)
        if not mq2:
            print(f"'{mon2}' not found in alexandria.json")
        if mq1 and mq2:
            dimers.append({ "mon1": mon1, "q1": mq1.charge, "m1": mq1.mult, "nat1": mq1.natom,
                            "mon2": mon2, "q2": mq2.charge, "m2": mq2.mult, "nat2": mq2.natom,
                            "pair": ("%s#%s" % (mon1, mon2))})
    return dimers

def get_monomer_selection(selection:str, act_mols:Molecules)->list:
    monomers = []
    for line in get_csv_rows(selection, 1):
        mon1 = line[0]
        q1   = 0
        m1   = 1
        mq1 = act_mols.find_mol(mon1)
        if mq1:
            monomers.append({ "mon1": mon1, "q1": mq1.charge, "m1": mq1.mult, "nat1": mq1.natom})
        else:
            print("%s missing from the alexandria.json file" % ( mon1 ))
    return monomers

def default_compounds()->str:
    '''The directory COMPOUNDS of ACT-utilities, with the structures of
    the compounds in alexandria.json.'''
    try:
        from actutils import actdata
    except ImportError as err:
        sys.exit("The structures of the compounds are in ACT-utilities, but its Python modules cannot be used (%s)" % str(err))
    return os.path.join(actdata(), "COMPOUNDS")

def get_compound(compounds:str, name:str, atomprops:dict):
    '''The elements and coordinates of compound name, from the file
    name.sdf in the directory compounds, with the center of mass at
    the origin. Returns None, None if there is no such file.'''
    sdf = os.path.join(compounds, name + ".sdf")
    if not os.path.isfile(sdf):
        print("Cannot find the structure of %s: there is no file %s" % ( name, sdf ))
        return None, None
    structures = read_sdf_structures(sdf)
    if len(structures) == 0:
        print("Empty file %s" % sdf)
        return None, None
    # The first structure, if there are more
    title, elem, coords = structures[0]
    reset_com(elem, coords, atomprops)
    return elem, coords

def reset_com(elem:list, coords:list, atomprops:dict):
    '''Put the center of mass of the atoms at the origin.'''
    com    = [ 0.0, 0.0, 0.0 ]
    tmass  = 0
    for i in range(len(elem)):
        mymass = 0
        if elem[i] in atomprops:
            mymass = atomprops[elem[i]]["mass"]
            tmass += mymass
        for m in range(3):
            com[m] += mymass*coords[i][m]
    if tmass > 0:
        for m in range(3):
            com[m] /= tmass
        for xx in coords:
            for m in range(3):
                xx[m] -= com[m]

def read_sdf_structures(filename:str)->list:
    '''The structures in a file in sdf format (V2000), as written by
    generate_conformations.py: a list of (name, elements, coordinates).'''
    structures = []
    with open(filename, "r") as inf:
        lines = inf.read().splitlines()
    i = 0
    while i < len(lines):
        if len(lines[i].strip()) == 0 and i+3 >= len(lines):
            break
        if i+3 >= len(lines):
            sys.exit("Incomplete structure at line %d of %s" % ( i+1, filename ))
        name   = lines[i].strip()
        counts = lines[i+3]
        if counts.find("V2000") < 0:
            sys.exit("Structure %s in %s is not in V2000 format" % ( name, filename ))
        natom  = int(counts[0:3])
        elem   = []
        coords = []
        for line in lines[i+4:i+4+natom]:
            # Fixed columns, coordinates may run into each other
            coords.append([ float(line[0:10]), float(line[10:20]), float(line[20:30]) ])
            elem.append(line[31:34].strip())
        if len(elem) != natom:
            sys.exit("Incomplete structure %s in %s" % ( name, filename ))
        structures.append(( name, elem, coords ))
        # On to the next structure
        i += 4 + natom
        while i < len(lines) and not lines[i].startswith("$$$$"):
            i += 1
        i += 1
    return structures

def random_angles()->tuple:
    '''Angles alpha, beta and gamma for orient() that give a random
    orientation, with all orientations equally likely. For that, alpha
    and gamma (the rotations around x and z) are uniform between 0 and
    2 pi, and the sine of beta (the rotation around y) is uniform
    between -1 and 1. With beta itself uniform the orientations pile up
    where its cosine is small: the x axis of a compound then points
    along the line between the two compounds three times as often as
    it should.'''
    alpha = rnd.uniform(0, 2*math.pi)
    beta  = math.asin(rnd.uniform(-1, 1))
    gamma = rnd.uniform(0, 2*math.pi)
    return alpha, beta, gamma

def orient(labels:list, coords:list, alpha:float, beta:float, gamma:float):
    '''The coordinates rotated by the angles alpha, beta and gamma
    (radians) around the x, y and z axis. See random_angles() for a
    random orientation.'''
    # The rotation matrix, Maple output
    #
    # Rot :=
    #
    #    [cos(beta) cos(gamma) , -cos(beta) sin(gamma) , sin(beta)]
    #
    #    [sin(alpha) sin(beta) cos(gamma) + cos(alpha) sin(gamma) ,
    #
    #    -sin(alpha) sin(beta) sin(gamma) + cos(alpha) cos(gamma) ,
    #
    #    -sin(alpha) cos(beta)]
    #
    #    [-cos(alpha) sin(beta) cos(gamma) + sin(alpha) sin(gamma) ,
    #
    #    cos(alpha) sin(beta) sin(gamma) + sin(alpha) cos(gamma) ,
    #
    #    cos(alpha) cos(beta)]

    cosa = math.cos(alpha)
    sina = math.sin(alpha)
    cosb = math.cos(beta)
    sinb = math.sin(beta)
    cosg = math.cos(gamma)
    sing = math.sin(gamma)
    A = [ [ cosb * cosg, -cosb * sing, sinb ],
          [ sina * sinb * cosg + cosa * sing, -sina * sinb * sing + cosa * cosg, -sina * cosb ],
          [-cosa * sinb * cosg + sina * sing, cosa * sinb * sing + sina * cosg, cosa * cosb ] ]

    myx = []
    for m in range(len(coords)):
        newx = [ 0, 0, 0 ]
        for i in range(3):
            for j in range(3):
                newx[i] += A[j][i] * coords[m][j]
        myx.append(newx)

    return myx
    
def compute_mindist(x1:list, x2:list):
    mindist2 = 1000
    mdvec    = [ 0, 0, 0 ]
    ij       = ( 0, 0 )
    for i in range(len(x1)):
        for j in range(len(x2)):
            md2 = 0
            newvec = [ 0, 0, 0 ]
            for m in range(3):
                newvec[m] = x2[j][m]-x1[i][m]
                md2 += (newvec[m])**2
            if md2 < mindist2:
                mindist2 = md2
                mdvec = newvec
                ij = (i, j)
    if 1000 == mindist2:
        sys.exit("Internal error computing mindist")
    return math.sqrt(mindist2), mdvec, ij

def compute_coms(x1:list, x2:list):
    com1 = [ 0, 0, 0 ]
    for i in range(len(x1)):
        for m in range(3):
            com1[m] += x1[i][m]
    com2 = [ 0, 0, 0 ]
    for i in range(len(x2)):
        for m in range(3):
            com2[m] += x2[i][m]
    comvec = [ 0, 0, 0 ]
    for m in range(3):
        com1[m] /= len(x1)
        com2[m] /= len(x2)
    return com1, com2

def subtract_com(xyz:list, com:list)->list:
    xyzcom = []
    for i in range(len(xyz)):
        xyzc = []
        for m in range(3):
            xyzc.append(xyz[i][m]-com[m])
        xyzcom.append(xyzc)
    return xyzcom

def get_monomers(root:str, userfile:str, mon1:str, nat1:int, mon2:str, nat2:int):
    pdbfile = None
    swapped = False
    if len(userfile) > 0:
        pdbfile = userfile
    else:
        pdbfile = ( "%s/xyz/dimers/%s#%s.pdb" % ( root, mon1, mon2 ))
        if not os.path.exists(pdbfile):
            print("Cannot find %s, giving up" % pdbfile)
            return None, None, None, None
            #pdbfile = ( "%s/xyz/dimers/%s#%s.pdb" % ( root, mon2, mon1 ))
            #swapped = True
    if not os.path.exists(pdbfile):
        print("No such file %s" % pdbfile )
        return None, None, None, None
    if (pdbfile.find("%s#%s" % ( mon1, mon2 )) < 0 and
        pdbfile.find("%s#%s" % ( mon2, mon1 )) < 0):
        print("Mismatch between filename %s and monomers %s resp. %s" % ( pdbfile, mon1, mon2 ))
        return None, None, None, None
    label = []
    xyz   = []
    with open(pdbfile, "r") as inf:
        atom = 0
        for line in inf:
            if line.find("ATOM") >= 0 or line.find("HETATM") >= 0:
                words = line.split()
                try:
                    if len(words) >= 8 and words[3].startswith("WW"):
                        x = float(words[5])
                        y = float(words[6])
                        z = float(words[7])
                    else:
                        x = float(line[30:38].strip())
                        y = float(line[38:46].strip())
                        z = float(line[46:54].strip())

                    coord  = [ x, y, z ]
                    elem   = words[2]
                    if atom == 0 or atom == nat1:
                        label.append([])
                        xyz.append([])
                    label[-1].append(elem)
                    xyz[-1].append(coord)
                    atom += 1
                except ValueError:
                   print(" incomprehensible line '%s' in %s" % ( line.strip(), pdbfile))
                   return None, None, None, None
    if len(label) == 2 and len(xyz) == 2:
        if swapped:
            return label[1],  xyz[1], label[0], xyz[0]
        else:
            return label[0],  xyz[0], label[1], xyz[1]
    else:
        print("len(label) = %d len(xyz) = %d trying to get_monomers from %s" % ( len(label), len(xyz), pdbfile ) )
        return None, None, None, None

def next_idir(idir:int):
    my_idir = ("%04d" % idir)
    while os.path.isdir(my_idir):
        idir += 1
        my_idir = ("%04d" % idir)
    return idir, my_idir

def conformation_finished(confdir:str, name:str, optimize:bool)->bool:
    '''Whether the calculation name in directory confdir has finished: an
    optimization has written name-output.xyz, other calculations write the
    energy to name.out at the end.'''
    if optimize:
        path = os.path.join(confdir, name + "-output.xyz")
        return os.path.isfile(path) and os.path.getsize(path) > 0
    path = os.path.join(confdir, name + ".out")
    if not os.path.isfile(path):
        return False
    with open(path, "r") as inf:
        for line in inf:
            if line.startswith("Energy"):
                return True
    return False

def calculation_started(calcdir:str, name:str)->bool:
    '''Whether the job of calculation name in directory calcdir has
    started: there is a log file, or an output file of Slurm.'''
    if os.path.exists(os.path.join(calcdir, name + ".log")) or os.path.exists(os.path.join(calcdir, name + ".log.gz")):
        return True
    return len(glob.glob(os.path.join(calcdir, "slurm-*.out"))) > 0

def attempt_files(calcdir:str, name:str)->list:
    '''The files of an attempt to run calculation name in calcdir: the
    log file and the output files of Slurm and of the job.'''
    files = [ os.path.join(calcdir, name + ending) for ending in [ ".log", ".log.gz", ".out" ] ]
    files += glob.glob(os.path.join(calcdir, "slurm-*.out"))
    return [ f for f in files if os.path.isfile(f) and not os.path.islink(f) ]

def previous_attempts(calcdir:str, name:str)->int:
    '''The number of earlier attempts to run calculation name in
    calcdir, of which the files were renamed by keep_attempt.'''
    count = 0
    for path in glob.glob(os.path.join(calcdir, "*.*")):
        base, ending = os.path.splitext(os.path.basename(path))
        if (ending[1:].isdigit() and
            ( base in [ name + ".log", name + ".log.gz", name + ".out" ] or
              ( base.startswith("slurm-") and base.endswith(".out") ) )):
            count = max(count, int(ending[1:]))
    return count

def keep_attempt(calcdir:str, name:str)->int:
    '''Rename the files of the last attempt to run calculation name in
    calcdir by adding the number of the attempt. Returns that number.'''
    number = previous_attempts(calcdir, name) + 1
    for path in attempt_files(calcdir, name):
        os.rename(path, "%s.%d" % ( path, number ))
    return number

def stop_reason(calcdir:str)->str:
    '''Why the job in calcdir stopped according to Slurm: "time" for
    the time limit, "memory" if it ran out of memory, or None.'''
    for path in glob.glob(os.path.join(calcdir, "slurm-*.out")):
        try:
            with open(path, "r", errors="replace") as inf:
                text = inf.read()
        except OSError:
            continue
        if "DUE TO TIME LIMIT" in text:
            return "time"
        lower = text.lower()
        if "out of memory" in lower or "out_of_memory" in lower or "oom-kill" in lower or "oom_kill" in lower:
            return "memory"
    return None

def script_sbatch(script:str, option:str):
    '''The value of an #SBATCH option, e.g. -t, in a job script, or
    None.'''
    try:
        with open(script, "r") as inf:
            for line in inf:
                words = line.split()
                if len(words) >= 3 and words[0] == "#SBATCH" and words[1] == option:
                    return words[2]
    except OSError:
        pass
    return None

def script_hours(script:str):
    '''The time limit in hours in a job script, or None.'''
    value = script_sbatch(script, "-t")
    try:
        return int(value.split(":")[0])
    except (AttributeError, ValueError):
        return None

def index_dirs()->list:
    '''The directories 0000, 0001 and so on in the current directory.'''
    return sorted([ d for d in os.listdir(".") if len(d) == 4 and d.isdigit() and
                    os.path.isdir(d) and not os.path.islink(d) ])

def script_geometry(script:str)->list:
    '''The lines of the geometry in a job script of a monomer, or None.'''
    try:
        with open(script, "r") as inf:
            return text_geometry(inf.read())
    except OSError:
        return None

def same_structure(elem1:list, coords1:list, elem2:list, coords2:list,
                   toler:float=1e-3)->bool:
    '''Whether two structures have the same atoms in the same order and
    the same distances between all atoms, within toler (Angstrom). The
    distances do not change when Psi4 moves or rotates a molecule, and
    the tolerance allows for the coordinates of sdf files, which are
    rounded to 0.0001 Angstrom.'''
    if len(elem1) != len(elem2) or len(coords1) != len(elem1) or len(coords2) != len(elem2):
        return False
    if [ e.lower() for e in elem1 ] != [ e.lower() for e in elem2 ]:
        return False
    for i in range(len(elem1)):
        for j in range(i+1, len(elem1)):
            if abs(math.dist(coords1[i], coords1[j]) - math.dist(coords2[i], coords2[j])) > toler:
                return False
    return True

def text_geometry(text:str)->list:
    '''The lines of the geometry in the text of a job script of a
    monomer, or None.'''
    lines = text.splitlines()
    start = 'geometry= """'
    if not start in lines:
        return None
    first = lines.index(start) + 1
    last  = first
    while last < len(lines) and lines[last] != '"""':
        last += 1
    return lines[first:last]

# Most structures of a dimer with -sobol: they are numbered with four digits
max_sobol   = 10000
# Decimals (Angstrom) of the coordinates of the structures made with
# -sobol, so that they are the same wherever they are made
sobol_decimals = 6
# What determines the structures made with -sobol, as stored in
# sobol.json: the flags and a checksum of the structures of the compounds
sobol_flags = [ "sobol", "mindist", "maxdist", "conformations", "minimized", "structures", "symmetry" ]
# What a file has that was written before there was such a flag
sobol_before = { "minimized": False, "symmetry": False }

def sobol_module():
    '''The module that makes and selects the structures for -sobol.'''
    try:
        import dimer_sampling
    except ImportError as err:
        sys.exit("The flag -sobol needs numpy and scipy (%s)" % str(err))
    return dimer_sampling

def rounded_coords(coords)->list:
    '''Coordinates as lists of numbers rounded to sobol_decimals.'''
    return [ [ round(float(c), sobol_decimals) + 0.0 for c in xyz ] for xyz in coords ]

def structures_checksum(labels:list, coords:list)->str:
    '''A checksum of the structures the dimers of -sobol are made of:
    for each of the two compounds the elements and the coordinates of
    its conformations.'''
    return hashlib.sha256(json.dumps([ labels, coords ]).encode()).hexdigest()[:16]

def read_sobol_flags(filename:str)->dict:
    '''The flags a set of structures was made with, from sobol.json,
    or None if there is no such file.'''
    if not os.path.isfile(filename):
        return None
    try:
        with open(filename, "r") as inf:
            flags = json.load(inf)
    except ( OSError, ValueError ) as err:
        sys.exit("Cannot read %s: %s" % ( os.path.abspath(filename), str(err) ))
    if not isinstance(flags, dict):
        sys.exit("Cannot interpret %s" % os.path.abspath(filename))
    return flags

# The part of a series script after the list of calculations, see
# Psi4jobs.write_series_script.
series_body = '''
def series_dir():
    # Under Slurm the script runs from a copy, so look for the calculations
    # in the directory the job was submitted from, next to the script
    # and in the directory it was written in.
    candidates = [ os.environ.get("SLURM_SUBMIT_DIR"),
                   os.path.dirname(os.path.abspath(__file__)), written_in ]
    for candidate in candidates:
        if candidate and os.path.isdir(os.path.join(candidate, names[0])):
            return os.path.abspath(candidate)
    sys.exit("Cannot find the directory %s of the first calculation" % names[0])

here = series_dir()
nrun = nfail = nskip = 0
for name in names:
    confdir = os.path.join(here, name)
    if conformation_finished(confdir, name, optimize):
        nskip += 1
        continue
    print("Running %s" % os.path.join(confdir, name + ".py"), flush=True)
    env = dict(os.environ)
    # The job script copies its results back to this directory
    env["SLURM_SUBMIT_DIR"] = confdir
    subprocess.run([ sys.executable, name + ".py" ], cwd=confdir, env=env)
    if conformation_finished(confdir, name, optimize):
        nrun += 1
    else:
        nfail += 1
        print("The calculation in %s did not finish" % confdir, flush=True)
print("%d calculations finished, %d did not finish, %d had finished before" %
      ( nrun, nfail, nskip ), flush=True)
'''


class Psi4jobs:
    '''Class to manage jobs run using the Psi4 software on HPC cluster'''
    def __init__(self, args):
        self.method      = None
        self.basis       = None
        self.memory      = args.memory
        self.memfrac     = args.memfrac
        self.ncores      = args.ncores
        self.hours       = args.hours
        self.frozen_core = args.frozen_core
        self.dryrun      = args.dryrun
        self.submit      = args.submit
        self.scratch     = args.scratch_dir
        self.optimize    = args.optimize
        self.esp         = args.esp
        self.fixed_geometry = args.fixed_geometry
        self.frequency   = args.frequency
        self.confdir     = args.conformations
        self.compounds   = None if args.compounds is None else os.path.abspath(args.compounds)
        if self.confdir is not None:
            self.confdir = os.path.abspath(self.confdir)
        self.userfile_list = args.userfile_list
        self.sobol       = args.sobol
        self.select      = args.select
        self.chunk       = args.chunk
        self.symmetry    = not args.nosym
        self.minimized   = args.minimized
        self.mindist     = args.mindist
        self.maxdist     = args.maxdist
        self.databases   = [ open_results_db(path) for path in (args.db or []) ]
        # Whether the queue refused a job in this run, and the names of
        # the jobs of the user in the queue
        self.refused     = False
        self.retries     = args.retries
        self.queued      = None
        self.root        = os.getcwd()
        self.verbose     = args.verbose
        self.vdw0        = args.vdw0
        self.nlayer      = args.nlayer
        self.dlayer      = args.layer
        self.vdw_radii_set     = args.vdw_radii_set
        self.point_density      = args.point_density
        self.min_point_distance = args.min_point_distance

    def compounds_dir(self)->str:
        '''The directory with the structures of the compounds, by default
        COMPOUNDS of ACT-utilities. Stops if it is not there.'''
        if self.compounds is None:
            self.compounds = default_compounds()
        if not os.path.isdir(self.compounds):
            sys.exit("No directory %s with the structures of the compounds" % self.compounds)
        return self.compounds

    def set_method(self, method):
        self.method = method
        
    def set_basis(self, basis):
        self.basis = basis

    def get_vdwradii_path(self)->Path:
        return get_vdwradii_path(self.root, self.vdw_radii_set)
        
    def lot(self)->str:
        lot = self.method+"-"+self.basis
        if self.frozen_core:
            lot += "-fc"
        return lot

    def run_one_job(self, job:str)->bool:
        '''Submit a job script, or run it if there is no queue. Returns
        whether the job was submitted. After the queue refused a job,
        for instance since the user has as many jobs as allowed, no more
        jobs are submitted in this run.'''
        if self.dryrun:
            if self.verbose:
                print("Not submitting %s" % job)
            return True
        if self.refused:
            return False
        if shutil.which(self.submit):
            result = subprocess.run([ self.submit, job ])
            if result.returncode != 0:
                self.refused = True
                print("%s did not accept %s, no more jobs are submitted in this run. Run this again later to submit the rest." %
                      ( self.submit, os.path.join(os.getcwd(), job) ))
                return False
        else:
            os.chmod(job, 0o755)
            # TODO: Check for path
            os.system("./%s 2>&1 output.dat &" % job)
        return True

    def write_job_runtime_setup(self, outf):
        outf.write("submit_dir = Path(os.environ.get('SLURM_SUBMIT_DIR', Path(__file__).resolve().parent)).resolve()\n")
        if self.scratch is not None:
            outf.write("requested_scratch_root = Path(%r)\n" % self.scratch)
        else:
            outf.write("requested_scratch_root = None\n")
        outf.write("""def scratch_root_candidates():
    # With -scratch only the directory asked for, otherwise the scratch
    # directories the batch system gives in the environment.
    if requested_scratch_root is not None:
        return [ requested_scratch_root ]
    candidates = []
    for env_name in ["SLURM_TMPDIR", "LOCAL_SCRATCH", "SCRATCH", "PDC_TMP", "TMPDIR", "TMP", "TEMP"]:
        raw = os.environ.get(env_name)
        if raw and not Path(raw) in candidates:
            candidates.append(Path(raw))
    return candidates

def pick_scratch_parent():
    for candidate in scratch_root_candidates():
        try:
            scratch_parent = candidate / "psi4_act"
            scratch_parent.mkdir(parents=True, exist_ok=True)
            probe_dir = Path(tempfile.mkdtemp(prefix="psi4act-probe-", dir=str(scratch_parent)))
            probe_dir.rmdir()
            return scratch_parent.resolve()
        except OSError as err:
            print("Cannot use scratch directory %s: %s" % (candidate, err), file=sys.stderr)
            continue
    print("No scratch directory, running in %s" % submit_dir, file=sys.stderr)
    return None

scratch_parent = pick_scratch_parent()
use_local_scratch = scratch_parent is not None
job_tag = Path(sys.argv[0]).stem or "psi4job"
if use_local_scratch:
    # The job ID keeps jobs on the same machine apart, the random
    # part of the name calculations without one.
    job_id = os.environ.get("SLURM_JOB_ID")
    if job_id:
        job_tag += "-job" + job_id
    workdir = Path(tempfile.mkdtemp(prefix=job_tag + "-", dir=str(scratch_parent)))
    print("Scratch directory %s" % workdir, flush=True)
else:
    workdir = submit_dir

def copy_entry(src: Path, dst: Path):
    if src.is_dir():
        if dst.exists() and not dst.is_dir():
            dst.unlink()
        shutil.copytree(src, dst, dirs_exist_ok=True)
    else:
        if dst.exists() and dst.is_dir():
            shutil.rmtree(dst)
        shutil.copy2(src, dst)

def copy_results_back():
    if not use_local_scratch:
        return
    try:
        psi4.core.close_outfile()
    except Exception:
        pass
    for item in workdir.iterdir():
        if item.name == "psi4_scratch":
            continue
        copy_entry(item, submit_dir / item.name)

def cleanup_local_scratch():
    if not use_local_scratch:
        return
    try:
        copy_results_back()
    finally:
        os.chdir(submit_dir)
        shutil.rmtree(workdir, ignore_errors=True)

if use_local_scratch:
    for basis_file in submit_dir.glob("*.gbs"):
        shutil.copy2(basis_file, workdir / basis_file.name)
atexit.register(cleanup_local_scratch)
os.chdir(workdir)
if use_local_scratch:
    psi4_scratch = workdir / "psi4_scratch"
    psi4_scratch.mkdir(exist_ok=True)
else:
    psi4_scratch = workdir
""")
        self.write_memory_check(outf)

    def write_memory_check(self, outf):
        # Psi4 gets a fraction of the memory the job may use, which is
        # known only when it runs.
        limit = None
        if self.memory > 0:
            limit = self.memory*self.ncores*1.0e6
        outf.write("memory_fraction = %g\n" % self.memfrac)
        outf.write("memory_limit    = %r\n" % limit)
        outf.write("""def cgroup_memory_limits(cgroup_file="/proc/self/cgroup", cgroup_root="/sys/fs/cgroup"):
    # The memory limits (bytes) of the control group of this process and
    # of the groups above it. Slurm kills a job that exceeds them.
    limits = []
    try:
        with open(cgroup_file, "r") as inf:
            lines = inf.read().splitlines()
    except OSError:
        return limits
    for line in lines:
        parts = line.split(":", 2)
        if len(parts) != 3:
            continue
        if parts[1] == "":
            # Version 2
            top, filename = Path(cgroup_root), "memory.max"
        elif "memory" in parts[1].split(","):
            top, filename = Path(cgroup_root) / "memory", "memory.limit_in_bytes"
        else:
            continue
        group = top / parts[2].lstrip("/")
        while True:
            try:
                with open(group / filename, "r") as inf:
                    value = inf.read().strip()
                # Without a limit version 2 says max, version 1 a huge number
                if value.isdigit() and int(value) < 2**60:
                    limits.append(int(value))
            except OSError:
                pass
            if group == top or not top in group.parents:
                break
            group = group.parent
    return limits

def slurm_memory_limits(env=os.environ):
    # The memory (bytes) Slurm gave the job, in MB in the environment
    limits = []
    try:
        if env.get("SLURM_MEM_PER_NODE"):
            limits.append(int(env["SLURM_MEM_PER_NODE"])*1024**2)
        elif env.get("SLURM_MEM_PER_CPU"):
            ncpu = env.get("SLURM_CPUS_PER_TASK") or env.get("SLURM_CPUS_ON_NODE") or "1"
            limits.append(int(env["SLURM_MEM_PER_CPU"])*int(ncpu)*1024**2)
    except ValueError:
        pass
    return limits

def machine_memory(meminfo="/proc/meminfo"):
    # The memory (bytes) available on the machine, or all of it if that
    # is not known
    try:
        with open(meminfo, "r") as inf:
            for line in inf:
                if line.startswith("MemAvailable:"):
                    return [ int(line.split()[1])*1024 ]
    except (OSError, ValueError, IndexError):
        pass
    try:
        return [ os.sysconf("SC_PHYS_PAGES")*os.sysconf("SC_PAGE_SIZE") ]
    except (OSError, ValueError, AttributeError):
        return []

def psi4_memory():
    # A fraction of the lowest of the limits, and not more than asked for
    limits = cgroup_memory_limits() + slurm_memory_limits() + machine_memory()
    if memory_limit is not None:
        limits.append(memory_limit/memory_fraction)
    if not limits:
        return 1.0e9
    return memory_fraction*min(limits)

psi4_mem = psi4_memory()
print("Memory for Psi4 %.1f GB" % ( psi4_mem/1.0e9 ), flush=True)
""")

    def write_sbatch_header(self, outf, jobname:str=None):
        outf.write("#SBATCH -t %d:00:00\n" % self.hours)
        outf.write("#SBATCH -c %d\n" % self.ncores)
        if jobname:
            outf.write("#SBATCH -J %s\n" % jobname)
        hn = "HOSTNAME"
        if hn in os.environ and "arrhenius" in os.environ[hn]:
            outf.write("#SBATCH -A naiss2025-2-4-cpu\n")
            partition = "cpu"
            outf.write(f"#SBATCH -p {partition}\n")
        else:
            outf.write("#SBATCH -p CLUSTER,CLUSTER-AMD\n")

    def write_job_header(self, outf, outfile:str, mult:int, jobname:str=None):
        outf.write("#!/usr/bin/env python3\n")
        self.write_sbatch_header(outf, jobname)
        outf.write("import atexit\n")
        outf.write("import os, shutil, sys, tempfile\n")
        outf.write("from pathlib import Path\n")
        self.write_job_runtime_setup(outf)
        outf.write("import numpy as np\n")
        outf.write("import psi4 as psi4\n")
        if self.esp:
            outf.write("def find_psi4act_root():\n")
            outf.write("    for candidate in (submit_dir, *submit_dir.parents):\n")
            outf.write("        if (candidate / 'generate_vdw_surface_grid.py').is_file() and (candidate / 'data').is_dir():\n")
            outf.write("            return candidate\n")
            outf.write("    raise FileNotFoundError('Could not locate the SaptACT root from %s' % submit_dir)\n")
            outf.write("psi4act_root = find_psi4act_root()\n")
            outf.write("sys.path.insert(0, str(psi4act_root))\n")
            outf.write("from generate_vdw_surface_grid import (\n")
            outf.write("    estimate_shell_area_angstrom2,\n")
            outf.write("    generate_shell_points,\n")
            outf.write("    get_vdw_radii as get_vdw_radii_angstrom,\n")
            outf.write("    write_area_xvg,\n")
            outf.write("    write_combined_grid,\n")
            outf.write("    write_molecule_pdb,\n")
            outf.write("    write_scaled_vdwradii,\n")
            outf.write("    write_surface_pdb,\n")
            outf.write("    write_xyz_points,\n")
            outf.write(")\n")
        if self.method == "MP2":
            self.write_calculate_polarizabilities(outf)
        outf.write("psi4.core.set_num_threads(%d)\n" % self.ncores)
        p4iopt = { "cachelevel": 1, "print": 1, 'damping_percentage': 20, "maxiter": 200 }
        # Psi4 keeps the damping on until the density error is below
        # damping_convergence, by default 1e-18, that is for the whole SCF.
        # The SCF can then stall at a density error near 1e-5 and fail on
        # maxiter. Damp the first iterations only.
        p4fopt = { "damping_convergence": 1.0e-2 }
        p4sopt = { "guess": "read" }
        reference = 'rhf'
        if mult > 1:
            reference = 'rohf'
        p4sopt['reference'] = reference
        if self.method == "MP2":
            # MP2 multipoles should come from an MP2 OPDM, not the reference SCF density.
            p4sopt["mp2_type"] = "df"
            p4sopt["opdm"] = "true"
            p4sopt["opdm_relax"] = "true"
            
        if self.frozen_core:
            p4sopt["freeze_core"] = "true"
        if self.optimize or self.esp:
            p4sopt["opt_coordinates"] = "cartesian"
            p4sopt["fail_on_maxiter"] = "false"
#            p4sopt["scf_initial_accelerator"] =  "none"
#            p4sopt["G_CONVERGENCE"] = "GAU_VERYTIGHT"
            p4iopt["geom_maxiter"] = 10000
            p4iopt["soscf_max_iter"] = 35

        outf.write("psi4.set_options({")
        comma = False
        for pp in p4sopt:
            if comma:
                outf.write(", ")
            outf.write("'%s': '%s'" % ( pp, p4sopt[pp] ))
            comma = True
        for pp in p4iopt:
            if comma:
                outf.write(", ")
            outf.write("'%s': %d" % ( pp, p4iopt[pp] ))
        for pp in p4fopt:
            if comma:
                outf.write(", ")
            outf.write("'%s': %g" % ( pp, p4fopt[pp] ))
        outf.write("})\n")

        outf.write("psi4.set_memory(int(psi4_mem))\n")
        outf.write("psi4_io = psi4.core.IOManager.shared_object()\n")
        outf.write("psi4_io.set_default_path(str(psi4_scratch))\n")
        outf.write("psi4.core.set_output_file(str(workdir / %r), False)\n" % outfile)

    def gen_diatomic_scan_script(self, name:str, ai:str, aj:str, dist:float, charge:int, mult:int)->str:
        jobname = name + "-scan.py"
        rmin    = round (0.84*dist, 2)
        rmax    = 1.2*dist
        npoints = int((rmax - rmin)*200)+1
        with open(jobname, "w") as outf:
            outfile = name + ".out"
            self.write_job_header(outf, outfile, mult)
            outf.write("geometry= \"\"\"\n")
            outf.write(" %d %d\n" % ( charge, mult ) )
            outf.write(" %s 0 0 0\n" % ai)
            outf.write(" %s 0 0 {0}\n" % aj)
            outf.write("\"\"\"\n")
            outf.write("table = []\n")
            outf.write("npoints    = %d\n" % npoints) 
            outf.write("for i in range(npoints):\n")
            outf.write("    r         = %g+0.005*i\n" % ( rmin ))
            outf.write("    geom      = psi4.geometry(geometry.format(r))\n")
            outf.write("    psi4.basis_helper(\"\"\"\n")
            outf.write("assign %s\n" % basis)
            numeric = False
            if self.basis in special_basis:
                if ai in special_basis[self.basis]:
                    outf.write("assign %s %s\n" % ( ai, special_basis[self.basis][ai] ) )
                    numeric = True
                    shutil.copy(("%s/basis/%s.gbs" % ( self.root, special_basis[self.basis][ai])), ".")
                if aj in special_basis[self.basis] and aj != ai:
                    outf.write("assign %s %s\n" % ( aj, special_basis[self.basis][aj] ) )
                    numeric = True
                    shutil.copy(("%s/basis/%s.gbs" % ( self.root, special_basis[self.basis][aj])), ".")
            if self.method.find("ccsd") >= 0:
                numeric = True
            outf.write("\"\"\", name=\'dz_PLUS\')\n")
            forces = False
            outf.write("    try:\n")
            if forces:
                outf.write("        grad, wfn = psi4.gradient(\"%s\", molecule=geom, return_wfn=True" % self.method)
                if numeric:
                    outf.write(", dertype=0")
                outf.write(")\n")
                outf.write("        myener    = wfn.energy()\n")
                outf.write("        forces    = grad.to_array()\n")
                outf.write("        fz        = -forces[0][2]\n")
            else:
                outf.write("        myener = psi4.energy(\"%s\", molecule=geom)\n" % self.method)
                outf.write("        fz     = 0\n")
            outf.write("        table.append([r, myener, fz])\n")
            outf.write("    except Exception as ex:\n")
            outf.write("        print(ex)\n")
            outf.write("        continue\n")
            outf.write("""# Now find minimum through bisection
npoints = len(table)
if npoints < 3:
    sys.exit(\"Not enough data points!\")
ia = 0
ib = npoints-1
# Find minimum
for i in range(npoints):
    if table[i][1] < table[ia][1]:
        ia = i
if ia == npoints-1:
    sys.exit(\"Incomplete scan\")
if table[ia-1][1] < table[ia+1][1]:
    ia = ia -1
ib = ia + 1
toler = 0.00001 # Angstrom
while (table[ib][0]-table[ia][0]) > toler:
    rx     = (table[ia][0]+table[ib][0])/2
    geom   = psi4.geometry(geometry.format(rx))
    myener = psi4.energy(\"%s\", molecule=geom)
    fz     = 0
    table.append([rx, myener, fz])
    if table[ia][1] < table[ib][1]:
        ib = len(table)-1
    else:
        ia = len(table)-1
""" % self.method)
            outf.write("if len(table) > 0:\n")
            outf.write("    with open(\"energy.xvg\", \"w\") as outf:\n")
            outf.write("        for tab in sorted(table):\n")
            outf.write("            outf.write(\"%20.15f  %20.15f\\n\" % ( tab[0], tab[1] ))\n")
            outf.write("    with open(\"force.xvg\", \"w\") as outf:\n")
            outf.write("        for tab in sorted(table):\n")
            outf.write("            outf.write(\"%20.15f  %20.15f\\n\" % ( tab[0], tab[2] ))\n")
        return jobname

    def gen_atomization_script(self, ai:str, charge:int, mult:int, args)->str:
        jobname = ai + ".py"
        with open(jobname, "w") as outf:
            outfile = ai + ".out"
            self.write_job_header(outf, outfile, mult)
            outf.write("geometry= \"\"\"\n")
            outf.write("%d %d\n" % (charge, mult ))
            outf.write(" %s 0 0 0\n" % ai)
            basis = self.basis
            os.popen("ls")
            if self.basis in special_basis:
                if ai in special_basis[self.basis]:
                    basis = special_basis[self.basis][ai]
                    shutil.copy(("%s/basis/%s.gbs" % ( self.root, basis)), ".")
            outf.write("\"\"\"\n")
            outf.write("geom    = psi4.geometry(geometry)\n")
            outf.write("myener  = psi4.energy(\"%s/%s\", molecule=geom)\n" % ( self.method, basis ))
            if args.frozen_core:
                outf.write("mybasis = \"%s-fc\"\n" % basis)
            else:
                outf.write("mybasis = \"%s\"\n" % basis)
            outf.write("with open('atomization_energy.dat', 'w') as aefile:\n")
            outf.write("    aefile.write('Atomization energy %f %s\\n' % ( myener, mybasis ))\n")

        return jobname

    def run_diatomic_scan(self):
        diatomics = get_diatomics()
        lot = self.lot()
        os.makedirs(lot, exist_ok=True)
        os.chdir(lot)
        scandir = "diatomic-scans"
        os.makedirs(scandir, exist_ok=True)
        os.chdir(scandir)
        scanroot = os.getcwd()
        for dim in diatomics:
            os.makedirs(dim, exist_ok=True)
            os.chdir(dim)
            doit = True
            for fn in [ "energy.xvg" ]:
                if os.path.exists(fn) and os.path.getsize(fn) > 0:
                    doit = False
            if doit:
                job = self.gen_diatomic_scan_script(dim,
                                                    diatomics[dim]["ai"],
                                                    diatomics[dim]["aj"],
                                                    diatomics[dim]["distance"],
                                                    diatomics[dim]["charge"],
                                                    diatomics[dim]["mult"])
                print("Generated new script in %s" % job)
                self.run_one_job(job)
            else:
                print("There is output already in %s" % os.getcwd())
            os.chdir(scanroot)
        os.chdir(self.root)

    def run_atoms(self):
        lot = self.lot()
        os.makedirs(lot, exist_ok=True)
        os.chdir(lot)
        monomers = "atomization"
        os.makedirs(monomers, exist_ok=True)
        os.chdir(monomers)
        atomroot = os.getcwd()
        for elem in elements.atomprops.keys():
            os.makedirs(elem, exist_ok=True)
            os.chdir(elem)
            if not os.path.exists("atomization_energy.dat"):
                job = self.gen_atomization_script(elements.atomprops[elem]["symbol"], 
                                                  elements.atomprops[elem]["charge"],
                                                  elements.atomprops[elem]["mult"], args)
                self.run_one_job(job)
            os.chdir(atomroot)
        os.chdir(self.root)

    def write_calculate_polarizabilities(self,outf):
        outf.write("def calculate_polarizabilities():\n")
        outf.write("    pert = 1.8897261250e-5\n")
        outf.write("    lambdas = [pert, -pert, 2.0*pert, -2.0*pert]\n")
        outf.write("    method = \"MP2\"\n")
        outf.write("    perturbed_energies = np.zeros((len(lambdas),3))\n")
        outf.write("    perturbed_dipoles = np.zeros((len(lambdas),3,3))\n")
        outf.write("    psi4.set_options({\"perturb_h\":True,\n")
        outf.write("                    \"perturb_with\":\"dipole\",})\n")
        outf.write("    for step, l in enumerate(lambdas):\n")
        outf.write("        for d in range(3):\n")
        outf.write("            perturb_dipole = list(l * np.eye(3)[d])\n")
        outf.write("            psi4.set_options({\"perturb_dipole\": perturb_dipole,})\n")
        outf.write("            perturbed_energies[step,d] = psi4.properties(method, properties=['dipole'])\n")
        outf.write("            dip = psi4.core.variable(method + \" dipole\")\n")
        outf.write("            for m in range(3):\n")
        outf.write("                perturbed_dipoles[step,m,d] = dip[m]\n")
        outf.write("    alpha_5pt = np.zeros((3,3))\n")
        outf.write("    for i in range(3):\n")
        outf.write("        alpha_5pt[i] = -(8.0*perturbed_dipoles[0,:,i] - 8.0*perturbed_dipoles[1,:,i] - perturbed_dipoles[2,:,i] + perturbed_dipoles[3,:,i]) / (12.0*pert)\n")
        outf.write("    return alpha_5pt\n")
    
    def write_esp_grid_generation(self, outf, labels:list, molecule_expr:str):
        scale_factors = [self.vdw0 + self.dlayer*i for i in range(self.nlayer)]
        radii_file = VDW_RADII_FILES[self.vdw_radii_set]
        outf.write("geom_arr = np.asarray(%s.geometry())\n" % molecule_expr)
        outf.write("labels = %r\n" % labels)
        outf.write("coords = []\n")
        outf.write("for i in range(len(labels)):\n")
        outf.write("    coords.append([geom_arr[i][0]*%f, geom_arr[i][1]*%f, geom_arr[i][2]*%f])\n" %
                   (BOHR, BOHR, BOHR))
        outf.write("write_molecule_pdb(\"mymol.pdb\", labels, coords)\n")
        outf.write("scale_factors = %r\n" % scale_factors)
        outf.write("radii_angstrom = get_vdw_radii_angstrom(psi4act_root / 'data' / %r)\n" % radii_file)
        outf.write("all_shell_points = []\n")
        outf.write("for distance in scale_factors:\n")
        outf.write("    folder = \"vdW_{0}\".format(distance)\n")
        outf.write("    surface_tag = int(distance*10)\n")
        outf.write("    surfpdb = \"surface_%d.pdb\" % surface_tag\n")
        outf.write("    surfacedat = \"surface_%d.dat\" % surface_tag\n")
        outf.write("    areaxvg = \"area_%g.xvg\" % distance\n")
        outf.write("    shell_points, candidate_counts, kept_counts, thinning_rejected, scaled_radii = generate_shell_points(\n")
        outf.write("        symbols=labels,\n")
        outf.write("        coords=coords,\n")
        outf.write("        base_radii=radii_angstrom,\n")
        outf.write("        scale_factor=distance,\n")
        outf.write("        point_density=%g,\n" % self.point_density)
        outf.write("        min_point_distance=%g,\n" % self.min_point_distance)
        outf.write("    )\n")
        outf.write("    area_angstrom2 = estimate_shell_area_angstrom2(\n")
        outf.write("        scaled_radii=scaled_radii,\n")
        outf.write("        candidate_counts=candidate_counts,\n")
        outf.write("        kept_counts=kept_counts,\n")
        outf.write("    )\n")
        outf.write("    os.makedirs(folder, exist_ok=True)\n")
        outf.write("    write_surface_pdb(os.path.join(folder, surfpdb), shell_points)\n")
        outf.write("    write_xyz_points(os.path.join(folder, surfacedat), shell_points)\n")
        outf.write("    write_molecule_pdb(os.path.join(folder, \"mymol.pdb\"), labels, coords)\n")
        outf.write("    write_scaled_vdwradii(os.path.join(folder, \"vdwradii.dat\"), radii_angstrom, distance)\n")
        outf.write("    write_area_xvg(os.path.join(folder, areaxvg), area_angstrom2, distance)\n")
        outf.write("    all_shell_points.extend(shell_points)\n")
        if self.verbose:
            outf.write("    print(\n")
            outf.write("        \"Generated ESP shell %.6g with %d kept points from %d candidates, %d thinning rejections, area %.6f A^2\"\n")
            outf.write("        % (\n")
            outf.write("            distance,\n")
            outf.write("            len(shell_points),\n")
            outf.write("            sum(candidate_counts),\n")
            outf.write("            thinning_rejected,\n")
            outf.write("            area_angstrom2,\n")
            outf.write("        )\n")
            outf.write("    )\n")
        outf.write("write_combined_grid(\"grid.dat\", coords, all_shell_points)\n")

    def write_esp_input(self, outf, labels:list):
        if self.fixed_geometry:
            self.write_esp_grid_generation(outf, labels, "geom")
            if self.method.strip() == "MP2":
                outf.write("mydict[\"energies\"][\"energy\"], wfn = psi4.properties(\"MP2\", molecule=geom, properties_origin=[\"NUCLEAR_CHARGE\"], properties=[\"GRID_ESP\", \"DIPOLE\", \"QUADRUPOLE\"], return_wfn=True)\n")
                outf.write("with open(\"grid_esp.dat\", \"w\") as espout:\n")
                outf.write("    for val in wfn.oeprop.Vvals():\n")
                outf.write("        espout.write(\"%20.15f\\n\" % val)\n")
            elif not self.method.strip() in [ "ccsd(t)" ]:
                outf.write("mydict[\"energies\"][\"energy\"], wfn = psi4.energy(\"%s\", molecule=geom, properties_origin=[\"NUCLEAR_CHARGE\"], properties=[\"GRID_ESP\", \"DIPOLE_POLARIZABILITIES\"], return_wfn=True)\n" % self.method)
                outf.write("mydict[\"polar\"] = psi4.properties(\"%s\", molecule=geom, properties=[\"DIPOLE_POLARIZABILITIES\"])\n" % self.method)
            else:
                outf.write("mydict[\"energies\"][\"energy\"], wfn = psi4.energy(\"%s\", molecule=geom, properties_origin=[\"NUCLEAR_CHARGE\"], properties=[\"GRID_ESP\"], return_wfn=True)\n" % self.method)
        elif self.method.strip() == "MP2":
            outf.write("_, opt_wfn = psi4.optimize(\"%s\", molecule=geom, return_wfn=True)\n" % self.method)
            self.write_esp_grid_generation(outf, labels, "opt_wfn.molecule()")
            outf.write("mydict[\"energies\"][\"energy\"], wfn = psi4.properties(\"MP2\", molecule=opt_wfn.molecule(), properties_origin=[\"NUCLEAR_CHARGE\"], properties=[\"GRID_ESP\", \"DIPOLE\", \"QUADRUPOLE\"], return_wfn=True)\n")
            outf.write("with open(\"grid_esp.dat\", \"w\") as espout:\n")
            outf.write("    for val in wfn.oeprop.Vvals():\n")
            outf.write("        espout.write(\"%20.15f\\n\" % val)\n")
        elif not self.method.strip() in [ "ccsd(t)" ]:
            outf.write("_, opt_wfn = psi4.optimize(\"%s\", molecule=geom, return_wfn=True)\n" % self.method)
            self.write_esp_grid_generation(outf, labels, "opt_wfn.molecule()")
            outf.write("mydict[\"energies\"][\"energy\"], wfn = psi4.energy(\"%s\", molecule=opt_wfn.molecule(), properties_origin=[\"NUCLEAR_CHARGE\"], properties=[\"GRID_ESP\", \"DIPOLE_POLARIZABILITIES\"], return_wfn=True)\n" % self.method)
            outf.write("mydict[\"polar\"] = psi4.properties(\"%s\", properties=[\"DIPOLE_POLARIZABILITIES\"])\n" % self.method)
        else:
            outf.write("_, opt_wfn = psi4.optimize(\"%s\", molecule=geom, return_wfn=True)\n" % self.method)
            self.write_esp_grid_generation(outf, labels, "opt_wfn.molecule()")
            outf.write("mydict[\"energies\"][\"energy\"], wfn = psi4.energy(\"%s\", molecule=opt_wfn.molecule(), properties_origin=[\"NUCLEAR_CHARGE\"], properties=[\"GRID_ESP\"], return_wfn=True)\n" % self.method)
        outf.write("geom = geom_arr\n")
        if self.method.strip() != "MP2":
            outf.write("oeprops = psi4.core.OEProp(wfn)\n")
            outf.write("oeprops.add(\"GRID_ESP\")\n")
            outf.write("oeprops.add(\"MULTIPOLE(4)\")\n")
            outf.write("oeprops.compute()\n")
        outf.write("psi4.core.print_variables()\n")
        
    def write_esp_output(self, outf):
        outf.write("    compvars = [ \"XX\", \"XY\", \"XZ\", \"YY\", \"YZ\", \"ZZ\" ]\n")
        outf.write("    qvars = [ \"X\", \"Y\", \"Z\" ]\n")
        outf.write("    mydict[\"dipole\"] = {}\n")
        outf.write("    mydict[\"quadrupole\"] = {}\n")
        if self.method.strip() == "MP2":
            outf.write("    dip = np.asarray(psi4.variable(\"MP2 DIPOLE\")).reshape(-1)\n")
            outf.write("    quad = np.asarray(psi4.variable(\"MP2 QUADRUPOLE\")).reshape(-1)\n")
            outf.write("    for m in range(3):\n")
            outf.write("        dm = dip[m]\n")
            outf.write("        result.write(\"DIPOLE %s %10g\\n\" % ( qvars[m], dm ))\n")
            outf.write("        mydict[\"dipole\"][qvars[m]] = dm\n")
            outf.write("    qindex = 0\n")
            outf.write("    for m in range(3):\n")
            outf.write("        for n in range(m,3):\n")
            outf.write("            qmn = quad[qindex]\n")
            outf.write("            result.write(\"QUADRUPOLE %s %g\\n\" % ( compvars[qindex], qmn ))\n")
            outf.write("            mydict[\"quadrupole\"][compvars[qindex]] = qmn\n")
            outf.write("            qindex += 1\n")
        else:
            outf.write("    wfnvars = wfn.variables(\"DIPOLE\")\n")
            outf.write("    dip = wfnvars[\"DIPOLE\"]\n")
            outf.write("    for m in range(3):\n")
            outf.write("        dm = dip[m]\n")
            outf.write("        result.write(\"DIPOLE %s %10g\\n\" % ( qvars[m], dm ))\n")
            outf.write("        mydict[\"dipole\"][qvars[m]] = dm\n")
            outf.write("    quad = wfnvars[\"QUADRUPOLE\"]\n")
            outf.write("    qindex = 0\n")
            outf.write("    for m in range(3):\n")
            outf.write("        for n in range(m,3):\n")
            outf.write("            qmn = quad[m][n]\n")
            outf.write("            result.write(\"QUADRUPOLE %s %g\\n\" % ( compvars[qindex], qmn ))\n")
            outf.write("            mydict[\"quadrupole\"][compvars[qindex]] = qmn\n")
            outf.write("            qindex += 1\n")
        if self.method.strip() != "MP2":
            outf.write("    for comp in compvars:\n")
            outf.write("        pvar    = \"DIPOLE POLARIZABILITY \" + comp\n")
            outf.write("        result.write(\"%s %s\\n\" % ( pvar, str(psi4.variable(pvar))))\n")
        else:
            outf.write("    new_geometry = \"\\n symmetry c1\" + geometry\n")
            outf.write("    new_geom = psi4.geometry(new_geometry)\n")
            outf.write("    polarizabilities = calculate_polarizabilities()\n")
            outf.write("    qindex = 0\n")
            outf.write("    mydict[\"alpha\"] = {}\n")
            outf.write("    for i in range(3):\n")
            outf.write("        for j in range(i,3):\n")
            outf.write("            alphaij = polarizabilities[i][j]\n")
            outf.write("            result.write(\"DIPOLE POLARIZABILITY %s %g\\n\" % ( compvars[qindex], alphaij ))\n")
            outf.write("            mydict[\"alpha\"][compvars[qindex]] = alphaij\n")
            outf.write("            qindex += 1\n")

    def dimer_geometry_lines(self, q1:int, m1:int, label1:list, xyz1ori:list,
                             q2:int, m2:int, label2:list, xyz2ori:list)->list:
        '''The lines of the geometry in the input script of a dimer.'''
        lines = [ " %d %d" % (q1, m1) ]
        for i in range(len(label1)):
            lines.append(" %s %s %s %s" % ( label1[i], xyz1ori[i][0],
                                            xyz1ori[i][1], xyz1ori[i][2] ))
        lines.append(" --")
        lines.append(" %d %d" % (q2, m2))
        for i in range(len(label2)):
            lines.append(" %s %s %s %s" % ( label2[i], xyz2ori[i][0],
                                            xyz2ori[i][1], xyz2ori[i][2] ))
        if self.esp:
            # See https://github.com/psi4/psi4/issues/2964
            lines += [ " noreorient", " nocom" ]
        return lines

    def write_dimer_input(self, myname:str, remark:str,
                          q1:int, m1:int, label1:list, xyz1ori:list,
                          q2:int, m2:int, label2:list, xyz2ori:list)->str:
        remark = Path(remark).name if remark else ""
        myjob = myname + ".py"
        with open(myjob, "w") as outf:
            outfile = myname + ".log"
            self.write_job_header(outf, outfile, max(m1, m2))
            extrabasis = {}
            for label in label1 + label2:
                if self.basis in special_basis and label in special_basis[self.basis]:
                    extrabasis[label] = 1
            outf.write("geometry= \"\"\"\n")
            for line in self.dimer_geometry_lines(q1, m1, label1, xyz1ori,
                                                  q2, m2, label2, xyz2ori):
                outf.write(line + "\n")
            outf.write("\"\"\"\n")
            outf.write("geom = psi4.geometry(geometry)\n")
            outf.write("psi4.basis_helper(\"\"\"\n")
            outf.write("assign %s\n" % self.basis)
            for eb in extrabasis.keys():
                outf.write("assign %s %s\n" % ( eb, special_basis[self.basis][eb] ))
                shutil.copy(("%s/basis/%s.gbs" % (self.root, special_basis[basis][eb])), ".")
            outf.write("\"\"\")\n")
            useSAPT = method.find("sapt") >= 0
            outf.write("forces = None\n")
            outf.write("mydict = {}\n")
            outf.write("mydict[\"energies\"] = {}\n")
            if len(remark) > 0:
                outf.write("mydict[\"remark\"] = %r\n" % remark)
            saptENER = {}
            if useSAPT:
                outf.write("mydict[\"energies\"][\"energy\"] = psi4.energy(\"%s\")\n" % self.method)
                saptENER = { "Electrostatics": 'SAPT ELST ENERGY',
                             "Exchange": 'SAPT EXCH ENERGY',
                             "Induction": 'SAPT IND ENERGY',
                             "Dispersion": 'SAPT DISP ENERGY',
                             "InteractionEnergy": 'SAPT TOTAL ENERGY' }
                for enm,esapt in saptENER.items():
                    outf.write("mydict[\"energies\"][\"%s\"] = psi4.variable('%s')\n" % ( enm, esapt))

            elif self.esp:
                self.write_esp_input(outf, label1 + label2)
            elif self.optimize:
                outf.write("try:\n")
                outf.write("    mydict[\"energies\"][\"energy\"], wfn = psi4.gradient(\"%s\", molecule=geom, return_wfn=True)\n" % self.method)
                outf.write("    geom = np.asarray(wfn.molecule().geometry())\n")
                output = myname + ".xyz"
                outf.write("    with open(\"%s\", \"w\") as result:\n" % output)
                labels = label1+label2
                outf.write("        result.write(\"%5d\\n\")\n" % (len(labels)))
                outf.write("        dist = %f*((geom[0][0]-geom[1][0])**2 + (geom[0][1]-geom[1][1])**2 + (geom[0][2]-geom[1][2])**2 )**0.5\n" % BOHR)
                outf.write("        result.write(\"%12.8f  %12.8f\\n\" % ( mydict[\"energies\"][\"energy\"], dist))\n")
                for i in range(len(labels)):
                    outf.write("        xyz = [ geom[%d][0]*%f, geom[%d][1]*%f, geom[%d][2]*%f ]\n" %
                               ( i, BOHR, i, BOHR, i, BOHR ))
                    outf.write("        result.write(\"%5s  %%12.8f  %%12.8f  %%12.8f\\n\" %% (xyz[0], xyz[1], xyz[2]))\n" % (labels[i]))
                outf.write("except psi4.ConvergenceError:\n")
                outf.write("    print(\"Did not converge\\n\")\n")
                if self.frequency:
                    outf.write("mydict[\"freq_en\"], mydict[\"freq_wfn\"] = psi4.frequency(\"%s/%s\", molecule=geom, return_wfn=True, dertype='gradient')\n" % (self.method, basis))

            else:
                outf.write("grad, wfn = psi4.gradient(\"%s\", molecule=geom, return_wfn=True" % self.method)
                if len(extrabasis.keys()) > 0 or self.method.find("ccsd") >= 0:
                    outf.write(", dertype=0")
                outf.write(")\n")
                outf.write("mydict[\"energies\"][\"energy\"] = wfn.energy()\n")
                outf.write("forces    = grad.to_array()\n")
            if not self.optimize:
                if self.frequency:
                    outf.write("psi4.driver.gradient(\"%s/%s\", return_wfn=True)\n" % (self.method, basis))
                    outf.write("freq_en, freq_wfn = psi4.frequency(\"%s/%s\", molecule=geom, return_wfn=True, dertype='gradient')\n" % (self.method, basis))
                output = myname + ".out"
                outf.write("with open(\"%s\", \"w\") as result:\n" % output)
                outf.write("    result.write(\"%5d\\n\")\n" % (len(label1)))
                if self.esp:
                    for i in range(len(label1)):
                        outf.write("    xyz = [ geom[%d][0]*%f, geom[%d][1]*%f, geom[%d][2]*%f ]\n" %
                                   (i, BOHR, i, BOHR, i, BOHR))
                        outf.write("    result.write(\" %s %%12.8f %%12.8f %%12.8f\\n\" %% (xyz[0], xyz[1], xyz[2]))\n" %
                                   label1[i])
                else:
                    for i in range(len(label1)):
                        outf.write("    result.write(\" %s %s %s %s\\n\")\n" % ( label1[i], xyz1ori[i][0],
                                                                                 xyz1ori[i][1], xyz1ori[i][2] ))
                outf.write("    result.write(\"%5d\\n\")\n" % (len(label2)))
                if self.esp:
                    for i in range(len(label2)):
                        ii = i + len(label1)
                        outf.write("    xyz = [ geom[%d][0]*%f, geom[%d][1]*%f, geom[%d][2]*%f ]\n" %
                                   (ii, BOHR, ii, BOHR, ii, BOHR))
                        outf.write("    result.write(\" %s %%12.8f %%12.8f %%12.8f\\n\" %% (xyz[0], xyz[1], xyz[2]))\n" %
                                   label2[i])
                else:
                    for i in range(len(label2)):
                        outf.write("    result.write(\" %s %s %s %s\\n\")\n" % ( label2[i], xyz2ori[i][0],
                                                                                 xyz2ori[i][1], xyz2ori[i][2] ))
                if remark:
                    outf.write("    result.write(\"Energy %12.8f %s\\n\" % (mydict[\"energies\"][\"energy\"], mydict[\"remark\"]))\n")
                else:
                    outf.write("    result.write(\"Energy %12.8f\\n\" % mydict[\"energies\"][\"energy\"])\n")
                if self.esp:
                    self.write_esp_output(outf)
                outf.write("    if None != forces and None != forces.all():\n")
                outf.write("        for f in forces:\n")
                outf.write("            result.write(\"%12.8f  %12.8f  %12.8f\\n\" % (f[0], f[1], f[2]))\n")

        return myjob

    def create_grid(self, labels:list, coords:list):
        pdb_file = "mymol.pdb"
        write_molecule_pdb(pdb_file, labels, coords)

        scale_factors = [self.vdw0 + self.dlayer*i for i in range(self.nlayer)]
        radii_angstrom = get_vdw_radii_angstrom(self.get_vdwradii_path())
        missing = sorted({label for label in labels if label not in radii_angstrom})
        if missing:
            sys.exit("Missing vdW radii for: %s" % ", ".join(missing))

        all_shell_points = []
        for distance in scale_factors:
            folder = "vdW_{0}".format(distance)
            surface_tag = int(distance*10)
            surfpdb = "surface_%d.pdb" % surface_tag
            surfacedat = "surface_%d.dat" % surface_tag
            areaxvg = "area_%g.xvg" % distance
            shell_points, candidate_counts, kept_counts, thinning_rejected, scaled_radii = generate_shell_points(
                symbols=labels,
                coords=coords,
                base_radii=radii_angstrom,
                scale_factor=distance,
                point_density=self.point_density,
                min_point_distance=self.min_point_distance,
            )
            area_angstrom2 = estimate_shell_area_angstrom2(
                scaled_radii=scaled_radii,
                candidate_counts=candidate_counts,
                kept_counts=kept_counts,
            )
            os.makedirs(folder, exist_ok=True)
            write_surface_pdb(os.path.join(folder, surfpdb), shell_points)
            write_xyz_points(os.path.join(folder, surfacedat), shell_points)
            write_molecule_pdb(os.path.join(folder, "mymol.pdb"), labels, coords)
            write_scaled_vdwradii(os.path.join(folder, "vdwradii.dat"), radii_angstrom, distance)
            write_area_xvg(os.path.join(folder, areaxvg), area_angstrom2, distance)
            all_shell_points.extend(shell_points)
            if self.verbose:
                print(
                    "Generated ESP shell %.6g with %d kept points from %d candidates, %d thinning rejections, area %.6f A^2"
                    % (
                        distance,
                        len(shell_points),
                        sum(candidate_counts),
                        thinning_rejected,
                        area_angstrom2,
                    )
                )

        write_combined_grid("grid.dat", coords, all_shell_points)

    def geometry_lines(self, q1:int, m1:int, label1:list, xyz1ori:list)->list:
        '''The lines of the geometry in the input script of a monomer.'''
        lines = [ " %d %d" % (q1, m1) ]
        for i in range(len(label1)):
            lines.append(" %s %s %s %s" % ( label1[i], xyz1ori[i][0],
                                            xyz1ori[i][1], xyz1ori[i][2] ))
        if self.esp:
            # See https://github.com/psi4/psi4/issues/2964
            lines += [ " noreorient", " nocom", " symmetry c1" ]
        return lines

    def write_monomer_input(self, myname:str, q1:int, m1:int, label1:list, xyz1ori:list,
                            jobname:str=None)->str:
        if not label1 or len(label1) == 0:
            print("Incorrect input to write_monomer_input")
            return None
        myjob = myname + ".py"
        with open(myjob, "w") as outf:
            outfile = myname + ".log"
            self.write_job_header(outf, outfile, m1, jobname)
            extrabasis = {}
            outf.write("geometry= \"\"\"\n")
            for line in self.geometry_lines(q1, m1, label1, xyz1ori):
                outf.write(line + "\n")
            outf.write("\"\"\"\n")
            for i in range(len(label1)):
                if basis in special_basis and label1[i] in special_basis[basis]:
                    extrabasis[label1[i]] = 1
                    shutil.copy(("%s/basis/%s.gbs" % (self.root, special_basis[basis][label1[i]])), ".")
            outf.write("geom = psi4.geometry(geometry)\n")
            outf.write("mydict = {}\n")
            outf.write("mydict[\"energies\"] = {}\n")
            outf.write("psi4.basis_helper(\"\"\"\n")
            outf.write("assign %s\n" % basis)
            numeric = False
            for eb in extrabasis.keys():
                outf.write("assign %s %s\n" % ( eb, special_basis[basis][eb] ))
                numeric = True
            outf.write("\"\"\")\n")
            outf.write("forces = None\n")
            if self.esp:
                self.write_esp_input(outf, label1)
            elif self.optimize:
                outf.write("mydict[\"energies\"][\"energy\"], wfn = psi4.optimize(\"%s\", molecule=geom, return_wfn=True)\n" % self.method)
                outf.write("geom = np.asarray(wfn.molecule().geometry())\n")
                if self.frequency:
                    outf.write("psi4.frequency(\"%s\")\n" % self.method)
                # After optimization write output xyz file for later processing
                output = myname + "-output.xyz"
                outf.write("with open(\"%s\", \"w\") as result:\n" % output)
                outf.write("    result.write(\"%5d\\n\")\n" % (len(label1)))
                if len(label1) == 2:
                    outf.write("    dist = %f*((geom[0][0]-geom[1][0])**2 + (geom[0][1]-geom[1][1])**2 + (geom[0][2]-geom[1][2])**2 )**0.5\n" % BOHR)
                    outf.write("    result.write(\"%12.8f  %12.8f\\n\" % ( mydict[\"energies\"][\"energy\"], dist))\n")
                else:
                    outf.write("    result.write(\"%12.8f\\n\" % ( mydict[\"energies\"][\"energy\"]))\n")
                for i in range(len(label1)):
                    outf.write("    xyz = []\n")

                    for m in range(3):
                        outf.write("    xyz.append(geom[%d][%d]*%f)\n" % ( i, m, BOHR ))
                    outf.write("    result.write(\"%5s  %%12.8f  %%12.8f  %%12.8f\\n\" %% (xyz[0], xyz[1], xyz[2]))\n" % (label1[i] ))
            else:
                outf.write("grad, wfn = psi4.gradient(\"%s\", molecule=geom, return_wfn=True" % method)
                if numeric:
                    outf.write(", dertype=0")
                outf.write(")\n")
                outf.write("mydict[\"energies\"][\"energy\"]    = wfn.energy()\n")
                outf.write("forces    = grad.to_array()\n")
            if not self.optimize:
                output = myname + ".out"
                outf.write("with open(\"%s\", \"w\") as result:\n" % output)
                outf.write("    result.write(\"%5d\\n\")\n" % (len(label1)))
                if self.esp:
                    for i in range(len(label1)):
                        outf.write("    xyz = [ geom[%d][0]*%f, geom[%d][1]*%f, geom[%d][2]*%f ]\n" %
                                   (i, BOHR, i, BOHR, i, BOHR))
                        outf.write("    result.write(\" %s %%12.8f %%12.8f %%12.8f\\n\" %% (xyz[0], xyz[1], xyz[2]))\n" %
                                   label1[i])
                else:
                    for i in range(len(label1)):
                        outf.write("    result.write(\" %s %s %s %s\\n\")\n" % ( label1[i], xyz1ori[i][0],
                                                                                 xyz1ori[i][1], xyz1ori[i][2] ))
                outf.write("    result.write(\"Energy %12.8f\\n\" % ( mydict[\"energies\"][\"energy\"] ) )\n")
                outf.write("    polstr = \"\"\n")
                if self.esp:
                    self.write_esp_output(outf)

        return myjob
    
    def get_dist_fractions(self, mindist:float, maxdist:float, ndist:int)->list:
        df = []
        for idist in range(ndist):
            if ndist > 1:
                df.append((mindist + (idist*(maxdist-mindist))/(ndist-1)))
            else:
                df.append(0)
        return df

    def run_one_dimer(self, dimer, userfile:str, vdwdict:dict):
        ndist    = args.ndist
        if len(userfile) > 0:
            norient = 0
        else:
            norient  = args.norient
        ncores   = args.ncores
        if norient == 0:
            label1, xyz1, label2, xyz2 = get_monomers(self.root, userfile, dimer["mon1"], dimer["nat1"], dimer["mon2"], dimer["nat2"])
            if None == label1 or None == label2:
                print("Cannot find monomer information for %s or %s" % (dimer["mon1"], dimer["mon2"])) 
                return
        else:
            label1, xyz1 = get_compound(self.compounds_dir(), dimer["mon1"], elements.atomprops)
            label2, xyz2 = get_compound(self.compounds_dir(), dimer["mon2"], elements.atomprops)
        if not xyz1 or not label1 or 0 == len(xyz1) or len(label1) != len(xyz1):
            print("Could not find coordinates for %s" % ( dimer["mon1"] ))
            return
        if not xyz2 or not label2 or 0 == len(xyz2) or len(label2) != len(xyz2):
            print("Could not find coordinates for %s" % ( dimer["mon2"] ))
            return
        com1, com2 = compute_coms(xyz1, xyz2)
        mindist = args.mindist # Angstrom or fraction
        maxdist = args.maxdist # id.
        idir    = 200
        mydir   = ( "%s#%s" % ( dimer["mon1"], dimer["mon2"] ))
        mydir2  = ( "%s#%s" % ( dimer["mon2"], dimer["mon1"] ))
        if os.path.exists(mydir2) and not os.path.exists(mydir):
            mydir = mydir2
        os.makedirs(mydir, exist_ok=True)
        curdir = os.getcwd()
        os.chdir(mydir)
        if self.verbose:
            print("There are %d orientations and %d distances for %s" % ( norient, ndist, mydir ))
            
        delta = 0.02
        maxorient = norient
        df = self.get_dist_fractions(mindist, maxdist, ndist)
        if 0 == norient:
            xyz1ori0 = xyz1[:]
            xyz2ori0 = xyz2[:]
            ori_dist, dist_vec, ij = compute_mindist(xyz1ori0, xyz2ori0)
            print(dist_vec)
            if ori_dist == 0:
                sys.exit("Distance between monomers is zero, check your input in %s" % ( os.getcwd()) )
                return
            # Loop over distances
            xyz1ori = xyz1ori0[:]
            for dist_frac in df:
                xyz2ori = copy.deepcopy(xyz2ori0)
                for i in range(len(xyz2)):
                    for m in range(3):
                        xyz2ori[i][m] = xyz2ori0[i][m] + dist_frac*dist_vec[m]/ori_dist
                # print("dist_frac %f dist %f xyz2ori %f xyz2ori0 %f" % ( dist_frac, xyz2ori[0][2]-xyz1ori[0][2], xyz2ori[0][2], xyz2ori0[0][2] ))
                # Make directory
                idir, my_idir = next_idir(idir)
                os.makedirs(my_idir, exist_ok=False)
                os.chdir(my_idir)
                myjob = self.write_dimer_input(my_idir, userfile,
                                               dimer["q1"], dimer["m1"], label1, xyz1ori,
                                               dimer["q2"], dimer["m2"], label2, xyz2ori)
                self.run_one_job(myjob)
                                  
                os.chdir("..")
                idir += 1
            
        else:
            # Loop over orientations
            for iorient in range(norient):
                # Put both compounds on the origin
                xyz1com  = subtract_com(xyz1, com1)
                xyz2com  = subtract_com(xyz2, com2)
                xyz1ori0 = orient(label1, xyz1com, *random_angles())
                xyz2ori0 = orient(label2, xyz2com, *random_angles())
                dist_vec = [ 0, 0, 1 ]
                
                # Loop over distances
                for dist_frac in df:
                    # Make directory
                    idir, my_idir = next_idir(idir)
                    os.makedirs(my_idir, exist_ok=False)
                    os.chdir(my_idir)
                    xyz1ori = copy.deepcopy(xyz1ori0)
                    xyz2ori = copy.deepcopy(xyz2ori0)

                    if args.absdist:
                        for i in range(len(xyz2ori)):
                            xyz2ori[i][2] = xyz2ori0[i][2] + dist_frac
                        if self.verbose:
                            print(f"xyz1ori {xyz1ori} xyz2ori {xyz2ori} xyz2ori0 {xyz2ori0}")
                    else:
                        rel_dist = 0
                        while rel_dist < dist_frac:
                            # Shift all atoms in compound 2 by delta in the Z direction
                            for m in range(len(xyz2ori)):
                                xyz2ori[m][2] += delta
                            # Compute relative distance between the compounds
                            new_ori_dist, new_dist_vec, new_ij = compute_mindist(xyz1ori, xyz2ori)
                            # Need to convert to Angstrom here
                            vdw_sum  = 10*(vdwdict[label1[new_ij[0]]] + vdwdict[label2[new_ij[1]]])
                            rel_dist = math.sqrt(new_dist_vec[0]**2+new_dist_vec[1]**2+new_dist_vec[2]**2)/vdw_sum
                            if self.verbose:
                                print("new_ori_dist %g vdw_sum %g rel_dist %g dist_frac %g" % ( new_ori_dist, vdw_sum, rel_dist, dist_frac ))

                    if self.verbose:
                        print("dist_frac %f dist %f xyz2ori %f xyz2ori0 %f" %
                              ( dist_frac, xyz2ori[0][2]-xyz1ori[0][2], xyz2ori[0][2], xyz2ori0[0][2] ))
                    myjob = self.write_dimer_input(my_idir, userfile,
                                                   dimer["q1"], dimer["m1"], label1, xyz1ori,
                                                   dimer["q2"], dimer["m2"], label2, xyz2ori)
                    self.run_one_job(myjob)
                                  
                    os.chdir("..")
                    idir += 1
        os.chdir(curdir)
    
    def sobol_jobname(self, pair:str)->str:
        '''The name in the queue of the job with the Sobol structures of a
        dimer. With -chunk the number of the part is added to it.'''
        return "%s-dimer-sobol-%s" % ( self.lot(), pair.replace("#", "_") )

    def sobol_jobs_queued(self, pair:str)->bool:
        '''Whether a job with Sobol structures of this dimer is in the
        queue, the whole series or a part of it.'''
        jobname = self.sobol_jobname(pair)
        if self.in_queue(jobname):
            return True
        part = re.compile(re.escape(jobname) + r"-\d\d\d$")
        return any([ part.match(name) for name in self.queued or [] ])

    def run_sobol_dimer(self, dimer, vdwdict:dict):
        '''Calculations for structures of a dimer from a Sobol sequence
        (-sobol), of which those that differ most are selected (-select),
        see dimer_sampling.py. With -conf the Sobol point also tells
        which conformation of each compound a structure is made of. The
        structure with rank i in the selection
        goes into directory i, as 0000, 0001 and so on. The calculations
        are run one after the other by one job, the series script, or with
        -chunk by one job for each part of the directories. Calculations
        that have finished are skipped, so that calling this again
        continues a series that was stopped, and a larger -select adds
        structures.'''
        ds     = sobol_module()
        pair   = dimer["pair"]
        # For each of the two compounds the elements, the names and the
        # coordinates of its conformations (one without -conf), and the
        # radii of the atoms
        labels = []
        names  = []
        coords = []
        radii  = []
        for mon in [ dimer["mon1"], dimer["mon2"] ]:
            confs = []
            if self.confdir is not None:
                confs = self.conformations(mon)
                if len(confs) == 0:
                    return
            if self.confdir is None or self.minimized:
                # The minimized structure, with -minimized as the first
                # conformation unless it is one of them already
                label, xyz = get_compound(self.compounds_dir(), mon, elements.atomprops)
                if not label or not xyz or len(label) != len(xyz):
                    print("Could not find coordinates for %s" % mon)
                    return
                if not rounded_coords(xyz) in [ rounded_coords(conf[2]) for conf in confs ]:
                    confs = [ ( mon, label, xyz ) ] + confs
            label = confs[0][1]
            for confname, conflabel, xyz in confs:
                if conflabel != label or len(xyz) != len(label) or len(label) == 0:
                    print("%s: the conformations of %s do not all have the same atoms in the same order, see %s" %
                          ( pair, mon, confname ))
                    return
            missing = sorted(set([ ll for ll in label if not ll in vdwdict ]))
            if len(missing) > 0:
                print("%s: no Van der Waals radius for %s in %s" %
                      ( pair, ", ".join(missing), self.get_vdwradii_path() ))
                return
            labels.append(label)
            names.append([ conf[0] for conf in confs ])
            coords.append([ rounded_coords(conf[2]) for conf in confs ])
            # From nm to Angstrom
            radii.append([ 10*vdwdict[ll] for ll in label ])
        flags = { "sobol": self.sobol, "mindist": self.mindist,
                  "maxdist": self.maxdist, "conformations": self.confdir is not None,
                  # Without -conf there are none but the minimized ones,
                  # with or without the flag
                  "minimized": self.minimized and self.confdir is not None,
                  "structures": structures_checksum(labels, coords),
                  "symmetry": self.symmetry }
        # The directory may have been made in another way
        jsonfile = os.path.join(pair, "sobol.json")
        oldflags = read_sobol_flags(jsonfile)
        if oldflags is not None:
            changed = []
            for ff in sobol_flags:
                old = oldflags.get(ff, sobol_before.get(ff))
                if old == flags[ff]:
                    continue
                if ff == "structures" and not ff in oldflags:
                    # Written before there was a checksum
                    continue
                if ff == "symmetry":
                    changed.append("%s the symmetry of the compounds, see -nosym" %
                                   ( "with" if old else "without" ))
                elif ff == "structures":
                    changed.append("other structures of the compounds")
                else:
                    changed.append("%s %s instead of %s" % ( ff, old, flags[ff] ))
            if len(changed) > 0:
                print("%s: the structures in %s were made in another way (%s), which gives other structures for the same directories. It is left alone: use the same flags and structures, or move the directory away to start anew." %
                      ( pair, os.path.join(os.getcwd(), pair), ", ".join(changed) ))
                return
            if oldflags.get("chunk", 0) != self.chunk and self.sobol_jobs_queued(pair):
                print("%s: there are jobs in the queue that were made with -chunk %s. Nothing is done until these have finished, since with another -chunk the same calculation could run twice." %
                      ( pair, oldflags.get("chunk", 0) ))
                return
        try:
            cand = ds.candidates(coords[0], radii[0], coords[1], radii[1],
                                 self.sobol, self.mindist, self.maxdist)
        except ValueError as err:
            print("%s: %s" % ( pair, str(err) ))
            return
        # Structures that differ in the numbering of equivalent atoms
        # only are the same for the selection: the symmetry operations
        # of each conformation, and the exchange of two molecules of
        # one compound
        symmetry = None
        norders  = 1
        if self.symmetry:
            perms    = [ [ ds.symmetries(labels[m], conf) for conf in coords[m] ] for m in [ 0, 1 ] ]
            exchange = dimer["mon1"] == dimer["mon2"]
            symmetry = ( cand["conf1"], cand["conf2"], perms[0], perms[1], exchange )
            norders  = ( max([ len(pp) for pp in perms[0] ])*max([ len(pp) for pp in perms[1] ])*
                         ( 2 if exchange else 1 ) )
            if norders > ds.MAX_IMAGES:
                print("%s: %d ways to number the atoms, more than the %d that are compared. The symmetry operations of the compounds are not used for those structures." %
                      ( pair, norders, ds.MAX_IMAGES ))
        try:
            order, insert = ds.select(cand["xyz1"], cand["xyz2"], self.select, symmetry)
        except ValueError as err:
            # Fewer different structures than asked for: take them all
            order, insert = ds.select(cand["xyz1"], cand["xyz2"], None, symmetry)
            print("%s: %s, all of them are used" % ( pair, str(err) ))
        if len(order) == 0:
            print("%s: no structures, the compounds do not come as close as asked for" % pair)
            return
        if len(order) > max_sobol:
            print("%s: %d structures, more than the %d there can be. Use -select." %
                  ( pair, len(order), max_sobol ))
            return
        os.makedirs(pair, exist_ok=True)
        curdir = os.getcwd()
        os.chdir(pair)
        flags["chunk"] = self.chunk
        with open("sobol.json", "w") as outf:
            json.dump(flags, outf, indent=2)
            outf.write("\n")
        # What each structure is. A file with more structures, of an
        # earlier run with a larger -select, is kept.
        angles = [ "phi", "theta", "alpha", "beta", "gamma" ]
        nrows  = 0
        if os.path.isfile("sobol.csv"):
            with open("sobol.csv", "r", newline="") as inf:
                nrows = max(0, len(list(csv.reader(inf))) - 1)
        if oldflags is None or nrows <= len(order):
            with open("sobol.csv", "w", newline="") as outf:
                writer = csv.writer(outf)
                header = ( [ "directory", "sobol_index" ] + angles +
                           [ "contact", "shift", "selection_distance" ] )
                if self.confdir is not None:
                    header += [ "conformation1", "conformation2" ]
                writer.writerow(header)
                for rank in range(len(order)):
                    k   = order[rank]
                    row = ( [ "%04d" % rank, cand["index"][k] ] +
                            [ "%.10g" % cand[name][k] for name in angles + [ "contact", "shift" ] ] +
                            [ "%.10g" % insert[rank] ] )
                    if self.confdir is not None:
                        row += [ names[0][cand["conf1"][k]], names[1][cand["conf2"][k]] ]
                    writer.writerow(row)
        todo      = []
        nfinished = 0
        nother    = 0
        for rank in range(len(order)):
            k    = order[rank]
            name = ("%04d" % rank)
            # The first compound is not moved
            xyz1 = coords[0][cand["conf1"][k]]
            xyz2 = rounded_coords(cand["xyz2"][k])
            if os.path.isdir(name):
                # Do not touch a calculation of another structure
                old = script_geometry(os.path.join(name, name + ".py"))
                new = self.dimer_geometry_lines(dimer["q1"], dimer["m1"], labels[0], xyz1,
                                                dimer["q2"], dimer["m2"], labels[1], xyz2)
                if old is not None and old != new:
                    print("Directory %s/%s holds another structure than Sobol point %d, it is left alone" %
                          ( pair, name, cand["index"][k] ))
                    nother += 1
                    continue
                if conformation_finished(name, name, False):
                    nfinished += 1
                    continue
            os.makedirs(name, exist_ok=True)
            os.chdir(name)
            self.write_dimer_input(name, "sobol-%d" % cand["index"][k],
                                   dimer["q1"], dimer["m1"], labels[0], xyz1,
                                   dimer["q2"], dimer["m2"], labels[1], xyz2)
            os.chdir("..")
            todo.append(name)
        msg = ("%s: %d structures out of %d Sobol points, %d finished before, %d to run" %
               ( pair, len(order), self.sobol, nfinished, len(todo) ))
        if self.confdir is not None:
            msg += ", from %d conformations of %s and %d of %s" % (
                len(coords[0]), dimer["mon1"], len(coords[1]), dimer["mon2"] )
            if self.minimized:
                msg += ", the minimized structures included"
        if nother > 0:
            msg += ", %d directories with another structure" % nother
        if norders > 1:
            msg += ". Symmetry: %s%d equivalent ways to number the atoms" % (
                "up to " if self.confdir is not None else "", norders )
        print(msg)
        # One job for all, or one for each part of the directories. A
        # directory is always in the same part, so that a part that is
        # in the queue is not run by another job as well.
        parts = {}
        for name in todo:
            suffix = ""
            if self.chunk > 0:
                suffix = "-%03d" % ( int(name)//self.chunk )
            parts.setdefault(suffix, []).append(name)
        # Series scripts of an earlier run divide the directories in
        # another way, or list calculations that have finished by now
        written = [ "%s-series%s.py" % ( pair, suffix ) for suffix in parts.keys() ]
        for old in glob.glob(glob.escape(pair) + "-series*.py"):
            if not old in written:
                os.remove(old)
        for suffix in sorted(parts.keys()):
            jobname = self.sobol_jobname(pair) + suffix
            series  = self.write_series_script("%s-series%s.py" % ( pair, suffix ), jobname, parts[suffix])
            if self.in_queue(jobname):
                print("Job %s is in the queue already, the series script is not submitted again" % jobname)
            else:
                self.run_one_job(series)
        os.chdir(curdir)

    def opt_dimer(self, dimer, userfile:str, force:bool):
        label1, xyz1, label2, xyz2 = get_monomers(self.root, userfile, dimer["mon1"], dimer["nat1"], dimer["mon2"], dimer["nat2"])
        if None == label1 or None == label2 or not xyz1 or not xyz2:
            print("Could not read dimer file for %s#%s" % ( dimer["mon1"], dimer["mon2"] ))
            return
        if self.verbose:
            print("Will try and optimize dimer %s#%s" % ( dimer["mon1"], dimer["mon2"] ))
        mydir   = ( "%s#%s" % ( dimer["mon1"], dimer["mon2"] ))
        os.makedirs(mydir, exist_ok=True)
        curdir = os.getcwd()
        os.chdir(mydir)
        output = mydir + ".xyz"
        if self.optimize and (force or not os.path.exists(output)):
            myjob = self.write_dimer_input(mydir, "optimization",
                                           dimer["q1"], dimer["m1"], label1, xyz1, 
                                           dimer["q2"], dimer["m2"], label2, xyz2)
            self.run_one_job(myjob)
        elif self.esp:
            idir    = 0
            my_idir = ("%04d" % idir)
            while os.path.isdir(my_idir):
                idir += 1
                my_idir = ("%04d" % idir)
            os.makedirs(my_idir, exist_ok=True)
            os.chdir(my_idir)
            myjob = self.write_dimer_input(mydir, userfile,
                                           dimer["q1"], dimer["m1"], label1, xyz1, 
                                           dimer["q2"], dimer["m2"], label2, xyz2)
            self.run_one_job(myjob)
            os.chdir("..")
            
        os.chdir(curdir)
    
    def run_one_monomer(self, monomer, act_mols):
        if len(monomer.strip()) == 0:
            print("Empty monomer name '%s'" % monomer)
            return
        amol   = act_mols.find_mol(monomer)
        if not amol:
            sys.exit(f"Cannot find {monomer} in alexandria.json")
        charge = amol.charge
        mult   = amol.mult
        curdir = os.getcwd()
        os.makedirs(monomer, exist_ok=True)
        os.chdir(monomer)
        if self.confdir is None:
            # One calculation of the structure in the compounds directory
            label1, xyz1 = get_compound(self.compounds_dir(), monomer, elements.atomprops)
            if label1 and len(label1) > 0:
                self.run_single_monomer(monomer, charge, mult, label1, xyz1)
            else:
                print(f"Problem reading the structure of {monomer}. Got label {label1}")
        else:
            self.run_monomer_series(monomer, charge, mult)
        # Back to where we started before this job
        os.chdir(curdir)

    def run_single_monomer(self, monomer:str, charge:int, mult:int, label1:list, xyz1:list):
        '''One calculation of a monomer, in the current directory
        (the one of the monomer). A calculation of the same structure
        that is there already is not done again when it has finished,
        when it is in a results database (-db), when its job is in the
        queue, or when it started and did not finish and may not be run
        again (see may_retry). If its job never started, for instance
        since the queue did not accept it, it is submitted again.
        Otherwise the calculation goes in a new directory.'''
        geometry = self.geometry_lines(charge, mult, label1, xyz1)
        stored   = {}
        if self.databases:
            stored = self.stored_calcs(self.scandir, monomer)
            for name, old in stored.items():
                if old is None or old == geometry:
                    print("%s: finished before, %s is in the database" % ( monomer, name ))
                    return
        if self.optimize:
            # The structure may be the result of an optimization, put
            # into the compounds directory by update_compounds.py
            where = self.optimization_result(monomer, label1, xyz1)
            if where is not None:
                print("%s: finished before, the structure is the result of the optimization %s" %
                      ( monomer, where ))
                return
        jobname = self.monomer_jobname(monomer)
        for name in index_dirs():
            old = script_geometry(os.path.join(name, name + ".py"))
            finished = (conformation_finished(name, name, self.optimize) or
                        os.path.isfile(os.path.join(name, "results.json")))
            if old is None and not finished:
                # Not a calculation that this can be sure about
                if not self.databases:
                    print("%s: directory %s has no input script; if results_db.py removed its files, give the database with -db" %
                          ( monomer, name ))
                continue
            if old is not None and old != geometry:
                # Another structure, for instance from an older file
                continue
            if finished:
                print("%s: finished before in %s" % ( monomer, name ))
            elif self.in_queue(jobname):
                print("%s: job %s is in the queue already" % ( monomer, jobname ))
            elif calculation_started(name, name) and not self.may_retry(monomer, name):
                pass
            else:
                os.chdir(name)
                # Write it again, the flags may have changed
                myjob = self.write_monomer_input(name, charge, mult, label1, xyz1, jobname)
                if self.run_one_job(myjob) and not self.dryrun:
                    print("%s: submitted %s again" % ( monomer, name ))
                os.chdir("..")
            return
        # A new directory, not one of a calculation in the database
        idir, my_idir = next_idir(0)
        while my_idir in stored:
            idir, my_idir = next_idir(idir + 1)
        os.makedirs(my_idir, exist_ok=False)
        os.chdir(my_idir)
        myjob = self.write_monomer_input(my_idir, charge, mult, label1, xyz1, jobname)
        if self.run_one_job(myjob) and not self.dryrun:
            print("%s: submitted %s" % ( monomer, my_idir ))
        os.chdir("..")

    def optimization_result(self, monomer:str, label1:list, xyz1:list):
        '''The optimization of monomer, in the current directory (the one
        of the monomer) or in a results database (-db), of which the
        optimized structure is this one (elements label1, coordinates
        xyz1), or None. The optimized structure is read from
        index-output.xyz, or else from results.json.'''
        from update_compounds import read_output_xyz, read_results
        readers = { "xyz": read_output_xyz, "results": read_results }
        for name in index_dirs():
            for kind, filename in [ ( "xyz", name + "-output.xyz" ), ( "results", "results.json" ) ]:
                path = os.path.join(name, filename)
                if not os.path.isfile(path):
                    continue
                with open(path, "r") as inf:
                    structure = readers[kind](inf.read())
                if structure is not None:
                    if same_structure(structure[1], structure[2], label1, xyz1):
                        return name
                    break
        if not self.databases:
            return None
        import results_db as rdb
        basis = self.basis + ("-fc" if self.frozen_core else "")
        for path, con, dicts in self.databases:
            try:
                rows = con.execute("SELECT id, idx FROM calc WHERE method = ? AND basis = ? AND calctype = ? AND system = ?",
                                   ( self.method, basis, self.scandir, monomer )).fetchall()
                for calc_id, index in rows:
                    for kind in [ "xyz", "results" ]:
                        name, content = rdb.read_file(con, dicts, calc_id, kind)
                        if content is None:
                            continue
                        structure = readers[kind](content.decode("utf-8", "replace"))
                        if structure is not None:
                            if same_structure(structure[1], structure[2], label1, xyz1):
                                return "%s in the database" % index
                            break
            except (rdb.DBError, sqlite3.Error) as err:
                sys.exit("Cannot read the calculations of %s from %s: %s" % ( monomer, path, str(err) ))
        return None

    def may_retry(self, monomer:str, name:str)->bool:
        '''Whether to run again the calculation in directory name, of
        which the job started and stopped without results. That is done
        at most -retries times, and after the time limit only with more
        -hours, after running out of memory only with more -ncores. The
        files of the attempt are renamed first, e.g. to name.log.1.'''
        script   = os.path.join(name, name + ".py")
        reason   = stop_reason(name)
        attempts = previous_attempts(name, name) + 1
        what     = { "time": "at the time limit", "memory": "out of memory" }.get(reason, "without results")
        if attempts > self.retries:
            print("%s: the calculation in %s stopped %s, %d times; check its files, and delete the directory to run it again" %
                  ( monomer, name, what, attempts ))
            return False
        if reason == "time":
            hours = script_hours(script)
            if hours is not None and self.hours <= hours:
                print("%s: the calculation in %s stopped at the time limit of %d hours, give -hours more than %d to run it again" %
                      ( monomer, name, hours, hours ))
                return False
        if reason == "memory":
            try:
                ncores = int(script_sbatch(script, "-c"))
            except (TypeError, ValueError):
                ncores = None
            if ncores is not None and self.ncores <= ncores:
                print("%s: the calculation in %s ran out of memory with %d cores, give -ncores more than %d to run it again" %
                      ( monomer, name, ncores, ncores ))
                return False
        number = keep_attempt(name, name)
        print("%s: the calculation in %s stopped %s, its files are kept as attempt %d and it is run again" %
              ( monomer, name, what, number ))
        return True

    def monomer_jobname(self, monomer:str)->str:
        '''The name in the queue of the job of a monomer.'''
        return "%s-%s-%s" % ( self.lot(), self.scandir, monomer )

    def stored_calcs(self, calctype:str, system:str)->dict:
        '''The calculations of system in the results databases (-db), for
        the current method and basis set, as a dictionary from the index
        to the geometry lines of the stored input script (None if there
        is no input script).'''
        import results_db as rdb
        basis  = self.basis + ("-fc" if self.frozen_core else "")
        stored = {}
        for path, con, dicts in self.databases:
            try:
                rows = con.execute("SELECT id, idx FROM calc WHERE method = ? AND basis = ? AND calctype = ? AND system = ?",
                                   ( self.method, basis, calctype, system )).fetchall()
                for calc_id, index in rows:
                    if index in stored and stored[index] is not None:
                        continue
                    name, content = rdb.read_file(con, dicts, calc_id, "input")
                    stored[index] = None if content is None else text_geometry(content.decode("utf-8", "replace"))
            except (rdb.DBError, sqlite3.Error) as err:
                sys.exit("Cannot read the calculations of %s from %s: %s" % ( system, path, str(err) ))
        return stored

    def conformations(self, monomer:str)->list:
        '''The conformations of a monomer in the file monomer.sdf in the
        conformation directory, as (name, elements, coordinates) with the
        center of mass at the origin.'''
        filename = os.path.join(self.confdir, monomer + ".sdf")
        if not os.path.isfile(filename):
            print("No conformations for %s: there is no file %s" % ( monomer, filename ))
            return []
        structures = read_sdf_structures(filename)
        for name, label, xyz in structures:
            reset_com(label, xyz, elements.atomprops)
        return structures

    def run_monomer_series(self, monomer:str, charge:int, mult:int):
        '''Calculations for the conformations of a monomer, which are run one
        after the other by one job, the series script. Conformation i (counted
        from zero, in the order of the file with conformations) goes into
        directory i, as 0000, 0001 and so on. Calculations that have finished
        are skipped, so that calling this again continues a series that was
        stopped.'''
        xyzs      = self.conformations(monomer)
        todo      = []
        nfinished = 0
        nother    = 0
        nstored   = 0
        stored    = self.stored_calcs(self.scandir, monomer) if self.databases else {}
        for i in range(len(xyzs)):
            name = ("%04d" % i)
            confname, label1, xyz1 = xyzs[i]
            if name in stored:
                # In a results database: finished, even if the files on
                # disk were removed, unless it is another structure
                if stored[name] is not None and stored[name] != self.geometry_lines(charge, mult, label1, xyz1):
                    print("The calculation %s/%s in the database holds another structure than %s, it is left alone" %
                          ( monomer, name, confname ))
                    nother += 1
                else:
                    nfinished += 1
                    nstored   += 1
                continue
            if os.path.isdir(name):
                # Do not touch a calculation of another structure, for
                # instance one made from an earlier set of conformations.
                old = script_geometry(os.path.join(name, name + ".py"))
                if old is not None and old != self.geometry_lines(charge, mult, label1, xyz1):
                    print("Directory %s/%s holds another structure than %s, it is left alone" %
                          ( monomer, name, confname ))
                    nother += 1
                    continue
                if conformation_finished(name, name, self.optimize):
                    nfinished += 1
                    continue
            os.makedirs(name, exist_ok=True)
            os.chdir(name)
            self.write_monomer_input(name, charge, mult, label1, xyz1)
            os.chdir("..")
            todo.append(name)
        indb = ""
        if self.databases:
            indb = " (%d in the database)" % nstored
        msg = ("%s: %d conformations, %d finished before%s, %d to run" %
               ( monomer, len(xyzs), nfinished, indb, len(todo) ))
        if nother > 0:
            msg += ", %d directories with another structure" % nother
        print(msg)
        if len(todo) == 0:
            return
        jobname = self.monomer_jobname(monomer)
        series  = self.write_series_script(monomer + "-series.py", jobname, todo)
        if self.in_queue(jobname):
            print("Job %s is in the queue already, the series script is not submitted again" % jobname)
        else:
            self.run_one_job(series)

    def write_series_script(self, series:str, jobname:str, names:list)->str:
        '''Write the script that runs the calculations in the directories
        names, one after the other, skipping those that have finished.'''
        with open(series, "w") as outf:
            outf.write("#!/usr/bin/env python3\n")
            self.write_sbatch_header(outf, jobname)
            outf.write('"""Runs the calculations below one after the other. Calculations that have\n')
            outf.write('finished are skipped, so the script can be submitted again to continue a\n')
            outf.write('series that was stopped, for instance by the time limit."""\n')
            outf.write("import os, subprocess, sys\n\n")
            outf.write(inspect.getsource(conformation_finished))
            outf.write("\noptimize   = %s\n" % self.optimize)
            outf.write("written_in = %r\n" % os.getcwd())
            outf.write("names      = [\n")
            for name in names:
                outf.write("    %r,\n" % name)
            outf.write("]\n")
            outf.write(series_body)
        os.chmod(series, 0o755)
        return series

    def in_queue(self, jobname:str)->bool:
        '''Whether a job of the user with this name is waiting or running
        in the Slurm queue. The queue is read once per run.'''
        if self.dryrun or not shutil.which("squeue"):
            return False
        if self.queued is None:
            self.queued = set()
            user = os.environ.get("USER") or os.environ.get("LOGNAME")
            if user:
                result = subprocess.run([ "squeue", "-h", "-u", user, "-o", "%j" ],
                                        capture_output=True, text=True)
                if result.returncode == 0:
                    self.queued = set([ line.strip() for line in result.stdout.splitlines() ])
        return jobname in self.queued
    
    def get_user_pdbfiles(self, template:str)->list:
        if self.userfile_list:
            list_path = Path(self.userfile_list)
            if not list_path.is_absolute():
                list_path = Path(self.root) / list_path
            pdbfiles = []
            with list_path.open() as handle:
                for line in handle:
                    item = line.strip()
                    if not item or item.startswith("#"):
                        continue
                    pdbfile = Path(item)
                    if not pdbfile.is_absolute():
                        pdbfile = Path(self.root) / pdbfile
                    if template in pdbfile.name:
                        pdbfiles.append(str(pdbfile))
            return sorted(pdbfiles)
        return sorted(glob.glob(("%s/user/%s*.pdb" % ( psi4ACT, template ))))

    def run_dimers(self, dimerfile:str, userfiles:bool,
                   vdwdict:dict, force:bool, act_mols:Molecules):
        if not os.path.exists(dimerfile):
            sys.exit("Selection file %s does not exist" % dimerfile)
        dimers  = get_dimer_selection(dimerfile, act_mols)
        print("There are %d dimers in the selection %s" % ( len(dimers), dimerfile ))
        if self.sobol > 0:
            scandir = "dimer-sobol"
        elif self.optimize:
            scandir = "dimer-opt"
        elif self.esp:
            scandir = "dimer-esp"
        else:
            scandir = "dimer-scans"
        lot     = self.lot()
        mydir   = ("%s/%s" % ( lot, scandir ))
        os.makedirs(mydir, exist_ok=True)
        os.chdir(mydir)
        if self.verbose:
            print("mydir = %s" % os.getcwd())
        
        for d in dimers:
            if self.sobol > 0:
                self.run_sobol_dimer(d, vdwdict)
            elif userfiles:
                template = d["mon1"] + "#" + d["mon2"]
                for pdbfile in self.get_user_pdbfiles(template):
                    print(pdbfile)
                    if self.optimize or self.esp:
                        self.opt_dimer(d, pdbfile, force)
                    else:
                        self.run_one_dimer(d, pdbfile, vdwdict)
            else:
                if self.optimize or self.esp:
                    self.opt_dimer(d, "", force)
                else:
                    self.run_one_dimer(d, "", vdwdict)
        os.chdir(self.root)
    
    def run_monomers(self, monomerfile:str, act_mols:Molecules):
        monomers = []
        with open(monomerfile, "r") as inf:
            for line in inf:
                monomers.append(line.strip())
        print("There are %d monomers in the selection %s" % ( len(monomers), monomerfile ))
        scandir = "monomer"
        if self.optimize:
            scandir += "-opt"
        if self.esp:
            scandir += "-esp"
        if not self.optimize and not self.esp:
            scandir += "-sp"
        self.scandir = scandir
        lot = self.lot()
        mydir   = ("%s/%s" % ( lot, scandir ))
        os.makedirs(mydir, exist_ok=True)
        os.chdir(mydir)
        for m in monomers:
            print("Will run %s" % m)
            self.run_one_monomer(m, act_mols)
        os.chdir(self.root)
    
def open_results_db(path:str)->tuple:
    '''Open a results database of results_db.py to read, as ( path,
    connection, dictionaries ). Stops with a message if that fails.'''
    import results_db as rdb
    try:
        con = rdb.open_db(path, readonly=True)
        # Wait while results_db.py add is writing to it
        con.execute("PRAGMA busy_timeout = 600000")
        return ( path, con, rdb.Dictionaries(con, rdb.Zstd()) )
    except rdb.DBError as err:
        sys.exit("Cannot use the database %s: %s" % ( path, str(err) ))

def add_lot_args(parser):
    parser.add_argument("-method","--method", nargs="+", help="QM method(s), for instance MP2 or sapt2+. Required", type=str, default=None)
    parser.add_argument("-basis", "--basis", nargs="+", help="Basis set(s), for instance aug-cc-pvtz. Required", type=str, default=None)

def check_lot_args(parser, args):
    '''Stop with a message if the method or the basis set is missing.'''
    missing = [ flag for flag, value in [ ( "-method", args.method ), ( "-basis", args.basis ) ] if not value ]
    if len(missing) > 0:
        parser.error("please give %s" % " and ".join(missing))

def check_sobol_args(parser, args):
    '''Stop with a message if the flags for the Sobol structures of
    dimers do not make sense or are combined with flags that do something
    else.'''
    if args.sobol < 0:
        parser.error("-sobol cannot be negative")
    if args.sobol == 0:
        for flag, value in [ ( "-select", args.select is not None ), ( "-chunk", args.chunk != 0 ),
                             ( "-nosym", args.nosym ), ( "-minimized", args.minimized ) ]:
            if value:
                parser.error("%s works with -sobol only" % flag)
        return
    if args.dimers is None:
        parser.error("-sobol works with -dimers only")
    other = [ flag for flag, value in [ ( "-norient", args.norient is not None ),
                                        ( "-ndist", args.ndist is not None ),
                                        ( "-absdist", args.absdist ),
                                        ( "-user", args.userfiles or args.userfile_list is not None ),
                                        ( "-opt", args.optimize ),
                                        ( "-esp", args.esp ),
                                        ( "-freq", args.frequency ) ] if value ]
    if len(other) > 0:
        parser.error("-sobol cannot be combined with %s" % " and ".join(other))
    if args.mindist is None or args.maxdist is None:
        parser.error("-sobol needs -mindist and -maxdist, the range of the relative contact distance, for instance 0.8 and 2")
    if not 0 < args.mindist <= args.maxdist:
        parser.error("-mindist should be larger than 0 and at most -maxdist")
    if args.select is not None and not 1 <= args.select <= args.sobol:
        parser.error("-select should be at least 1 and at most the number of -sobol")
    if args.chunk < 0:
        parser.error("-chunk cannot be negative")
    if ( args.sobol if args.select is None else args.select ) > max_sobol:
        parser.error("At most %d structures for each dimer, use -select" % max_sobol)

def parse_args():
    desc = """
Run Psi4 calculations for use in ACT. When running dimers, the product of the ndist and norient and
the number of dimers in the selection file equals the total number of calculations. It can be a lot!
If the number of orientations is zero, the script will look for minimized structures for the dimers
and make a distance scan based on that. In this case the minimum and maximum distance are interpreted
as a fraction of the distance of the closest atoms in the minimized input structure, e.g. from 0.9 to 1.5
times that distance. If norient is larger than zero, monomers will be randomly rotated and
a distance scan done along the z-coordinate. The mindist and maxdist given by the user are interpreted
as being relative to the sum of the Van der Waals radii of the closest atoms.
With -sobol the structures of a dimer are taken from a Sobol sequence instead, which covers
orientations and distances evenly, see that flag.
    """
    parser  = argparse.ArgumentParser(description=desc)
    add_lot_args(parser)
    parser.add_argument("-fc","--frozen_core", help="Use frozen core orbitals, useful for expensive methods. Note that this is the default in other QM codes, such as Gaussian, but not in Psi4. If used, the basis set name will be extended with '-fc'", action="store_true")
    parser.add_argument("-v", "--verbose", help="Write debugging output", action="store_true")
    parser.add_argument("-diatomics", "--diatomics", help="Run distance scans for diatomic compounds", action="store_true")
    parser.add_argument("-atomization", "--atomization", help="Compute atomization energies", action="store_true")
    parser.add_argument("-dimers", "--dimers", help="Compute dimer interactions based on compounds in a selection file, please provide file name with this flag", type=str, default=None)
    parser.add_argument("-monomers", "--monomers", help="Compute energy for monomeric compounds in a selection file, please provide file name with this flag", type=str, default=None)
    parser.add_argument("-user", "--userfiles", help="Employ input coordinates supplied in the 'user' directory with name similar to those in xyz/dimers, namely mol1#mol2#number.pdb. You still need to provide the -dimer flag", action="store_true")
    parser.add_argument("-userfile_list", "--userfile_list", help="Optional newline-delimited list of user PDB files to use with -user. Relative paths are resolved from the SaptACT root.", type=str, default=None)
    parser.add_argument("-esp", "--esp", help="Compute electrostatic potential for monomers", action="store_true")
    parser.add_argument("--fixed_geometry", help="When used with --esp, skip the Psi4 geometry optimization and compute ESP/properties at the input geometry.", action="store_true")
    parser.add_argument("-opt", "--optimize", help="Optimize geometry, only for monomers", action="store_true")
    vdw0 = 1.4
    parser.add_argument("-vdw0", "--vdw0", help="Factor on Van der Waals radii for creating the first grid layer around atoms when doing ESP calculations. Default "+str(vdw0), type=float, default=vdw0)
    nlayer = 4
    parser.add_argument("-nlayer", "--nlayer", help="Number of grid layers around atoms when doing ESP calculations. Default "+str(nlayer), type=int, default=nlayer)
    dlayer = 0.2
    parser.add_argument("-layer", "--layer", help="Thickness of grid layers relative to the Van der Waals radius around atoms when doing ESP calculations. Default "+str(dlayer), type=float, default=dlayer)
    parser.add_argument("-vdw_radii_set", "--vdw_radii_set", help="Van der Waals radii table to use. 'gromacs' keeps the legacy data/vdwradii.dat values, 'gaussian' uses data/vdwradii_gauss.dat.", choices=sorted(VDW_RADII_FILES), default="gromacs")
    parser.add_argument("-point_density", "--point_density", help="Target candidate-point density on each atom sphere in points/Angstrom^2 for ESP shell generation. Default "+str(DEFAULT_POINT_DENSITY), type=float, default=DEFAULT_POINT_DENSITY)
    parser.add_argument("-min_point_distance", "--min_point_distance", help="Global minimum separation in Angstrom used to thin surviving ESP shell points. Default "+str(DEFAULT_MIN_POINT_DISTANCE), type=float, default=DEFAULT_MIN_POINT_DISTANCE)
    parser.add_argument("-freq", "--frequency", help="Compute frequencies. This will also optimize the geometry, only for monomers", action="store_true")
    confdir = os.path.join("conf", "monomer")
    parser.add_argument("-conf", "--conformations", help="Compute the conformations of each monomer in the file compound.sdf in this directory, as written by generate_conformations.py, instead of the structure in the directory of -compounds. Without a directory "+confdir+" is used. With -dimers and -sobol the structures of a dimer are made of these conformations of its two compounds, see -sobol. A single job per monomer, the script compound-series.py, runs the calculations one after the other. Calling this script again with the same flags continues a series that was stopped, for instance by the time limit (-hours is for the whole series): finished calculations are skipped, the series is not submitted again while its job is in the queue.", nargs="?", const=confdir, default=None, type=str)
    ndist   = 1
    parser.add_argument("-ndist", "--ndist", help="Number of dimer distances to compute, see helptext. Default "+str(ndist), type=int, default=None)
    mindist = 2.5
    parser.add_argument("-mindist", "--mindist", help="Minimum dimer distances to compute, default "+str(mindist)+". With -sobol there is no default", type=float, default=None)
    maxdist = 5.0
    parser.add_argument("-maxdist", "--maxdist", help="Maximum dimer distances to compute, default "+str(maxdist)+". With -sobol there is no default", type=float, default=None)
    parser.add_argument("-absdist", "--absdist", help="Use the distances as absolute numbers", action="store_true")
    norient = 1
    parser.add_argument("-norient", "--norient", help="Number of dimer orientation to compute, see help text. Default "+str(norient), type=int, default=None)
    parser.add_argument("-sobol", "--sobol", help="With -dimers: make structures of each dimer from this many points of a Sobol sequence, which covers the directions, the orientations and the distances evenly and is the same every time; powers of two cover best. The structures of the compounds are those in the directory of -compounds, or with -conf their conformations: the Sobol point then also tells which conformation of each compound a structure is made of, such that the conformations are spread evenly over the structures. The first compound is not moved, the second one is turned and put in the direction the point gives, at a relative contact distance between -mindist and -maxdist, which have to be given: the smallest distance between an atom of the one and an atom of the other compound, divided by the sum of their Van der Waals radii. The structures go into the directories 0000, 0001 and so on in method-basis/dimer-sobol/compound1#compound2, with the file sobol.csv that tells what each one is. One job per dimer, the script compound1#compound2-series.py, runs the calculations one after the other, see -chunk. Calling this script again with the same flags continues a series that was stopped: finished calculations are skipped, a series is not submitted again while its job is in the queue. Instead of -norient and -ndist. Default 0, not used", type=int, default=0)
    parser.add_argument("-select", "--select", help="With -sobol: compute only this many of the structures, those that differ most from each other in the distances between the atoms of the two compounds (farthest-point sampling). The directories are numbered in the order in which the structures are selected, hence a larger number later on adds structures to those that are there. By default all structures are computed", type=int, default=None)
    parser.add_argument("-minimized", "--minimized", help="With -sobol: make the structures of the dimers of the minimized structure of each compound, the one in the directory of -compounds. Without -conf these are the only structures of the compounds that are used, which is also what happens without this flag. With -conf the minimized structure is used as well as the conformations: it is one more conformation, the first, next to those in the file with conformations, and as likely to be used as each of those. In sobol.csv it has the name of the compound", action="store_true")
    parser.add_argument("-nosym", "--nosym", help="With -sobol: do not use the symmetry of the compounds in the selection. By default structures that differ in the numbering of equivalent atoms only, like the two hydrogens of water or the two molecules in a dimer of one compound, are the same structure for the selection, which then covers more really different ones. The symmetry operations are taken from the structure of each compound: atoms of the same element can change places if that changes no distance within the compound by more than 0.1 Angstrom. Use this flag to continue a set of structures that was made without symmetry", action="store_true")
    parser.add_argument("-chunk", "--chunk", help="With -sobol: divide the calculations of a dimer over jobs of this many directories each, the scripts compound1#compound2-series-000.py and so on, instead of one job for all. -hours is for one such job. Do not change this number while jobs of the dimer are in the queue. Default 0, one job", type=int, default=0)
    ncores = 4
    parser.add_argument("-ncores", "--ncores", help="Number of cores to use for each calculation, default "+str(ncores), type=int, default=ncores)
    memory = 0
    parser.add_argument("-mem", "--memory", help="Largest amount of memory per core (MB) for each calculation. By default the job script gives Psi4 the fraction -memfrac of the memory the job may use, which it determines when it starts: the lowest of the limit of its control group (which Slurm enforces), the memory Slurm gave the job and the memory available on the machine. Use this flag to run several calculations at the same time on a machine without Slurm. Default "+str(memory)+", no limit", type=int, default=memory)
    memfrac = 0.8
    parser.add_argument("-memfrac", "--memfrac", help="Fraction of the memory the job may use that Psi4 gets, the rest is a margin since Psi4 uses more than it is told. Default "+str(memfrac), type=float, default=memfrac)
    hours = 24
    parser.add_argument("-compounds", "--compounds", help="Directory with the structures of the compounds, sdf files with the names in alexandria.json, for monomers without -conf and for dimers with random orientations. Default the directory COMPOUNDS of ACT-utilities", type=str, default=None)
    parser.add_argument("-retries", "--retries", help="With -monomers and without -conf: how many times to run a calculation again that started and stopped without results. The files of each attempt are kept, e.g. as 0000.log.1. A calculation that stopped at the time limit is only run again with more -hours, one that ran out of memory only with more -ncores. Default 2", type=int, default=2)
    parser.add_argument("-hours", "--hours", help="Amount of hours to queue for, default "+str(hours), type=int, default=hours)
    parser.add_argument("-dryrun", "--dryrun", help="Write scripts but do not perform the runs", action="store_true")
    parser.add_argument("-force" , "--force", help="Run optimization even though it may have been done before", action="store_true")
    parser.add_argument("-scratch", "--scratch_dir", help="Directory in which each job makes its own scratch directory, below psi4_act, named after the calculation and the Slurm job ID. Without this flag the first usable directory of the environment variables SLURM_TMPDIR, LOCAL_SCRATCH, SCRATCH, PDC_TMP, TMPDIR, TMP and TEMP is used. If there is none, the job runs in the directory of the calculation. Results are copied back after the job finishes, then the scratch directory is deleted.", type=str, default=None)
    submit = "sbatch"
    parser.add_argument("-submit", "--submit", help="Command to submit to batch system, default "+submit, type=str, default=submit)
    parser.add_argument("-db", "--db", nargs="+", help="Results database(s) of results_db.py. With -monomers a calculation that is in one of them, for the same method and basis set, has finished, also if its files were removed with results_db.py add -remove_files or its directory is gone. With -conf it is left alone if the input script in the database has another structure.", type=str, default=None)
    args = parser.parse_args()
    check_lot_args(parser, args)
    check_sobol_args(parser, args)
    # The defaults of the flags that -sobol does not use or needs given
    for flag, value in [ ( "ndist", ndist ), ( "mindist", mindist ),
                         ( "maxdist", maxdist ), ( "norient", norient ) ]:
        if getattr(args, flag) is None:
            setattr(args, flag, value)
    if args.retries < 0:
        parser.error("-retries must be zero or more")
    if args.db and args.monomers is None:
        parser.error("-db works with -monomers only")
    if not 0 < args.memfrac <= 1:
        parser.error("-memfrac should be larger than 0 and at most 1")
    if args.memory < 0:
        parser.error("-mem cannot be negative")
    if args.verbose:
        print("Turning on debugging.")
    return args

if __name__ == "__main__":
    args    = parse_args()
    if not args.dryrun and None == shutil.which("psi4"):
        sys.exit("Psi4 command not found in search path")
    psi4    = Psi4jobs(args)
    methods = args.method
    bases   = args.basis
    elements.get_atomprops()
    act_mols   = Molecules()
    act_mols.read_default()
    print("Read molecule data for %d compounds" % act_mols.nmols())

    vdwdict = get_vdwradii(str(get_vdwradii_path(psi4ACT, args.vdw_radii_set)))
    for method in methods:
        psi4.set_method(method)
        for basis in bases:
            psi4.set_basis(basis)
            if args.diatomics:
                psi4.run_diatomic_scan()
            if args.atomization:
                psi4.run_atoms()
            if args.dimers:
                psi4.run_dimers(args.dimers, args.userfiles, vdwdict, args.force, act_mols)
            if args.monomers:
                psi4.run_monomers(args.monomers, act_mols)

