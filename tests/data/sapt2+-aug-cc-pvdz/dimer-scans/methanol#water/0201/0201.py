#!/usr/bin/env python3
#SBATCH -t 24:00:00
#SBATCH -c 32
import json, os
import numpy as np
import psi4 as psi4
psi4.core.set_num_threads(32)
psi4.set_options({"cachelevel": 1, "print": 1})
psi4.set_memory(96000000000)
psi4_io = psi4.core.IOManager.shared_object()
tmpdir = "/scratch"
psi4_io.set_default_path(tmpdir)
psi4.core.set_output_file('0201.log', False)
geometry= """
 0 1
 O 0.06990457559576867 -0.41596200920152776 0.5681945756533235
 H 0.9995586370830011 -0.3856461805029262 0.8520760399329523
 C -0.12604292651719182 0.4261410541843107 -0.6010453524592674
 H 0.10140602429177642 1.4770574415371809 -0.396093961529685
 H 0.4695797850155431 0.0909978657529128 -1.456063180947658
 H -1.1782113669845318 0.34243481658759495 -0.8570444842452324
 --
 0 1
 O 0.026292278224858526 -0.03925684226330877 3.8453195383825984
 H -0.884799811687556 0.2642993400657995 3.791594145235541
 H 0.4674363071426591 0.3588635948559013 3.0890037093150187
"""
geom = psi4.geometry(geometry)
psi4.basis_helper("""
assign aug-cc-pvdz
""")
forces = None
mydict = {}
mydict["energies"] = {}
mydict["energies"]["energy"] = psi4.energy("sapt2+")
mydict["energies"]["Electrostatics"] = psi4.variable('SAPT ELST ENERGY')
mydict["energies"]["Exchange"] = psi4.variable('SAPT EXCH ENERGY')
mydict["energies"]["Induction"] = psi4.variable('SAPT IND ENERGY')
mydict["energies"]["Dispersion"] = psi4.variable('SAPT DISP ENERGY')
mydict["energies"]["InteractionEnergy"] = psi4.variable('SAPT TOTAL ENERGY')
with open("0201.out", "w") as result:
    result.write("    6\n")
    result.write(" O 0.06990457559576867 -0.41596200920152776 0.5681945756533235\n")
    result.write(" H 0.9995586370830011 -0.3856461805029262 0.8520760399329523\n")
    result.write(" C -0.12604292651719182 0.4261410541843107 -0.6010453524592674\n")
    result.write(" H 0.10140602429177642 1.4770574415371809 -0.396093961529685\n")
    result.write(" H 0.4695797850155431 0.0909978657529128 -1.456063180947658\n")
    result.write(" H -1.1782113669845318 0.34243481658759495 -0.8570444842452324\n")
    result.write("    3\n")
    result.write(" O 0.026292278224858526 -0.03925684226330877 3.8453195383825984\n")
    result.write(" H -0.884799811687556 0.2642993400657995 3.791594145235541\n")
    result.write(" H 0.4674363071426591 0.3588635948559013 3.0890037093150187\n")
    result.write("Energy %12.8f \n" % mydict["energies"]["energy"])
    if None != forces and None != forces.all():
        for f in forces:
            result.write("%12.8f  %12.8f  %12.8f\n" % (f[0], f[1], f[2]))
mydict["mols"] = []
atoms = []
atom = {}
atom["elem"] = "O"
atom["coords"] = [ 0.0699046, -0.415962, 0.568195 ]
atoms.append(atom)
atom = {}
atom["elem"] = "H"
atom["coords"] = [ 0.999559, -0.385646, 0.852076 ]
atoms.append(atom)
atom = {}
atom["elem"] = "C"
atom["coords"] = [ -0.126043, 0.426141, -0.601045 ]
atoms.append(atom)
atom = {}
atom["elem"] = "H"
atom["coords"] = [ 0.101406, 1.47706, -0.396094 ]
atoms.append(atom)
atom = {}
atom["elem"] = "H"
atom["coords"] = [ 0.46958, 0.0909979, -1.45606 ]
atoms.append(atom)
atom = {}
atom["elem"] = "H"
atom["coords"] = [ -1.17821, 0.342435, -0.857044 ]
atoms.append(atom)
mydict["mols"].append(atoms)
atoms = []
atom = {}
atom["elem"] = "O"
atom["coords"] = [ 0.0262923, -0.0392568, 3.84532 ]
atoms.append(atom)
atom = {}
atom["elem"] = "H"
atom["coords"] = [ -0.8848, 0.264299, 3.79159 ]
atoms.append(atom)
atom = {}
atom["elem"] = "H"
atom["coords"] = [ 0.467436, 0.358864, 3.089 ]
atoms.append(atom)
mydict["mols"].append(atoms)
with open("results.json", "w") as outf:
    json.dump(mydict, outf, sort_keys=True, indent=4)
