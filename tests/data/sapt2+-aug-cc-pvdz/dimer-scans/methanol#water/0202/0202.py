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
psi4.core.set_output_file('0202.log', False)
geometry= """
 0 1
 O 0.6648375459654555 -0.2260507052508936 0.08745418640786318
 H 0.6481905213260236 -1.19646305653395 0.1489940460021142
 C -0.6829634015538099 0.28904788516256086 -0.09354595298739114
 H -1.1425910283993477 -0.0724309200442868 -1.0188777146282895
 H -1.3357686720390007 0.04373831150677624 0.7501431782559528
 H -0.5848851971922324 1.369027298437049 -0.1537609804783807
 --
 0 1
 O 0.021119170828689846 0.04886780943718105 3.2018927573515086
 H 0.5155716623411708 -0.4185821079989084 3.8816933739488264
 H -0.8508172836890626 -0.35714527597691714 3.203220821934016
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
with open("0202.out", "w") as result:
    result.write("    6\n")
    result.write(" O 0.6648375459654555 -0.2260507052508936 0.08745418640786318\n")
    result.write(" H 0.6481905213260236 -1.19646305653395 0.1489940460021142\n")
    result.write(" C -0.6829634015538099 0.28904788516256086 -0.09354595298739114\n")
    result.write(" H -1.1425910283993477 -0.0724309200442868 -1.0188777146282895\n")
    result.write(" H -1.3357686720390007 0.04373831150677624 0.7501431782559528\n")
    result.write(" H -0.5848851971922324 1.369027298437049 -0.1537609804783807\n")
    result.write("    3\n")
    result.write(" O 0.021119170828689846 0.04886780943718105 3.2018927573515086\n")
    result.write(" H 0.5155716623411708 -0.4185821079989084 3.8816933739488264\n")
    result.write(" H -0.8508172836890626 -0.35714527597691714 3.203220821934016\n")
    result.write("Energy %12.8f \n" % mydict["energies"]["energy"])
    if None != forces and None != forces.all():
        for f in forces:
            result.write("%12.8f  %12.8f  %12.8f\n" % (f[0], f[1], f[2]))
mydict["mols"] = []
atoms = []
atom = {}
atom["elem"] = "O"
atom["coords"] = [ 0.664838, -0.226051, 0.0874542 ]
atoms.append(atom)
atom = {}
atom["elem"] = "H"
atom["coords"] = [ 0.648191, -1.19646, 0.148994 ]
atoms.append(atom)
atom = {}
atom["elem"] = "C"
atom["coords"] = [ -0.682963, 0.289048, -0.093546 ]
atoms.append(atom)
atom = {}
atom["elem"] = "H"
atom["coords"] = [ -1.14259, -0.0724309, -1.01888 ]
atoms.append(atom)
atom = {}
atom["elem"] = "H"
atom["coords"] = [ -1.33577, 0.0437383, 0.750143 ]
atoms.append(atom)
atom = {}
atom["elem"] = "H"
atom["coords"] = [ -0.584885, 1.36903, -0.153761 ]
atoms.append(atom)
mydict["mols"].append(atoms)
atoms = []
atom = {}
atom["elem"] = "O"
atom["coords"] = [ 0.0211192, 0.0488678, 3.20189 ]
atoms.append(atom)
atom = {}
atom["elem"] = "H"
atom["coords"] = [ 0.515572, -0.418582, 3.88169 ]
atoms.append(atom)
atom = {}
atom["elem"] = "H"
atom["coords"] = [ -0.850817, -0.357145, 3.20322 ]
atoms.append(atom)
mydict["mols"].append(atoms)
with open("results.json", "w") as outf:
    json.dump(mydict, outf, sort_keys=True, indent=4)
