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
psi4.core.set_output_file('0203.log', False)
geometry= """
 0 1
 O 0.00024044819793641765 0.3972948869422288 -0.5855875968497646
 H -0.7536700743520434 1.009556545212083 -0.5353980055782552
 C 0.04364894229743851 -0.4443582356478765 0.5994823278024465
 H 0.17851052304202564 0.13900926100778832 1.5158109091310294
 H -0.852657880451754 -1.0647990024182339 0.6986296560631376
 H 0.9038553540259757 -1.0952028125798354 0.47280564209187664
 --
 0 1
 O -0.05875808524920617 0.017250282685538937 4.096844886459635
 H 0.627214526319684 0.5964437189229642 4.441950826131549
 H 0.305511050757555 -0.8702746275438707 4.165613340529548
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
with open("0203.out", "w") as result:
    result.write("    6\n")
    result.write(" O 0.00024044819793641765 0.3972948869422288 -0.5855875968497646\n")
    result.write(" H -0.7536700743520434 1.009556545212083 -0.5353980055782552\n")
    result.write(" C 0.04364894229743851 -0.4443582356478765 0.5994823278024465\n")
    result.write(" H 0.17851052304202564 0.13900926100778832 1.5158109091310294\n")
    result.write(" H -0.852657880451754 -1.0647990024182339 0.6986296560631376\n")
    result.write(" H 0.9038553540259757 -1.0952028125798354 0.47280564209187664\n")
    result.write("    3\n")
    result.write(" O -0.05875808524920617 0.017250282685538937 4.096844886459635\n")
    result.write(" H 0.627214526319684 0.5964437189229642 4.441950826131549\n")
    result.write(" H 0.305511050757555 -0.8702746275438707 4.165613340529548\n")
    result.write("Energy %12.8f \n" % mydict["energies"]["energy"])
    if None != forces and None != forces.all():
        for f in forces:
            result.write("%12.8f  %12.8f  %12.8f\n" % (f[0], f[1], f[2]))
mydict["mols"] = []
atoms = []
atom = {}
atom["elem"] = "O"
atom["coords"] = [ 0.000240448, 0.397295, -0.585588 ]
atoms.append(atom)
atom = {}
atom["elem"] = "H"
atom["coords"] = [ -0.75367, 1.00956, -0.535398 ]
atoms.append(atom)
atom = {}
atom["elem"] = "C"
atom["coords"] = [ 0.0436489, -0.444358, 0.599482 ]
atoms.append(atom)
atom = {}
atom["elem"] = "H"
atom["coords"] = [ 0.178511, 0.139009, 1.51581 ]
atoms.append(atom)
atom = {}
atom["elem"] = "H"
atom["coords"] = [ -0.852658, -1.0648, 0.69863 ]
atoms.append(atom)
atom = {}
atom["elem"] = "H"
atom["coords"] = [ 0.903855, -1.0952, 0.472806 ]
atoms.append(atom)
mydict["mols"].append(atoms)
atoms = []
atom = {}
atom["elem"] = "O"
atom["coords"] = [ -0.0587581, 0.0172503, 4.09684 ]
atoms.append(atom)
atom = {}
atom["elem"] = "H"
atom["coords"] = [ 0.627215, 0.596444, 4.44195 ]
atoms.append(atom)
atom = {}
atom["elem"] = "H"
atom["coords"] = [ 0.305511, -0.870275, 4.16561 ]
atoms.append(atom)
mydict["mols"].append(atoms)
with open("results.json", "w") as outf:
    json.dump(mydict, outf, sort_keys=True, indent=4)
