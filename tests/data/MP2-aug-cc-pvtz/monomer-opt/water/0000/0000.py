#!/usr/bin/env python3
#SBATCH -t 24:00:00
#SBATCH -c 4
#SBATCH -p CLUSTER,CLUSTER-AMD
import os, sys
import numpy as np
import psi4 as psi4
def calculate_polarizabilities():
    pert = 1.8897261250e-5
    lambdas = [pert, -pert, 2.0*pert, -2.0*pert]
    method = "MP2"
    perturbed_energies = np.zeros((len(lambdas),3))
    perturbed_dipoles = np.zeros((len(lambdas),3,3))
    psi4.set_options({"perturb_h":True,
                    "perturb_with":"dipole",})
    for step, l in enumerate(lambdas):
        for d in range(3):
            perturb_dipole = list(l * np.eye(3)[d])
            psi4.set_options({"perturb_dipole": perturb_dipole,})
            perturbed_energies[step,d] = psi4.properties(method, properties=['dipole'])
            dip = psi4.core.variable(method + " dipole")
            for m in range(3):
                perturbed_dipoles[step,m,d] = dip[m]
    alpha_5pt = np.zeros((3,3))
    for i in range(3):
        alpha_5pt[i] = -(8.0*perturbed_dipoles[0,:,i] - 8.0*perturbed_dipoles[1,:,i] - perturbed_dipoles[2,:,i] + perturbed_dipoles[3,:,i]) / (12.0*pert)
    return alpha_5pt
psi4.core.set_num_threads(4)
psi4.set_options({'guess': 'read', 'reference': 'rhf', 'opt_coordinates': 'cartesian', 'fail_on_maxiter': 'false', 'cachelevel': 1, 'print': 1, 'damping_percentage': 20, 'geom_maxiter': 10000, 'soscf_max_iter': 35})
psi4.set_memory(12000000000)
psi4_io = psi4.core.IOManager.shared_object()
tmpdir = "/scratch"
psi4_io.set_default_path(tmpdir)
psi4.core.set_output_file('0000.log', False)
geometry= """
 0 1
 O 0.0 -0.0 0.06557011856654381
 H 0.0 0.757 -0.5204298814334561
 H 0.0 -0.757 -0.5204298814334561
"""
geom = psi4.geometry(geometry)
mydict = {}
mydict["energies"] = {}
psi4.basis_helper("""
assign aug-cc-pvtz
""")
forces = None
mydict["energies"]["energy"], wfn = psi4.optimize("MP2", molecule=geom, return_wfn=True)
geom = np.asarray(wfn.molecule().geometry())
psi4.frequency("MP2")
with open("0000-output.xyz", "w") as result:
    result.write("    3\n")
    result.write("%12.8f\n" % ( mydict["energies"]["energy"]))
    xyz = []
    xyz.append(geom[0][0]*0.529177)
    xyz.append(geom[0][1]*0.529177)
    xyz.append(geom[0][2]*0.529177)
    result.write("    O  %12.8f  %12.8f  %12.8f\n" % (xyz[0], xyz[1], xyz[2]))
    xyz = []
    xyz.append(geom[1][0]*0.529177)
    xyz.append(geom[1][1]*0.529177)
    xyz.append(geom[1][2]*0.529177)
    result.write("    H  %12.8f  %12.8f  %12.8f\n" % (xyz[0], xyz[1], xyz[2]))
    xyz = []
    xyz.append(geom[2][0]*0.529177)
    xyz.append(geom[2][1]*0.529177)
    xyz.append(geom[2][2]*0.529177)
    result.write("    H  %12.8f  %12.8f  %12.8f\n" % (xyz[0], xyz[1], xyz[2]))
