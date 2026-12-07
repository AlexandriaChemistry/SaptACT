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
psi4.set_options({'guess': 'read', 'reference': 'rhf', 'cachelevel': 1, 'print': 1, 'damping_percentage': 20})
psi4.set_memory(12000000000)
psi4_io = psi4.core.IOManager.shared_object()
tmpdir = "/scratch"
psi4_io.set_default_path(tmpdir)
psi4.core.set_output_file('0401.log', False)
geometry= """
 0 1
 O 0.0 0.0 0.07776660819752834
 H 0.0 0.7289999999999992 -0.6172333918024719
 H 0.0 -0.7289999999999992 -0.6172333918024719
"""
geom = psi4.geometry(geometry)
mydict = {}
mydict["energies"] = {}
psi4.basis_helper("""
assign aug-cc-pvtz
""")
forces = None
grad, wfn = psi4.gradient("MP2", molecule=geom, return_wfn=True)
mydict["energies"]["energy"]    = wfn.energy()
forces    = grad.to_array()
with open("0401.out", "w") as result:
    result.write("    3\n")
    result.write(" O 0.0 0.0 0.07776660819752834\n")
    result.write(" H 0.0 0.7289999999999992 -0.6172333918024719\n")
    result.write(" H 0.0 -0.7289999999999992 -0.6172333918024719\n")
    result.write("Energy %12.8f\n" % ( mydict["energies"]["energy"] ) )
    polstr = ""
