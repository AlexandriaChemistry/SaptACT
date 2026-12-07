#!/usr/bin/env python3
#SBATCH -t 24:00:00
#SBATCH -c 4
import os
import numpy as np
import psi4 as psi4
psi4.core.set_num_threads(4)
psi4.set_options({"cachelevel": 1, "print": 1})
psi4.set_memory(12000000000)
psi4_io = psi4.core.IOManager.shared_object()
tmpdir = "TMPDIR"
if tmpdir in os.environ:
    tmpdir = os.environ[tmpdir]
else:
    tmpdir = "."
psi4_io.set_default_path(tmpdir)
psi4.core.set_output_file('0000.log', False)
geometry= """
 0 1
 O 0.0 0.0 0.117
 H 0.0 0.7634 -0.4681
 H 0.0 -0.7634 -0.4681
 noreorient
 nocom
"""
geom = psi4.geometry(geometry)
psi4.basis_helper("""
assign aug-cc-pvtz
""")
forces = None
myener, wfn = psi4.energy("HF", molecule=geom, properties_origin=["NUCLEAR_CHARGE"], properties=["GRID_ESP", "DIPOLE_POLARIZABILITIES"], return_wfn=True)
polar = psi4.properties("HF", properties=["DIPOLE_POLARIZABILITIES"])
oeprops = psi4.core.OEProp(wfn)
oeprops.add("GRID_ESP")
oeprops.add("MULTIPOLE(4)")
oeprops.compute()
psi4.core.print_variables()
with open("0000.out", "w") as result:
    result.write("    3\n")
    result.write(" O 0.0 0.0 0.117\n")
    result.write(" H 0.0 0.7634 -0.4681\n")
    result.write(" H 0.0 -0.7634 -0.4681\n")
    result.write("Energy %12.8f\n" % ( myener ) )
    polstr = ""
    compvars = [ "XX", "XY", "XZ", "YY", "YZ", "ZZ" ]
    for comp in compvars:
        pvar    = "DIPOLE POLARIZABILITY " + comp
        result.write("%s %s\n" % ( pvar, str(psi4.variable(pvar))))
    wfnvars = wfn.variables("DIPOLE")
    qvars = [ "X", "Y", "Z" ]
    dip = wfnvars["DIPOLE"]
    for m in range(3):
        result.write("DIPOLE %s %10g\n" % ( qvars[m], dip[m] ))
    quad = wfnvars["QUADRUPOLE"]
    qindex = 0
    for m in range(3):
        for n in range(m,3):
            result.write("QUADRUPOLE %s %g\n" % ( compvars[qindex], quad[m][n] ))
            qindex += 1
    if None != forces.all():
        for f in forces:
            result.write("%12.8f  %12.8f  %12.8f\n" % (f[0], f[1], f[2]))
