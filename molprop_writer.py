'''Writer of ACT molprop files from the results of calculations, used
by results_db.py molprop. The calculations come from a source, which
gives the results dictionaries, interaction energies and electrostatic
potentials of the calculations at one level of theory; see DBSource in
results_db.py.'''

import os, sys, shutil, subprocess

# From ACT-utilities
import molprops
import get_mol_dict as gmd
from atomic_heat_of_formation import *
from elements import *
from mol_csv_api import *
# Local code
from run_calcs  import get_dimer_selection, get_monomer_selection
from psi4files  import *

write_xml_debug   = False

def read_opt(comp:str, mp:molprops.Molprop):
    print("Do not know how to read opt file for %s. Forget about it." % comp)

def esp_points(grid_lines:list, esp_lines:list, comp:str)->list:
    '''The electrostatic potential on the grid points, from the lines of
    the files grid.dat and grid_esp.dat of an ESP calculation.'''
    grid_file  = "grid.dat"
    esp_data   = "grid_esp.dat"
    pot  = []
    grid = []
    for line in grid_lines:
        words = line.strip().split()
        if len(words) == 3:
            try:
                grid.append([ float(words[0]), float(words[1]), float(words[2]) ])
            except ValueError:
                print("Strange line '%s' in %s/%s" % ( line.strip(), comp, grid_file ))
    index = 0
    for line in esp_lines:
        try:
            val = float(line.strip())
            if index < len(grid):
                pot.append({ "grid": grid[index], "value": val})
            else:
                print("Inconsistency: %s has more lines than %s for %s" % ( esp_data, grid_file, comp ) )
                return []
        except ValueError:
            print("Strange line '%s' in %s/%s" % ( line.strip(), comp, grid_file ))
        index += 1
    return pot

def get_dimerselection(selfile:str, act_mols:Molecules)->list:
    # Will return a list of dimer data including specific output files
    dimsel = {}
    with open(selfile, "r") as inf:
        for line in inf:
            words = line.strip().split()
            if 2 == len(words):
                if not words[0] in dimsel:
                    dimsel[words[0]] = []
                dimsel[words[0]].append(words[1])
    dims = []
    for pair in dimsel.keys():
        mons  = pair.split("#")
        known = len(mons) == 2
        for mon in mons:
            if not act_mols.find_mol(mon):
                print(f"'{mon}' not found in alexandria.json")
                known = False
        if known:
            dims.append({ "pair": pair, "selection": dimsel[pair] })
    return dims

def add_dimers(mm:molprops.Molprop, act_mols:Molecules, args:list, logf, ahof, source):
    '''Add the dimers at the level of theory args.method, args.basis
    from the calculations in source.'''
    lot = args.method + "-" + args.basis
    if not source.exists():
        logf.write("No such LoT %s\n" % lot)
        return
    temperature = 0
    dimerlist   = []
    if None != args.selection:
        if None != args.dimerselection:
            sys.exit("Use only one of the options -selection and -dimsel")
        dimerlist = get_dimer_selection(args.selection, act_mols)
    elif None != args.dimerselection:
        dimerlist = get_dimerselection(args.dimerselection, act_mols)
    for calc in [ "opt", "scans", "sobol" ]:
        dimers = "dimer-" + calc
        if not source.has_type(dimers):
            continue
        logf.write("Will try to add dimers for %s\n" % lot)
        for mycomplex in source.systems(dimers):
            if mycomplex == "fluoride#bromide":
                logf.write("Found %s\n" % mycomplex)
            myskip = len(dimerlist) != 0
            for dk in dimerlist:
                if mycomplex == dk["pair"]:
                    myskip = False
            if myskip:
                continue
            # Find compounds
            molnames      = mycomplex.split("#")
            if len(molnames) != 2:
                logf.write("Skipping incomprehensible complex %s\n" % mycomplex)
                continue
            outfile = Psi4Files(args.compounds, act_mols, mycomplex, molnames, args.json, logf)
            # Two compounds in a complex
            # First time around we need to add fragments
            if "opt" == calc:
                read_opt(mycomplex, outfile.molprop())
            else:
                # First extract the lowest energy for this complex
                for ener in source.interaction_energies(dimers, mycomplex):
                    outfile.update_energy_minimum(ener)
                if write_xml_debug:
                    logf.write("Energy minimum for %s = %g\n" % ( mycomplex, outfile.edimerMin ))
                for index in source.indices(dimers, mycomplex):
                    # If there is a user selection with -dimsel, honour that.
                    if dimerlist:
                        selkey = "selection"
                        found = False
                        for ddd in dimerlist:
                            if ddd["pair"] == mycomplex:
                                if (selkey in ddd and index in ddd[selkey]) or not selkey in ddd:
                                    found = True
                        if not found:
                            continue
                    potential = []
                    where     = source.where(dimers, mycomplex, index)
                    status = outfile.read(args, molnames, act_mols, calc, mycomplex, index,
                                          ahof, temperature, potential, logf,
                                          source.results(dimers, mycomplex, index), where)
                    if not status == Psi4Error.OK:
                        logf.write("%s:  %s\n" % ( where, psi4msg(status) ) )
            mm.add_molecule(outfile.molprop(), True)

def add_monomers(mm:molprops.Molprop, act_mols:Molecules, args:list, logf, ahof, source):
    '''Add the monomers at the level of theory args.method, args.basis
    from the calculations in source.'''
    lot = args.method + "-" + args.basis
    if not source.exists():
        logf.write("No such LoT %s\n" % lot)
        return
    monomerlist = []
    if None != args.selection:
        monomerlist = get_monomer_selection(args.selection, act_mols)
    temperature = 0
    ahof        = AtomicHOF(None, temperature, False)

    for calc in [ "esp", "opt", "scans", "sp" ]:
        monomers = "monomer-" + calc
        if not source.has_type(monomers):
            continue
        logf.write("Will try to add monomers for %s jobtype %s\n" % (lot, calc))
        for mymol in source.systems(monomers):
            myskip = len(monomerlist) != 0
            for km in monomerlist:
                if mymol == km["mon1"]:
                    myskip = False
            if myskip:
                continue
            # Find compounds
            # First time around we need to add fragments
            outfile = Psi4Files(args.compounds, act_mols, mymol, [ mymol ], args.json, logf)
            for mysubdir in source.indices(monomers, mymol):
                potential = []
                if "esp" == calc and not args.skipESP:
                    potential = source.potential(monomers, mymol, mysubdir)
                if write_xml_debug:
                    logf.write("Will try to read data from %s\n" % mymol)
                where  = source.where(monomers, mymol, mysubdir)
                status = outfile.read(args, [ mymol ], act_mols, calc, mymol, mysubdir,
                                      ahof, temperature, potential, logf,
                                      source.results(monomers, mymol, mysubdir), where)
                if Psi4Error.OK != status:
                    logf.write("%s in %s\n" % ( psi4msg(status), where ))
            mm.add_molecule(outfile.molprop(), True)

def write_molprops(args, act_mols:Molecules, sources:list, tempxml:str, output:str, logf):
    '''Write the molprop file output for the calculations in sources,
    a list of ( method, basis, source ). The compounds are written to the
    file tempxml first, which is then processed by alexandria edit_mp if
    that program is there, and renamed to output otherwise.'''
    ahof = AtomicHOF(None, 0, False)
    mm   = molprops.Molprops()
    mm.open(tempxml)
    get_atomprops()
    for method, basis, source in sources:
        args.method = method
        args.basis  = basis
        add_monomers(mm, act_mols, args, logf, ahof, source)
        add_dimers(mm, act_mols, args, logf, ahof, source)
    mm.close()
    alex = "alexandria"
    if shutil.which(alex):
        subprocess.run([ alex, "edit_mp", "-mp", tempxml, "-o", output, "-v", "3" ])
        return True
    else:
        print("Cannot find %s executable" % alex)
        shutil.move(tempxml, output)
        return False
