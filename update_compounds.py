#!/usr/bin/env python3
'''Update the structures in the directory COMPOUNDS of ACT-utilities with
those from the geometry optimizations of run_calcs.py -opt.

The optimized structures are the files index-output.xyz that an
optimization writes when it has finished, either in the directories
method-basis/monomer-opt/compound/index below the working directory or
in results databases made by results_db.py. For an optimization without
that file, the final structure in results.json is used, which is only
there if the optimization converged. If a compound has more than one
optimized structure, the one with the lowest energy is used.

In compound.sdf only the coordinates of the first structure, the comment
line and the data items program, method, basis, energy and energy_unit
are changed; the items that the file does not have are added. The energy
is the final energy of the optimization, in Hartree. The atoms, their
order, the bonds and all else stay as they are, therefore a compound is
left alone if its atoms differ from those in the file, if bonds formed
or broke during the optimization, or if the optimized structure is
another stereoisomer. The bonds of the optimized structure follow from
the distances between the atoms and are compared with the bond table of
the file: a bond of the file is broken if it is longer than 1.35 times
the sum of the covalent radii, and two other atoms are bonded if they
are closer than 1.3 times that sum, except two atoms bonded to the same
atom with an angle of 75 degrees or more at that atom (as across a
four-membered ring). The stereochemistry check needs RDKit and is left
out, with a message, if that is not installed.'''

import argparse, json, math, os, sys

calctype     = "monomer-opt"
output_xyz   = "-output.xyz"
results_json = "results.json"
# Covalent radii in Angstrom, Cordero et al., Dalton Trans. 2008, 2832
covalent_radius = {
    "H": 0.31, "He": 0.28, "Li": 1.28, "Be": 0.96, "B": 0.84, "C": 0.76,
    "N": 0.71, "O": 0.66, "F": 0.57, "Ne": 0.58, "Na": 1.66, "Mg": 1.41,
    "Al": 1.21, "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02, "Ar": 1.06,
    "K": 2.03, "Ca": 1.76, "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39,
    "Mn": 1.39, "Fe": 1.32, "Co": 1.26, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22,
    "Ga": 1.22, "Ge": 1.20, "As": 1.19, "Se": 1.20, "Br": 1.20, "Kr": 1.16,
    "Rb": 2.20, "Sr": 1.95, "Ag": 1.45, "Cd": 1.44, "In": 1.42, "Sn": 1.39,
    "Sb": 1.39, "Te": 1.38, "I": 1.39, "Xe": 1.40, "Cs": 2.44, "Ba": 2.15 }
# For elements that are not in the table
default_radius = 1.5
# Two atoms that are not bonded in the file count as bonded in the
# optimized structure if their distance is less than this times the sum
# of their covalent radii
bond_factor    = 1.3
# A bond of the file counts as broken only if it is longer than this
# times the sum of the covalent radii. Some bonds are long, such as N-N
# in dinitrogen trioxide and O-F in dioxygen difluoride (1.31-1.32 times
# the sum in MP2 structures).
broken_factor  = 1.35
# Two atoms bonded to the same atom count as bonded only if the angle at
# that atom is less than this, in degrees: such a bond makes a
# three-membered ring. Without this limit the atoms across a
# four-membered ring (angles of 80-95 degrees) and the iodines of CH2I2
# (115 degrees) would count as bonded.
ring3_angle    = 75

def read_output_xyz(text:str):
    '''The energy (Hartree), elements and coordinates (Angstrom) in the
    content of a file index-output.xyz, or None if it is not complete.'''
    lines = text.splitlines()
    try:
        natom  = int(lines[0])
        energy = float(lines[1].split()[0])
        elem   = []
        coords = []
        for line in lines[2:2+natom]:
            words = line.split()
            elem.append(words[0])
            coords.append([ float(words[m]) for m in range(1, 4) ])
    except (IndexError, ValueError):
        return None
    if natom == 0 or len(elem) != natom:
        return None
    return energy, elem, coords

def read_results(text:str):
    '''The energy (Hartree), elements and coordinates (Angstrom) in the
    content of a file results.json, or None if it has no structure.'''
    try:
        results = json.loads(text)
        energy  = float(results["energies"]["energy"])
        atoms   = [ atom for mol in results["mols"] for atom in mol["atoms"] ]
        elem    = [ atom["elem"] for atom in atoms ]
        coords  = [ [ float(atom["coords"][m]) for m in range(3) ] for atom in atoms ]
    except (KeyError, IndexError, TypeError, ValueError):
        return None
    if len(elem) == 0:
        return None
    return energy, elem, coords

def add_structure(found:dict, compound:str, xyz, results, where:str):
    '''Store the structure of an optimization, from the content of its
    file index-output.xyz or else of results.json (either may be None),
    if it is the first one of the compound or lower in energy than the
    one found before.'''
    if xyz is not None:
        structure = read_output_xyz(xyz)
    elif results is not None:
        structure = read_results(results)
    else:
        return
    if structure is None:
        print("No complete structure in %s" % where)
        return
    if not compound in found or structure[0] < found[compound]["energy"]:
        found[compound] = { "energy": structure[0], "elem": structure[1],
                            "coords": structure[2], "where": where }

def directory_structures(found:dict, lotdir:str, selection):
    '''Add the optimized structures in the directories below
    lotdir/monomer-opt, for the compounds in the selection if there is one.'''
    optdir = os.path.join(lotdir, calctype)
    if not os.path.isdir(optdir):
        return
    for compound in sorted(os.listdir(optdir)):
        if selection is not None and not compound in selection:
            continue
        compdir = os.path.join(optdir, compound)
        if not os.path.isdir(compdir):
            continue
        for index in sorted(os.listdir(compdir)):
            content = []
            for name in [ index + output_xyz, results_json ]:
                path = os.path.join(compdir, index, name)
                content.append(None)
                if os.path.isfile(path):
                    with open(path, "r") as inf:
                        content[-1] = inf.read()
            add_structure(found, compound, content[0], content[1], os.path.join(compdir, index))

def database_structures(found:dict, names:list, method:str, basis:str, selection):
    '''Add the optimized structures in results databases.'''
    import results_db as rdb
    try:
        data = rdb.DataSet(names)
    except rdb.DBError as err:
        sys.exit("Cannot use the database %s: %s" % ( " ".join(names), str(err) ))
    try:
        sel = { "method": [ method ], "basis": [ basis ], "type": [ calctype ],
                "systems": selection }
        for row in rdb.select_calcs(data.con, sel):
            calc_id, mymethod, mybasis, mytype, compound, index = row[:6]
            content = []
            for kind in [ "xyz", "results" ]:
                name, data_kind = data.read_file(calc_id, kind)
                content.append(None if data_kind is None else data_kind.decode("utf-8"))
            member, member_id = data.member(calc_id)
            where = "%s: %s-%s/%s/%s/%s" % ( member["label"], method, basis, calctype, compound, index )
            add_structure(found, compound, content[0], content[1], where)
    finally:
        data.close()

def angle(a:list, b:list, c:list)->float:
    '''The angle a-b-c in degrees.'''
    u   = [ a[k] - b[k] for k in range(3) ]
    v   = [ c[k] - b[k] for k in range(3) ]
    cos = sum([ u[k]*v[k] for k in range(3) ]) / ( math.hypot(*u)*math.hypot(*v) )
    return math.degrees(math.acos(max(-1.0, min(1.0, cos))))

def bond_changes(elem:list, coords:list, bonds:set)->tuple:
    '''The bonds of the set (pairs of atoms counted from 0) that are
    broken in the structure and the pairs of atoms that formed a bond
    that is not in the set, judged from the distances.'''
    radius    = [ covalent_radius.get(e.capitalize(), default_radius) for e in elem ]
    neighbors = [ set() for e in elem ]
    for i, j in bonds:
        neighbors[i].add(j)
        neighbors[j].add(i)
    broken = set()
    formed = set()
    for i in range(len(elem)):
        for j in range(i+1, len(elem)):
            dist = math.dist(coords[i], coords[j])
            rsum = radius[i] + radius[j]
            if ( i, j ) in bonds:
                if dist > broken_factor*rsum:
                    broken.add(( i, j ))
            elif dist < bond_factor*rsum:
                common = neighbors[i] & neighbors[j]
                if ( len(common) == 0 or
                     min([ angle(coords[i], coords[k], coords[j]) for k in common ]) < ring3_angle ):
                    formed.add(( i, j ))
    return broken, formed

def table_bonds(lines:list, natom:int)->set:
    '''The pairs of atoms, counted from 0, in the lines of the bond table
    of a V2000 sdf file. Raises ValueError if a line cannot be read.'''
    pairs = set()
    for line in lines:
        i, j = int(line[0:3]) - 1, int(line[3:6]) - 1
        if not ( 0 <= i < natom and 0 <= j < natom ) or i == j:
            raise ValueError("bond %d-%d" % ( i+1, j+1 ))
        pairs.add(( min(i, j), max(i, j) ))
    return pairs

def pair_names(elem:list, pairs)->str:
    return ", ".join([ "%s%d-%s%d" % ( elem[i], i+1, elem[j], j+1 ) for i, j in sorted(pairs) ])

def stereo_smiles(lines:list):
    '''The SMILES with the stereochemistry that follows from the
    coordinates of the first structure in the lines of an sdf file. None
    if there is no RDKit or if it cannot interpret the structure.'''
    try:
        from rdkit import Chem, RDLogger
    except ImportError:
        return None
    RDLogger.DisableLog("rdApp.*")
    block = []
    for line in lines:
        block.append(line.rstrip("\r\n"))
        if block[-1].startswith("M  END"):
            break
    mol = Chem.MolFromMolBlock("\n".join(block) + "\n", removeHs=False)
    if mol is None:
        return None
    mol.GetConformer().Set3D(True)
    Chem.AssignStereochemistryFrom3D(mol, replaceExistingTags=True)
    return Chem.MolToSmiles(mol)

def have_rdkit()->bool:
    try:
        import rdkit
        return True
    except ImportError:
        return False

def update_sdf(path:str, structure:dict, method:str, basis:str, force:bool, dryrun:bool)->tuple:
    '''Put the coordinates of the structure into the first structure of
    an sdf file. Returns ( True, "" ) if the file changed (or would
    change in a dry run), ( False, "" ) if it has the structure already
    and ( False, reason ) if the file cannot be updated.'''
    # Without translation of the line endings, to keep these as they are
    with open(path, "r", newline="") as inf:
        lines = inf.read().splitlines(keepends=True)
    if len(lines) < 4 or lines[3].find("V2000") < 0:
        return False, "the file is not in V2000 format"
    try:
        natom = int(lines[3][0:3])
        nbond = int(lines[3][3:6])
        # Fixed columns, coordinates may run into each other
        oldelem   = [ line[31:34].strip() for line in lines[4:4+natom] ]
    except ValueError:
        return False, "cannot read the atoms in the file"
    try:
        oldbonds = table_bonds(lines[4+natom:4+natom+nbond], natom)
    except ValueError:
        return False, "cannot read the bonds in the file"
    elem   = structure["elem"]
    coords = structure["coords"]
    if len(oldelem) != natom or [ e.capitalize() for e in oldelem ] != [ e.capitalize() for e in elem ]:
        return False, ( "the atoms %s differ from %s in the file" % ( " ".join(elem), " ".join(oldelem) ) )
    if not force:
        # The bonds of the file against those that follow from the
        # distances in the optimized structure. The old coordinates are
        # not used: they may be poor enough to suggest bonds that are not
        # there.
        broken, formed = bond_changes(elem, coords, oldbonds)
        change = []
        if len(broken) > 0:
            change.append("broken: " + pair_names(oldelem, broken))
        if len(formed) > 0:
            change.append("formed: " + pair_names(oldelem, formed))
        if len(change) > 0:
            return False, "the bonds changed (%s), use -force if this is correct" % "; ".join(change)

    def replace(index:int, text:str):
        # Keep the end of the line
        line         = lines[index]
        lines[index] = text + line[len(line.rstrip("\r\n")):]

    original = list(lines)
    for i in range(natom):
        # No negative zeros
        xyz = [ round(x, 4) + 0.0 for x in coords[i] ]
        replace(4+i, "%10.4f%10.4f%10.4f%s" % ( xyz[0], xyz[1], xyz[2], lines[4+i].rstrip("\r\n")[30:] ))
    # The comment line, at most 80 characters
    replace(2, ( "Psi4 %s/%s optimization, energy %.8f Hartree" %
                 ( method, basis, structure["energy"] ) )[:80])
    # The data items of the first structure that describe the calculation
    items = { "program": "Psi4", "method": method, "basis": basis,
              "energy": "%.8f" % structure["energy"], "energy_unit": "Hartree" }
    eol   = lines[3][len(lines[3].rstrip("\r\n")):] or "\n"
    i     = 4 + natom + nbond
    while i < len(lines) and not lines[i].startswith("$$$$"):
        if lines[i].startswith(">"):
            for key in list(items.keys()):
                if lines[i].find("<%s>" % key) >= 0:
                    value = items.pop(key)
                    if ( i+1 < len(lines) and len(lines[i+1].strip()) > 0 and
                         not lines[i+1].startswith("$$$$") ):
                        replace(i+1, value)
                    else:
                        # An item without a value
                        lines.insert(i+1, value + eol)
        i += 1
    # The other items go to the end of the structure, which is line i
    if i == len(lines):
        # No end of the structure, as in a mol file
        while len(lines[-1].strip()) == 0:
            lines.pop()
        if not lines[-1].endswith(( "\r", "\n" )):
            lines[-1] += eol
        lines.append("$$$$" + eol)
        i = len(lines) - 1
    new = []
    if len(lines[i-1].strip()) > 0 and not lines[i-1].startswith("M  END"):
        # The item before has no empty line after its value
        new.append(eol)
    for key, value in items.items():
        new += [ ">  <%s>%s" % ( key, eol ), value + eol, eol ]
    lines[i:i] = new
    if lines == original:
        return False, ""
    if not force:
        old = stereo_smiles(original)
        new = stereo_smiles(lines)
        if old != new:
            return False, ( "the stereochemistry changed from %s to %s, use -force if this is correct" %
                            ( old, new ) )
    if not dryrun:
        with open(path, "w", newline="") as outf:
            outf.write("".join(lines))
    return True, ""

def read_selection(filename:str)->list:
    '''The compounds in a selection file, one per line.'''
    compounds = []
    with open(filename, "r") as inf:
        for line in inf:
            # ACT selection files have more information after a |
            words = line.split("|")[0].split()
            if len(words) > 0:
                compounds.append(words[0])
    return compounds

def parse_args():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-method", "--method", help="QM method of the optimizations, for instance MP2", type=str, required=True)
    parser.add_argument("-basis", "--basis", help="Basis set of the optimizations, for instance aug-cc-pvtz, including -fc for frozen core calculations", type=str, required=True)
    parser.add_argument("-compounds", "--compounds", help="The directory with the structures to update, compound.sdf, for instance share/COMPOUNDS in your copy of the ACT-utilities repository", type=str, required=True)
    parser.add_argument("-monomers", "--monomers", help="Selection file with the compounds to update, one per line. Default is all compounds that have an optimized structure", type=str, default=None)
    parser.add_argument("-db", "--db", nargs="+", help="Results database(s) or manifest(s) of results_db.py to take optimized structures from, next to those in the directories", type=str, default=None)
    parser.add_argument("-force", "--force", help="Update a structure also if bonds formed or broke during the optimization, judged from the distances between the atoms against the bond table of the file, or if it is another stereoisomer", action="store_true")
    parser.add_argument("-dryrun", "--dryrun", help="Print what would be done without changing any file", action="store_true")
    return parser.parse_args()

def main():
    args = parse_args()
    if not os.path.isdir(args.compounds):
        sys.exit("No such directory %s" % args.compounds)
    selection = read_selection(args.monomers) if args.monomers else None
    found     = {}
    directory_structures(found, "%s-%s" % ( args.method, args.basis ), selection)
    if args.db:
        database_structures(found, args.db, args.method, args.basis, selection)

    if not args.force and not have_rdkit():
        print("RDKit is not installed, therefore the stereochemistry of the structures is not checked.")
    updated   = 0
    unchanged = 0
    problems  = []
    for compound in sorted(found.keys()):
        structure = found[compound]
        sdf       = os.path.join(args.compounds, compound + ".sdf")
        if not os.path.isfile(sdf):
            problems.append(( compound, "there is no file %s" % sdf ))
            continue
        changed, reason = update_sdf(sdf, structure, args.method, args.basis, args.force, args.dryrun)
        if changed:
            updated += 1
            print("%s: %s from %s, energy %.8f Hartree" %
                  ( compound, "would be updated" if args.dryrun else "updated",
                    structure["where"], structure["energy"] ))
        elif len(reason) == 0:
            unchanged += 1
        else:
            problems.append(( compound, "%s (%s)" % ( reason, structure["where"] ) ))
    for compound in dict.fromkeys(selection or []):
        if not compound in found:
            problems.append(( compound, "no optimized structure at the %s/%s level of theory" %
                              ( args.method, args.basis ) ))

    print("%s %d structures in %s, %d had the optimized structure already." %
          ( "Would update" if args.dryrun else "Updated", updated, args.compounds, unchanged ))
    if len(problems) > 0:
        print("%d compounds were not updated:" % len(problems))
        for compound, reason in problems:
            print("  %s: %s" % ( compound, reason ))

if __name__ == "__main__":
    main()
