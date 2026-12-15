#!/usr/bin/env python3
'''Tests of update_compounds.py, which puts the structures of geometry
optimizations into the sdf files of the compounds. The optimizations are
made up here: files index-output.xyz as run_calcs.py -opt writes them.'''

import os, shutil, subprocess, sys
import pytest

here      = os.path.dirname(os.path.abspath(__file__))
saptact   = os.path.dirname(here)
sys.path.insert(0, saptact)
import results_db as rdb

script    = os.path.join(saptact, "update_compounds.py")
compounds = os.path.join(here, "compounds")
data      = os.path.join(here, "data")
method    = "MP2"
basis     = "aug-cc-pvtz"
optdir    = os.path.join("%s-%s" % ( method, basis ), "monomer-opt")
# An optimized water, not in the frame of the file in tests/compounds
water     = [ ( "O", [ 0.1, 0.0, 0.0659148 ] ),
              ( "H", [ 0.1, 0.7566199, -0.5230579 ] ),
              ( "H", [ 0.1, -0.7566199, -0.5230579 ] ) ]

def write_xyz(root, compound:str, index:str, energy:float, atoms:list):
    '''The output file of an optimization.'''
    mydir = root / optdir / compound / index
    os.makedirs(mydir, exist_ok=True)
    with open(mydir / ( index + "-output.xyz" ), "w") as outf:
        outf.write("%5d\n%12.8f\n" % ( len(atoms), energy ))
        for elem, xyz in atoms:
            outf.write("%5s  %12.8f  %12.8f  %12.8f\n" % ( elem, xyz[0], xyz[1], xyz[2] ))

def read_atoms(path)->list:
    '''The atoms of the first structure in an sdf file.'''
    with open(path, "r") as inf:
        lines = inf.read().splitlines()
    natom = int(lines[3][0:3])
    return [ ( line[31:34].strip(), [ float(line[0:10]), float(line[10:20]), float(line[20:30]) ] )
             for line in lines[4:4+natom] ]

def read_text(path)->str:
    with open(path, "r", newline="") as inf:
        return inf.read()

@pytest.fixture
def root(tmp_path):
    '''A working directory with copies of the structures of the compounds.'''
    root = tmp_path / "root"
    shutil.copytree(compounds, root / "COMPOUNDS")
    return root

def update(root, flags:list=[])->str:
    run = subprocess.run([ sys.executable, script, "-method", method, "-basis", basis,
                           "-compounds", "COMPOUNDS" ] + flags,
                         cwd=root, capture_output=True, text=True)
    assert run.returncode == 0, run.stderr
    return run.stdout

def test_lowest_energy_structure(root):
    sdf      = root / "COMPOUNDS" / "water.sdf"
    original = read_text(sdf).splitlines()
    higher   = [ ( elem, [ x + 0.5 for x in xyz ] ) for elem, xyz in water ]
    write_xyz(root, "water", "0000", -76.30, higher)
    write_xyz(root, "water", "0001", -76.34409167, water)
    write_xyz(root, "water", "0002", -76.31, higher)
    stdout = update(root)
    assert "water: updated from %s," % os.path.join(optdir, "water", "0001") in stdout
    assert "Updated 1 structures in COMPOUNDS, 0 had the optimized structure already." in stdout
    lines = read_text(sdf).splitlines()
    assert lines[4:7] == [ "    0.1000    0.0000    0.0659 O   0  0  0  0  0  0  0  0  0  0  0  0",
                           "    0.1000    0.7566   -0.5231 H   0  0  0  0  0  0  0  0  0  0  0  0",
                           "    0.1000   -0.7566   -0.5231 H   0  0  0  0  0  0  0  0  0  0  0  0" ]
    assert lines[2] == "Psi4 MP2/aug-cc-pvtz optimization, energy -76.34409167 Hartree"
    # All else is as it was, but for the data items at the end
    assert lines[:2] == original[:2] and lines[3] == original[3] and lines[7:10] == original[7:10]
    assert lines[10:] == [ ">  <program>", "Psi4", "", ">  <method>", method, "", ">  <basis>", basis, "",
                           ">  <energy>", "-76.34409167", "", ">  <energy_unit>", "Hartree", "", "$$$$" ]

    # Nothing to do the second time
    updated = read_text(sdf)
    stdout  = update(root)
    assert "Updated 0 structures in COMPOUNDS, 1 had the optimized structure already." in stdout
    assert read_text(sdf) == updated

def test_data_items_and_atom_properties(root):
    sdf      = root / "COMPOUNDS" / "alanine.sdf"
    original = read_text(sdf).splitlines()
    moved    = [ ( elem, [ xyz[0] + 1, xyz[1] - 2, xyz[2] + 3 ] ) for elem, xyz in read_atoms(sdf) ]
    write_xyz(root, "alanine", "0000", -323.0, moved)
    assert "alanine: updated" in update(root)
    lines = read_text(sdf).splitlines()
    assert read_atoms(sdf) == [ ( elem, [ pytest.approx(x, abs=1e-4) for x in xyz ] ) for elem, xyz in moved ]
    # The chirality flag of the second atom and the bonds
    assert lines[5][30:] == original[5][30:] == " C   0  0  2  0  0  0  0  0  0  0  0  0"
    assert lines[17:30] == original[17:30]
    # The items the file has are changed, the energy is added after them
    assert lines[30:] == [ ">  <program>", "Psi4", "", ">  <basis>", basis, "", ">  <method>", method, "",
                           ">  <energy>", "-323.00000000", "", ">  <energy_unit>", "Hartree", "", "$$$$" ]
    assert len(lines) == len(original) + 6

    # The energy of another optimization replaces it
    write_xyz(root, "alanine", "0001", -323.5, moved)
    assert "alanine: updated" in update(root)
    newer = read_text(sdf).splitlines()
    assert newer[39:41] == [ ">  <energy>", "-323.50000000" ]
    assert [ i for i in range(len(lines)) if lines[i] != newer[i] ] == [ 2, 40 ] and len(newer) == len(lines)

def test_bonds_changed(root):
    sdf      = root / "COMPOUNDS" / "alanine.sdf"
    original = read_text(sdf)
    atoms    = read_atoms(sdf)
    # The proton of the acid, atom 7, moves to the nitrogen, atom 1
    nitrogen = atoms[0][1]
    atoms[6] = ( "H", [ nitrogen[0] + 0.3, nitrogen[1] + 0.9, nitrogen[2] + 0.3 ] )
    write_xyz(root, "alanine", "0000", -323.0, atoms)
    stdout = update(root)
    assert "Updated 0 structures" in stdout and "1 compounds were not updated:" in stdout
    assert "alanine: the bonds changed (broken: O4-H7; formed: N1-H7), use -force if this is correct" in stdout
    assert read_text(sdf) == original

    assert "alanine: updated" in update(root, [ "-force" ])
    assert read_atoms(sdf)[6][1] == [ pytest.approx(x, abs=1e-4) for x in atoms[6][1] ]

def test_poor_original_structure(root):
    # The B-C bonds in the file are 1.14 Angstrom, which puts carbons 2
    # and 4 at 1.91 Angstrom, close enough to look bonded. Only the bond
    # table counts, so an optimized structure with normal B-C bonds,
    # every methyl group moved outwards, is no change of the bonds.
    sdf   = root / "COMPOUNDS" / "trimethylborane.sdf"
    atoms = read_atoms(sdf)
    boron = atoms[0][1]
    # The atoms of every methyl group, carbon first, from the bond table
    methyl = [ [ 1, 10, 11, 12 ], [ 2, 7, 8, 9 ], [ 3, 4, 5, 6 ] ]
    for members in methyl:
        bc     = [ atoms[members[0]][1][k] - boron[k] for k in range(3) ]
        length = sum([ x*x for x in bc ])**0.5
        shift  = [ x*(1.58 - length)/length for x in bc ]
        for i in members:
            atoms[i] = ( atoms[i][0], [ atoms[i][1][k] + shift[k] for k in range(3) ] )
    write_xyz(root, "trimethylborane", "0000", -183.0, atoms)
    stdout = update(root)
    assert "trimethylborane: updated" in stdout and "the bonds changed" not in stdout
    assert read_atoms(sdf) == [ ( elem, [ pytest.approx(x, abs=1e-4) for x in xyz ] ) for elem, xyz in atoms ]

# MP2/aug-cc-pvtz structures, in the atom order of the files in tests/compounds
mp2 = {
    # The iodines are 3.56 Angstrom apart, less than 1.3 times the sum of
    # the radii, but the angle at the carbon is 115 degrees
    "diiodomethane": [ ( "I", [ 1.78089691, 0.0, -0.06408710 ] ), ( "C", [ 0.0, 0.0, 1.07308500 ] ),
                       ( "H", [ 0.0, 0.89029565, 1.68127377 ] ), ( "H", [ 0.0, -0.89029565, 1.68127377 ] ),
                       ( "I", [ -1.78089691, 0.0, -0.06408710 ] ) ],
    # Sulfur and carbon 4 across the four-membered ring, angles of 85 and 94 degrees
    "4H-thiazete": [ ( "S", [ 0.92009314, 0.27687936, -0.00004038 ] ), ( "N", [ -0.71752927, 0.92003512, 0.00008574 ] ),
                     ( "C", [ -0.14370291, -1.21801572, -0.00006294 ] ), ( "C", [ -1.26750516, -0.25284225, 0.00008672 ] ),
                     ( "H", [ -0.04003702, -1.82237120, 0.89521756 ] ), ( "H", [ -0.04015466, -1.82214167, -0.89558216 ] ),
                     ( "H", [ -2.33607207, -0.40919756, 0.00017118 ] ) ],
    # O-F bonds of 1.62 Angstrom, 1.31 times the sum of the radii
    "perfluoroperoxide": [ ( "O", [ -0.52275591, -0.25190190, 0.58771429 ] ), ( "O", [ 0.52275591, 0.25190190, 0.58771429 ] ),
                           ( "F", [ 0.57252729, 1.45063990, -0.49480158 ] ), ( "F", [ -0.57252729, -1.45063990, -0.49480158 ] ) ],
    # Two hydrogens moved to bridges between the borons, B-B-H angles of 57 degrees
    "boranylborane": [ ( "B", [ -0.72791958, -0.00087843, -0.06115538 ] ), ( "B", [ 0.72785440, 0.00079727, -0.06207401 ] ),
                       ( "H", [ -1.88688342, -0.00200563, 0.06330821 ] ), ( "H", [ 1.88686920, 0.00236959, 0.06117100 ] ),
                       ( "H", [ -0.00066860, 0.89095084, 0.61095403 ] ), ( "H", [ 0.00139487, -0.89042826, 0.61070326 ] ) ],
    # The S-N bond broke: 2.44 Angstrom, 1.38 times the sum of the radii
    "sulfinyl-nitrite": [ ( "S", [ -1.02026181, 0.01224537, 0.45360382 ] ), ( "O", [ -0.29194712, -1.10118304, -0.31315109 ] ),
                          ( "O", [ 1.45703067, 0.07696357, -0.50996245 ] ), ( "N", [ 1.10643489, 1.08264539, -0.05737458 ] ),
                          ( "H", [ -1.49730185, 0.82398206, -0.52945927 ] ) ] }

def write_mp2(root, compound:str):
    # Moved by 1 Angstrom, as some files have the structure already
    atoms = [ ( elem, [ xyz[0] + 1.0, xyz[1], xyz[2] ] ) for elem, xyz in mp2[compound] ]
    write_xyz(root, compound, "0000", -100.0, atoms)
    return atoms

@pytest.mark.parametrize("compound", [ "diiodomethane", "4H-thiazete", "perfluoroperoxide" ])
def test_no_bond_change(root, compound):
    atoms  = write_mp2(root, compound)
    stdout = update(root)
    assert "%s: updated" % compound in stdout and "the bonds changed" not in stdout
    assert read_atoms(root / "COMPOUNDS" / ( compound + ".sdf" )) == [ ( elem, [ pytest.approx(x, abs=1e-4) for x in xyz ] ) for elem, xyz in atoms ]

@pytest.mark.parametrize("compound, change", [ ( "boranylborane", "formed: B1-H6, B2-H5" ),
                                               ( "sulfinyl-nitrite", "broken: S1-N4" ) ])
def test_bond_change(root, compound, change):
    sdf      = root / "COMPOUNDS" / ( compound + ".sdf" )
    original = read_text(sdf)
    write_mp2(root, compound)
    stdout   = update(root)
    assert "%s: the bonds changed (%s), use -force if this is correct" % ( compound, change ) in stdout
    assert read_text(sdf) == original

def test_other_stereoisomer(root):
    pytest.importorskip("rdkit")
    sdf      = root / "COMPOUNDS" / "alanine.sdf"
    original = read_text(sdf)
    # The mirror image has the same bonds
    mirror   = [ ( elem, [ -xyz[0], xyz[1], xyz[2] ] ) for elem, xyz in read_atoms(sdf) ]
    write_xyz(root, "alanine", "0000", -323.0, mirror)
    stdout = update(root)
    assert "alanine: the stereochemistry changed from " in stdout and "[C@" in stdout
    assert "use -force if this is correct" in stdout
    assert read_text(sdf) == original

    assert "alanine: updated" in update(root, [ "-force" ])
    assert read_atoms(sdf) == [ ( elem, [ pytest.approx(x, abs=1e-4) for x in xyz ] ) for elem, xyz in mirror ]

def test_other_atoms(root):
    sdf      = root / "COMPOUNDS" / "water.sdf"
    original = read_text(sdf)
    # Another order of the atoms, and another compound
    write_xyz(root, "water", "0000", -76.3, [ water[1], water[0], water[2] ])
    write_xyz(root, "ethanol-trans", "0000", -154.0, water)
    stdout = update(root, [ "-force" ])
    assert "water: the atoms H O H differ from O H H in the file" in stdout
    assert "ethanol-trans: the atoms O H H differ from" in stdout
    assert read_text(sdf) == original

def test_selection_and_dryrun(root):
    sdf      = root / "COMPOUNDS" / "water.sdf"
    original = read_text(sdf)
    write_xyz(root, "water", "0000", -76.34409167, water)
    write_xyz(root, "alanine", "0000", -323.0, read_atoms(root / "COMPOUNDS" / "alanine.sdf"))
    write_xyz(root, "neon", "0000", -128.8, [ ( "Ne", [ 0.0, 0.0, 0.0 ] ) ])
    # An optimization that did not finish
    os.makedirs(root / optdir / "1-butanol" / "0000")
    with open(root / "sel.dat", "w") as outf:
        outf.write("water\nneon\n1-butanol|Train\n")

    stdout = update(root, [ "-monomers", "sel.dat", "-dryrun" ])
    assert "water: would be updated" in stdout and "Would update 1 structures" in stdout
    assert read_text(sdf) == original

    stdout = update(root, [ "-monomers", "sel.dat" ])
    assert "water: updated" in stdout and not "alanine" in stdout
    assert "2 compounds were not updated:" in stdout
    assert "neon: there is no file %s" % os.path.join("COMPOUNDS", "neon.sdf") in stdout
    assert "1-butanol: no optimized structure at the MP2/aug-cc-pvtz level of theory" in stdout
    assert read_text(sdf) != original

def test_structure_from_results_json(root):
    # The optimization of water in the test data has no output file
    calc = os.path.join(optdir, "water", "0000")
    shutil.copytree(os.path.join(data, calc), root / calc)
    # One without a structure, and one that the output file overrules
    os.makedirs(root / optdir / "water" / "0001")
    with open(root / optdir / "water" / "0001" / "results.json", "w") as outf:
        outf.write('{ "energies": { "energy": -77.0 }, "mols": [] }\n')
    shutil.copytree(root / calc, root / optdir / "alanine" / "0000")
    alanine = read_atoms(root / "COMPOUNDS" / "alanine.sdf")
    write_xyz(root, "alanine", "0000", -323.0, alanine)
    stdout = update(root)
    assert "No complete structure in %s" % os.path.join(optdir, "water", "0001") in stdout
    assert "water: updated from %s, energy -76.34409167 Hartree" % calc in stdout
    assert "alanine: updated" in stdout
    lines = read_text(root / "COMPOUNDS" / "water.sdf").splitlines()
    assert lines[4:7] == [ "    0.0000    0.0000    0.0659 O   0  0  0  0  0  0  0  0  0  0  0  0",
                           "    0.0000    0.7566   -0.5231 H   0  0  0  0  0  0  0  0  0  0  0  0",
                           "    0.0000   -0.7566   -0.5231 H   0  0  0  0  0  0  0  0  0  0  0  0" ]
    assert [ elem for elem, xyz in read_atoms(root / "COMPOUNDS" / "alanine.sdf") ] == [ elem for elem, xyz in alanine ]

def test_line_endings_kept(root):
    sdf = root / "COMPOUNDS" / "water.sdf"
    with open(sdf, "w", newline="") as outf:
        outf.write(read_text(os.path.join(compounds, "water.sdf")).replace("\n", "\r\n"))
    write_xyz(root, "water", "0000", -76.34409167, water)
    assert "water: updated" in update(root)
    text = read_text(sdf)
    assert text.count("\r\n") == text.count("\n") == 26
    assert "    0.1000    0.7566   -0.5231 H   0  0  0  0  0  0  0  0  0  0  0  0\r\n" in text

def test_data_items_in_other_files(root):
    sdf   = root / "COMPOUNDS" / "water.sdf"
    lines = read_text(os.path.join(compounds, "water.sdf")).splitlines()
    assert lines[-2:] == [ "M  END", "$$$$" ]
    variants = {
        # A mol file, without the end of the structure
        "mol":      ( lines[:-1] + [ "", "" ], [] ),
        # No newline at the end of the file
        "newline":  ( lines[:-1], [] ),
        # An item without an empty line after it, and one without a value
        "items":    ( lines[:-1] + [ "> <PUBCHEM_COMPOUND_CID>", "962", ">  <method>", "", "$$$$" ],
                      [ "> <PUBCHEM_COMPOUND_CID>", "962", ">  <method>", method, "" ] ),
        # A second structure, that stays as it is
        "second":   ( lines + lines, [] ) }
    write_xyz(root, "water", "0000", -76.34409167, water)
    for name, ( content, kept ) in variants.items():
        with open(sdf, "w") as outf:
            outf.write("\n".join(content) + ( "" if name == "newline" else "\n" ))
        assert "water: updated" in update(root), name
        expect = lines[:2] + [ "Psi4 MP2/aug-cc-pvtz optimization, energy -76.34409167 Hartree", lines[3],
                               "    0.1000    0.0000    0.0659 O   0  0  0  0  0  0  0  0  0  0  0  0",
                               "    0.1000    0.7566   -0.5231 H   0  0  0  0  0  0  0  0  0  0  0  0",
                               "    0.1000   -0.7566   -0.5231 H   0  0  0  0  0  0  0  0  0  0  0  0" ]
        expect += lines[7:10] + kept + [ ">  <program>", "Psi4", "" ]
        if name != "items":
            expect += [ ">  <method>", method, "" ]
        expect += [ ">  <basis>", basis, "", ">  <energy>", "-76.34409167", "",
                    ">  <energy_unit>", "Hartree", "", "$$$$" ]
        if name == "second":
            expect += lines
        text = read_text(sdf)
        assert text.splitlines() == expect and text.endswith("$$$$\n"), name
        # Nothing to do the second time
        assert "Updated 0 structures" in update(root), name
        assert read_text(sdf) == text, name

def test_data_items_read_by_rdkit(root):
    Chem = pytest.importorskip("rdkit.Chem")
    write_xyz(root, "alanine", "0000", -323.0, read_atoms(root / "COMPOUNDS" / "alanine.sdf"))
    write_xyz(root, "water", "0000", -76.34409167, water)
    update(root)
    for compound, energy in [ ( "alanine", -323.0 ), ( "water", -76.34409167 ) ]:
        mols = list(Chem.SDMolSupplier(str(root / "COMPOUNDS" / ( compound + ".sdf" )), removeHs=False))
        assert len(mols) == 1 and mols[0] is not None
        props = mols[0].GetPropsAsDict()
        assert props["energy"] == pytest.approx(energy, abs=1e-8) and props["energy_unit"] == "Hartree"
        assert ( props["program"], props["method"], props["basis"] ) == ( "Psi4", method, basis )

def test_structure_from_database(root, tmp_path):
    # The optimization of water in the test data, with an output file
    calc = os.path.join(optdir, "water", "0000")
    shutil.copytree(os.path.join(data, calc), root / calc)
    os.remove(root / calc / "results.json")
    write_xyz(root, "water", "0000", -76.34409167, water)
    path = rdb.create_db(str(tmp_path / "opt"))
    con  = rdb.open_db(path, readonly=False)
    try:
        summary = rdb.add_calcs(con, str(root), method, basis,
                                monoq={ "water": { "charge": 0, "mult": 1, "natom": 3 } })
    finally:
        con.close()
    # The database is all there is
    shutil.rmtree(root / ( "%s-%s" % ( method, basis ) ))

    assert "Updated 0 structures" in update(root)
    stdout = update(root, [ "-db", path ])
    assert "water: updated from opt.db: %s" % os.path.join(optdir, "water", "0000") in stdout
    assert read_atoms(root / "COMPOUNDS" / "water.sdf") == [
        ( elem, [ pytest.approx(x, abs=1e-4) for x in xyz ] ) for elem, xyz in water ]
    # Another level of theory
    assert "Updated 0 structures" in update(root, [ "-db", path, "-basis", "aug-cc-pvdz" ])
