'''Tests of generate_conformations.py. Run them with

    pytest tests

The structures in tests/compounds are those of ACT-utilities. Most tests
need RDKit only; those of the command line need ACT-utilities as well,
for the names of the compounds.'''

import os, subprocess, sys
import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("rdkit")
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign

here = os.path.dirname(os.path.abspath(__file__))
top  = os.path.dirname(here)
sys.path.insert(0, top)
import generate_conformations as gc

compounds = os.path.join(here, "compounds")
script    = os.path.join(top, "generate_conformations.py")

def structure(name:str):
    return gc.read_structure(os.path.join(compounds, name + ".sdf"))

def from_smiles(smiles:str):
    '''A molecule with hydrogens and coordinates'''
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=1) == 0
    return mol

def generate(mol, nconf=20, ntry=200, bondtol=0.05, angletol=0.10, improper=5.0, mirror=False):
    return gc.generate_conformations(mol, nconf, ntry, bondtol, angletol, improper,
                                     seed=1, ncores=1, mirror=mirror)

def rdkit_rmsd(mol, atoms:list, x1, x2)->float:
    '''The RMSD of RDKit with symmetry, without mirror images, for the
    atoms of mol in the list.'''
    sub = Chem.RWMol(mol)
    for i in sorted(set(range(mol.GetNumAtoms())) - set(atoms), reverse=True):
        sub.RemoveAtom(i)
    sub = sub.GetMol()
    sub.RemoveAllConformers()
    for x in [ x1, x2 ]:
        conf = Chem.Conformer(len(atoms))
        for i, atom in enumerate(atoms):
            conf.SetAtomPosition(i, [ float(c) for c in x[atom] ])
        sub.AddConformer(conf, assignId=True)
    return rdMolAlign.GetBestRMS(sub, sub, prbId=1, refId=0)

def test_read_selection(tmp_path):
    sel = tmp_path / "sel.dat"
    sel.write_text("water\n\n  ethanol  \n1-butanol|Train\nwater\n")
    assert gc.read_selection(str(sel)) == [ "water", "ethanol", "1-butanol" ]

def test_internal_coordinates():
    mol = structure("water")
    bonds, angles = gc.internal_coordinates(mol)
    assert bonds.tolist() == [ [ 0, 1 ], [ 0, 2 ] ] and angles.tolist() == [ [ 1, 0, 2 ] ]
    r, a = gc.measure(mol.GetConformer().GetPositions(), bonds, angles)
    assert r == pytest.approx([ 0.9618, 0.9618 ], abs=1e-3) and a == pytest.approx([ 105.06 ], abs=0.01)
    # Nine bonds less the ring closure: 3 + 3x6 angles around carbon and one on oxygen
    mol = structure("ethanol-trans")
    bonds, angles = gc.internal_coordinates(mol)
    assert bonds.shape == ( 8, 2 ) and angles.shape == ( 13, 3 )
    # Atoms without bonds
    mol = from_smiles("[Ne]")
    bonds, angles = gc.internal_coordinates(mol)
    assert bonds.shape == ( 0, 2 ) and angles.shape == ( 0, 3 )

def test_reference_bounds():
    # The bonds can vary as much as the limit allows
    mol = structure("ethanol-trans")
    bonds, angles = gc.internal_coordinates(mol)
    x  = mol.GetConformer().GetPositions()
    bm = gc.reference_bounds(mol, bonds, angles, 0.05, 0.10)
    for i, j in bonds:
        lo, hi = min(i, j), max(i, j)
        dist   = np.linalg.norm(x[i] - x[j])
        assert bm[hi, lo] == pytest.approx(0.95*dist) and bm[lo, hi] == pytest.approx(1.05*dist)
    # The structure is within the bounds for all pairs
    for i in range(mol.GetNumAtoms()):
        for j in range(i + 1, mol.GetNumAtoms()):
            assert bm[j, i] <= np.linalg.norm(x[i] - x[j]) <= bm[i, j]
    # Water: any bond lengths and distance between the hydrogens within
    # the bounds give an angle within the limit, and the shortest and the
    # longest bonds reach it
    mol = structure("water")
    bonds, angles = gc.internal_coordinates(mol)
    bm  = gc.reference_bounds(mol, bonds, angles, 0.05, 0.10)
    r0, a0 = gc.measure(mol.GetConformer().GetPositions(), bonds, angles)
    def angle(r, d):
        return np.degrees(np.arccos((2*r*r - d*d)/(2*r*r)))
    rmin, rmax, dmin, dmax = bm[1, 0], bm[0, 1], bm[2, 1], bm[1, 2]
    assert rmin == pytest.approx(0.95*r0[0]) and dmin < dmax
    assert angle(rmax, dmin) == pytest.approx(0.9*a0[0]) and angle(rmin, dmax) == pytest.approx(1.1*a0[0])
    for r in np.linspace(rmin, rmax, 5):
        for d in np.linspace(dmin, dmax, 5):
            assert abs(angle(r, d)/a0[0] - 1) <= 0.10 + 1e-9

@pytest.mark.parametrize("name", [ "ethanol-trans", "1-butanol", "alanine" ])
def test_bonds_and_angles_within_limits(name):
    mol = structure(name)
    x, stats = generate(mol)
    assert x.shape[0] > 1 and x.shape[1:] == ( mol.GetNumAtoms(), 3 )
    bonds, angles = gc.internal_coordinates(mol)
    r0, a0 = gc.measure(mol.GetConformer().GetPositions(), bonds, angles)
    r, a   = gc.measure(x, bonds, angles)
    assert np.abs(r/r0 - 1).max() <= 0.05 and np.abs(a/a0 - 1).max() <= 0.10
    assert stats["bond"] == pytest.approx(np.abs(r/r0 - 1).max())
    assert stats["angle"] == pytest.approx(np.abs(a/a0 - 1).max())
    # and they use the room the limits give
    assert stats["bond"] > 0.045 and stats["angle"] > 0.08
    assert stats["valid"] >= 20 and stats["embedded"] % 200 == 0

def test_impropers():
    # Benzene is planar: all six carbons, with three neighbours each
    mol   = from_smiles("c1ccccc1")
    x0    = mol.GetConformer().GetPositions()
    quads = gc.planar_centres(mol, x0, 5.0)
    assert sorted(quads[:, 0].tolist()) == list(range(6))
    assert np.abs(gc.impropers(x0, quads)).max() < 1
    # Pushing a carbon out of the plane of its neighbours
    x1    = x0.copy()
    c     = quads[0]
    nrm   = np.cross(x0[c[2]] - x0[c[1]], x0[c[3]] - x0[c[1]])
    x1[c[0]] += 0.2*nrm/np.linalg.norm(nrm)
    phi   = gc.impropers(np.array([ x0, x1 ]), quads[:1])
    assert abs(phi[0, 0]) < 1 and abs(phi[1, 0]) > 10
    # The nitrogen of ammonia is pyramidal, hence not checked
    mol   = from_smiles("N")
    quads = gc.planar_centres(mol, mol.GetConformer().GetPositions(), 5.0)
    assert len(quads) == 0
    assert len(gc.planar_centres(mol, mol.GetConformer().GetPositions(), 90.0)) == 1
    # Water has no atom with three neighbours
    assert gc.planar_centres(structure("water"), structure("water").GetConformer().GetPositions(), 5.0).shape == ( 0, 4 )

def test_planar_atoms_stay_planar():
    # The carboxyl carbon and maybe the nitrogen of alanine are planar
    mol   = structure("alanine")
    x0    = mol.GetConformer().GetPositions()
    quads = gc.planar_centres(mol, x0, 5.0)
    assert mol.GetAtomWithIdx(int(quads[0, 0])).GetSymbol() in [ "C", "N" ] and len(quads) >= 1
    x, stats = generate(mol, mirror=True)
    assert np.abs(gc.impropers(x, quads)).max() <= 5.0
    assert stats["improper"] == pytest.approx(np.abs(gc.impropers(x, quads)).max())
    # ETKDG keeps them planar, plain distance geometry does not
    bonds, angles = gc.internal_coordinates(mol)
    y = gc.embed(mol, 50, 1, 1, gc.reference_bounds(mol, bonds, angles, 0.05, 0.10), plain=True)
    assert np.sum(np.abs(gc.impropers(y, quads)).max(axis=1) > 5.0) > 10

def test_fallback_for_a_sulfine():
    # RDKit makes the sulfur of N=S=O linear, the input structure has an
    # angle of about 117 degrees. Plain distance geometry follows that.
    mol = structure("thionylimide")
    assert mol.GetNumAtoms() == 4
    x, stats = generate(mol)
    assert stats["method"] == gc.FALLBACK and x.shape[0] == 20
    bonds, angles = gc.internal_coordinates(mol)
    r0, a0 = gc.measure(mol.GetConformer().GetPositions(), bonds, angles)
    assert a0.min() < 130
    r, a = gc.measure(x, bonds, angles)
    assert np.abs(r/r0 - 1).max() <= 0.05 and np.abs(a/a0 - 1).max() <= 0.10
    # but ETKDG does not
    x = gc.embed(mol, 50, 1, 1, gc.reference_bounds(mol, bonds, angles, 0.05, 0.10))
    dr, da = gc.deviations(x, bonds, angles, r0, a0)
    assert x.shape[0] > 0 and np.all(da > 0.10)

def test_fallback_keeps_chirality():
    # RDKit cannot embed this strained compound with its check of the
    # chirality, without that the chirality is checked here
    mol = structure("4-oxa-2-thiabicyclo-1.1.0-butane")
    bonds, angles = gc.internal_coordinates(mol)
    assert gc.embed(mol, 20, 1, 1, gc.reference_bounds(mol, bonds, angles, 0.05, 0.10)).shape[0] == 0
    x, stats = generate(mol, mirror=True)
    assert stats["method"] == gc.FALLBACK and x.shape[0] == 20
    want = Chem.FindMolChiralCenters(mol, useLegacyImplementation=False)
    assert len(want) == 2
    reference = gc.stereo(mol, mol.GetConformer().GetPositions())
    for xk in x:
        assert gc.stereo(mol, xk) == reference
    # This compound is its own mirror image, alanine is not
    assert gc.stereo(mol, x[0]*[ 1, 1, -1 ]) == reference
    ala = structure("alanine")
    x0  = ala.GetConformer().GetPositions()
    assert gc.stereo(ala, x0*[ 1, 1, -1 ]) != gc.stereo(ala, x0)

def test_input_structure_as_last_resort():
    # No embedded conformation has the bonds within this limit, with
    # neither method. Which compounds end up here in practice, like this
    # sulfine, depends on the random numbers of RDKit.
    mol = structure("3-sulfinylprop-1-ene")
    x, stats = generate(mol, bondtol=1e-6)
    assert stats["method"] == gc.INPUT and stats["valid"] == 0 and stats["rmsd"] is None
    assert x.shape[0] == 1 and np.array_equal(x[0], mol.GetConformer().GetPositions())
    assert stats["bond"] == stats["angle"] == stats["improper"] == 0

def test_tighter_limits():
    mol = structure("1-butanol")
    x, stats = generate(mol, bondtol=0.02, angletol=0.06)
    assert 0 < stats["valid"] < stats["embedded"]
    bonds, angles = gc.internal_coordinates(mol)
    r0, a0 = gc.measure(mol.GetConformer().GetPositions(), bonds, angles)
    r, a   = gc.measure(x, bonds, angles)
    assert np.abs(r/r0 - 1).max() <= 0.02 and np.abs(a/a0 - 1).max() <= 0.06

def test_narrower_bounds_when_too_few():
    # Few conformations of butanol have all bonds and angles within the
    # limits with bounds at the limits, more are embedded with narrower ones
    mol = structure("1-butanol")
    bonds, angles = gc.internal_coordinates(mol)
    r0, a0 = gc.measure(mol.GetConformer().GetPositions(), bonds, angles)
    x      = gc.embed(mol, 100, 1, 1, gc.reference_bounds(mol, bonds, angles, 0.05, 0.10))
    dr, da = gc.deviations(x, bonds, angles, r0, a0)
    assert np.sum(np.logical_and(dr <= 0.05, da <= 0.10)) < 50
    x, stats = generate(mol, nconf=50, ntry=100)
    assert x.shape[0] == 50 and stats["embedded"] > 100 and stats["valid"] >= 50
    assert stats["bond"] <= 0.05 and stats["angle"] <= 0.10

def test_rdkit_bounds_miss_the_limits():
    # Why the distance bounds are taken from the structure: with those
    # of RDKit fewer conformations are within the limits
    mol = structure("alanine")
    bonds, angles = gc.internal_coordinates(mol)
    r0, a0 = gc.measure(mol.GetConformer().GetPositions(), bonds, angles)
    count  = []
    for bounds in [ None, gc.reference_bounds(mol, bonds, angles, 0.05, 0.10) ]:
        x      = gc.embed(mol, 200, 1, 1, bounds)
        dr, da = gc.deviations(x, bonds, angles, r0, a0)
        count.append(int(np.logical_and(dr <= 0.05, da <= 0.10).sum()))
    assert count[1] >= 20 and count[0] < count[1]

def test_symmetry_permutations():
    def nperm(mol):
        atoms = gc.rmsd_atoms(mol)
        perms = gc.symmetry_permutations(mol, atoms)
        # The first leaves the atoms in place and all are different
        assert perms[0].tolist() == list(range(len(atoms)))
        assert len(set(tuple(p) for p in perms.tolist())) == len(perms)
        return len(atoms), len(perms)
    # natom without the hydrogens on carbon, number of operations
    assert nperm(structure("water")) == ( 3, 2 )
    assert nperm(structure("ethanol-trans")) == ( 4, 1 )
    assert nperm(from_smiles("c1ccccc1")) == ( 6, 12 )
    # The two oxygens of a nitro and of a carboxylate group
    assert nperm(from_smiles("C[N+](=O)[O-]")) == ( 4, 2 )
    assert nperm(from_smiles("CC(=O)[O-]")) == ( 4, 2 )
    # but not those of the acid
    assert nperm(from_smiles("CC(=O)O")) == ( 5, 1 )
    # The double bond is at one end only
    assert nperm(from_smiles("C=CCCC")) == ( 5, 1 )
    assert nperm(from_smiles("CCCCC")) == ( 5, 2 )
    # Hydrogen molecule and a single atom
    assert nperm(from_smiles("[H][H]")) == ( 2, 2 )
    assert nperm(from_smiles("[Na+]")) == ( 1, 1 )
    # No more than asked for
    mol = from_smiles("c1ccccc1")
    assert len(gc.symmetry_permutations(mol, gc.rmsd_atoms(mol), 5)) == 5

def centered(x):
    return x - x.mean(axis=1, keepdims=True)

def test_rmsd_symmetry_and_mirror_images():
    mol   = structure("alanine")
    atoms = gc.rmsd_atoms(mol)
    perms = gc.symmetry_permutations(mol, atoms)
    # The hydrogens of the amino group can be swapped
    assert len(atoms) == 9 and len(perms) == 2
    x0 = mol.GetConformer().GetPositions()
    # Rotated and moved
    c, s = np.cos(0.7), np.sin(0.7)
    rot  = np.array([ [ c, -s, 0 ], [ s, c, 0 ], [ 0, 0, 1 ] ])
    x1   = x0 @ rot.T + [ 1.0, -2.0, 3.0 ]
    # Amino hydrogens renumbered
    hn   = [ n.GetIdx() for n in mol.GetAtoms() if n.GetAtomicNum() == 1 and
             n.GetNeighbors()[0].GetAtomicNum() == 7 ]
    x2   = x1.copy()
    x2[hn] = x1[hn[::-1]]
    # Mirror image
    x3   = x1 * [ 1, 1, -1 ]
    x    = centered(np.array([ x0, x1, x2, x3 ])[:, atoms, :])
    one  = np.array([ list(range(len(atoms))) ])
    assert gc.rmsd_to_all(x, 0, perms, False)[:3] == pytest.approx([ 0, 0, 0 ], abs=1e-6)
    assert gc.rmsd_to_all(x, 0, one, False)[2] > 0.2
    assert gc.rmsd_to_all(x, 0, perms, False)[3] > 0.2
    assert gc.rmsd_to_all(x, 0, perms, True)[3] == pytest.approx(0, abs=1e-6)

@pytest.mark.parametrize("smiles", [ "CCCCO", "C[N+](=O)[O-]", "NCC(=O)O", "c1ccccc1O", "CC(C)(C)CO" ])
def test_rmsd_equals_rdkit(smiles):
    mol   = from_smiles(smiles)
    x     = gc.embed(mol, 12, 3, 1)
    atoms = gc.rmsd_atoms(mol)
    perms = gc.symmetry_permutations(mol, atoms)
    mine  = gc.rmsd_to_all(centered(x[:, atoms, :]), 0, perms, False)
    assert mine[0] == pytest.approx(0, abs=1e-6)
    for k in range(1, x.shape[0]):
        assert mine[k] == pytest.approx(rdkit_rmsd(mol, atoms, x[0], x[k]), abs=1e-5)
    # A mirror image is never further away
    assert np.all(gc.rmsd_to_all(centered(x[:, atoms, :]), 0, perms, True) <= mine + 1e-9)

def test_selection_is_most_different():
    # One atom that moves along a line: the two ends come first
    pos = [ 0.0, 0.1, 0.2, 0.5, 0.55, 1.0 ]
    x   = np.array([ [ [ 0, 0, 0 ], [ 1, 0, 0 ], [ 0, 1, 0 ], [ p, p, 1 ] ] for p in pos ])
    one = np.array([ [ 0, 1, 2, 3 ] ])
    xc  = centered(x)
    rms = np.array([ gc.rmsd_to_all(xc, k, one, False) for k in range(len(pos)) ])
    assert rms == pytest.approx(rms.T, abs=1e-9) and rms[0, 5] == pytest.approx(rms.max())
    chosen, separation = gc.select_conformations(x, one, 10, False)
    assert chosen[:2] == [ 5, 0 ] and sorted(chosen) == [ 0, 1, 2, 3, 4, 5 ]
    # Every next one is the structure farthest from those selected before
    for n in range(1, len(chosen)):
        nearest = rms[:, chosen[:n]].min(axis=1)
        assert nearest[chosen[n]] == pytest.approx(nearest.max())
        assert separation[n] == pytest.approx(nearest.max())
    assert separation[0] == np.inf and separation[1:] == sorted(separation[1:], reverse=True)
    assert gc.select_conformations(x, one, 2, False)[0] == [ 5, 0 ]
    assert gc.select_conformations(x[:0], one, 10, False) == ( [], [] )
    # The same structure is not picked twice
    same = np.concatenate([ x[:2], x[:2] ])
    assert sorted(gc.select_conformations(same, one, 10, False)[0]) in [ [ 0, 1 ], [ 0, 3 ], [ 1, 2 ], [ 2, 3 ] ]

def test_conformations_differ():
    mol   = structure("1-butanol")
    atoms = gc.rmsd_atoms(mol)
    x, stats = generate(mol, nconf=20, ntry=500, mirror=True)
    assert x.shape[0] == 20 and stats["rmsd"] > 0.1
    for i in range(x.shape[0]):
        for j in range(i):
            assert rdkit_rmsd(mol, atoms, x[i], x[j]) >= stats["rmsd"] - 1e-5
    # Mirror images have the same energy and count as the same by default
    y, ystats = generate(mol, nconf=20, ntry=500)
    perms = gc.symmetry_permutations(mol, atoms)
    yc    = centered(y[:, atoms, :])
    for k in range(y.shape[0]):
        rms = gc.rmsd_to_all(yc, k, perms, True)
        assert np.delete(rms, k).min() >= ystats["rmsd"] - 1e-5

def test_ethanol_hydroxyl_rotation():
    # The conformations of ethanol differ in the position of the hydroxyl
    # hydrogen only, which therefore has to count in the RMSD. The two
    # that differ most have it on either side of the C-O bond.
    mol = structure("ethanol-trans")
    assert [ mol.GetAtomWithIdx(i).GetSymbol() for i in [ 0, 4, 7, 8 ] ] == [ "C", "C", "O", "H" ]
    x, stats = generate(mol, nconf=2, ntry=500)
    assert x.shape[0] == 2
    ccoh = sorted(abs(float(np.degrees(dihedral(xi[0], xi[4], xi[7], xi[8])))) for xi in x)
    assert ccoh[0] < 45 and ccoh[1] > 135

def dihedral(a, b, c, d)->float:
    b1, b2, b3 = b - a, c - b, d - c
    n1, n2     = np.cross(b1, b2), np.cross(b2, b3)
    return np.arctan2(np.dot(np.cross(n1, n2), b2/np.linalg.norm(b2)), np.dot(n1, n2))

def test_rigid_compounds():
    # As many conformations as asked for, which differ in the bonds and
    # angles only, up to the limits
    for mol in [ structure("water"), from_smiles("c1ccccc1"), from_smiles("C"), from_smiles("[H][H]") ]:
        x, stats = generate(mol, nconf=10, ntry=100)
        assert x.shape[0] == 10 and 0 < stats["rmsd"] < 0.1
        assert stats["bond"] > 0.04
    # Methane: all atoms count, since there is one without the hydrogens
    assert gc.rmsd_atoms(from_smiles("C")) == list(range(5))
    # A single atom has one
    x, stats = generate(from_smiles("[Na+]"), nconf=10, ntry=50)
    assert x.shape[0] == 1 and stats["rmsd"] is None

def test_reproducible():
    mol = structure("1-butanol")
    x1, s1 = generate(mol, nconf=5, ntry=50)
    x2, s2 = generate(mol, nconf=5, ntry=50)
    assert np.array_equal(x1, x2) and s1 == s2
    x3, s3 = gc.generate_conformations(mol, 5, 50, 0.05, 0.10, seed=2, ncores=1)
    assert s1["method"] == s3["method"] == gc.DEFAULT
    assert not np.array_equal(x1, x3)

def read_conformations(filename:str)->list:
    return [ mol for mol in Chem.SDMolSupplier(filename, removeHs=False) ]

def test_chirality_is_kept(tmp_path):
    mol  = structure("alanine")
    want = Chem.FindMolChiralCenters(mol, useLegacyImplementation=False)
    assert len(want) == 1
    x, stats = generate(mol, nconf=20, ntry=200, mirror=True)
    filename = str(tmp_path / "alanine.sdf")
    gc.write_conformations(mol, x, filename, "alanine")
    confs = read_conformations(filename)
    assert len(confs) == x.shape[0] > 5
    for conf in confs:
        Chem.AssignStereochemistryFrom3D(conf)
        assert Chem.FindMolChiralCenters(conf, useLegacyImplementation=False) == want

def test_write_conformations(tmp_path):
    mol = structure("1-butanol")
    assert mol.GetProp("_Name") != ""
    x, stats = generate(mol, nconf=3, ntry=50)
    outdir   = str(tmp_path / "conf" / "monomer")
    filename = gc.conformation_file(outdir, "butanol")
    assert filename == os.path.join(outdir, "butanol.sdf")
    gc.write_conformations(mol, x, filename, "butanol")
    # One file, nothing else
    assert os.listdir(outdir) == [ "butanol.sdf" ]
    assert gc.count_conformations(filename) == 3
    elements = [ a.GetSymbol() for a in mol.GetAtoms() ]
    bonded   = sorted(sorted([ b.GetBeginAtomIdx(), b.GetEndAtomIdx() ]) for b in mol.GetBonds())
    confs    = read_conformations(filename)
    assert len(confs) == 3
    for index, out in enumerate(confs):
        assert out.GetProp("_Name") == "butanol_%04d" % index
        # No properties of the input structure
        assert list(out.GetPropNames()) == []
        # Atoms in the order of the input structure, and its bonds
        assert [ a.GetSymbol() for a in out.GetAtoms() ] == elements
        assert sorted(sorted([ b.GetBeginAtomIdx(), b.GetEndAtomIdx() ]) for b in out.GetBonds()) == bonded
        assert out.GetConformer().GetPositions() == pytest.approx(x[index], abs=1e-4)
    # The input molecule is not changed
    assert mol.GetConformer().GetPositions() == pytest.approx(structure("1-butanol").GetConformer().GetPositions())
    # A file is replaced as a whole
    gc.write_conformations(mol, x[:1], filename, "butanol")
    assert gc.count_conformations(filename) == 1 and os.listdir(outdir) == [ "butanol.sdf" ]

def test_structures_that_cannot_be_used(tmp_path):
    with pytest.raises(ValueError):
        gc.read_structure(str(tmp_path / "nosuch.sdf"))
    bad = tmp_path / "bad.sdf"
    bad.write_text("not a structure\n")
    with pytest.raises(ValueError):
        gc.read_structure(str(bad))
    # Two molecules in one file
    two = Chem.AddHs(Chem.MolFromSmiles("O.O"))
    assert AllChem.EmbedMolecule(two, randomSeed=1) == 0
    Chem.MolToMolFile(two, str(tmp_path / "two.sdf"))
    with pytest.raises(ValueError, match="more than one molecule"):
        gc.read_structure(str(tmp_path / "two.sdf"))

# ----------------------------------------------------------------------
# The command line, with the names of the compounds from ACT-utilities
# ----------------------------------------------------------------------

def run_script(args:list, cwd:str):
    return subprocess.run([ sys.executable, script ] + args, cwd=cwd, capture_output=True, text=True)

def test_command_line(tmp_path):
    pytest.importorskip("mol_csv_api")
    cwd = str(tmp_path)
    with open(os.path.join(cwd, "sel.dat"), "w") as outf:
        outf.write("water\nno-such-compound\n")
    args = [ "-monomers", "sel.dat", "-compounds", compounds, "-nconf", "4", "-ntry", "20" ]
    run  = run_script(args, cwd)
    assert not "Traceback" in run.stderr
    # One compound of the two has no conformations
    assert run.returncode == 1
    assert "water: 4 conformations" in run.stdout
    assert "no-such-compound: not found in alexandria.json" in run.stdout
    assert "No conformations for 1 compound: no-such-compound" in run.stdout
    mdir     = os.path.join(cwd, "conf", "monomer")
    filename = os.path.join(mdir, "water.sdf")
    assert os.listdir(mdir) == [ "water.sdf" ]
    assert [ m.GetProp("_Name") for m in read_conformations(filename) ] == [ "water_%04d" % i for i in range(4) ]
    first = open(filename).read()
    # Compounds with conformations are left alone
    run = run_script(args, cwd)
    assert "water: has 4 conformations in %s already, skipped" % os.path.join("conf", "monomer", "water.sdf") in run.stdout
    assert open(filename).read() == first
    # unless told otherwise
    run = run_script([ "-monomers", "sel.dat", "-compounds", compounds, "-nconf", "3", "-ntry", "20", "-force" ], cwd)
    assert "water: 3 conformations" in run.stdout
    assert gc.count_conformations(filename) == 3 and os.listdir(mdir) == [ "water.sdf" ]
    # Another output directory
    with open(os.path.join(cwd, "one.dat"), "w") as outf:
        outf.write("water|Train\n")
    run = run_script([ "-monomers", "one.dat", "-compounds", compounds, "-nconf", "4", "-ntry", "20", "-o", "mine" ], cwd)
    assert run.returncode == 0, run.stderr
    assert os.path.isfile(os.path.join(cwd, "mine", "water.sdf"))

def test_command_line_errors(tmp_path):
    pytest.importorskip("mol_csv_api")
    cwd = str(tmp_path)
    open(os.path.join(cwd, "sel.dat"), "w").write("water\n")
    for args in [ [], [ "-monomers", "sel.dat", "-nconf", "0" ],
                  [ "-monomers", "sel.dat", "-nconf", "10", "-ntry", "5" ],
                  [ "-monomers", "sel.dat", "-compounds", "nosuchdir" ] ]:
        run = run_script(args, cwd)
        assert run.returncode != 0 and not "Traceback" in run.stderr
    # A selection file that is not there or is not text
    open(os.path.join(cwd, "binary.dat"), "wb").write(bytes([ 0xff, 0xfe, 0x00, 0x80 ]))
    os.mkdir(os.path.join(cwd, "adir"))
    for selection in [ "nosuch.dat", "binary.dat", "adir" ]:
        run = run_script([ "-monomers", selection ], cwd)
        assert run.returncode != 0 and not "Traceback" in run.stderr
        assert "Cannot read the selection file %s" % selection in run.stderr
    assert not os.path.exists(os.path.join(cwd, "conf"))
