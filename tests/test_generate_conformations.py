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

# ----------------------------------------------------------------------
# Minimized structures (-ff). The program alexandria is replaced by a
# script that does what the "force field", a file in JSON, tells it to:
# scale the structure, mirror it, fail and so on. It writes what
# alexandria minimize -json writes, with a shell after each atom.
# ----------------------------------------------------------------------

STUB = '''#!%s
import json, sys
args = sys.argv[1:]
assert args[0] == "minimize"
opt = { args[i]: args[i+1] for i in range(1, len(args), 2) }
with open(opt["-ff"]) as inf:
    ff = json.load(inf)
if "record" in ff:
    with open(ff["record"], "a") as outf:
        outf.write(" ".join(args) + "\\n")
if "fatal" in ff:
    sys.stderr.write("-------------\\nProgram:     alexandria minimize\\nSource file: forcefield_xml.cpp (line 577)\\n"
                     "Function:    void processTree()\\nInternal error (bug):\\n%%s\\n"
                     "For more information and tips for troubleshooting, please check\\n"
                     "the ACT website at https://github.com/AlexandriaChemistry/ACT/\\n-------------\\n" %% ff["fatal"])
    sys.exit(1)
if "error" in ff:
    sys.stderr.write("Error - Missing parameter in force field: %%s\\nError: Cannot make topology for\\n" %% ff["error"])
    sys.exit(1)
with open(opt["-f"]) as inf:
    lines = inf.read().splitlines()
natom   = int(lines[3][0:3])
number  = { "H": 1, "C": 6, "N": 7, "O": 8, "S": 16, "I": 53 }
elem, x = [], []
for line in lines[4:4+natom]:
    x.append([ float(line[0:10]), float(line[10:20]), float(line[20:30]) ])
    elem.append(line[31:34].strip())
center = [ sum(c[m] for c in x)/natom for m in range(3) ]
shift  = ff.get("shift", 0.0)
before = [ [ ( c[m] - center[m] + shift )/10 for m in range(3) ] for c in x ]
after  = [ [ ff.get("scale", 1.0)*c[m] for m in range(3) ] for c in before ]
if ff.get("mirror", False):
    after = [ [ -c[0], c[1], c[2] ] for c in after ]
order  = list(range(natom))
if ff.get("reverse", False):
    order.reverse()
particles, cbefore, cafter = [], [], []
for i in order:
    particles.append({ "element": elem[i], "atomicnumber": number[elem[i]], "particletype": "Atom" })
    cbefore.append(before[i])
    cafter.append(after[i])
    particles.append({ "element": elem[i], "atomicnumber": number[elem[i]], "particletype": "Shell" })
    cbefore.append(before[i])
    cafter.append([ c + 0.01 for c in after[i] ])
converged = ff.get("converged", True)
result = { "Checksum": ff.get("checksum", "abc123"), "status": "OK" if converged else "Too many iterations",
           "converged": converged,
           "Energies after": { "EPOT": { "value": ff.get("energy", -12.5), "unit": "kJ/mol" } },
           "molecule": { "particles": particles },
           "coordinates": { "unit": ff.get("unit", "nm"), "before": cbefore, "after": cafter } }
with open(opt["-json"], "w") as outf:
    json.dump({ "minimize": result }, outf)
'''

def stub_alexandria(directory)->str:
    '''A program to use instead of alexandria'''
    name = os.path.join(str(directory), "alexandria")
    with open(name, "w") as outf:
        outf.write(STUB % sys.executable)
    os.chmod(name, 0o755)
    return name

def force_field(directory, name:str="ff.xml", **settings)->str:
    '''A "force field" for the stub'''
    import json
    filename = os.path.join(str(directory), name)
    with open(filename, "w") as outf:
        json.dump(settings, outf)
    return filename

class Names:
    '''Instead of the compounds of ACT-utilities: those in tests/compounds'''
    class Compound:
        def __init__(self, name:str):
            self.filename = name + ".sdf"

    def find_mol(self, name:str):
        if os.path.isfile(os.path.join(compounds, name + ".sdf")):
            return Names.Compound(name)
        return None

def conformation_files(directory, names:list, nconf:int=3)->dict:
    '''Files with conformations of the compounds, and their content'''
    outdir = os.path.join(str(directory), "conf", "monomer")
    text   = {}
    for name in names:
        mol      = structure(name)
        x, stats = generate(mol, nconf=nconf, ntry=10*nconf)
        assert x.shape[0] == nconf
        filename = gc.conformation_file(outdir, name)
        gc.write_conformations(mol, x, filename, name)
        with open(filename) as inf:
            text[name] = inf.read()
    return outdir, text

def rotated(x):
    '''The structure somewhere else'''
    c, s = np.cos(0.7), np.sin(0.7)
    return x @ np.array([ [ c, -s, 0 ], [ s, c, 0 ], [ 0, 0, 1 ] ]) + np.array([ 1.5, -2.0, 0.5 ])

def test_superposed_rmsd():
    x = structure("alanine").GetConformer().GetPositions()
    assert gc.superposed_rmsd(x, x) == pytest.approx(0, abs=1e-6)
    assert gc.superposed_rmsd(x, rotated(x)) == pytest.approx(0, abs=1e-6)
    # A mirror image is another structure, but not for a planar compound
    assert gc.superposed_rmsd(x, x*np.array([ -1, 1, 1 ])) > 0.1
    w = structure("water").GetConformer().GetPositions()
    assert gc.superposed_rmsd(w, w*np.array([ -1, 1, 1 ])) == pytest.approx(0, abs=1e-6)
    # Atoms count as numbered
    assert gc.superposed_rmsd(w, w[[ 2, 1, 0 ]]) > 0.1
    moved       = np.array(x)
    moved[0, 0] += 0.5
    assert 0.01 < gc.superposed_rmsd(x, moved) < 0.5

def test_failure_reason():
    assert gc.failure_reason("Welcome\nbla\n", 3) == "exit status 3"
    out = "Welcome\nError - Missing parameter in force field: BONDS c3:h\nError - Missing parameter in force field: BONDS c3:h\nError: Cannot make topology for\nThanks\n"
    assert gc.failure_reason(out, 1) == "Error - Missing parameter in force field: BONDS c3:h Error: Cannot make topology for"
    out = ( "noise\n-----\nProgram:     alexandria minimize\nSource file: a.cpp (line 5)\nFunction:    void f()\n"
            "Internal error (bug):\nEntries stack is empty.\nFor more information and tips\nthe ACT website\n-----\nmore noise\n" )
    assert gc.failure_reason(out, 1) == "Internal error (bug): Entries stack is empty."
    out = "".join("Error - Missing parameter %d\n" % i for i in range(10))
    assert gc.failure_reason(out, 1).endswith("Error - Missing parameter 3 and 6 more errors")

def test_add_conformation(tmp_path):
    outdir, text = conformation_files(tmp_path, [ "ethanol-trans" ])
    filename = gc.conformation_file(outdir, "ethanol-trans")
    mol      = structure("ethanol-trans")
    x0       = mol.GetConformer().GetPositions()
    x        = 1.03*x0
    index, added = gc.add_conformation(mol, x, filename, "ethanol-trans", { "program": "alexandria minimize", "energy": "-1.5" })
    assert ( index, added ) == ( 3, True )
    assert os.listdir(outdir) == [ "ethanol-trans.sdf" ]
    # What was there is as it was, with one structure after it
    after = open(filename).read()
    assert after.startswith(text["ethanol-trans"])
    assert after[len(text["ethanol-trans"]):].count("$$$$") == 1
    confs = read_conformations(filename)
    assert [ c.GetProp("_Name") for c in confs ] == [ "ethanol-trans_%04d" % i for i in range(4) ]
    last  = confs[-1]
    assert last.GetConformer().GetPositions() == pytest.approx(x, abs=1e-4)
    assert [ a.GetSymbol() for a in last.GetAtoms() ] == [ a.GetSymbol() for a in mol.GetAtoms() ]
    assert last.GetNumBonds() == mol.GetNumBonds()
    assert last.GetPropsAsDict() == { "program": "alexandria minimize", "energy": -1.5 }
    assert list(confs[0].GetPropNames()) == []
    # The same structure is not added again, wherever it is
    assert gc.add_conformation(mol, rotated(x), filename, "ethanol-trans") == ( 3, False )
    assert gc.add_conformation(mol, confs[1].GetConformer().GetPositions(), filename, "ethanol-trans") == ( 1, False )
    assert open(filename).read() == after
    # but another one is, also without the end of the last line
    with open(filename, "w") as outf:
        outf.write(after.rstrip("\n"))
    assert gc.add_conformation(mol, 0.97*x0, filename, "ethanol-trans") == ( 4, True )
    assert open(filename).read().startswith(after)
    assert len(read_conformations(filename)) == 5
    # The input molecule is not changed
    assert mol.GetConformer().GetPositions() == pytest.approx(x0)
    assert not mol.HasProp("program")

def test_add_conformation_refused(tmp_path):
    outdir, text = conformation_files(tmp_path, [ "water", "ethanol-trans" ])
    water   = gc.conformation_file(outdir, "water")
    ethanol = structure("ethanol-trans")
    x       = 1.03*ethanol.GetConformer().GetPositions()
    # A file for other atoms
    with pytest.raises(ValueError, match="other atoms"):
        gc.add_conformation(ethanol, x, water, "ethanol-trans")
    assert open(water).read() == text["water"]
    # No file, a file that is not complete, and one that is no sdf
    with pytest.raises(ValueError, match="cannot read"):
        gc.add_conformation(ethanol, x, os.path.join(outdir, "nosuch.sdf"), "ethanol-trans")
    filename = gc.conformation_file(outdir, "ethanol-trans")
    cut      = text["ethanol-trans"].rstrip()[:-4]
    for content, message in [ ( cut, "not complete" ), ( "not a structure\n$$$$\n", "cannot interpret structure 0" ) ]:
        with open(filename, "w") as outf:
            outf.write(content)
        with pytest.raises(ValueError, match=message):
            gc.add_conformation(ethanol, x, filename, "ethanol-trans")
        assert open(filename).read() == content
    assert sorted(os.listdir(outdir)) == [ "ethanol-trans.sdf", "water.sdf" ]

def minimize_result(mol, x, converged:bool=True)->dict:
    '''What alexandria minimize reports for a structure x (Angstrom) of mol'''
    x0        = mol.GetConformer().GetPositions()
    particles = []
    before    = []
    after     = []
    for i, atom in enumerate(mol.GetAtoms()):
        particles.append({ "atomicnumber": atom.GetAtomicNum(), "particletype": "Atom" })
        before.append([ c/10 for c in x0[i] ])
        after.append([ c/10 for c in x[i] ])
        if atom.GetAtomicNum() > 1:
            particles.append({ "atomicnumber": atom.GetAtomicNum(), "particletype": "VSite" })
            before.append([ 0.0, 0.0, 0.0 ])
            after.append([ 9.0, 9.0, 9.0 ])
    return { "converged": converged, "status": "OK" if converged else "Too many iterations",
             "Energies after": { "EPOT": { "value": -3.25, "unit": "kJ/mol" } },
             "molecule": { "particles": particles },
             "coordinates": { "unit": "nm", "before": before, "after": after } }

def test_minimized_structure():
    mol = structure("ethanol-trans")
    x0  = mol.GetConformer().GetPositions()
    x   = 1.02*x0
    # Atoms only, in Angstrom
    got, energy = gc.minimized_structure(minimize_result(mol, x), mol)
    assert got == pytest.approx(x) and got.shape == x0.shape
    assert energy == -3.25
    # No energy, or another unit
    result = minimize_result(mol, x)
    result["Energies after"]["EPOT"]["unit"] = "Hartree"
    assert gc.minimized_structure(result, mol)[1] is None
    del result["Energies after"]
    assert gc.minimized_structure(result, mol)[1] is None
    with pytest.raises(ValueError, match="did not converge .Too many iterations"):
        gc.minimized_structure(minimize_result(mol, x, False), mol)
    # Another compound, other coordinates to start from, another unit
    with pytest.raises(ValueError, match="other atoms"):
        gc.minimized_structure(minimize_result(structure("water"), x[:3]), mol)
    result = minimize_result(mol, x)
    result["coordinates"]["before"][0][0] += 0.05
    with pytest.raises(ValueError, match="did not start from the input structure"):
        gc.minimized_structure(result, mol)
    result = minimize_result(mol, x)
    result["coordinates"]["unit"] = "Angstrom"
    with pytest.raises(ValueError, match="coordinates in Angstrom"):
        gc.minimized_structure(result, mol)
    result = minimize_result(mol, x)
    result["coordinates"]["after"][2][1] = float("nan")
    with pytest.raises(ValueError, match="not numbers"):
        gc.minimized_structure(result, mol)
    # Output that is not what it should be
    for broken in [ {}, { "converged": True }, { "converged": True, "molecule": { "particles": [ {} ] } } ]:
        with pytest.raises(ValueError, match="cannot interpret|did not converge"):
            gc.minimized_structure(broken, mol)
    result = minimize_result(mol, x)
    result["coordinates"]["after"].pop()
    with pytest.raises(ValueError, match="cannot interpret"):
        gc.minimized_structure(result, mol)

def test_run_minimize(tmp_path):
    alexandria = stub_alexandria(tmp_path)
    record     = str(tmp_path / "record.txt")
    sdf        = os.path.join(compounds, "water.sdf")
    result     = gc.run_minimize(alexandria, force_field(tmp_path, record=record), sdf,
                                 str(tmp_path / "charges.xml"))
    assert result["converged"] and len(result["molecule"]["particles"]) == 6
    # The charges are passed on, and nothing is left behind
    assert "-charges %s" % str(tmp_path / "charges.xml") in open(record).read()
    assert sorted(os.listdir(str(tmp_path))) == [ "alexandria", "ff.xml", "record.txt" ]
    with pytest.raises(ValueError, match="alexandria minimize failed. Error - Missing parameter in force field: BONDS Error: Cannot make topology for"):
        gc.run_minimize(alexandria, force_field(tmp_path, error="BONDS"), sdf)
    with pytest.raises(ValueError, match="failed. Internal error .bug.: Entries stack is empty"):
        gc.run_minimize(alexandria, force_field(tmp_path, fatal="Entries stack is empty"), sdf)
    with pytest.raises(ValueError, match="cannot run"):
        gc.run_minimize(str(tmp_path / "nosuch"), force_field(tmp_path), sdf)
    # A program that writes something else
    other = str(tmp_path / "other")
    with open(other, "w") as outf:
        outf.write("#!/bin/sh\necho '{ \"simulate\": 1 }' > minimize.json\n")
    os.chmod(other, 0o755)
    with pytest.raises(ValueError, match="cannot interpret"):
        gc.run_minimize(other, force_field(tmp_path), sdf)

def test_find_alexandria(tmp_path, monkeypatch):
    stub = stub_alexandria(tmp_path)
    assert gc.find_alexandria(stub) == stub
    assert gc.find_alexandria(str(tmp_path / "nosuch")) is None
    monkeypatch.setenv("PATH", str(tmp_path / "empty"))
    assert gc.find_alexandria(None) is None
    # The one in the PATH, in double precision if that is all there is
    monkeypatch.setenv("PATH", str(tmp_path))
    assert gc.find_alexandria(None) == stub
    os.rename(stub, stub + "_d")
    assert gc.find_alexandria(None) == stub + "_d"
    # A relative name gets its directory: the program runs elsewhere
    monkeypatch.chdir(tmp_path)
    assert gc.find_alexandria("./alexandria_d") == stub + "_d"

def test_add_minimized(tmp_path, capsys):
    alexandria   = stub_alexandria(tmp_path)
    names        = [ "water", "no-such-compound", "ethanol-trans", "alanine", "diiodomethane" ]
    outdir, text = conformation_files(tmp_path, [ "water", "ethanol-trans", "alanine" ])
    ff           = force_field(tmp_path, scale=1.02, energy=-7.125, checksum="c0ffee")

    def run(forcefield, **flags):
        capsys.readouterr()
        failed = gc.add_minimized(names, Names(), compounds, outdir, alexandria, forcefield, **flags)
        return failed, capsys.readouterr().out

    failed, out = run(ff)
    assert failed == 2
    for name in [ "water", "ethanol-trans", "alanine" ]:
        filename = gc.conformation_file(outdir, name)
        assert ( "%s: minimized structure added to %s as %s_0003. It is" % ( name, filename, name ) ) in out
        assert "largest deviations: bond 2.0%, angle 0.0%." in out
        content  = open(filename).read()
        assert content.startswith(text[name]) and gc.count_conformations(filename) == 4
        confs    = read_conformations(filename)
        last     = confs[-1]
        assert last.GetProp("_Name") == "%s_0003" % name
        # The atoms without the shells, in the order of the input, with
        # all distances 2% longer
        mol      = structure(name)
        assert [ a.GetSymbol() for a in last.GetAtoms() ] == [ a.GetSymbol() for a in mol.GetAtoms() ]
        x0       = mol.GetConformer().GetPositions()
        assert gc.superposed_rmsd(1.02*x0, last.GetConformer().GetPositions()) < 2e-4
        assert last.GetPropsAsDict() == { "program": "alexandria minimize", "forcefield": "ff.xml",
                                          "checksum": "c0ffee", "energy": -7.125, "energy_unit": "kJ/mol" }
    assert "no-such-compound: no file %s with conformations" % gc.conformation_file(outdir, "no-such-compound") in out
    assert "diiodomethane: no file" in out
    assert "Added the minimized structure of 3 compounds to the files in %s." % outdir in out
    assert "No minimized structure for 2 compounds: no-such-compound diiodomethane" in out
    assert sorted(os.listdir(outdir)) == [ "alanine.sdf", "ethanol-trans.sdf", "water.sdf" ]
    grown = { name: open(gc.conformation_file(outdir, name)).read() for name in text }

    # Once more: nothing is added, with one program at a time as well
    failed, out = run(ff, ncores=1)
    assert failed == 2
    assert "water: the minimized structure is structure water_0003 in %s already, not added." % gc.conformation_file(outdir, "water") in out
    assert "Added the minimized structure of 0 compounds" in out and "3 compounds had it already." in out
    assert { name: open(gc.conformation_file(outdir, name)).read() for name in text } == grown

    # Another force field gives another structure, the next one
    failed, out = run(force_field(tmp_path, "ff2.xml", scale=0.97))
    assert "alanine: minimized structure added to %s as alanine_0004." % gc.conformation_file(outdir, "alanine") in out
    assert "bond 3.0%" in out
    for name in text:
        filename = gc.conformation_file(outdir, name)
        assert open(filename).read().startswith(grown[name]) and gc.count_conformations(filename) == 5
    grown = { name: open(gc.conformation_file(outdir, name)).read() for name in text }

    # A file for a compound that is not known, and one that has no
    # structure that can be used
    with open(gc.conformation_file(outdir, "no-such-compound"), "w") as outf:
        outf.write(text["water"])
    failed, out = run(ff)
    assert failed == 2 and "no-such-compound: not found in alexandria.json" in out
    os.remove(gc.conformation_file(outdir, "no-such-compound"))

    # Minimizations that fail or do not converge, and output for other
    # atoms or another structure, leave the files alone
    for settings, message in [ ( { "error": "BONDS c3:h" }, "water: alexandria minimize failed. Error - Missing parameter in force field: BONDS c3:h" ),
                               ( { "converged": False, "scale": 1.1 }, "water: the minimization did not converge (Too many iterations)" ),
                               ( { "reverse": True, "scale": 1.1 }, "water: alexandria minimize has other atoms than the input structure, or in another order" ),
                               ( { "shift": 0.3, "scale": 1.1 }, None ),
                               ( { "unit": "Angstrom", "scale": 1.1 }, "water: alexandria minimize gives coordinates in Angstrom" ) ]:
        failed, out = run(force_field(tmp_path, "bad.xml", **settings))
        if message is None:
            # The center is not the same as that of ACT, which is fine
            assert failed == 2 and "Added the minimized structure of 3 compounds" in out
            for name in text:
                filename = gc.conformation_file(outdir, name)
                assert gc.count_conformations(filename) == 6
                with open(filename, "w") as outf:
                    outf.write(grown[name])
            continue
        assert failed == 5 and message in out
        assert "Added the minimized structure of 0 compounds" in out
        assert "No minimized structure for 5 compounds: water no-such-compound ethanol-trans alanine diiodomethane" in out
        assert { name: open(gc.conformation_file(outdir, name)).read() for name in text } == grown

    # The mirror image of alanine is another isomer, that of the others
    # is the same compound
    mirror      = force_field(tmp_path, "mirror.xml", scale=1.05, mirror=True)
    failed, out = run(mirror)
    assert failed == 3
    assert "alanine: the minimized structure is another isomer" in out and "use -isomers" in out
    assert "No minimized structure for 3 compounds: no-such-compound alanine diiodomethane" in out
    assert open(gc.conformation_file(outdir, "alanine")).read() == grown["alanine"]
    assert gc.count_conformations(gc.conformation_file(outdir, "water")) == 6
    failed, out = run(mirror, isomers=True)
    assert failed == 2
    assert "alanine: minimized structure added to %s as alanine_0005." % gc.conformation_file(outdir, "alanine") in out
    assert "It is another isomer" in out and out.count("It is another isomer") == 1
    last = read_conformations(gc.conformation_file(outdir, "alanine"))[-1]
    assert "isomer" in last.GetPropsAsDict()
    want = Chem.FindMolChiralCenters(structure("alanine"), useLegacyImplementation=False)
    Chem.AssignStereochemistryFrom3D(last)
    assert Chem.FindMolChiralCenters(last, useLegacyImplementation=False) != want
    assert "water: the minimized structure is structure water_0005" in out

def test_command_line_minimized(tmp_path):
    pytest.importorskip("mol_csv_api")
    cwd        = str(tmp_path)
    alexandria = stub_alexandria(tmp_path)
    record     = os.path.join(cwd, "record.txt")
    ff         = force_field(tmp_path, scale=1.02, record=record)
    with open(os.path.join(cwd, "sel.dat"), "w") as outf:
        outf.write("water\nno-such-compound\n")
    select = [ "-monomers", "sel.dat", "-compounds", compounds ]
    # No conformations yet
    run = run_script(select + [ "-ff", "ff.xml", "-alexandria", alexandria ], cwd)
    assert run.returncode == 1 and not "Traceback" in run.stderr
    assert "water: no file %s with conformations" % os.path.join("conf", "monomer", "water.sdf") in run.stdout
    assert not os.path.exists(os.path.join(cwd, "conf")) and not os.path.exists(record)
    run = run_script(select + [ "-nconf", "4", "-ntry", "20" ], cwd)
    assert "water: 4 conformations" in run.stdout
    filename = os.path.join(cwd, "conf", "monomer", "water.sdf")
    first    = open(filename).read()
    # The program by a relative name, and charges
    run = run_script(select + [ "-ff", "ff.xml", "-alexandria", "./alexandria", "-charges", "ff.xml" ], cwd)
    assert not "Traceback" in run.stderr
    assert run.returncode == 1
    assert "Minimizing with the force field ff.xml by %s" % alexandria in run.stdout
    assert "water: minimized structure added to %s as water_0004." % os.path.join("conf", "monomer", "water.sdf") in run.stdout
    assert "no-such-compound: no file" in run.stdout
    assert "No minimized structure for 1 compound: no-such-compound" in run.stdout
    assert open(filename).read().startswith(first)
    assert [ m.GetProp("_Name") for m in read_conformations(filename) ] == [ "water_%04d" % i for i in range(5) ]
    assert os.listdir(os.path.join(cwd, "conf", "monomer")) == [ "water.sdf" ]
    calls = open(record).read().splitlines()
    assert len(calls) == 1
    assert "-ff %s" % ff in calls[0] and "-charges %s" % ff in calls[0]
    assert "-f %s" % os.path.join(compounds, "water.sdf") in calls[0]
    # The program in the PATH, another directory, all compounds done
    with open(os.path.join(cwd, "one.dat"), "w") as outf:
        outf.write("water|Train\n")
    os.rename(os.path.join(cwd, "conf"), os.path.join(cwd, "mine"))
    env = dict(os.environ)
    env["PATH"] = cwd + os.pathsep + env["PATH"]
    run = subprocess.run([ sys.executable, script, "-monomers", "one.dat", "-compounds", compounds,
                           "-ff", "ff.xml", "-o", os.path.join("mine", "monomer") ],
                         cwd=cwd, env=env, capture_output=True, text=True)
    assert run.returncode == 0, run.stderr
    assert "water: the minimized structure is structure water_0004 in %s already" % os.path.join("mine", "monomer", "water.sdf") in run.stdout
    assert len(open(record).read().splitlines()) == 2
    # What run_calcs.py reads: one more conformation
    rc = pytest.importorskip("run_calcs")
    structures = rc.read_sdf_structures(os.path.join(cwd, "mine", "monomer", "water.sdf"))
    assert [ s[0] for s in structures ] == [ "water_%04d" % i for i in range(5) ]
    assert structures[-1][1] == structures[0][1] and sorted(structures[-1][1]) == [ "H", "H", "O" ]

def test_command_line_minimized_errors(tmp_path):
    pytest.importorskip("mol_csv_api")
    cwd        = str(tmp_path)
    alexandria = stub_alexandria(tmp_path)
    force_field(tmp_path)
    open(os.path.join(cwd, "sel.dat"), "w").write("water\n")
    select = [ "-monomers", "sel.dat", "-compounds", compounds ]
    for args, message in [ ( [ "-ff", "nosuch.xml", "-alexandria", alexandria ], "No force field file nosuch.xml" ),
                           ( [ "-ff", "ff.xml", "-alexandria", alexandria, "-charges", "nosuch.xml" ], "No charges file nosuch.xml" ),
                           ( [ "-ff", "ff.xml", "-alexandria", "nosuchprogram" ], "Cannot find the program nosuchprogram of ACT" ),
                           ( [ "-ff", "ff.xml", "-alexandria", alexandria, "-force" ], "-force cannot be used with -ff" ),
                           ( [ "-charges", "ff.xml" ], "-charges is for use with -ff" ),
                           ( [ "-isomers" ], "-isomers is for use with -ff" ),
                           ( [ "-alexandria", alexandria ], "-alexandria is for use with -ff" ) ]:
        run = run_script(select + args, cwd)
        assert run.returncode != 0 and not "Traceback" in run.stderr
        assert message in run.stderr
    assert not os.path.exists(os.path.join(cwd, "conf"))
