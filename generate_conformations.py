#!/usr/bin/env python3
'''Generate different conformations of monomers with the distance
geometry code of RDKit, AllChem.EmbedMultipleConfs.

The compounds are taken from a selection file and their structures from
the directory COMPOUNDS of ACT-utilities. For each compound

- many conformations are embedded. The distance bounds that RDKit
  derives from the topology are changed such that the bond lengths and
  the distances between the outer atoms of the angles can vary as much
  as the limits for the bonds and the angles allow, around the values in
  the structure in ACT-utilities, which is taken to be the equilibrium
  structure,
- the conformations in which a bond or an angle deviates too much from
  the equilibrium structure are discarded, as are those in which an atom
  that is planar in the equilibrium structure, with three neighbours,
  is not planar,
- of the remaining ones the requested number that differ most from
  each other is selected, based on the root mean square deviation (RMSD)
  after superposition. How different they are depends on the compound:
  the conformations of a rigid compound like water differ in the bond
  lengths and angles only.

If none of the conformations meets these conditions, which happens when
RDKit imposes a geometry that differs from the equilibrium structure,
for instance a linear sulfine or a planar amino group, the embedding is
repeated without the ideal geometries and the torsion preferences of
RDKit (ETKDG), with plain distance geometry. The chirality is then
checked by this script. If that does not give any conformation either,
the equilibrium structure itself is written as the only one.

All conformations of a compound are written to one file in sdf format,
conf/monomer/compound.sdf, in which they are named compound_0000,
compound_0001 and so on. The atoms are in the order of the structure in
ACT-utilities.'''

import argparse, os, sys

try:
    import numpy as np
    from rdkit import Chem, DistanceGeometry, RDLogger
    from rdkit.Chem import AllChem, rdDistGeom
except ImportError as err:
    sys.exit("This script needs RDKit and numpy (%s)" % str(err))

# Margin in Angstrom around the distances of the equilibrium structure
# for the pairs of atoms that are not in a bond or an angle
MARGIN = 0.01
# The embedded conformations of larger compounds exceed the distance
# bounds by a percent or so, which puts many of them outside the limits.
# If too few are within, the bounds are narrowed to these fractions of
# the limits, one after the other.
NARROWING = [ 1.0, 0.9, 0.8, 0.7, 0.6, 0.5 ]
# RMSD (Angstrom) below which two structures are the same
SAME = 1e-6
# How many symmetry operations of a compound are used for the RMSD
MAX_PERMUTATIONS = 1000
# How the conformations were made
DEFAULT  = "ETKDG"
FALLBACK = "distance geometry"
INPUT    = "input structure"

def read_selection(filename:str)->list:
    '''The compounds in a selection file, one per line. What follows
    a | on the line, as in the selection files of ACT, is ignored.'''
    names = []
    with open(filename, "r") as inf:
        for line in inf:
            name = line.split("|")[0].strip()
            if name and name not in names:
                names.append(name)
    return names

def internal_coordinates(mol)->tuple:
    '''The atoms of all bonds (n x 2) and of all angles (n x 3, the
    central atom in the middle) of an RDKit molecule.'''
    bonds  = [ ( b.GetBeginAtomIdx(), b.GetEndAtomIdx() ) for b in mol.GetBonds() ]
    angles = []
    for atom in mol.GetAtoms():
        nb = sorted([ n.GetIdx() for n in atom.GetNeighbors() ])
        for i in range(len(nb)):
            for j in range(i+1, len(nb)):
                angles.append(( nb[i], atom.GetIdx(), nb[j] ))
    return ( np.array(bonds, dtype=int).reshape(-1, 2),
             np.array(angles, dtype=int).reshape(-1, 3) )

def measure(x, bonds, angles)->tuple:
    '''Bond lengths and angles (degrees) in the coordinates x, either of
    one structure (natom x 3) or of many (n x natom x 3).'''
    x  = np.asarray(x, dtype=float)
    r  = np.linalg.norm(x[..., bonds[:, 0], :] - x[..., bonds[:, 1], :], axis=-1)
    u  = x[..., angles[:, 0], :] - x[..., angles[:, 1], :]
    v  = x[..., angles[:, 2], :] - x[..., angles[:, 1], :]
    uv = np.linalg.norm(u, axis=-1)*np.linalg.norm(v, axis=-1)
    with np.errstate(divide="ignore", invalid="ignore"):
        cosine = np.where(uv > 0, np.sum(u*v, axis=-1)/uv, 1.0)
    return r, np.degrees(np.arccos(np.clip(cosine, -1.0, 1.0)))

def deviations(x, bonds, angles, bond0, angle0)->tuple:
    '''The largest relative deviation of a bond length and of an angle
    from the equilibrium values bond0 and angle0, for each structure in
    x (n x natom x 3).'''
    r, a = measure(x, bonds, angles)
    nx   = r.shape[0]
    dr   = np.abs(r/bond0 - 1).max(axis=1) if len(bonds) > 0 else np.zeros(nx)
    da   = np.abs(a/angle0 - 1).max(axis=1) if len(angles) > 0 else np.zeros(nx)
    return dr, da

def planar_centres(mol, x0, limit:float):
    '''The atoms with three neighbours that are planar in the structure
    x0 (natom x 3): the improper dihedral, see impropers(), is within
    limit degrees. Returns the atoms ( centre, neighbour, neighbour,
    neighbour ) of these impropers (n x 4).'''
    quads = []
    for atom in mol.GetAtoms():
        if atom.GetDegree() == 3:
            quads.append([ atom.GetIdx() ] + sorted([ n.GetIdx() for n in atom.GetNeighbors() ]))
    quads = np.array(quads, dtype=int).reshape(-1, 4)
    if len(quads) > 0:
        quads = quads[np.abs(impropers(x0, quads)) <= limit]
    return quads

def impropers(x, quads):
    '''The improper dihedrals (degrees) i-j-k-l in the coordinates x, of
    one structure (natom x 3) or of many (n x natom x 3), for the atoms in
    quads (n x 4), with the central atom i first. That is the angle between
    the planes i-j-k and j-k-l, which is zero if i is in the plane of its
    three neighbours.'''
    x  = np.asarray(x, dtype=float)
    b1 = x[..., quads[:, 1], :] - x[..., quads[:, 0], :]
    b2 = x[..., quads[:, 2], :] - x[..., quads[:, 1], :]
    b3 = x[..., quads[:, 3], :] - x[..., quads[:, 2], :]
    n1 = np.cross(b1, b2)
    n2 = np.cross(b2, b3)
    m1 = np.cross(n1, b2/np.linalg.norm(b2, axis=-1, keepdims=True))
    phi = np.degrees(np.arctan2(np.sum(m1*n2, axis=-1), np.sum(n1*n2, axis=-1)))
    # Undefined if three of the atoms are on a line, then not counted
    return np.nan_to_num(phi)

def third_side(a, b, angle):
    '''The distance between the outer atoms of an angle (degrees) with
    sides a and b.'''
    return np.sqrt(np.maximum(a*a + b*b - 2*a*b*np.cos(np.radians(angle)), 0))

def reference_bounds(mol, bonds, angles, bondtol:float, angletol:float):
    '''The distance bounds of RDKit for mol, in which those of the bonds
    and of the outer atoms of the angles are replaced by the range that
    the structure of mol allows when its bond lengths change by at most
    the fraction bondtol and its angles by at most angletol: the angles
    stay within the limits for any bond lengths within theirs. The bounds
    for all other pairs of atoms are widened where needed to make that
    structure fit. Without this the conformations get the bond lengths
    and angles that RDKit deems ideal, which may differ by several percent,
    or vary much less than the limits allow. Returns None if the bounds
    make no sense.'''
    natom = mol.GetNumAtoms()
    bm    = rdDistGeom.GetMoleculeBoundsMatrix(mol, useMacrocycle14config=True)
    x     = mol.GetConformer().GetPositions()
    dist  = np.linalg.norm(x[:, None, :] - x[None, :, :], axis=-1)
    # RDKit has the upper bounds above and the lower bounds below the
    # diagonal. First make all distances of the structure fit, then set
    # those for the angles and the bonds.
    upper = np.maximum(np.triu(bm, 1), np.triu(dist + MARGIN, 1))
    lower = np.minimum(np.tril(bm, -1), np.tril(dist - MARGIN, -1))
    ranges = []
    if len(angles) > 0:
        a     = dist[angles[:, 0], angles[:, 1]]
        b     = dist[angles[:, 2], angles[:, 1]]
        theta = np.degrees(np.arccos(np.clip(np.sum((x[angles[:, 0]] - x[angles[:, 1]])*
                                                    (x[angles[:, 2]] - x[angles[:, 1]]), axis=1)/(a*b), -1, 1)))
        # Such that every distance within these bounds and bonds within
        # theirs give an angle within the limits
        shortest = third_side(a*(1 + bondtol), b*(1 + bondtol), theta*(1 - angletol))
        longest  = third_side(a*(1 - bondtol), b*(1 - bondtol), np.minimum(theta*(1 + angletol), 180))
        longest  = np.maximum(longest, shortest)
        ranges.append(( angles[:, [0, 2]], shortest, longest ))
    if len(bonds) > 0:
        r = dist[bonds[:, 0], bonds[:, 1]]
        ranges.append(( bonds, r*(1 - bondtol), r*(1 + bondtol) ))
    for pairs, shortest, longest in ranges:
        for ( i, j ), lo_dist, hi_dist in zip(pairs, shortest, longest):
            lo, hi = min(i, j), max(i, j)
            upper[lo, hi] = hi_dist
            lower[hi, lo] = lo_dist
    bm = upper + np.maximum(lower, 0)
    if natom > 1 and not DistanceGeometry.DoTriangleSmoothing(bm):
        return None
    return bm

def embed(mol, ntry:int, seed:int, ncores:int, bounds=None, plain:bool=False):
    '''Try to embed ntry conformations of mol with the ETKDG method of
    RDKit, or if plain is set with distance geometry only: without the
    ideal geometries (basic knowledge), the torsion preferences and the
    check of the chirality of RDKit. Returns the coordinates (n x natom x 3)
    of those that worked.'''
    params = rdDistGeom.ETKDGv3()
    params.randomSeed = seed
    params.numThreads = ncores
    if plain:
        params.useBasicKnowledge       = False
        params.useExpTorsionAnglePrefs = False
        params.enforceChirality        = False
    if bounds is not None:
        params.SetBoundsMat(bounds)
    work = Chem.Mol(mol)
    ids  = AllChem.EmbedMultipleConfs(work, ntry, params)
    x    = [ work.GetConformer(i).GetPositions() for i in ids ]
    return np.array(x, dtype=float).reshape(-1, mol.GetNumAtoms(), 3)

def rmsd_atoms(mol)->list:
    '''The atoms that the RMSD is computed for: all but the hydrogens
    on carbon. The positions of those follow from the other atoms, but
    for the rotation of methyl groups, which gives the same conformation
    after 120 degrees. If that leaves less than three atoms, as for
    methane or ethane, all atoms are used.'''
    atoms = []
    for atom in mol.GetAtoms():
        if (atom.GetAtomicNum() != 1 or atom.GetDegree() == 0 or
            any(n.GetAtomicNum() != 6 for n in atom.GetNeighbors())):
            atoms.append(atom.GetIdx())
    if len(atoms) < 3:
        atoms = list(range(mol.GetNumAtoms()))
    return atoms

def symmetry_permutations(mol, atoms:list, maxperm:int=MAX_PERMUTATIONS):
    '''The ways to renumber atoms, a subset of those in mol, that give
    the same compound (nperm x len(atoms)), the first one leaving all
    atoms in place. Atoms are equivalent if they are of the same element
    with the same number of hydrogens and are bonded to equivalent atoms.
    Bond orders and formal charges are not compared, which makes the
    oxygens of, for instance, a nitro or a carboxylate group equivalent.'''
    index = { atom: i for i, atom in enumerate(atoms) }
    graph = Chem.RWMol()
    for atom in atoms:
        orig = mol.GetAtomWithIdx(atom)
        node = Chem.Atom(orig.GetAtomicNum())
        # Atoms match if element and isotope match
        node.SetIsotope(1 + orig.GetTotalNumHs(includeNeighbors=True))
        node.SetNoImplicit(True)
        graph.AddAtom(node)
    for bond in mol.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if i in index and j in index:
            graph.AddBond(index[i], index[j], Chem.BondType.SINGLE)
    graph = graph.GetMol()
    graph.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(graph)
    identity = tuple(range(len(atoms)))
    perms    = [ identity ]
    for match in graph.GetSubstructMatches(graph, uniquify=False, maxMatches=maxperm):
        if tuple(match) != identity:
            perms.append(tuple(match))
    return np.array(perms[:maxperm], dtype=int)

def rmsd_to_all(x, k:int, perms, mirror:bool):
    '''The RMSD after superposition between structure k and all
    structures in x (n x natom x 3, each with its center in the origin),
    the lowest value over the symmetry operations perms. If mirror is set
    the mirror image of a structure counts as that structure.'''
    natom  = x.shape[1]
    square = np.sum(x*x, axis=(1, 2))
    best   = np.full(x.shape[0], np.inf)
    for perm in perms:
        # Kabsch: the best rotation follows from the singular values of
        # the covariance matrix. Changing the sign of the smallest one
        # where the determinant is negative excludes mirror images.
        cov = np.einsum("ma,nmb->nab", x[k][perm], x)
        sv  = np.linalg.svd(cov, compute_uv=False)
        if not mirror:
            sv[:, 2] *= np.where(np.linalg.det(cov) < 0, -1.0, 1.0)
        best = np.minimum(best, square[k] + square - 2*sv.sum(axis=1))
    return np.sqrt(np.maximum(best, 0)/natom)

def select_conformations(x, perms, nconf:int, mirror:bool)->tuple:
    '''Pick nconf structures from x (n x natom x 3), or all if there are
    fewer, that differ as much as possible from each other: every next one
    is the structure with the largest RMSD to the nearest one picked
    before. Structures that are the same as one picked before, within
    numerical precision, are not picked, which matters only for a single
    atom. Returns the indices and, for each, that RMSD (infinite for the
    first).'''
    if x.shape[0] == 0 or nconf <= 0:
        return [], []
    x = x - x.mean(axis=1, keepdims=True)
    # Start from a structure at the edge: the one farthest from the first
    first      = int(np.argmax(rmsd_to_all(x, 0, perms, mirror)))
    chosen     = [ first ]
    separation = [ np.inf ]
    nearest    = rmsd_to_all(x, first, perms, mirror)
    nearest[first] = -1
    while len(chosen) < nconf:
        k = int(np.argmax(nearest))
        if nearest[k] <= SAME:
            break
        chosen.append(k)
        separation.append(float(nearest[k]))
        nearest = np.minimum(nearest, rmsd_to_all(x, k, perms, mirror))
        nearest[chosen] = -1
    return chosen, separation

def read_structure(filename:str):
    '''The RDKit molecule in an sdf file, with all its atoms in the order
    of the file. Raises ValueError with the reason if it cannot be used.'''
    try:
        mol = Chem.MolFromMolFile(filename, removeHs=False)
    except OSError as err:
        raise ValueError(str(err))
    if mol is None:
        raise ValueError("RDKit cannot interpret %s" % filename)
    if mol.GetNumConformers() == 0:
        raise ValueError("no coordinates in %s" % filename)
    if len(Chem.GetMolFrags(mol)) > 1:
        raise ValueError("more than one molecule in %s" % filename)
    # Chiral centers and double bonds as they are in the structure
    Chem.AssignStereochemistryFrom3D(mol)
    return mol

def stereo(mol, x)->str:
    '''The SMILES of mol with the chirality and the configuration of the
    double bonds in the coordinates x (natom x 3).'''
    work = Chem.Mol(mol)
    conf = work.GetConformer()
    for i in range(work.GetNumAtoms()):
        conf.SetAtomPosition(i, [ float(c) for c in x[i] ])
    Chem.AssignStereochemistryFrom3D(work)
    return Chem.MolToSmiles(work)

def generate_conformations(mol, nconf:int, ntry:int, bondtol:float, angletol:float,
                           improper:float=5.0, seed:int=1, ncores:int=0, mirror:bool=False)->tuple:
    '''Generate nconf conformations of mol that differ as much as
    possible, fewer if not as many pass the checks, in which
    no bond length deviates by more than the fraction bondtol and no
    angle by more than angletol from the structure in mol, and in which
    the atoms with three neighbours that are planar in that structure
    have an improper dihedral within improper degrees. See the top of
    this file for the method. Returns the coordinates (n x natom x 3) and
    a dictionary with the method that gave them (DEFAULT, FALLBACK or
    INPUT), the number of conformations that were embedded by it and that
    passed the checks, the smallest RMSD between the selected ones (None
    if less than two) and the largest deviations of a bond and an angle
    (fractions) and of an improper dihedral (degrees) among them.'''
    natom = mol.GetNumAtoms()
    x0    = mol.GetConformer().GetPositions()
    stats = { "method": DEFAULT, "embedded": 0, "valid": 0, "rmsd": None,
              "bond": 0.0, "angle": 0.0, "improper": 0.0 }
    bonds, angles  = internal_coordinates(mol)
    bond0, angle0  = measure(x0, bonds, angles)
    if np.any(bond0 <= 0) or np.any(angle0 <= 0):
        raise ValueError("atoms on top of each other in the input structure")
    if reference_bounds(mol, bonds, angles, bondtol, angletol) is None:
        raise ValueError("inconsistent distances in the input structure")
    quads  = planar_centres(mol, x0, improper)

    def check(x):
        dr, da = deviations(x, bonds, angles, bond0, angle0)
        di     = np.zeros(x.shape[0])
        if len(quads) > 0 and x.shape[0] > 0:
            di = np.abs(impropers(x, quads)).max(axis=1)
        valid  = np.logical_and.reduce([ dr <= bondtol, da <= angletol, di <= improper ])
        return valid, dr, da, di

    reference = stereo(mol, x0)

    def attempt(plain:bool):
        # Embed with ever narrower bounds until there are nconf
        # conformations within the limits, and keep all of those
        pool, embedded = [], 0
        for step, fraction in enumerate(NARROWING):
            bounds = reference_bounds(mol, bonds, angles, fraction*bondtol, fraction*angletol)
            if bounds is None:
                continue
            x = embed(mol, ntry, seed + step if seed >= 0 else seed, ncores, bounds, plain)
            embedded += x.shape[0]
            valid, dr, da, di = check(x)
            if plain:
                # The chirality is not checked by RDKit then
                for k in np.where(valid)[0]:
                    valid[k] = stereo(mol, x[k]) == reference
            pool.append(( x[valid], dr[valid], da[valid], di[valid] ))
            if sum(len(p[0]) for p in pool) >= nconf:
                break
        return embedded, [ np.concatenate(p) for p in zip(*pool) ]

    stats["embedded"], ( x, dr, da, di ) = attempt(False)
    if x.shape[0] == 0:
        # RDKit imposes its own geometry, try without
        stats["method"] = FALLBACK
        stats["embedded"], ( x, dr, da, di ) = attempt(True)
    if x.shape[0] == 0:
        stats["method"] = INPUT
        x     = x0.reshape(1, natom, 3)
        dr, da, di = np.zeros(1), np.zeros(1), np.zeros(1)
    stats["valid"] = x.shape[0] if stats["method"] != INPUT else 0
    atoms  = rmsd_atoms(mol)
    perms  = symmetry_permutations(mol, atoms)
    chosen, separation = select_conformations(x[:, atoms, :], perms, nconf, not mirror)
    if len(chosen) > 1:
        stats["rmsd"] = min(separation[1:])
    stats["bond"]     = float(dr[chosen].max())
    stats["angle"]    = float(da[chosen].max())
    stats["improper"] = float(di[chosen].max())
    return x[chosen].reshape(-1, natom, 3), stats

def conformation_file(directory:str, compound:str)->str:
    '''The file with the conformations of compound in directory.'''
    return os.path.join(directory, compound + ".sdf")

def count_conformations(filename:str)->int:
    '''The number of structures in an sdf file.'''
    with open(filename, "r") as inf:
        return sum(1 for line in inf if line.startswith("$$$$"))

def write_conformations(mol, x, filename:str, compound:str):
    '''Write the conformations in x (n x natom x 3) of mol to one file in
    sdf format, named compound_0000, compound_0001 and so on. An existing
    file is replaced, but only once the new one is complete.'''
    directory = os.path.dirname(filename)
    if directory:
        os.makedirs(directory, exist_ok=True)
    out = Chem.Mol(mol)
    for prop in out.GetPropNames(includePrivate=False, includeComputed=False):
        # Properties of the input structure, like an energy
        out.ClearProp(prop)
    conf = out.GetConformer()
    conf.Set3D(True)
    temp = filename + ".tmp"
    with Chem.SDWriter(temp) as writer:
        for index in range(x.shape[0]):
            for i in range(out.GetNumAtoms()):
                conf.SetAtomPosition(i, [ float(c) for c in x[index, i] ])
            out.SetProp("_Name", "%s_%04d" % ( compound, index ))
            writer.write(out)
    os.replace(temp, filename)

def act_utilities(compounds:str)->tuple:
    '''The compound database of ACT-utilities and the directory with the
    structures of the compounds, which is that of ACT-utilities unless
    another one is given.'''
    try:
        from actutils import actdata
        from mol_csv_api import Molecules
    except ImportError as err:
        sys.exit("This script needs the Python modules of ACT-utilities (%s), see the README." % str(err))
    if not compounds:
        compounds = os.path.join(actdata(), "COMPOUNDS")
        if not os.path.isdir(compounds):
            sys.exit("No directory %s with the structures of the compounds. Please update ACT-utilities." % compounds)
    elif not os.path.isdir(compounds):
        sys.exit("No directory %s" % compounds)
    act_mols = Molecules()
    act_mols.read_default()
    return act_mols, compounds

def count(number:int, what:str)->str:
    return "%d %s%s" % ( number, what, "" if number == 1 else "s" )

def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-monomers", "--monomers", help="Selection file with the names of the compounds, one per line. The names have to be present in alexandria.json of ACT-utilities.", type=str, required=True)
    nconf = 100
    parser.add_argument("-nconf", "--nconf", help="Number of conformations to write for each compound, those that differ most (RMSD after superposition, for all atoms but the hydrogens on carbon, taking the symmetry of the compound into account) of the ones embedded. Default "+str(nconf), type=int, default=nconf)
    parser.add_argument("-ntry", "--ntry", help="Number of conformations to embed for each compound, from which the most different ones are selected. Default ten times -nconf", type=int, default=None)
    bondtol = 5
    parser.add_argument("-bondtol", "--bondtol", help="Largest deviation (percent) of a bond length from the value in the input structure. Default "+str(bondtol), type=float, default=bondtol)
    angletol = 10
    parser.add_argument("-angletol", "--angletol", help="Largest deviation (percent) of an angle from the value in the input structure. Default "+str(angletol), type=float, default=angletol)
    improper = 5
    parser.add_argument("-improper", "--improper", help="Atoms with three neighbours that are planar in the input structure, with an improper dihedral between -IMPROPER and IMPROPER degrees, have to be planar within the same limits in the conformations. Default "+str(improper), type=float, default=improper)
    outdir = os.path.join("conf", "monomer")
    parser.add_argument("-o", "--outdir", help="Directory for the conformations, with a file compound.sdf for each compound. Default "+outdir, type=str, default=outdir)
    parser.add_argument("-compounds", "--compounds", help="Directory with the input structures of the compounds, sdf files with the names in alexandria.json. Default the directory COMPOUNDS of ACT-utilities", type=str, default=None)
    parser.add_argument("-mirror", "--mirror", help="Treat mirror images as different conformations. By default only one of them is kept, since they have the same energy.", action="store_true")
    seed = 1
    parser.add_argument("-seed", "--seed", help="Random number seed, the same seed gives the same conformations. Use -1 for a different result every time. Default "+str(seed), type=int, default=seed)
    ncores = 0
    parser.add_argument("-ncores", "--ncores", help="Number of cores for the embedding, 0 means all there are. Default "+str(ncores), type=int, default=ncores)
    parser.add_argument("-force", "--force", help="Replace the conformations of compounds that have a file with them already. By default such compounds are skipped.", action="store_true")
    parser.add_argument("-v", "--verbose", help="Print the messages of RDKit", action="store_true")
    args = parser.parse_args(argv)
    if args.nconf < 1:
        parser.error("-nconf should be at least 1")
    if args.nconf > 10000:
        parser.error("-nconf can be at most 10000, since the files are numbered with four digits")
    if args.ntry is None:
        args.ntry = 10*args.nconf
    if args.ntry < args.nconf:
        parser.error("-ntry should not be less than -nconf")
    if args.bondtol <= 0 or args.angletol <= 0 or args.improper <= 0:
        parser.error("-bondtol, -angletol and -improper have to be positive")
    return args

def main(argv=None)->int:
    '''Returns the number of compounds in the selection without conformations.'''
    args = parse_args(argv)
    if not args.verbose:
        RDLogger.DisableLog("rdApp.*")
    try:
        names = read_selection(args.monomers)
    except (OSError, UnicodeDecodeError) as err:
        sys.exit("Cannot read the selection file %s: %s" % ( args.monomers, err.strerror if isinstance(err, OSError) and err.strerror else str(err) ))
    act_mols, compounds = act_utilities(args.compounds)
    print("There are %s in the selection %s" % ( count(len(names), "compound"), args.monomers ))
    print("Input structures from %s" % compounds)
    done, present, failed, fallback, inputonly = 0, 0, [], [], []
    for name in names:
        filename = conformation_file(args.outdir, name)
        if os.path.exists(filename) and not args.force:
            print("%s: has %s in %s already, skipped. Use -force to replace them." %
                  ( name, count(count_conformations(filename), "conformation"), filename ))
            present += 1
            continue
        amol = act_mols.find_mol(name)
        if not amol:
            print("%s: not found in alexandria.json" % name)
            failed.append(name)
            continue
        try:
            mol = read_structure(os.path.join(compounds, amol.filename))
            x, stats = generate_conformations(mol, args.nconf, args.ntry,
                                              args.bondtol/100, args.angletol/100, args.improper,
                                              args.seed, args.ncores, args.mirror)
        except ValueError as err:
            print("%s: %s" % ( name, str(err) ))
            failed.append(name)
            continue
        write_conformations(mol, x, filename, name)
        done += 1
        if stats["method"] == INPUT:
            print("%s: only the input structure. None of the conformations was within the limits, also not with %s." %
                  ( name, FALLBACK ))
            inputonly.append(name)
            continue
        how = ""
        if stats["method"] == FALLBACK:
            how = " from %s" % FALLBACK
            fallback.append(name)
        apart = ""
        if stats["rmsd"] is not None:
            apart = ", at least %.3f Angstrom apart" % stats["rmsd"]
        print("%s: %s%s%s. %d of %d embedded ones were within the limits; largest deviations in what was written: bond %.1f%%, angle %.1f%%, improper %.1f degrees." %
              ( name, count(x.shape[0], "conformation"), how, apart, stats["valid"], stats["embedded"],
                100*stats["bond"], 100*stats["angle"], stats["improper"] ))
    print("Wrote conformations for %s in %s." % ( count(done, "compound"), args.outdir ))
    if present > 0:
        print("%s had conformations already." % count(present, "compound"))
    if fallback:
        print("With %s instead of ETKDG for %s: %s" % ( FALLBACK, count(len(fallback), "compound"), " ".join(fallback) ))
    if inputonly:
        print("Only the input structure for %s: %s" % ( count(len(inputonly), "compound"), " ".join(inputonly) ))
    if failed:
        print("No conformations for %s: %s" % ( count(len(failed), "compound"), " ".join(failed) ))
    return len(failed)

if __name__ == "__main__":
    sys.exit(1 if main() > 0 else 0)
