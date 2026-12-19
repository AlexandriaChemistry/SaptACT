'''Structures of dimers from a Sobol sequence, and the selection of those
that differ most from each other.

The first compound stays where it is. A point of a six-dimensional Sobol
sequence gives the direction in which the second compound lies (two
coordinates), its orientation (three) and how close it comes (one). The
sequence covers these six coordinates evenly and is the same every time,
so that a set of structures can be made again, or extended: the first N
points of a longer sequence are those of the sequence of N.

A compound may come in more than one conformation. Two more coordinates
of the Sobol point then tell which conformation of the first and which
of the second compound a structure is made of, so that the conformations
are spread evenly over the structures as well. These coordinates do not
change the other six: with one conformation of each compound the
structures are those of the six-dimensional sequence.

How close the compounds come is the relative contact distance: the
smallest value, over all pairs of an atom of the first and an atom of
the second compound, of their distance divided by the sum of their Van
der Waals radii.

From the candidates the structures that differ most are selected by
farthest-point sampling on the distances between the atoms of the two
compounds. The selection is incremental: the first M structures are the
same whatever the number asked for.

Structures can be the same but for the numbering of the atoms: with the
hydrogens of a water molecule exchanged, or the two molecules of a
dimer of one compound. To let the selection see these as the same, the
distances of a structure are put in the order, out of those that the
symmetry of its compounds allows, that comes first when the lists are
compared number by number. The symmetry of a compound is taken from its
structure: the ways to renumber atoms of the same element that leave
all distances within the compound as they are, within a tolerance.

All coordinates, radii and distances are in Angstrom. The functions
work on arrays only; they read and write no files.

The method, and the code this module is derived from, are by Julian
Köngeter (sobol_fsp_sampling_multimers_nm.py).'''

import math

import numpy as np
from scipy.stats import qmc

# Number of coordinates of the Sobol sequence for the position and the
# orientation of the second compound
DIMENSION = 6
# and with the conformations of the two compounds
DIMENSION_CONF = 8
# Structures of which all distances between the compounds agree to this
# many decimals (Angstrom) are the same
DECIMALS = 5
# A renumbering of the atoms of a compound is a symmetry operation if no
# distance within the compound changes by more than this (Angstrom).
# Wide enough for the conformations of generate_conformations.py of a
# symmetric compound, in which bond lengths differ by a few percent.
SYMMETRY_TOLERANCE = 0.1
# Most symmetry operations of a compound, and most ways to renumber the
# atoms of a dimer, that are used
MAX_IMAGES = 4096

def sobol_points(count:int, dimension:int=DIMENSION):
    '''The first count points of the Sobol sequence (count x dimension),
    with coordinates from 0 up to, not including, 1. The sequence is not
    scrambled, so it is always the same.'''
    if count < 1:
        raise ValueError("The number of Sobol points must be at least 1")
    power = 0
    while 2**power < count:
        power += 1
    return qmc.Sobol(d=dimension, scramble=False).random_base2(power)[:count]

def rotation(alpha:float, beta:float, gamma:float):
    '''The rotation matrix Rz(alpha) Ry(beta) Rz(gamma). With alpha and
    gamma uniform between 0 and 2 pi and the cosine of beta uniform
    between -1 and 1 the orientations are uniform.'''
    ca, sa = math.cos(alpha), math.sin(alpha)
    cb, sb = math.cos(beta), math.sin(beta)
    cg, sg = math.cos(gamma), math.sin(gamma)
    return np.array([ [ ca*cb*cg - sa*sg, -ca*cb*sg - sa*cg, ca*sb ],
                      [ sa*cb*cg + ca*sg, -sa*cb*sg + ca*cg, sa*sb ],
                      [ -sb*cg,            sb*sg,            cb    ] ])

def direction(phi:float, theta:float):
    '''The unit vector with azimuth phi and polar angle theta.'''
    return np.array([ math.sin(theta)*math.cos(phi),
                      math.sin(theta)*math.sin(phi),
                      math.cos(theta) ])

def placement(q)->dict:
    '''The angles and the fraction of the distance range that a Sobol
    point q gives: phi and theta of the direction of the second
    compound, alpha, beta and gamma of its orientation, and the
    fraction, from 0 up to 1.'''
    # Rounding must not take a cosine out of its range
    cos_theta = min(1.0, max(-1.0, 2*q[1] - 1))
    cos_beta  = min(1.0, max(-1.0, 2*q[4] - 1))
    return { "phi": 2*math.pi*q[0], "theta": math.acos(cos_theta),
             "alpha": 2*math.pi*q[2], "gamma": 2*math.pi*q[3],
             "beta": math.acos(cos_beta), "fraction": q[5] }

def sum_of_radii(radii1, radii2):
    '''The sums of the Van der Waals radii of all pairs of an atom of
    the first and an atom of the second compound (n1 x n2).'''
    return np.asarray(radii1, dtype=float)[:, None] + np.asarray(radii2, dtype=float)[None, :]

def relative_contact(xyz1, xyz2, radii1, radii2)->float:
    '''The relative contact distance of two compounds: the smallest
    distance between an atom of the first and an atom of the second
    compound, divided by the sum of their Van der Waals radii.'''
    dist = np.linalg.norm(np.asarray(xyz1, dtype=float)[:, None, :] -
                          np.asarray(xyz2, dtype=float)[None, :, :], axis=2)
    return float(np.min(dist/sum_of_radii(radii1, radii2)))

def contact_shift(xyz1, xyz2, radii1, radii2, along, contact:float):
    '''How far the second compound has to be moved along the unit vector
    along to have the relative contact distance contact to the first
    one, coming from far away. Returns None if the compounds do not come
    that close on this line.

    For a pair of atoms, with c the vector from the atom of the first
    to the atom of the second compound, the distance equals contact
    times the sum of the radii, d, after a shift

        r = -c.along + sqrt((c.along)^2 - c.c + d^2)

    and before that shift, coming from far away, it is larger. The
    largest shift of all pairs therefore is the one at which the first
    pair of atoms gets that close.'''
    vec   = np.asarray(xyz2, dtype=float)[None, :, :] - np.asarray(xyz1, dtype=float)[:, None, :]
    proj  = vec @ np.asarray(along, dtype=float)
    limit = contact*sum_of_radii(radii1, radii2)
    disc  = proj**2 - np.sum(vec**2, axis=2) + limit**2
    real  = disc >= 0
    if not np.any(real):
        return None
    return float(np.max(-proj[real] + np.sqrt(disc[real])))

def conformations(xyz):
    '''The coordinates of a compound as conformations x atoms x 3: one
    structure (n x 3) is a single conformation.'''
    xyz = np.asarray(xyz, dtype=float)
    if xyz.ndim == 2:
        xyz = xyz[None, :, :]
    if xyz.ndim != 3 or xyz.shape[2] != 3 or xyz.shape[0] == 0 or xyz.shape[1] == 0:
        raise ValueError("Coordinates should be given as n x 3 numbers, or as m x n x 3 for m conformations")
    return xyz

def conformation(q:float, count:int)->int:
    '''The number of the conformation, out of count, for a Sobol
    coordinate q.'''
    return min(count - 1, int(q*count))

def candidates(xyz1, radii1, xyz2, radii2, count:int,
               mindist:float, maxdist:float)->dict:
    '''Structures of a dimer for the first count points of the Sobol
    sequence. The first compound is not moved. The second one is turned
    around the origin of its coordinates and moved away from the origin
    of the first, so the coordinates of both should have the center of
    mass at the origin. The relative contact distance lies between
    mindist and maxdist.

    The coordinates of a compound are either one structure (n x 3) or
    a number of conformations (m x n x 3) with the atoms in the same
    order. In the latter case the Sobol point also tells which
    conformation is used.

    A point is left out if the compounds cannot have that contact
    distance in that direction, or have it only with the second
    compound on the other side of the first, as can happen when one
    passes through the other.

    Returns a dictionary of arrays with one entry per structure:
    index (the number of the Sobol point, from 0), conf1 and conf2 (the
    numbers of the conformations, from 0), xyz1 (the coordinates of the
    first compound, k x n1 x 3), xyz2 (those of the second compound,
    k x n2 x 3), phi, theta, alpha, beta, gamma (radians), contact (the
    relative contact distance) and shift (the distance between the two
    origins).'''
    conf1 = conformations(xyz1)
    conf2 = conformations(xyz2)
    if len(radii1) != conf1.shape[1] or len(radii2) != conf2.shape[1]:
        raise ValueError("There should be one Van der Waals radius for each atom")
    if min(np.min(radii1), np.min(radii2)) <= 0:
        raise ValueError("Van der Waals radii have to be positive")
    if not 0 < mindist <= maxdist:
        raise ValueError("The contact distances should be positive, the lowest one first")
    names  = [ "phi", "theta", "alpha", "beta", "gamma", "contact", "shift" ]
    whole  = [ "index", "conf1", "conf2" ]
    result = { name: [] for name in whole + [ "xyz1", "xyz2" ] + names }
    for index, q in enumerate(sobol_points(count, DIMENSION_CONF)):
        place   = placement(q)
        which1  = conformation(q[6], len(conf1))
        which2  = conformation(q[7], len(conf2))
        along   = direction(place["phi"], place["theta"])
        turned  = conf2[which2] @ rotation(place["alpha"], place["beta"], place["gamma"]).T
        contact = mindist + place["fraction"]*(maxdist - mindist)
        shift   = contact_shift(conf1[which1], turned, radii1, radii2, along, contact)
        if shift is None or shift <= 0:
            continue
        place.update({ "contact": contact, "shift": shift,
                       "index": index, "conf1": which1, "conf2": which2 })
        result["xyz1"].append(conf1[which1])
        result["xyz2"].append(turned + shift*along)
        for name in whole + names:
            result[name].append(place[name])
    for name in whole:
        result[name] = np.array(result[name], dtype=int)
    result["xyz1"]  = np.array(result["xyz1"], dtype=float).reshape(-1, conf1.shape[1], 3)
    result["xyz2"]  = np.array(result["xyz2"], dtype=float).reshape(-1, conf2.shape[1], 3)
    for name in names:
        result[name] = np.array(result[name], dtype=float)
    return result

def descriptors(xyz1, xyz2):
    '''What the selection compares structures by: for each structure
    the distances between all atoms of the first compound and all atoms
    of the second one (k x n2 x 3), as k x (n1 n2) numbers. The first
    compound is either the same in all structures (n1 x 3) or given for
    each of them (k x n1 x 3).'''
    xyz1 = np.asarray(xyz1, dtype=float)
    xyz2 = np.asarray(xyz2, dtype=float)
    if xyz1.ndim == 2:
        xyz1 = xyz1[None, :, :]
    elif len(xyz1) != len(xyz2):
        raise ValueError("There should be as many structures of the first as of the second compound")
    dist = np.linalg.norm(xyz1[:, :, None, :] - xyz2[:, None, :, :], axis=3)
    return dist.reshape(len(xyz2), xyz1.shape[1]*xyz2.shape[1])

def symmetries(elements:list, xyz, tolerance:float=SYMMETRY_TOLERANCE,
               most:int=MAX_IMAGES):
    '''The symmetry operations of a structure (n x 3) as ways to
    renumber its atoms (m x n), the first one leaving all atoms in
    place: operation p puts atom p[i] in the place of atom i. Atoms
    change places with atoms of the same element only, and no distance
    between two atoms changes by more than tolerance. Rotations and
    reflections both give such a renumbering; one that leaves all
    atoms in place, like the reflection in the plane of a flat
    molecule, is not listed again. If there are more than most
    operations just the first one is returned.'''
    xyz = np.asarray(xyz, dtype=float)
    if xyz.ndim != 2 or xyz.shape[1] != 3 or len(elements) != len(xyz):
        raise ValueError("One element and three coordinates for each atom are needed")
    natom    = len(xyz)
    identity = np.arange(natom).reshape(1, natom)
    dist     = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=2)
    # An atom can take the place of one with the same element and the
    # same distances to the other atoms, in whatever order
    profile  = np.sort(dist, axis=1)
    allowed  = [ [ j for j in range(natom) if elements[j] == elements[i] and
                   np.max(np.abs(profile[i] - profile[j])) <= tolerance ]
                 for i in range(natom) ]
    found    = []
    perm     = []
    used     = [ False ]*natom
    def place(i:int)->bool:
        # Whether the search can go on
        if i == natom:
            found.append(list(perm))
            return len(found) <= most
        for j in allowed[i]:
            if used[j] or ( i > 0 and np.max(np.abs(dist[j, perm] - dist[i, :i])) > tolerance ):
                continue
            used[j] = True
            perm.append(j)
            more = place(i + 1)
            perm.pop()
            used[j] = False
            if not more:
                return False
        return True
    if not place(0):
        return identity
    # With a tolerance two operations one after the other need not have
    # been found: add those, to make it a group
    group = { tuple(p): None for p in [ list(range(natom)) ] + found }
    todo  = list(group.keys())
    while len(todo) > 0:
        p = todo.pop()
        for q in list(group.keys()):
            for new in [ tuple(p[k] for k in q), tuple(q[k] for k in p) ]:
                if not new in group:
                    group[new] = None
                    todo.append(new)
        if len(group) > most:
            return identity
    return np.array(list(group.keys()), dtype=int)

def canonical(desc, n1:int, n2:int, perms1, perms2, exchange:bool=False):
    '''The descriptors desc (k x (n1 n2)) of structures of two compounds
    with n1 and n2 atoms, each in the order that comes first out of
    those that the symmetry operations perms1 (m1 x n1) and perms2
    (m2 x n2) of the two compounds give, and with exchange (two
    molecules of one compound) also the two molecules taking each
    other's place. Lists are compared number by number, rounded to
    DECIMALS; the first number that differs decides. Structures that
    differ in the numbering of equivalent atoms only get the same
    descriptor in this way. With more than MAX_IMAGES orders the
    symmetry operations are left out.'''
    desc   = np.asarray(desc, dtype=float)
    perms1 = np.asarray(perms1, dtype=int).reshape(-1, n1)
    perms2 = np.asarray(perms2, dtype=int).reshape(-1, n2)
    if desc.ndim != 2 or desc.shape[1] != n1*n2:
        raise ValueError("The descriptors should have %d numbers for each structure" % ( n1*n2 ))
    for perms, natom in [ ( perms1, n1 ), ( perms2, n2 ) ]:
        if len(perms) == 0 or not np.array_equal(np.sort(perms, axis=1), np.tile(np.arange(natom), ( len(perms), 1 ))):
            raise ValueError("A symmetry operation should have each atom once")
    if exchange and n1 != n2:
        raise ValueError("Two compounds with different numbers of atoms cannot be exchanged")
    if len(perms1)*len(perms2)*( 2 if exchange else 1 ) > MAX_IMAGES:
        perms1 = perms1[:1]
        perms2 = perms2[:1]
    # Where in the descriptor each number of an order comes from. With
    # the compounds exchanged it is taken from the transposed distances.
    orders = [ ( False, ( p1[:, None]*n2 + p2[None, :] ).ravel() ) for p1 in perms1 for p2 in perms2 ]
    if exchange:
        orders += [ ( True, ( p2[:, None]*n1 + p1[None, :] ).ravel() ) for p2 in perms2 for p1 in perms1 ]
    given  = np.arange(n1*n2)
    orders = [ order for order in orders if order[0] or not np.array_equal(order[1], given) ]
    if len(orders) == 0 or len(desc) == 0:
        return desc.copy()
    source  = { False: desc }
    if exchange:
        source[True] = desc.reshape(-1, n1, n2).transpose(0, 2, 1).reshape(-1, n1*n2)
    rounded = { key: np.round(value, DECIMALS) for key, value in source.items() }
    best    = rounded[False].copy()
    choice  = np.full(len(desc), -1, dtype=int)
    for number, ( swap, index ) in enumerate(orders):
        mine    = rounded[swap][:, index]
        differ  = mine != best
        rows    = np.flatnonzero(differ.any(axis=1))
        first   = differ[rows].argmax(axis=1)
        rows    = rows[mine[rows, first] < best[rows, first]]
        best[rows]   = mine[rows]
        choice[rows] = number
    result = desc.copy()
    for number in np.unique(choice[choice >= 0]):
        rows = np.flatnonzero(choice == number)
        swap, index  = orders[number]
        result[rows] = source[swap][rows][:, index]
    return result

def symmetric_descriptors(xyz1, xyz2, conf1, conf2, perms1:list, perms2:list,
                          exchange:bool=False):
    '''The descriptors of structures, see descriptors(), in the order
    that canonical() gives. conf1 and conf2 are the numbers of the
    conformations of the two compounds in each structure, perms1 and
    perms2 the symmetry operations of each conformation, see
    symmetries().'''
    desc  = descriptors(xyz1, xyz2)
    conf1 = np.asarray(conf1, dtype=int)
    conf2 = np.asarray(conf2, dtype=int)
    if len(conf1) != len(desc) or len(conf2) != len(desc):
        raise ValueError("There should be a conformation number for each structure")
    n2    = np.asarray(xyz2).shape[1]
    n1    = desc.shape[1]//n2 if n2 > 0 else 0
    for which1, which2 in sorted(set(zip(conf1.tolist(), conf2.tolist()))):
        rows = np.flatnonzero(( conf1 == which1 ) & ( conf2 == which2 ))
        desc[rows] = canonical(desc[rows], n1, n2, perms1[which1], perms2[which2], exchange)
    return desc

def unique_rows(values, decimals:int=DECIMALS):
    '''The numbers of the rows that differ from all rows before them
    when rounded to decimals, in increasing order.'''
    values = np.asarray(values, dtype=float)
    if len(values) == 0:
        return np.array([], dtype=int)
    first = np.unique(np.round(values, decimals), axis=0, return_index=True)[1]
    return np.sort(first)

def scale(values):
    '''The columns of values with the median subtracted, divided by
    the range between the first and third quartile, so that all columns
    count equally whatever their spread. A column without such a range
    is divided by its standard deviation, a constant one is not
    divided.'''
    values = np.asarray(values, dtype=float)
    center = np.median(values, axis=0)
    width  = np.percentile(values, 75, axis=0) - np.percentile(values, 25, axis=0)
    width  = np.where(width > 0, width, np.std(values, axis=0))
    width  = np.where(width > 0, width, 1.0)
    return (values - center)/width

def farthest_points(features, count:int)->tuple:
    '''Farthest-point sampling of count rows of features (k x m). The
    first one is the row closest to the origin; each next one is the
    row farthest from all rows chosen so far. Of rows that are equally
    far the first one is taken. Returns the numbers of the rows in the
    order in which they were chosen, and for each the distance to the
    rows chosen before it (0 for the first).

    The rows chosen do not depend on count: a larger count adds rows
    after those of a smaller one.'''
    features = np.asarray(features, dtype=float)
    if count < 0 or count > len(features):
        raise ValueError("Cannot select %d out of %d structures" % ( count, len(features) ))
    if count == 0:
        return np.array([], dtype=int), np.array([], dtype=float)
    first   = int(np.argmin(np.linalg.norm(features, axis=1)))
    chosen  = [ first ]
    insert  = [ 0.0 ]
    nearest = np.linalg.norm(features - features[first], axis=1)
    nearest[first] = -1
    while len(chosen) < count:
        best = np.max(nearest)
        # The first of those that are as far within rounding, so that the
        # choice does not depend on the last bits
        nxt  = int(np.flatnonzero(np.isclose(nearest, best))[0])
        chosen.append(nxt)
        insert.append(float(nearest[nxt]))
        nearest = np.minimum(nearest, np.linalg.norm(features - features[nxt], axis=1))
        nearest[chosen] = -1
    return np.array(chosen, dtype=int), np.array(insert, dtype=float)

def select(xyz1, xyz2, count:int=None, symmetry:tuple=None)->tuple:
    '''The count structures that differ most, out of those with the
    first compound at xyz1 (n1 x 3, or k x n1 x 3 if it is not the same
    in all structures) and the second one at xyz2 (k x n2 x 3).
    Structures that are the same as an earlier one are
    left out first. Without count all remaining structures are
    returned. Returns the numbers of the structures in the order in
    which they were chosen, and for each the distance (in the scaled
    descriptors) to those chosen before it.

    With symmetry, the arguments of symmetric_descriptors() after the
    coordinates, structures that differ in the numbering of equivalent
    atoms only are the same.'''
    if symmetry is None:
        desc = descriptors(xyz1, xyz2)
    else:
        desc = symmetric_descriptors(xyz1, xyz2, *symmetry)
    keep = unique_rows(desc)
    if count is None:
        count = len(keep)
    if count > len(keep):
        raise ValueError("There are %d different structures, cannot select %d" %
                         ( len(keep), count ))
    if len(keep) == 0:
        return np.array([], dtype=int), np.array([], dtype=float)
    chosen, insert = farthest_points(scale(desc[keep]), count)
    return keep[chosen], insert
