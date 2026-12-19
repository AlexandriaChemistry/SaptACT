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

def select(xyz1, xyz2, count:int=None)->tuple:
    '''The count structures that differ most, out of those with the
    first compound at xyz1 (n1 x 3, or k x n1 x 3 if it is not the same
    in all structures) and the second one at xyz2 (k x n2 x 3).
    Structures that are the same as an earlier one are
    left out first. Without count all remaining structures are
    returned. Returns the numbers of the structures in the order in
    which they were chosen, and for each the distance (in the scaled
    descriptors) to those chosen before it.'''
    desc = descriptors(xyz1, xyz2)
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
