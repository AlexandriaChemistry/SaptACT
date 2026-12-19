'''Tests of dimer_sampling.py. Run them with

    pytest tests

They need numpy and scipy only.'''

import math, os, sys
import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("scipy")

here = os.path.dirname(os.path.abspath(__file__))
top  = os.path.dirname(here)
sys.path.insert(0, top)
import dimer_sampling as ds

# Structures (Angstrom) with the center of mass close to the origin, and
# Van der Waals radii
water        = np.array([ [ 0.0, 0.0, 0.0656 ], [ 0.7572, 0.0, -0.5207 ], [ -0.7572, 0.0, -0.5207 ] ])
water_radii  = [ 1.52, 1.2, 1.2 ]
ammonia      = np.array([ [ 0.0, 0.0, 0.0679 ], [ 0.9377, 0.0, -0.3144 ],
                          [ -0.4689, 0.8121, -0.3144 ], [ -0.4689, -0.8121, -0.3144 ] ])
ammonia_radii = [ 1.55, 1.2, 1.2, 1.2 ]

def water_ammonia(count:int, mindist:float=0.8, maxdist:float=2.0)->dict:
    return ds.candidates(water, water_radii, ammonia, ammonia_radii, count, mindist, maxdist)

def test_sobol_points():
    points = ds.sobol_points(100)
    assert points.shape == ( 100, 6 )
    assert np.min(points) >= 0 and np.max(points) < 1
    # Always the same, and the start of a longer sequence
    assert np.array_equal(points, ds.sobol_points(100))
    assert np.array_equal(points, ds.sobol_points(1000)[:100])
    # Coordinates that are added leave the others as they were
    assert np.array_equal(points, ds.sobol_points(100, 8)[:, :6])
    with pytest.raises(ValueError):
        ds.sobol_points(0)

def test_rotation():
    for q in ds.sobol_points(64):
        place = ds.placement(q)
        rot   = ds.rotation(place["alpha"], place["beta"], place["gamma"])
        assert np.allclose(rot @ rot.T, np.eye(3), atol=1e-12)
        assert math.isclose(np.linalg.det(rot), 1.0, abs_tol=1e-12)
    # Rz(alpha) Ry(beta) Rz(gamma)
    quarter = math.pi/2
    assert np.allclose(ds.rotation(quarter, 0, 0) @ [ 1, 0, 0 ], [ 0, 1, 0 ], atol=1e-12)
    assert np.allclose(ds.rotation(0, quarter, 0) @ [ 0, 0, 1 ], [ 1, 0, 0 ], atol=1e-12)
    assert np.allclose(ds.rotation(0, quarter, quarter) @ [ 1, 0, 0 ], [ 0, 1, 0 ], atol=1e-12)

def fractions(values)->list:
    '''The fractions of the absolute values in five ranges of equal
    width between 0 and 1.'''
    hist = np.histogram(np.abs(values), bins=[ 0, 0.2, 0.4, 0.6, 0.8, 1.0 ])[0]
    return ( hist/len(values) ).tolist()

def test_uniform():
    '''The directions of the second compound, and the directions in which
    its axes point, are spread evenly over the sphere: each coordinate of
    a unit vector is then uniform between -1 and 1.'''
    points = ds.sobol_points(4096)
    along  = []
    axes   = [ [], [], [] ]
    for q in points:
        place = ds.placement(q)
        along.append(ds.direction(place["phi"], place["theta"]))
        rot = ds.rotation(place["alpha"], place["beta"], place["gamma"])
        for k in range(3):
            axes[k].append(rot[:, k])
    for vectors in [ along ] + axes:
        vectors = np.array(vectors)
        assert np.allclose(np.linalg.norm(vectors, axis=1), 1.0, atol=1e-12)
        assert np.max(np.abs(np.mean(vectors, axis=0))) < 0.01
        for m in range(3):
            assert fractions(vectors[:, m]) == pytest.approx([ 0.2 ]*5, abs=0.01)

def test_contact_shift():
    # Two atoms meet at the contact distance times the sum of the radii
    atom = np.zeros(( 1, 3 ))
    for along in [ [ 0, 0, 1 ], [ 1, 0, 0 ], [ 0.6, 0, -0.8 ] ]:
        shift = ds.contact_shift(atom, atom, [ 1.5 ], [ 1.2 ], along, 0.9)
        assert shift == pytest.approx(0.9*2.7)
    # An atom that passes at a distance does not come close enough
    pair = np.array([ [ 5.0, 0, 0 ], [ -5.0, 0, 0 ] ])
    assert ds.contact_shift(atom, pair, [ 1.0 ], [ 1.0, 1.0 ], [ 0, 0, 1 ], 1.0) is None
    # ... unless the contact distance is large enough
    shift = ds.contact_shift(atom, pair, [ 1.0 ], [ 1.0, 1.0 ], [ 0, 0, 1 ], 6.5)
    assert shift == pytest.approx(12.0)

def test_candidates():
    count  = 256
    result = water_ammonia(count)
    index  = result["index"]
    assert len(index) > 0.9*count
    assert np.all(np.diff(index) > 0) and index[0] >= 0 and index[-1] < count
    assert result["xyz2"].shape == ( len(index), len(ammonia), 3 )
    assert np.min(result["contact"]) >= 0.8 and np.max(result["contact"]) < 2.0
    assert np.min(result["shift"]) > 0
    points = ds.sobol_points(count)
    for k in range(len(index)):
        xyz2 = result["xyz2"][k]
        # The closest pair of atoms is at the contact distance, no pair
        # is closer
        contact = ds.relative_contact(water, xyz2, water_radii, ammonia_radii)
        assert contact == pytest.approx(result["contact"][k], abs=1e-9)
        # The compound was turned and moved, not deformed
        for i in range(len(ammonia)):
            for j in range(i):
                assert ( np.linalg.norm(xyz2[i] - xyz2[j]) ==
                         pytest.approx(np.linalg.norm(ammonia[i] - ammonia[j]), abs=1e-9) )
        # What is reported is what was done
        q   = points[index[k]]
        assert result["phi"][k] == pytest.approx(2*math.pi*q[0])
        assert math.cos(result["beta"][k]) == pytest.approx(2*q[4] - 1)
        rot   = ds.rotation(result["alpha"][k], result["beta"][k], result["gamma"][k])
        along = ds.direction(result["phi"][k], result["theta"][k])
        assert np.allclose(xyz2, ammonia @ rot.T + result["shift"][k]*along, atol=1e-12)

def test_candidates_again():
    '''The same structures every time, and the start of a longer set.'''
    first  = water_ammonia(64)
    second = water_ammonia(64)
    longer = water_ammonia(128)
    nfirst = len(first["index"])
    for name in first:
        assert np.array_equal(first[name], second[name])
        assert np.array_equal(first[name], longer[name][:nfirst])
    assert len(longer["index"]) > nfirst

def test_candidates_single_distance():
    result = water_ammonia(32, 1.0, 1.0)
    assert np.all(result["contact"] == 1.0)
    for xyz2 in result["xyz2"]:
        assert ds.relative_contact(water, xyz2, water_radii, ammonia_radii) == pytest.approx(1.0, abs=1e-9)

def test_candidates_left_out():
    '''A ring around an atom: on the axis of the ring the two do not come
    close, so those points are left out.'''
    atom  = np.zeros(( 1, 3 ))
    angle = np.arange(12)*math.pi/6
    ring  = 6*np.column_stack([ np.cos(angle), np.sin(angle), np.zeros(12) ])
    result = ds.candidates(atom, [ 1.0 ], ring, [ 1.0 ]*12, 256, 1.0, 1.5)
    assert 0 < len(result["index"]) < 256
    for xyz2, contact in zip(result["xyz2"], result["contact"]):
        assert ds.relative_contact(atom, xyz2, [ 1.0 ], [ 1.0 ]*12) == pytest.approx(contact, abs=1e-9)

@pytest.mark.parametrize("change", [ "count", "order", "zero", "radii", "radius", "shape" ])
def test_candidates_input(change):
    count, mindist, maxdist = 16, 0.8, 2.0
    xyz2, radii2 = ammonia, list(ammonia_radii)
    if change == "count":
        count = 0
    elif change == "order":
        mindist, maxdist = 2.0, 0.8
    elif change == "zero":
        mindist = 0.0
    elif change == "radii":
        radii2 = radii2[:-1]
    elif change == "radius":
        radii2[0] = 0.0
    else:
        xyz2 = ammonia[:, :2]
    with pytest.raises(ValueError):
        ds.candidates(water, water_radii, xyz2, radii2, count, mindist, maxdist)

def test_descriptors():
    result = water_ammonia(8)
    desc   = ds.descriptors(water, result["xyz2"])
    assert desc.shape == ( len(result["index"]), len(water)*len(ammonia) )
    for k, xyz2 in enumerate(result["xyz2"]):
        for i in range(len(water)):
            for j in range(len(ammonia)):
                assert desc[k][i*len(ammonia) + j] == pytest.approx(np.linalg.norm(water[i] - xyz2[j]))

def test_unique_rows():
    values = np.array([ [ 1.0, 2.0 ], [ 3.0, 4.0 ], [ 1.000001, 2.0 ], [ 1.0, 2.1 ], [ 3.0, 4.0 ] ])
    assert ds.unique_rows(values).tolist() == [ 0, 1, 3 ]
    assert ds.unique_rows(values, 7).tolist() == [ 0, 1, 2, 3 ]
    assert len(ds.unique_rows(np.zeros(( 0, 2 )))) == 0

def test_scale():
    values = np.array([ [ 0.0, 5.0, 1.0 ], [ 1.0, 5.0, 1.0 ], [ 2.0, 5.0, 1.0 ],
                        [ 3.0, 5.0, 1.0 ], [ 4.0, 5.0, 9.0 ] ])
    scaled = ds.scale(values)
    # Median 2 and quartiles 1 and 3
    assert scaled[:, 0].tolist() == [ -1.0, -0.5, 0.0, 0.5, 1.0 ]
    # A constant column
    assert scaled[:, 1].tolist() == [ 0.0 ]*5
    # No range between the quartiles: the standard deviation, 3.2
    assert scaled[:, 2].tolist() == pytest.approx([ 0, 0, 0, 0, 2.5 ])

def test_farthest_points():
    features = np.array([ [ 0.0 ], [ 1.0 ], [ 2.0 ], [ 10.0 ] ])
    chosen, insert = ds.farthest_points(features, 4)
    assert chosen.tolist() == [ 0, 3, 2, 1 ]
    assert insert.tolist() == [ 0.0, 10.0, 2.0, 1.0 ]
    # The first of two that are equally far
    features = np.array([ [ 0.0, 0.0 ], [ 0.0, 3.0 ], [ 3.0, 0.0 ], [ 0.1, 0.1 ] ])
    assert ds.farthest_points(features, 2)[0].tolist() == [ 0, 1 ]
    assert len(ds.farthest_points(features, 0)[0]) == 0
    with pytest.raises(ValueError):
        ds.farthest_points(features, 5)

def test_farthest_points_incremental():
    rng      = np.random.default_rng(3)
    features = rng.normal(size=( 200, 5 ))
    chosen, insert = ds.farthest_points(features, 200)
    assert sorted(chosen.tolist()) == list(range(200))
    # Each next one is closer to those before it
    assert np.all(np.diff(insert[1:]) <= 1e-12)
    for count in [ 1, 7, 50 ]:
        part = ds.farthest_points(features, count)
        assert np.array_equal(part[0], chosen[:count])
        assert np.array_equal(part[1], insert[:count])

def test_select():
    result = water_ammonia(256)
    xyz2   = result["xyz2"]
    order, insert = ds.select(water, xyz2)
    assert sorted(order.tolist()) == list(range(len(xyz2)))
    for count in [ 1, 10, 100 ]:
        part = ds.select(water, xyz2, count)
        assert np.array_equal(part[0], order[:count])
        assert np.array_equal(part[1], insert[:count])
    # The structures chosen first are farther apart than the first ones
    # of the sequence
    def spread(numbers)->float:
        desc = ds.descriptors(water, xyz2[numbers])
        dist = np.linalg.norm(desc[:, None, :] - desc[None, :, :], axis=2)
        return float(np.min(dist[np.triu_indices(len(numbers), 1)]))
    assert spread(order[:20]) > 1.5*spread(np.arange(20))

def test_select_duplicates():
    result = water_ammonia(64)
    xyz2   = result["xyz2"]
    nxyz   = len(xyz2)
    double = np.concatenate([ xyz2, xyz2[:10] ])
    order, insert = ds.select(water, double)
    assert sorted(order.tolist()) == list(range(nxyz))
    assert np.array_equal(order, ds.select(water, xyz2)[0])
    with pytest.raises(ValueError):
        ds.select(water, double, nxyz + 1)
    assert len(ds.select(water, np.zeros(( 0, len(ammonia), 3 )))[0]) == 0

def water_conformations(count:int):
    # Conformations that differ in the bond lengths
    return np.array([ water*(1 + 0.03*i) for i in range(count) ])

def test_candidates_conformations():
    conf1  = water_conformations(4)
    conf2  = np.array([ ammonia*(1 + 0.02*i) for i in range(8) ])
    result = ds.candidates(conf1, water_radii, conf2, ammonia_radii, 64, 0.8, 2.0)
    assert len(result["index"]) == 64
    assert result["xyz1"].shape == ( 64, 3, 3 ) and result["xyz2"].shape == ( 64, 4, 3 )
    # The conformations and their combinations are spread evenly
    assert np.array_equal(np.bincount(result["conf1"]), [ 16 ]*4)
    assert np.array_equal(np.bincount(result["conf2"]), [ 8 ]*8)
    assert len(set(zip(result["conf1"], result["conf2"]))) == 32
    for k in range(64):
        which1, which2 = result["conf1"][k], result["conf2"][k]
        # The first compound is not moved, the second one is turned
        # and moved as a whole
        assert np.array_equal(result["xyz1"][k], conf1[which1])
        mine = result["xyz2"][k]
        for i in range(4):
            for j in range(i):
                assert abs(np.linalg.norm(mine[i] - mine[j]) -
                           np.linalg.norm(conf2[which2][i] - conf2[which2][j])) < 1e-10
        assert abs(ds.relative_contact(result["xyz1"][k], mine, water_radii, ammonia_radii) -
                   result["contact"][k]) < 1e-10
    # The position and the orientation are those without conformations
    rigid = water_ammonia(64)
    for name in [ "phi", "theta", "alpha", "beta", "gamma", "contact" ]:
        assert np.array_equal(result[name], rigid[name])

def test_candidates_one_conformation():
    # One conformation is the same as one structure
    rigid = water_ammonia(64)
    assert np.array_equal(rigid["conf1"], [ 0 ]*64) and np.array_equal(rigid["conf2"], [ 0 ]*64)
    result = ds.candidates(water[None], water_radii, ammonia[None], ammonia_radii, 64, 0.8, 2.0)
    for name in rigid:
        assert np.array_equal(result[name], rigid[name]), name
    for bad in [ np.zeros(( 0, 3, 3 )), np.zeros(( 2, 2, 3, 3 )), np.zeros(( 2, 3, 2 )) ]:
        with pytest.raises(ValueError):
            ds.candidates(bad, water_radii, ammonia, ammonia_radii, 4, 0.8, 2.0)

def test_conformation():
    assert [ ds.conformation(q, 4) for q in [ 0.0, 0.24, 0.25, 0.5, 0.99 ] ] == [ 0, 0, 1, 2, 3 ]
    assert ds.conformation(1.0, 4) == 3 and ds.conformation(0.7, 1) == 0

def test_select_conformations():
    conf1  = water_conformations(4)
    result = ds.candidates(conf1, water_radii, ammonia, ammonia_radii, 64, 0.8, 2.0)
    desc   = ds.descriptors(result["xyz1"], result["xyz2"])
    assert desc.shape == ( 64, 12 )
    for k in [ 0, 17, 63 ]:
        assert np.allclose(desc[k], ds.descriptors(result["xyz1"][k], result["xyz2"][k:k+1])[0])
    order, insert = ds.select(result["xyz1"], result["xyz2"], 8)
    assert len(set(order)) == 8
    assert np.array_equal(order, ds.select(result["xyz1"], result["xyz2"], 16)[0][:8])
    with pytest.raises(ValueError):
        ds.descriptors(result["xyz1"][:5], result["xyz2"])

# ----------------------------------------------------------------------
# Symmetry
# ----------------------------------------------------------------------

water_elem   = [ "O", "H", "H" ]
ammonia_elem = [ "N", "H", "H", "H" ]

def is_group(perms)->bool:
    # The first leaves the atoms in place, all differ, and one after
    # the other is one of them again
    have = set([ tuple(p) for p in perms.tolist() ])
    if perms[0].tolist() != list(range(perms.shape[1])) or len(have) != len(perms):
        return False
    return all([ tuple(p[q].tolist()) in have for p in perms for q in perms ])

def test_symmetries():
    perms = ds.symmetries(water_elem, water)
    assert perms.tolist() == [ [ 0, 1, 2 ], [ 0, 2, 1 ] ]
    assert len(ds.symmetries(ammonia_elem, ammonia)) == 6
    t = 0.6291
    methane = np.array([ [ 0, 0, 0 ], [ t, t, t ], [ t, -t, -t ], [ -t, t, -t ], [ -t, -t, t ] ])
    perms   = ds.symmetries([ "C" ] + [ "H" ]*4, methane)
    assert len(perms) == 24 and is_group(perms)
    # The reflection in the plane of benzene leaves the atoms in place
    angle   = np.arange(6)*math.pi/3
    benzene = np.concatenate([ np.c_[radius*np.cos(angle), radius*np.sin(angle), 0*angle]
                               for radius in [ 1.39, 2.48 ] ])
    perms   = ds.symmetries([ "C" ]*6 + [ "H" ]*6, benzene)
    assert len(perms) == 12 and is_group(perms)
    # Each operation keeps the distances
    dist = np.linalg.norm(benzene[:, None] - benzene[None, :], axis=2)
    for p in perms:
        assert np.allclose(dist[p][:, p], dist)
    # One atom, two atoms of one and of two elements
    assert ds.symmetries([ "He" ], [ [ 0, 0, 0 ] ]).tolist() == [ [ 0 ] ]
    pair = [ [ 0, 0, 0.55 ], [ 0, 0, -0.55 ] ]
    assert ds.symmetries([ "N", "N" ], pair).tolist() == [ [ 0, 1 ], [ 1, 0 ] ]
    assert ds.symmetries([ "C", "O" ], pair).tolist() == [ [ 0, 1 ] ]
    # Atoms of another element do not change places
    assert len(ds.symmetries([ "O", "H", "F" ], water)) == 1
    # A structure that is a little off is symmetric still, one that is
    # further off is not; the tolerance decides
    longer = water + [ [ 0, 0, 0 ], [ 0.04, 0, -0.03 ], [ 0, 0, 0 ] ]
    assert len(ds.symmetries(water_elem, longer)) == 2
    assert len(ds.symmetries(water_elem, longer, tolerance=0.01)) == 1
    assert len(ds.symmetries(water_elem, water + [ [ 0, 0, 0 ], [ 0.2, 0, 0 ], [ 0, 0, 0 ] ])) == 1
    # Too many operations: none
    assert ds.symmetries([ "C" ] + [ "H" ]*4, methane, most=23).tolist() == [ [ 0, 1, 2, 3, 4 ] ]
    assert len(ds.symmetries([ "C" ] + [ "H" ]*4, methane, most=24)) == 24
    with pytest.raises(ValueError):
        ds.symmetries(water_elem, ammonia)

def test_symmetries_group_with_tolerance():
    # Three atoms of which the distances differ by a little less than
    # the tolerance: the operations found are completed to a group
    xyz   = np.array([ [ 0, 0, 0 ], [ 1.0, 0, 0 ], [ 0.5, 0.92, 0 ] ])
    perms = ds.symmetries([ "H" ]*3, xyz)
    assert is_group(perms) and len(perms) in [ 1, 2, 3, 6 ]

def renumbered(xyz, perm):
    # The structures with atom perm[i] in the place of atom i
    return np.asarray(xyz)[..., perm, :]

def test_canonical():
    result = water_ammonia(64)
    perms1 = ds.symmetries(water_elem, water)
    perms2 = ds.symmetries(ammonia_elem, ammonia)
    plain  = ds.descriptors(water, result["xyz2"])
    mine   = ds.canonical(plain, 3, 4, perms1, perms2)
    assert mine.shape == plain.shape
    # Each is one of the orders of the distances, the first when
    # compared number by number
    for k in range(64):
        orders = [ plain[k].reshape(3, 4)[p1][:, p2].ravel() for p1 in perms1 for p2 in perms2 ]
        assert len(orders) == 12
        assert min([ tuple(np.round(o, ds.DECIMALS)) for o in orders ]) == tuple(np.round(mine[k], ds.DECIMALS))
        assert any([ np.array_equal(o, mine[k]) for o in orders ])
    # Some structures were given in another order than that
    assert 0 < np.sum(np.any(mine != plain, axis=1)) < 64
    # The same again, and the same with the atoms renumbered (but for
    # rounding, where two orders have the same distances)
    assert np.array_equal(ds.canonical(mine, 3, 4, perms1, perms2), mine)
    for p1 in perms1:
        for p2 in perms2:
            other = ds.descriptors(renumbered(water, p1), renumbered(result["xyz2"], p2))
            assert np.allclose(ds.canonical(other, 3, 4, perms1, perms2), mine, rtol=0, atol=1e-12)
    # Without operations nothing changes
    same = ds.canonical(plain, 3, 4, perms1[:1], perms2[:1])
    assert np.array_equal(same, plain) and same is not plain
    assert ds.canonical(plain[:0], 3, 4, perms1, perms2).shape == ( 0, 12 )
    for bad in [ ( plain, 3, 3, perms1, perms1 ), ( plain, 3, 4, [ [ 0, 1, 1 ] ], perms2 ),
                 ( plain, 3, 4, perms1, [ [ 0, 1, 2 ] ] ), ( plain, 3, 4, perms1, perms2, True ) ]:
        with pytest.raises(ValueError):
            ds.canonical(*bad)

def test_canonical_exchange():
    # Two water molecules: the one can be taken for the other
    result = ds.candidates(water, water_radii, water, water_radii, 64, 0.8, 2.0)
    perms  = ds.symmetries(water_elem, water)
    plain  = ds.descriptors(water, result["xyz2"])
    mine   = ds.canonical(plain, 3, 3, perms, perms, True)
    turned = ds.descriptors(result["xyz2"], np.array([ water ]*64))
    assert not np.allclose(turned, plain)
    assert np.allclose(ds.canonical(turned, 3, 3, perms, perms, True), mine, rtol=0, atol=1e-12)
    # Not the same without the exchange, for most structures
    assert np.sum(np.any(ds.canonical(turned, 3, 3, perms, perms) != ds.canonical(plain, 3, 3, perms, perms), axis=1)) > 32

def test_canonical_mirror_image():
    # The reflection that exchanges the hydrogens of this water (x to
    # -x) gives another position of the ammonia with the same energy
    result = water_ammonia(32)
    mirror = result["xyz2"]*[ -1, 1, 1 ]
    perms1 = ds.symmetries(water_elem, water)
    perms2 = ds.symmetries(ammonia_elem, ammonia)
    plain  = ds.descriptors(water, result["xyz2"])
    other  = ds.descriptors(water, mirror)
    assert not np.allclose(plain, other)
    assert np.allclose(ds.canonical(plain, 3, 4, perms1, perms2), ds.canonical(other, 3, 4, perms1, perms2), atol=1e-9)
    # The selection takes just one of each pair
    both   = np.concatenate([ result["xyz2"], mirror ])
    zero   = np.zeros(64, dtype=int)
    order, insert = ds.select(water, both, None, ( zero, zero, [ perms1 ], [ perms2 ], False ))
    assert sorted(order.tolist()) == list(range(32))
    assert len(ds.select(water, both)[0]) == 64

def test_canonical_too_many(monkeypatch):
    result = ds.candidates(water, water_radii, water, water_radii, 16, 0.8, 2.0)
    perms  = ds.symmetries(water_elem, water)
    plain  = ds.descriptors(water, result["xyz2"])
    whole  = ds.canonical(plain, 3, 3, perms, perms, True)
    # Eight orders. With fewer allowed the operations of the compounds
    # are left out, the exchange of the two is not
    monkeypatch.setattr(ds, "MAX_IMAGES", 7)
    fewer  = ds.canonical(plain, 3, 3, perms, perms, True)
    assert np.array_equal(fewer, ds.canonical(plain, 3, 3, perms[:1], perms[:1], True))
    assert not np.array_equal(fewer, whole)
    monkeypatch.setattr(ds, "MAX_IMAGES", 3)
    assert np.array_equal(ds.canonical(plain, 3, 3, perms, perms), plain)

def test_symmetric_descriptors():
    # Conformations with their own operations: the second water is
    # not symmetric
    conf1  = np.array([ water, water + [ [ 0, 0, 0 ], [ 0.3, 0, 0 ], [ 0, 0, 0 ] ] ])
    perms1 = [ ds.symmetries(water_elem, conf) for conf in conf1 ]
    perms2 = [ ds.symmetries(ammonia_elem, ammonia) ]
    assert [ len(p) for p in perms1 ] == [ 2, 1 ]
    result = ds.candidates(conf1, water_radii, ammonia, ammonia_radii, 64, 0.8, 2.0)
    mine   = ds.symmetric_descriptors(result["xyz1"], result["xyz2"], result["conf1"], result["conf2"],
                                      perms1, perms2)
    plain  = ds.descriptors(result["xyz1"], result["xyz2"])
    for which in [ 0, 1 ]:
        rows = np.flatnonzero(result["conf1"] == which)
        assert len(rows) == 32
        assert np.array_equal(mine[rows], ds.canonical(plain[rows], 3, 4, perms1[which], perms2[0]))
    # The selection with symmetry is incremental as well
    symmetry = ( result["conf1"], result["conf2"], perms1, perms2, False )
    order, insert = ds.select(result["xyz1"], result["xyz2"], 8, symmetry)
    assert np.array_equal(order, ds.select(result["xyz1"], result["xyz2"], 16, symmetry)[0][:8])
    with pytest.raises(ValueError):
        ds.symmetric_descriptors(result["xyz1"], result["xyz2"], result["conf1"][:5], result["conf2"], perms1, perms2)

def test_select_symmetry_spread():
    # With symmetry the structures selected differ more from each
    # other, also when their atoms are renumbered
    result = ds.candidates(water, water_radii, water, water_radii, 1024, 0.8, 2.0)
    perms  = ds.symmetries(water_elem, water)
    plain  = ds.descriptors(water, result["xyz2"])
    zero   = np.zeros(len(plain), dtype=int)
    def nearest(order)->float:
        # Mean distance to the nearest other structure, in any numbering
        total = 0
        for i in order:
            orders = []
            for source in [ plain[i].reshape(3, 3), plain[i].reshape(3, 3).T ]:
                orders += [ source[p1][:, p2].ravel() for p1 in perms for p2 in perms ]
            total += min([ np.min(np.linalg.norm(np.array(orders) - plain[j], axis=1)) for j in order if j != i ])
        return total/len(order)
    without = nearest(ds.select(water, result["xyz2"], 40)[0])
    with_it = nearest(ds.select(water, result["xyz2"], 40, ( zero, zero, [ perms ], [ perms ], True ))[0])
    assert with_it > 1.2*without
