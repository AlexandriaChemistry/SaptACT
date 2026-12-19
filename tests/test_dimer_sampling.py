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
