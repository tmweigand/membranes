import membranes
import numpy as np


def make_regions():
    regions = {
        "region1": (0, 5),
        "region2": (5, 10),
    }

    box = membranes.Box(domain=np.array([[0, 10], [0, 10], [0, 10]]))

    return membranes.RegionClassifier(bounds=regions, box=box)


def test_init_density_stats():
    region_classifier = make_regions()

    stats = membranes.analysis.DensityStats(region_classifier)

    assert set(stats._data.keys()) == {"region1", "region2"}

    assert stats._volumes == {
        "region1": 500,
        "region2": 500,
    }


def test_call_update():
    positions = np.array(
        [
            [0, 0, 1],
            [0, 0, 2],
            [0, 0, 6],
            [0, 0, 9],
        ]
    )

    masses = np.array([16.0, 1.0, 16.0, 1.0])

    atom_data = {
        "positions": positions,
        "mass": masses,
    }

    region_classifier = make_regions()
    stats = membranes.analysis.DensityStats(region_classifier)

    stats.update(atom_data)

    density = 17.0 / 500 * 1.66053906660

    assert stats.counter == 1

    assert np.isclose(stats._data["region1"]["sum"], density)
    assert np.isclose(stats._data["region2"]["sum"], density)

    assert stats._data["region1"]["count"] == 1
    assert stats._data["region2"]["count"] == 1


def test_summary():
    positions = np.array(
        [
            [0, 0, 1],
            [0, 0, 2],
            [0, 0, 6],
            [0, 0, 9],
        ]
    )

    masses = np.array([16.0, 1.0, 16.0, 1.0])

    atom_data = {
        "positions": positions,
        "mass": masses,
    }

    region_classifier = make_regions()
    stats = membranes.analysis.DensityStats(region_classifier)

    stats.update(atom_data)

    expected_density = 17.0 / 500 * 1.66053906660

    summary = stats.summary()

    assert np.isclose(summary["region1"]["mean"], expected_density)
    assert np.isclose(summary["region2"]["mean"], expected_density)

    assert summary["region1"]["std"] == 0.0
    assert summary["region2"]["std"] == 0.0

    assert summary["region1"]["volume"] == 500
    assert summary["region2"]["volume"] == 500

    assert summary["region1"]["frames"] == 1
    assert summary["region2"]["frames"] == 1


def test_empty_region():
    positions = np.array(
        [
            [0, 0, 1],
            [0, 0, 2],
        ]
    )

    masses = np.array([16.0, 1.0])

    atom_data = {
        "positions": positions,
        "mass": masses,
    }

    region_classifier = make_regions()
    stats = membranes.analysis.DensityStats(region_classifier)

    stats.update(atom_data)

    summary = stats.summary()

    expected_density = 17.0 / 500 * 1.66053906660

    assert np.isclose(summary["region1"]["mean"], expected_density)
    assert summary["region2"]["mean"] == 0.0


def test_multiple_frames():
    positions = np.array(
        [
            [0, 0, 1],
            [0, 0, 2],
            [0, 0, 6],
            [0, 0, 9],
        ]
    )

    region_classifier = make_regions()
    stats = membranes.analysis.DensityStats(region_classifier)

    atom_data1 = {
        "positions": positions,
        "mass": np.array([16.0, 1.0, 16.0, 1.0]),
    }

    atom_data2 = {
        "positions": positions,
        "mass": np.array([18.0, 2.0, 18.0, 2.0]),
    }

    stats.update(atom_data1)
    stats.update(atom_data2)

    summary = stats.summary()

    density1 = 17.0 / 500 * 1.66053906660
    density2 = 20.0 / 500 * 1.66053906660

    expected_mean = (density1 + density2) / 2
    expected_std = abs(density2 - density1) / 2

    assert np.isclose(summary["region1"]["mean"], expected_mean)
    assert np.isclose(summary["region1"]["std"], expected_std)
    assert summary["region1"]["frames"] == 2
