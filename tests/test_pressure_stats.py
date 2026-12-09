import membranes
import numpy as np


def make_regions():
    regions = {
        "region1": (0, 5),
        "region2": (5, 10),
    }

    box = membranes.Box(domain=np.array([[0, 10], [0, 10], [0, 10]]))

    return membranes.RegionClassifier(bounds=regions, box=box)


def make_atom_data():
    positions = np.array(
        [
            [0, 0, 1],
            [0, 0, 2],
            [0, 0, 6],
            [0, 0, 9],
        ]
    )

    return {
        "positions": positions,
        "v_peratompress": np.array([10.0, 20.0, 30.0, 40.0]),
    }


def test_init_pressure_stats():
    region_classifier = make_regions()

    stats = membranes.analysis.PressureStats(
        region_classifier, pressure_column="v_peratompress"
    )

    assert stats.pressure_column == "v_peratompress"
    assert stats.counter == 0

    assert stats._volumes == {
        "region1": 500,
        "region2": 500,
    }

    assert stats._data == {
        "region1": {"sum": 0.0, "sum_sq": 0.0, "count": 0},
        "region2": {"sum": 0.0, "sum_sq": 0.0, "count": 0},
    }


def test_call_update():
    atom_data = make_atom_data()

    region_classifier = make_regions()
    stats = membranes.analysis.PressureStats(
        region_classifier, pressure_column="v_peratompress"
    )

    stats.update(atom_data)

    # region1: (10 + 20) / 500 = 0.06
    # region2: (30 + 40) / 500 = 0.14

    assert stats.counter == 1

    assert np.isclose(stats._data["region1"]["sum"], 0.06)
    assert np.isclose(stats._data["region2"]["sum"], 0.14)

    assert np.isclose(stats._data["region1"]["sum_sq"], 0.06**2)
    assert np.isclose(stats._data["region2"]["sum_sq"], 0.14**2)

    assert stats._data["region1"]["count"] == 1
    assert stats._data["region2"]["count"] == 1


def test_summary():
    atom_data = make_atom_data()

    region_classifier = make_regions()
    stats = membranes.analysis.PressureStats(
        region_classifier, pressure_column="v_peratompress"
    )

    stats.update(atom_data)

    summary = stats.summary()

    assert np.isclose(summary["region1"]["mean"], 0.06)
    assert np.isclose(summary["region2"]["mean"], 0.14)

    assert summary["region1"]["sem"] == 0.0
    assert summary["region2"]["sem"] == 0.0

    assert summary["region1"]["frames"] == 1
    assert summary["region2"]["frames"] == 1

    assert summary["region1"]["volume"] == 500
    assert summary["region2"]["volume"] == 500


def test_multiple_frames():
    atom_data1 = make_atom_data()

    atom_data2 = {
        "positions": atom_data1["positions"],
        "v_peratompress": np.array([20.0, 30.0, 40.0, 50.0]),
    }

    region_classifier = make_regions()
    stats = membranes.analysis.PressureStats(
        region_classifier, pressure_column="v_peratompress"
    )

    stats.update(atom_data1)
    stats.update(atom_data2)

    summary = stats.summary()

    # region1: frame pressures = 0.06, 0.10
    # region2: frame pressures = 0.14, 0.18

    assert stats.counter == 2

    assert np.isclose(summary["region1"]["mean"], 0.08)
    assert np.isclose(summary["region2"]["mean"], 0.16)

    assert np.isclose(summary["region1"]["sem"], 0.02 / np.sqrt(2))
    assert np.isclose(summary["region2"]["sem"], 0.02 / np.sqrt(2))

    assert summary["region1"]["frames"] == 2
    assert summary["region2"]["frames"] == 2


def test_empty_region():
    atom_data = make_atom_data()

    # Keep only atoms in region1.
    atom_data = {key: value[:2] for key, value in atom_data.items()}

    region_classifier = make_regions()
    stats = membranes.analysis.PressureStats(
        region_classifier, pressure_column="v_peratompress"
    )

    stats.update(atom_data)

    summary = stats.summary()

    assert np.isclose(summary["region1"]["mean"], 0.06)

    # Empty region contributes zero pressure in this implementation.
    assert summary["region2"]["mean"] == 0.0
    assert summary["region2"]["sem"] == 0.0

    assert summary["region2"]["frames"] == 1


def test_custom_pressure_column():
    atom_data = make_atom_data()

    atom_data["custom_pressure"] = atom_data.pop("v_peratompress")

    region_classifier = make_regions()
    stats = membranes.analysis.PressureStats(
        region_classifier,
        pressure_column="custom_pressure",
    )

    stats.update(atom_data)

    assert np.isclose(stats.summary()["region1"]["mean"], 0.06)


def test_invalid_array_lengths():
    atom_data = make_atom_data()
    atom_data["v_peratompress"] = np.array([10.0, 20.0])

    region_classifier = make_regions()
    stats = membranes.analysis.PressureStats(
        region_classifier, pressure_column="v_peratompress"
    )

    try:
        stats.update(atom_data)
    except ValueError as error:
        assert str(error) == "Position and pressure arrays have different lengths."
    else:
        raise AssertionError("Expected ValueError for mismatched array lengths.")


def test_nonfinite_pressure():
    atom_data = make_atom_data()
    atom_data["v_peratompress"][0] = np.nan

    region_classifier = make_regions()
    stats = membranes.analysis.PressureStats(
        region_classifier, pressure_column="v_peratompress"
    )

    try:
        stats.update(atom_data)
    except ValueError as error:
        assert str(error) == "Non-finite pressure-volume values detected."
    else:
        raise AssertionError("Expected ValueError for non-finite pressure values.")
