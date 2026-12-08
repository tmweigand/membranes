import numpy as np
from ..regions import make_region_bounds


class WaterBox:

    input_type = None

    oxygen_type = 1
    box = [[0, 31.1], [0, 31.1], [0, 31.1]]
    # region_bounds = {"whole_box": (0, 100)}

    box_min = 0
    box_max = 31.1

    eps = 0  # boundary cushion

    box_bounds = make_region_bounds(box_min, box_max, n_bins=25, name="strip")
    region_bounds = {**box_bounds}
    cutoffs = np.linspace(3.0, 4.0, 11)
    simulation_timestep = 1e-6
    initial_iteration = 101000
    data_columns = {
        "id": int,
        "mol": float,
        "type": np.uint8,
        "mass": float,
        "x": float,
        "y": float,
        "z": float,
        "v_p_atom": float,
    }
    pressure_column = "v_p_atom"
