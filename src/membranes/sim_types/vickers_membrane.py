import numpy as np
from ..regions import make_region_bounds


class VickersMembrane:

    input_type = None

    oxygen_type = 15

    box = [[0, 175.8], [0, 175.8], [-287.0, 237.0]]

    membrane_min = -100
    membrane_max = 100

    eps = 0  # boundary cushion

    membrane_bounds = make_region_bounds(
        membrane_min, membrane_max, n_bins=200, name="mem"
    )
    feed_bounds = make_region_bounds(
        -200.0, membrane_min - eps, n_bins=100, name="feed"
    )
    permeate_bounds = make_region_bounds(
        membrane_max + eps, 150, n_bins=50, name="perm"
    )
    # feed_bounds = make_region_bounds(
    #     box[2][0] + eps, membrane_min - eps, n_bins=100, name="feed"
    # )
    # permeate_bounds = make_region_bounds(
    #     membrane_max + eps, box[2][1] - eps, n_bins=100, name="perm"
    # )
    # region_bounds = {
    #     "feed": (box[2][0] + eps, membrane_min - eps),
    #     **membrane_bounds,
    #     "permeate": (membrane_max + eps, box[2][1] - eps),
    # }
    region_bounds = {
        **feed_bounds,
        **membrane_bounds,
        **permeate_bounds,
    }

    cutoffs = np.linspace(3.0, 4.0, 11)
    initial_iteration = 71045000
    simulation_timestep = 2e-6
    data_columns = {
        "id": int,
        "mol": float,
        "type": np.uint8,
        "mass": float,
        "x": float,
        "y": float,
        "z": float,
        "v_peratompress": float,
    }
    pressure_column = "v_peratompress"
