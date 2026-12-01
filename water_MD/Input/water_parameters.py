# Water forcefield parameters and simulation settings

forcefield_parameters = {
    "riley": {
        "pair_style": "lj/charmm/coul/long",
        "pair_cutoffs": (7.0, 9.0),
        "pair_mix": "sixthpower",
        "special_bonds": "charmm",
        "mass_o": 16.000000,
        "mass_h": 1.008000,
        "charge_o": -0.84844,
        "charge_h": 0.42422,
        "epsilon_o": 0.155865,
        "sigma_o": 3.178,
        "epsilon_h": 0.0,
        "sigma_h": 0.0,
        "bond_k": 450.0,
        "bond_r0": 1.0118,
        "angle_k": 55.0,
        "angle_theta": 108.15,
    },
    "tip3p_orig": {
        "pair_style": "lj/cut/coul/long",
        "pair_cutoffs": (9.0,),
        "pair_mix": "arithmetic",
        "special_bonds": "lj/coul 0.0 0.0 0.0",
        "mass_o": 15.9994,
        "mass_h": 1.00800,
        "charge_o": -0.834,
        "charge_h": 0.417,
        "epsilon_o": 0.1521,
        "sigma_o": 3.1507,
        "epsilon_h": 0.0,
        "sigma_h": 1.0,
        "bond_k": 450.0,
        "bond_r0": 0.9572,
        "angle_k": 55.0,
        "angle_theta": 104.52,
    },
}

simulation_parameters = {
    "temperature": 300.0,  # Kelvin
    "pressure_bar": 100.0,  # bar
    "pressure_conversion": 0.986923,  # bar to atm
    "timestep_fs": 1.0,  # Simulation timestep in femtoseconds
    "thermo_frequency": 1000,  # Frequency of thermodynamic output in timesteps
    "dump_frequency": 1000,  # Frequency of trajectory output in timesteps
    "chunk_steps": 10000,  # Chunk size for equilibration and production
    "min_equilibration_steps": 50000,  # Minimum number of equilibration steps
    "max_equilibration_steps": 500000,  # Maximum number of equilibration steps
    "density_relative_tolerance": 0.001,  # Relative tolerance for output convergence
    "consecutive_converged_chunks": 5,  # Consecutive chunks that must converge to consider equilibration complete
    "min_production_steps": 100000,  # Minimum number of production steps
    "max_production_steps": 1000000,  # Maximum number of production steps
}
