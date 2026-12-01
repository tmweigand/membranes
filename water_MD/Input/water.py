#!/usr/bin/env python3

import argparse
import os
from mpi4py import MPI
from lammps import lammps

from water_parameters import forcefield_parameters, simulation_parameters

parser = argparse.ArgumentParser()
parser.add_argument("--forcefield", required=True, choices=forcefield_parameters.keys())
parser.add_argument(
    "--pressure", type=float, default=simulation_parameters["pressure_bar"]
)
parser.add_argument("--output", required=True)
args = parser.parse_args()

parameters = forcefield_parameters[args.forcefield]

output_dir = os.path.abspath(args.output)
os.makedirs(output_dir, exist_ok=True)

data_file = os.path.join(output_dir, "water.data")
equilibrated_file = os.path.join(output_dir, "water_equilibrated.data")
final_file = os.path.join(output_dir, "water_final.data")
restart_file = os.path.join(output_dir, "water_final.restart")
trajectory_file = os.path.join(output_dir, "traj.lammpstrj")
log_file = os.path.join(output_dir, "log.lammps")
thermo_file = os.path.join(output_dir, "thermo.dat")

pressure_atm = args.pressure * simulation_parameters["pressure_conversion"]

# Generate the initial water configuration.
import subprocess
import sys

subprocess.run(
    [
        sys.executable,
        os.path.join(os.path.dirname(__file__), "make_water_data.py"),
        "--forcefield",
        args.forcefield,
        "--output",
        data_file,
    ],
    check=True,
)

# Initialize MPI enabled LAMMPS through its Python interface.
comm = MPI.COMM_WORLD
rank = comm.Get_rank()
size = comm.Get_size()
if rank == 0:
    print(f"Running LAMMPS with {size} MPI ranks")

lmp = lammps(comm=comm, cmdargs=["-log", log_file])

lmp.command("units real")
lmp.command("atom_style full")
lmp.command("boundary p p p")
lmp.command("newton off")
lmp.command(f"read_data {data_file}")

lmp.command(f"mass 1 {parameters['mass_o']}")
lmp.command(f"mass 2 {parameters['mass_h']}")

# Forcefield-specific pair style and settings.
pair_style = parameters["pair_style"]
pair_cutoffs = " ".join(str(value) for value in parameters["pair_cutoffs"])

lmp.command(f"pair_style {pair_style} {pair_cutoffs}")
lmp.command(f"pair_modify mix {parameters['pair_mix']}")
lmp.command(f"special_bonds {parameters['special_bonds']}")

lmp.command("kspace_style pppm 1.0e-4")
lmp.command("kspace_modify diff ad")

lmp.command("bond_style harmonic")
lmp.command("angle_style harmonic")

lmp.command(f"pair_coeff 1 1 {parameters['epsilon_o']} {parameters['sigma_o']}")
lmp.command(f"pair_coeff 2 2 {parameters['epsilon_h']} {parameters['sigma_h']}")

lmp.command(f"bond_coeff 1 {parameters['bond_k']} {parameters['bond_r0']}")
lmp.command(f"angle_coeff 1 {parameters['angle_k']} {parameters['angle_theta']}")

lmp.command("dielectric 1.0")
lmp.command("neighbor 4.0 bin")
lmp.command("neigh_modify delay 0 every 1 check yes")

lmp.command(f"timestep {simulation_parameters['timestep_fs']}")

lmp.command(f"thermo {simulation_parameters['thermo_frequency']}")
lmp.command("thermo_style custom step temp press density pe ke etotal")
lmp.command("thermo_modify flush yes")

# Initial minimization.
lmp.command("min_style cg")
lmp.command("minimize 1.0e-6 1.0e-8 1000 10000")

# Velocity initialization and molecular constraints.
lmp.command(
    f"velocity all create {simulation_parameters['temperature']} 4928459 "
    "mom yes rot yes dist gaussian"
)
lmp.command("fix shake all shake 1.0e-4 20 0 b 1 a 1")

# NPT equilibration.
lmp.command(
    f"fix npt all npt temp {simulation_parameters['temperature']} "
    f"{simulation_parameters['temperature']} 100.0 "
    f"iso {pressure_atm} {pressure_atm} 1000.0"
)

# Write thermo output.
lmp.command(f"variable temp_now equal temp")
lmp.command(f"variable press_now equal press")
lmp.command(f"variable density_now equal density")
lmp.command(f"variable pe_now equal pe")
lmp.command(f"variable ke_now equal ke")
lmp.command(f"variable etotal_now equal etotal")

lmp.command(
    f"fix thermo_out all ave/time 100 10 1000 "
    "v_temp_now v_press_now v_density_now v_pe_now v_ke_now "
    f"v_etotal_now file {thermo_file}"
)

# Equilibrate until density converges.
chunk_steps = simulation_parameters["chunk_steps"]
min_steps = simulation_parameters["min_equilibration_steps"]
max_steps = simulation_parameters["max_equilibration_steps"]
tolerance = simulation_parameters["density_relative_tolerance"]
required_consecutive = simulation_parameters["consecutive_converged_chunks"]

equilibration_steps = 0
previous_density = None
converged_chunks = 0
equilibrated = False

print("Starting density-based equilibration")

while equilibration_steps < max_steps:
    lmp.command(f"run {chunk_steps}")

    equilibration_steps += chunk_steps
    density = lmp.get_thermo("density")

    print(
        f"Equilibration steps: {equilibration_steps}, " f"density: {density:.6f} g/cm^3"
    )

    if previous_density is not None and equilibration_steps >= min_steps:
        relative_change = abs(density - previous_density) / abs(previous_density)

        if relative_change < tolerance:
            converged_chunks += 1
        else:
            converged_chunks = 0

        print(
            f"Density relative change: {relative_change:.6e}, "
            f"consecutive converged chunks: {converged_chunks}"
        )

        if converged_chunks >= required_consecutive:
            equilibrated = True
            break

    previous_density = density

if not equilibrated:
    print("WARNING: Density did not converge before maximum equilibration steps.")
    # lmp.close()
    # exit(1)

lmp.command(f"write_data {equilibrated_file}")

# Production run, using the same density-convergence criterion.
min_production_steps = simulation_parameters["min_production_steps"]
max_production_steps = simulation_parameters["max_production_steps"]

lmp.command(
    f"dump trajectory all custom {simulation_parameters['dump_frequency']} "
    f"{trajectory_file} id mol type q x y z xu yu zu ix iy iz"
)
lmp.command("dump_modify trajectory sort id")

production_steps = 0
previous_density = None
converged_chunks = 0
production_converged = False

print("Starting production")

while production_steps < max_production_steps:
    lmp.command(f"run {chunk_steps}")

    production_steps += chunk_steps
    density = lmp.get_thermo("density")

    print(f"Production steps: {production_steps}, " f"density: {density:.6f} g/cm^3")

    if previous_density is not None and production_steps >= min_production_steps:
        relative_change = abs(density - previous_density) / abs(previous_density)

        if relative_change < tolerance:
            converged_chunks += 1
        else:
            converged_chunks = 0

        print(
            f"Density relative change: {relative_change:.6e}, "
            f"consecutive converged chunks: {converged_chunks}"
        )

        if converged_chunks >= required_consecutive:
            production_converged = True
            break

    previous_density = density

if not production_converged:
    print("WARNING: Production density did not converge before the maximum steps.")

# Save final configuration.
lmp.command("undump trajectory")
lmp.command("unfix npt")
lmp.command("unfix thermo_out")

lmp.command(f"write_data {final_file}")
lmp.command(f"write_restart {restart_file}")

print(f"Equilibration steps: {equilibration_steps}")
print(f"Production steps: {production_steps}")
print(f"Final density: {lmp.get_thermo('density'):.6f} g/cm^3")

lmp.close()
