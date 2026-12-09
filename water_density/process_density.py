import argparse
import membranes
from membranes.input_config import SYSTEMS


def validate_frame(atom_data, input_file):
    if atom_data["positions"].size == 0:
        raise ValueError(f"No atoms found in {input_file}")

    if "mass" not in atom_data:
        raise ValueError(f"Mass column missing in {input_file}")

    if len(atom_data["positions"]) != len(atom_data["mass"]):
        raise ValueError(f"Position and mass arrays differ in length: {input_file}")


def parse_arguments():
    parser = argparse.ArgumentParser(description="Calculate spatial density.")
    parser.add_argument(
        "--system",
        required=True,
        choices=list(SYSTEMS),
        help="Which system to analyze",
    )
    parser.add_argument(
        "--input",
        required=True,
        help="Path to the input simulation folder or trajectory file",
    )
    parser.add_argument("--output", required=True, help="Path to the output directory")

    return parser.parse_args()


def main():
    args = parse_arguments()

    config = membranes.input_config.InputConfig(args.input, args.output, args.system)

    region_classifier = membranes.RegionClassifier(
        bounds=config.sim.region_bounds,
        box=membranes.Box(domain=config.sim.box),
    )

    stats = membranes.analysis.DensityStats(regions=region_classifier)

    writer = membranes.analysis.DensityWriter(
        out_dir=args.output,
        stats=stats,
    )

    for input_file in config.get_input_files():
        atom_data, _, timestep = membranes.io.read_lammps_file(
            file=input_file,
            config=config,
        )

        validate_frame(atom_data, input_file)
        stats.update(atom_data)

    writer.plots()


if __name__ == "__main__":
    main()
