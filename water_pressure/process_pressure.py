import argparse
import membranes
from membranes.input_config import SYSTEMS


def parse_arguments():
    parser = argparse.ArgumentParser(description="Calculate spatial pressure.")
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

    stats = membranes.analysis.PressureStats(
        regions=region_classifier,
        pressure_column=config.sim.pressure_column,
    )

    writer = membranes.analysis.PressureWriter(
        out_dir=args.output,
        stats=stats,
    )

    for input_file in config.get_input_files():
        atom_data, _, _ = membranes.io.read_lammps_file(
            file=input_file,
            config=config,
        )
        stats.update(atom_data)

    stats1 = stats.summary()

    # Print per-strip values
    print(
        f"{'Region':<12} {'Mean P (atm)':>14} {'Std Err':>14} {'Volume (A^3)':>14} {'Frames':>8}"
    )
    print("-" * 66)
    for region, vals in stats1.items():
        print(
            f"{region:<12} {vals['mean']:>14.2f} {vals['sem']:>14.2f} "
            f"{vals['volume']:>14.2f} {vals['frames']:>8d}"
        )
    total_vol = sum(v["volume"] for v in stats1.values())
    box_mean_p = sum(v["mean"] * v["volume"] for v in stats1.values()) / total_vol
    print(
        f"Overall Box Average Pressure: {box_mean_p:.2f} atm ({box_mean_p * 1.01325:.2f} bar)"
    )
    print(f"Total Box Volume: {total_vol:.2f} A^3")
    writer.plots()


if __name__ == "__main__":
    main()
