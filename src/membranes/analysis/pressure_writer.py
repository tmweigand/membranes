import os
import matplotlib.pyplot as plt

from .coordination_writer import RC_PARAMS


class PressureWriter:
    """Writes pressure profiles using region names and z-coordinate."""

    def __init__(self, out_dir, stats):
        self.out_dir = out_dir
        self.stats = stats
        self.regions = stats.regions
        self.plots_dir = os.path.join(out_dir, "plots")

        os.makedirs(self.plots_dir, exist_ok=True)

    def _region_data(self):
        summary = self.stats.summary()

        names = list(self.regions.bounds.keys())
        centers = [
            (self.regions.bounds[name][0] + self.regions.bounds[name][1]) / 2
            for name in names
        ]

        means = [summary[name]["mean"] for name in names]
        sems = [summary[name]["sem"] for name in names]

        return names, centers, means, sems

    def _save(self, fig, filename):
        fig.tight_layout()
        fig.savefig(
            os.path.join(self.plots_dir, filename),
            dpi=RC_PARAMS["savefig.dpi"],
        )
        plt.close(fig)

    def _plot_profile(self, names, centers, means, sems):
        """Plot density against z-coordinate with region names on the upper axis."""

        fig, ax = plt.subplots()

        ax.plot(centers, means, marker="o", linewidth=1.5)

        ax.fill_between(
            centers,
            [m - s for m, s in zip(means, sems)],
            [m + s for m, s in zip(means, sems)],
            alpha=0.2,
        )

        ax.set_xlabel("z (Å)", fontsize=RC_PARAMS["axes.titlesize"])
        ax.set_ylabel(
            "Pressure (atm) = v_peratompress (atm*Å$^3$)/ V (Å$^3$)",
            fontsize=RC_PARAMS["axes.titlesize"],
        )
        ax.grid(RC_PARAMS["axes.grid"])

        # Upper x-axis showing region names
        ax_top = ax.twiny()
        ax_top.set_xlim(ax.get_xlim())
        ax_top.set_xticks(centers)
        ax_top.set_xticklabels(names, rotation=45, ha="left")

        ax_top.set_xlabel("Region", fontsize=RC_PARAMS["axes.titlesize"])

        self._save(fig, "pressure_profile.png")

    def plots(self):
        names, centers, means, sems = self._region_data()

        self._plot_profile(names, centers, means, sems)
