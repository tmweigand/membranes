import numpy as np
from ..regions import RegionClassifier


class PressureStats:
    """Calculate and accumulate average pressure in spatial regions."""

    def __init__(
        self,
        regions: RegionClassifier,
        pressure_column,
    ):
        self.regions = regions
        self.pressure_column = pressure_column
        self.counter = 0

        domain = regions.box.domain
        lx = domain[0, 1] - domain[0, 0]
        ly = domain[1, 1] - domain[1, 0]

        self._volumes = {
            region: lx * ly * (high - low)
            for region, (low, high) in regions.bounds.items()
        }

        self._data = {
            region: {"sum": 0.0, "sum_sq": 0.0, "count": 0} for region in regions.bounds
        }

    def update(self, atom_data):
        positions = atom_data["positions"]
        stress_volume = np.asarray(atom_data[self.pressure_column], dtype=float)

        if len(positions) != len(stress_volume):
            raise ValueError("Position and pressure arrays have different lengths.")

        if not np.all(np.isfinite(stress_volume)):
            raise ValueError("Non-finite pressure-volume values detected.")

        labels = self.regions.classify_regions(positions[:, 2])

        for region, volume in self._volumes.items():
            mask = labels == region

            # Sum per-atom contributions and normalize by region volume.
            pressure = stress_volume[mask].sum() / (volume)

            data = self._data[region]
            data["sum"] += pressure
            data["sum_sq"] += pressure**2
            data["count"] += 1

        self.counter += 1

    def summary(self):
        results = {}

        for region, data in self._data.items():
            count = data["count"]

            mean = data["sum"] / count if count else np.nan

            variance = data["sum_sq"] / count - mean**2 if count else np.nan

            results[region] = {
                "mean": mean,
                "std": np.sqrt(max(variance, 0.0)) if count else np.nan,
                "sem": (
                    np.sqrt(max(variance, 0.0)) / np.sqrt(count) if count else np.nan
                ),
                "frames": count,
                "volume": self._volumes[region],
            }

        return results
