import numpy as np
from ..regions import RegionClassifier


class DensityStats:
    """Calculate and accumulate mass density in spatial regions."""

    AMU_A3_TO_G_CM3 = 1.66053906660

    def __init__(self, regions: RegionClassifier):
        self.regions = regions
        self.counter = 0

        self._volumes = self._get_volumes()

        self._data = {
            region: {
                "sum": 0.0,
                "sum_sq": 0.0,
                "count": 0,
            }
            for region in regions.bounds
        }

    def _get_volumes(self):
        """Calculate bin volumes in Angstrom^3."""

        domain = self.regions.box.domain

        lx = domain[0, 1] - domain[0, 0]
        ly = domain[1, 1] - domain[1, 0]

        return {
            region: lx * ly * (high - low)
            for region, (low, high) in self.regions.bounds.items()
        }

    def update(self, atom_data):
        """Calculate density in each region for one frame."""

        positions = atom_data["positions"]
        masses = np.asarray(atom_data["mass"], dtype=float)

        region_labels = self.regions.classify_regions(positions[:, 2])

        for region, volume in self._volumes.items():
            mask = region_labels == region
            total_mass = masses[mask].sum()
            density = total_mass / volume * self.AMU_A3_TO_G_CM3

            data = self._data[region]
            data["sum"] += density
            data["sum_sq"] += density**2
            data["count"] += 1

        self.counter += 1

    def summary(self):
        """Return mean density and temporal standard deviation."""

        results = {}
        for region, data in self._data.items():
            count = data["count"]
            if count == 0:
                mean = std = np.nan
            else:
                mean = data["sum"] / count
                variance = max(
                    data["sum_sq"] / count - mean**2,
                    0.0,
                )
                std = np.sqrt(variance)

            results[region] = {
                "mean": mean,
                "std": std,
                "sem": std / np.sqrt(count),
                "volume": self._volumes[region],
                "frames": count,
            }

        return results
