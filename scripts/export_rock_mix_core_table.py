"""Print the resolution table for the core of rock with 12 wt% iron and 8 wt% FeS.

The record holds the saved states at or on either side of 1.2 Myr after formation.
The reference is the core mass at 1.2 Myr in the model with 400 spherical shells.
"""

import csv
from pathlib import Path


def main() -> None:
    """Write the core mass and its deficit relative to the 1-D model in Markdown."""
    record = (
        Path(__file__).resolve().parents[1]
        / "benchmarks/records/runs/rock_mix_core.csv"
    )
    print(
        "| Nodes per side | Time after formation (Myr) | Core mass ($10^{15}$ kg) | Deficit (%) |"
    )
    print("|---:|---:|---:|---:|")
    with record.open() as stream:
        for row in csv.DictReader(stream):
            time = float(row["time_yr"]) / 1e6
            mass = float(row["core_mass_kg"])
            deficit = 100 * (1 - mass / float(row["reference_kg"]))
            print(
                f"| {row['nodes']} | {time:.3f} | {mass / 1e15:.3f} | {deficit:.1f} |"
            )


if __name__ == "__main__":
    main()
