"""Check the hydrated fraction figure with the optional CSV files absent."""

import sys
import tempfile
import unittest
from copy import deepcopy
from pathlib import Path
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import generate_validation_pore_heat_figures as figures  # noqa: E402


class SphereFigure(unittest.TestCase):
    """Require the record and a finite fraction for each plotted grid."""

    def setUp(self):
        """Read the recorded values independently of the plot."""
        self.addCleanup(figures.plt.close, "all")
        path = figures.REPO_ROOT / "benchmarks/records/pore_heat.toml"
        self.data = figures.tomllib.loads(path.read_text(encoding="utf-8"))

    def test_panels(self):
        """Check grid spacing in km, hydrated fractions and both test intervals."""
        rows = self.data["metrics"]
        radial = self.data["config"]["coarser_shares"] + [rows[0]["value"]]
        square = [row["value"] for row in rows[1:]]
        for name, theme in figures.THEMES.items():
            with self.subTest(theme=name):
                fig, _ = figures.plot_share(None, theme)
                self.assertEqual(len(fig.axes), 2)
                self.assertEqual(
                    fig.axes[0].get_title(), "(a) Radial shells at 4.5 Myr"
                )
                self.assertEqual(
                    fig.axes[1].get_title(), "(b) Erebus at the first step past 4.5 Myr"
                )
                for ax, widths, values, bounds in (
                    (
                        fig.axes[0],
                        (50 / 60) / 2 ** np.arange(6),
                        radial,
                        [0.711, 0.715],
                    ),
                    (fig.axes[1], [4.375, 2.1875, 1.09375], square, [0.693, 0.733]),
                ):
                    self.assertEqual(ax.get_xscale(), "log")
                    self.assertEqual(ax.get_xlabel(), "Grid spacing (km)")
                    self.assertEqual(ax.get_ylabel(), "Hydrated fraction")
                    self.assertCountEqual(
                        ax.get_legend_handles_labels()[1],
                        ["Test interval", "Target", "Recorded fraction"],
                    )
                    target, marks = ax.lines
                    np.testing.assert_allclose(marks.get_xdata(), widths)
                    np.testing.assert_allclose(marks.get_ydata(), values)
                    np.testing.assert_allclose(target.get_ydata(), [0.713, 0.713])
                    (band,) = ax.patches
                    display = band.get_path().transformed(band.get_transform())
                    y = ax.transData.inverted().transform(display.vertices)[:, 1]
                    np.testing.assert_allclose([min(y), max(y)], bounds)
                    low, high = ax.get_ylim()
                    self.assertLess(low, min(*values, *bounds))
                    self.assertGreater(high, max(*values, *bounds))

    def test_invalid_panel(self):
        """Reject clipped points, inconsistent intervals and incomplete grids."""
        for section, index, key, value in (
            ("config", None, "shells", [60, 120, 240, 480, 960, 960]),
            ("config", None, "nodes", [33, 65]),
            ("config", None, "pore_properties", "constant"),
            ("metrics", 0, "case", "other"),
            ("metrics", 2, "comparison", "atleast"),
            ("metrics", 0, "nx", False),
            ("metrics", 1, "rtol", False),
            ("config", None, "coarser_shares", [0.55] * 5),
            ("config", None, "start_Myr", 1.0),
            ("config", None, "duration_Myr", 6.5),
            ("metrics", 0, "age_Myr", 9.0),
            ("metrics", 1, "age_Myr", 4.5),
            ("metrics", 3, "age_Myr", 4.506),
            ("metrics", 0, "value", "unknown"),
            ("metrics", 1, "units", "kg"),
            ("metrics", 0, "reference", float("nan")),
            ("metrics", 0, "atol", -0.002),
            ("metrics", 1, "atol", float("inf")),
            ("metrics", 2, "reference", 0.714),
            ("metrics", 2, "nx", 33),
            ("metrics", 3, "id", "nodes_65"),
            ("metrics", 3, "value", 0.8),
            ("metrics", 3, "atol", 0.01),
            ("metrics", 3, "rtol", 0.1),
            ("metrics", None, None, self.data["metrics"][:-1]),
        ):
            with self.subTest(section=section, index=index, key=key):
                data = deepcopy(self.data)
                if key is None:
                    data[section] = value
                elif index is None:
                    data[section][key] = value
                else:
                    data[section][index][key] = value
                if isinstance(value, bool):
                    self.assertIs(data[section][index][key], False)
                    self.assertIsNot(self.data[section][index][key], False)
                else:
                    self.assertNotEqual(data, self.data)
                with patch.object(figures.tomllib, "loads", return_value=data):
                    with self.assertRaises(ValueError):
                        figures.plot_share(None, figures.THEMES["light"])

    def test_missing_fields(self):
        """Reject an incomplete row or grid before drawing the panels."""
        for section in ("metrics", "coarser_shares", "value"):
            data = deepcopy(self.data)
            with self.subTest(field=section):
                if section == "value":
                    del data["metrics"][0][section]
                elif section == "coarser_shares":
                    del data["config"][section]
                else:
                    del data[section]
                with patch.object(figures.tomllib, "loads", return_value=data):
                    with self.assertRaises(ValueError):
                        figures.plot_share(None, figures.THEMES["light"])

    def test_record(self):
        """Draw both themes, then reject missing data before either file changes."""
        name = "benchmarks/records/pore_heat.toml"
        original = (figures.REPO_ROOT / name).read_text(encoding="utf-8")
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            out = root / "assets"
            record = root / name
            record.parent.mkdir(parents=True)
            with patch.object(figures, "REPO_ROOT", root):
                with (
                    self.subTest(field="missing"),
                    self.assertRaises(FileNotFoundError),
                ):
                    figures.main(folder, out)
                record.write_text(original, encoding="utf-8")
                figures.main(folder, out)
                paths = sorted(out.glob("validation_pore_heat_share_*.svg"))
                self.assertEqual(len(paths), 2)
                saved = [p.read_bytes() for p in paths]
                for svg in saved:
                    self.assertNotIn(b"<dc:creator>", svg)
                self.assertEqual(original.count("\nvalue = "), 4)
                self.assertEqual(original.count("\ncoarser_shares = "), 1)
                for line in original.splitlines():
                    if line.startswith(("value = ", "coarser_shares = ")):
                        with self.subTest(field=line):
                            if line.startswith("value"):
                                replacement = "value = nan"
                            else:
                                replacement = (
                                    "coarser_shares = [nan," + line.split(",", 1)[1]
                                )
                            bad = original.replace(line, replacement)
                            self.assertNotEqual(bad, original)
                            record.write_text(bad, encoding="utf-8")
                            with self.assertRaises(ValueError):
                                figures.main(folder, out)
                            self.assertEqual(saved, [p.read_bytes() for p in paths])


if __name__ == "__main__":
    unittest.main()
