"""Check the hydrated fraction figure with the optional CSV files absent."""

import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import generate_validation_pore_heat_figures as figures  # noqa: E402


class SphereFigure(unittest.TestCase):
    """Require the record and a finite fraction for each plotted grid."""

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
