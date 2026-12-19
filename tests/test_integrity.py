import contextlib
from concurrent.futures import ThreadPoolExecutor
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

APP = Path(__file__).resolve().parents[1] / "APP"
sys.path.insert(0, str(APP))
import execute_ARTDECO as runner


class Integrity(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        for key in ("OUTPUTS_MOUNT", "INPUTS_ROOT"):
            replacement = patch.object(runner, key, self.root / key)
            replacement.start()
            self.addCleanup(replacement.stop)

    def test_matrix(self):
        for scene in ("GAS", "CLD", "AER", "GAC"):
            for band in ("SW", "LW"):
                req = runner.requirements(scene, band)
                self.assertEqual(len(req["config"]), 7)
                self.assertEqual(req["cloud"], scene in ("CLD", "GAC"))
                self.assertEqual(req["albedo"], band == "SW")
                self.assertEqual(
                    req["aerosol_reference"], band == "LW" and scene in ("AER", "GAC")
                )

    def test_concurrent_missing_cases(self):
        def launch(_):
            return runner.run_one("GAS", "LW", "2018110412")

        with ThreadPoolExecutor(2) as pool:
            paths = list(pool.map(launch, range(2)))
        self.assertNotEqual(*paths)
        for p in paths:
            report = json.loads(p.read_bytes())
            self.assertEqual(report["status"], "BLOCKED")
            self.assertTrue(report["errors"])
            self.assertFalse(report["results"])

    def test_syntax_and_missing_reported_together(self):
        cfg = self.root / "config"
        cfg.mkdir()
        (cfg / "main.py").write_text("x = [")
        report = {}
        with self.assertRaises(ValueError):
            runner.preflight(cfg, "GAS", "LW", "2018110412", self.root, report)
        self.assertEqual(len(report["errors"]), 7)

    def test_truncated_flux(self):
        path = self.root / "ARTDECO_Integrated_flux.dat"
        path.write_text("# number of sampled altitudes\n2\n1 2 3 4 5\n")
        with self.assertRaisesRegex(RuntimeError, "truncada"):
            runner.validate_ascii_output(path, 5)

    def test_partial(self):
        paths = [self.root / "SW", self.root / "LW"]
        for p, status in zip(paths, ["BLOCKED", "SUCCESS_WITH_FALLBACK"]):
            runner.save(p, dict(status=status))
        with contextlib.redirect_stdout(io.StringIO()) as out:
            self.assertEqual(runner.summarize(paths), 1)
        self.assertIn("PARTIAL_SUCCESS", out.getvalue())

    def test_cloud_rejects_synthetic_and_wrong_date(self):
        from preparation import cloud_input

        file = self.root / "cloud.json"
        for kind, stamp in [("synthetic", "2018110412"), ("observed", "2018110411")]:
            runner.save(file, dict(kind=kind, stamp_utc=stamp))
            with self.assertRaisesRegex(ValueError, "Procedencia"):
                cloud_input(file, "2018110412")

    def test_real_gas_and_mutated_albedo(self):
        import os

        with (
            patch.object(runner, "INPUTS_ROOT", APP / "INPUTS"),
            patch.dict(os.environ, {"ARTDECO_UPC_USER": ""}),
        ):
            manifest = runner.run_one(
                "GAS", "SW", "2018110412", prepare=True, validate_only=True
            )
        data = json.loads(manifest.read_bytes())
        self.assertEqual(data["status"], "READY", data["errors"])
        cfg = manifest.parent / "inputs/GAS/SW/SW_2018110412/config"
        file = next(cfg.glob("surfalb*"))
        file.write_text("2\n0.2 nan\n4.0 0.1\n")
        with self.assertRaisesRegex(ValueError, "Albedo"):
            runner.preflight(cfg, "GAS", "SW", "2018110412", runner.ARTDECO_ROOT, {})

    def test_no_out_of_season_replacement(self):
        from surface_artdeco import seasonal_albedo
        from datetime import datetime
        import os

        source = next((APP / "INPUTS/resources").glob("Barcelona*AERONET*"))
        with patch.dict(os.environ, {"ARTDECO_AERONET_FILE": str(source)}):
            with self.assertRaisesRegex(ValueError, "estacional"):
                seasonal_albedo(self.root, datetime(2025, 1, 16, 12))
