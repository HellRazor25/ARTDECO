"""Regression tests for the CGD campaign; none are counted as observations."""

from datetime import datetime
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "scripts"), str(ROOT / "APP")]
import cgd_physics as physics
from cgd_report import summarize
from cgd_catalog import seasonal, inputs
from cgd_pbl import validate_absence, layer_profile
from preparation import CGD_LIMITS
from validate_cgd import fingerprint
from atmosphere_artdeco import cgd_pressures
from prop_rad_aer_artdeco import cgd_l15_profile


class ValidationTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def test_complete_game(self):
        for band, n, limits in (("SW", 2375, (0.2, 4.0)), ("LW", 115, (4.0, 50.0))):
            self.assertEqual(CGD_LIMITS[band], limits)
            grid, _ = physics.definition(band)
            self.assertEqual(len(grid), n)
            self.assertEqual((grid[0, 2], grid[-1, 3]), limits)

    def test_isolated_kdis(self):
        from execute_ARTDECO import IMMUTABLE_TABLES

        self.assertFalse({"kdis", "opt", "surface", "atm"} & IMMUTABLE_TABLES)

    def test_conditional_dat_inventory(self):
        files = {f"{s}.py": "digest" for s in physics.REQUIRED}
        m = dict(
            scene="GAC",
            band="SW",
            target_utc="2025-01-15T12:00:00Z",
            inputs=files,
            sources={"atmosphere": {"kind": "standard"}},
        )
        for expected, name in (
            ("albedo", "surfalb_2025011512_sw.dat"),
            ("nube", "opt_2025011512_1_cld_sw.dat"),
            ("aerosol", "opt_2025011512_1_aer_sw.dat"),
        ):
            with self.assertRaisesRegex(ValueError, expected):
                physics.check_dat(m)
            files[name] = "digest"
        physics.check_dat(m)
        m.update(scene="AER", band="LW")
        with self.assertRaisesRegex(ValueError, "referencia LW"):
            physics.check_dat(m)
        files["opt_aerosol_lw.dat"] = "digest"
        physics.check_dat(m)
        m["sources"]["atmosphere"]["kind"] = "sounding"
        with self.assertRaisesRegex(ValueError, "perfil fechado"):
            physics.check_dat(m)

    def test_only_reconstructed_is_not_global_acceptance(self):
        row = dict(
            scene="CLD",
            band="SW",
            year="2022",
            combination="CLD_SW",
            status="PASS",
            stamp="2022040812",
            fallbacks=[],
            started="2026",
            errors=[],
            evidence_class="cloud_reconstruction",
        )
        summary = summarize([row], ["2022"], 1, ["CLD"], ["SW"])
        self.assertEqual(summary["global_status"], "NOT_VALIDATED")
        self.assertEqual(summary["matrix"]["CLD_SW"]["status"], "PARTIALLY_VALIDATED")
        self.assertEqual(summary["quota_without_reconstruction"], 0)

    def test_pressure_ties_match_matlab(self):
        pressure = np.array([1000.0, 999.0, 999.0, 999.0, 998.0, 992.0, 992.0])
        np.testing.assert_allclose(
            cgd_pressures(pressure),
            [1000.0, 999.03, 999.02, 999.01, 998.0, 992.02, 992.01],
        )
        self.assertEqual(pressure[1], 999.0)

    def test_pbl_requires_two_explicit_negative_responses(self):
        url = "https://mplnet.gsfc.nasa.gov/download?site=Barcelona&version=V3&level=L15&product=AER&year=2026&month=6&day=16&var="
        meta = dict(
            stamp="2026061612",
            level="L15",
            state="NO_DATA",
            empty=[
                dict(status=200, body="Fail, no files found", url=url + v)
                for v in ("extinction", "extinction%2Caerosol_top")
            ],
        )
        validate_absence(meta, "2026061612")
        for code in (401, 403, 429, 500):
            meta["empty"][1]["status"] = code
            with self.assertRaises(ValueError):
                validate_absence(meta, "2026061612")
        meta["empty"].pop()
        with self.assertRaises(ValueError):
            validate_absence(meta, "2026061612")

    def test_layer_conservation(self):
        out = layer_profile([0.005, 0.5, 1.0, 2.0, 3.0], 0.3)
        np.testing.assert_allclose(out[:, 1], [0.1, 0.1, 0.1, 0.0, 0.0])
        self.assertAlmostEqual(out[:, 0].sum(), 1.0)
        with self.assertRaises(ValueError):
            layer_profile([0.005, 0.4, 0.1, 2.0], 0.1)

    def test_l15_day_and_first_usable_window(self):
        day = datetime(2023, 1, 1, 12)
        dates = np.datetime64("2023-01-01T00:00:30") + np.arange(1440) * np.timedelta64(
            1, "m"
        )
        z = np.arange(20) * 0.0749
        ext = np.full((20, 1440), 0.0002)
        ext[10, :] = 0.0
        ext[10, 720] = np.nan
        meta = {}
        args = (ROOT / "APP/INPUTS", "not-opened", day, z)
        out = cgd_l15_profile(*args, dates, ext, None, meta)
        self.assertEqual(meta["radius_minutes"], 30)
        self.assertAlmostEqual(out[:, 0].sum(), 1.0)
        with self.assertRaises(ValueError):
            cgd_l15_profile(*args, dates[:-1], ext, None, {})

    def test_only_printing_roundoff_allowed(self):
        f = np.array([[100, 1, 100, 10, 100.000000005], [0, 1013, 70, 7, 60.0]])
        np.testing.assert_allclose(physics.check_flux(f, 2375), [90, 63])
        f[0, 4] += 0.01
        with self.assertRaisesRegex(ValueError, "negativo"):
            physics.check_flux(f, 2375)

    def test_convergence_and_termination(self):
        physics.check_log("converged\nExit ARTDECO OK")
        for text in (
            "failed to converge",
            "did not converge",
            "non-convergence",
            "Fortran runtime error",
            "NaN",
        ):
            with self.assertRaises(ValueError):
                physics.check_log(text + "\nExit ARTDECO OK")
        with self.assertRaises(ValueError):
            physics.check_log("RUNNING")

    def test_integrity_rejects_truncation_and_missing(self):
        f = self.root / "flux.dat"
        f.write_bytes(b"1 2 3\n4 5 6\n")
        hashes = {f.name: physics.sha(f)}
        physics.verify_files(self.root, hashes)
        f.write_bytes(b"1 2 3\n")
        with self.assertRaises(ValueError):
            physics.verify_files(self.root, hashes)
        f.unlink()
        with self.assertRaises(ValueError):
            physics.verify_files(self.root, hashes)

    def test_resume_rejects_modified_file_parameters_or_solver(self):
        f = self.root / "observations.all"
        f.write_text("A")

        def key(version="v1", band="SW"):
            return fingerprint(
                version, "GAS", band, "2025010112", {"ARTDECO_AERONET_FILE": str(f)}
            )

        original = key()
        self.assertEqual(original, key())
        self.assertNotEqual(original, key("v2"))
        self.assertNotEqual(original, key(band="LW"))
        f.write_text("B")
        self.assertNotEqual(original, key())

    def test_distinct_days_and_independent_bands(self):
        def row(day, status="PASS", band="SW", fallback=False):
            return dict(
                scene="GAS",
                band=band,
                combination="GAS_" + band,
                year="2025",
                stamp="202501" + day + "12",
                status=status,
                fallbacks=["AFGL"] if fallback else [],
                started="start",
                errors=[],
                evidence_class="operational",
            )

        rows = [
            row("01", fallback=True),
            row("01"),
            row("02"),
            row("03", "REPLAY"),
            row("04", "CANCELLED"),
            row("01", "BLOCKED", "LW"),
            row("02", "FAILED", "LW"),
        ]
        s = summarize(rows, ["2025"], 2, ["GAS"])
        self.assertEqual((s["quota"], s["required"], s["with_fallback"]), (2, 4, 0))
        self.assertEqual(s["matrix"]["GAS_SW"]["status"], "VALIDATED")
        self.assertEqual(s["matrix"]["GAS_LW"]["status"], "NOT_VALIDATED")
        self.assertFalse(rows[0]["counted"])

    def test_reconstructions_explicit_only(self):
        (self.root / "cloud").mkdir()
        f = self.root / "cloud/cloud_2025020312.json"
        f.write_text(json.dumps({"reconstruction": True}))
        with patch("cgd_catalog.RES", self.root):
            with self.assertRaises(FileNotFoundError):
                inputs(self.root, "CLD", "LW", "2025020312", False)
            self.assertEqual(
                inputs(self.root, "CLD", "LW", "2025020312", True)[
                    "ARTDECO_CLOUD_FILE"
                ],
                str(f),
            )

    def test_candidates_distinct_deterministic_seasonal(self):
        days = [datetime(2024, m, 15).date() for m in range(1, 13)]
        selected = seasonal(days, "2024", 6)
        self.assertEqual(selected, seasonal(reversed(days), "2024", 6))
        self.assertEqual(len(set(selected)), 6)
        self.assertEqual(selected[:2], ["2024011512", "2024041512"])
