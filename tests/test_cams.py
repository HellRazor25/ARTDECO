"""ADS: formato mensual real, selección y conversión sin acceder a una cuenta."""
from datetime import datetime
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import Mock, patch
from zipfile import ZipFile

from netCDF4 import Dataset
import numpy as np

APP = Path(__file__).resolve().parents[1] / "APP"
sys.path.insert(0, str(APP))
import atmosphere_artdeco as atm
import cams
import source_calendar as sc


class CamsTests(unittest.TestCase):
    def setUp(self):
        self.day = datetime(2025, 1, 16, 12)
        self.kind = "interim_reanalysis"
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.inputs = self.root / "INPUTS"
        self.enterContext(patch.object(cams, "_session", "dummy"))
        self.enterContext(patch.dict(os.environ, ARTDECO_CAMS_FILE=""))

    def test_check_identity_licence_and_isolation(self):
        with patch.object(cams, "client") as make:
            client = make.return_value
            client.check_authentication.return_value = {"email": "demo@example.org"}
            client.get_accepted_licences.return_value = []
            with self.assertRaisesRegex(RuntimeError, "licencia"):
                cams.verify("demo@example.org", "dummy")
            client.get_accepted_licences.return_value = [{"id": "cc-by", "revision": 1}]
            cams.verify("DEMO@example.org", "dummy")
            with self.assertRaisesRegex(RuntimeError, "correo"):
                cams.verify("other@example.org", "dummy")
            client.check_authentication.side_effect = ValueError("sensitive")
            with self.assertRaisesRegex(RuntimeError, "^(?!.*sensitive)"):
                cams.verify("", "dummy")
            with patch.dict(os.environ, ARTDECO_CAMS_TOKEN="external"):
                cams.set_session()
                self.assertFalse(cams.access_key())

    def test_all_levels_and_preference(self):
        row = cams.parameters(self.day, self.kind)
        final = dict(row, type=["validated_reanalysis"])
        with patch.object(cams.requests, "get") as get:
            get.return_value.json.side_effect = [
                {"links": [{"rel": "constraints", "href": "test"}]}, [row, final],
                {"links": [{"rel": "constraints", "href": "test"}]}, [row, dict(final, level=["0"])],
                {"links": [{"rel": "constraints", "href": "test"}]}, [dict(row, model=["ensemble"])],
            ]
            self.assertEqual(cams.product_type(self.day), "validated_reanalysis")
            self.assertEqual(cams.product_type(self.day), self.kind)
            self.assertIsNone(cams.product_type(self.day))

    def test_catalogue_and_no_sounding(self):
        days = sc.month_days(2025, 1)
        with patch.object(cams, "product_type", return_value=self.kind):
            data = {sc.CAMS: sc.cams_calendar(days)}
        self.assertEqual(len(data[sc.CAMS]), 31)
        def entry():
            return sc.legend(days[15], data, set(), set(), False, False)[sc.CAMS]
        self.assertEqual(entry().status, "Catálogo")
        cams.set_session()
        self.assertEqual(entry().status, "Respaldo")
        self.assertIn(atm.STANDARD_PROFILE, entry().detail)
        data[sc.CAMS][days[15]] = sc.Entry("Local", "month.json", self.kind)
        self.assertEqual(entry().status, "Local")
        self.assertFalse(sc.prefer_local_cams(data[sc.CAMS][days[15]], sc.Entry("Catálogo", "", "validated_reanalysis")))

    def fake_download(self, key, day, kind, target):
        path = self.root / "test.nc"
        with ZipFile(target, "w") as archive:
            for z in reversed(cams.LEVELS):
                with Dataset(path, "w") as nc:
                    nc.Title = "CAMS European air quality interim reanalysis"
                    for name, grid in (("lat", [41.25, 41.35]), ("lon", [2.15, 2.25]), ("time", range(744))):
                        nc.createDimension(name, len(grid))
                        nc.createVariable(name, "f8", (name,))[:] = grid
                    nc["time"].units = "hours since 2025-01-01 00:00:00"
                    v = nc.createVariable("o3", "f4", ("time", "lat", "lon"))
                    v.standard_name = "mass_concentration_of_ozone_in_air"
                    v.units = "µg/m3"
                    v.source = f"mass concentration of ozone at {z} meters above the surface from MONARCH"
                    v[:, 1, 0] = np.arange(744) + z
                archive.write(path, f"cams.eaq.ira.MONARCHa.o3.l{z}.2025-01.nc")

    def test_extract_cache_and_convert_both_bands(self):
        with patch.object(cams, "product_type", return_value=self.kind), \
                patch.object(cams, "retrieve", side_effect=self.fake_download) as download:
            path, kind = cams.resolve(self.inputs, self.day)
            self.assertEqual(cams.resolve(self.inputs, self.day), (path, kind))
            download.assert_called_once()
            self.assertNotIn("dummy", path.read_text())
        cams.set_session()
        self.assertEqual(cams.resolve(self.inputs, self.day), (path, kind))
        self.assertIsNone(cams.resolve(self.inputs, self.day.replace(hour=0)))
        self.assertEqual(list(path.parent.iterdir()), [path])
        for band in ("SW", "LW"):
            cfg = self.root / f"{band}_2025011612" / "config"
            atm.use_standard_atmosphere(APP / "INPUTS", cfg)
            profile = cfg / f"atm_2025011612_{band.lower()}_ppmv.dat"
            before = np.loadtxt(profile, skiprows=10)
            meta = cams.apply_ozone(APP / "INPUTS", profile, path, self.day, kind)
            after = np.loadtxt(profile, skiprows=10)
            self.assertEqual(meta["grid"], [41.35, 2.15])
            self.assertEqual(meta["ozone"], [372 + z for z in cams.LEVELS])
            np.testing.assert_array_equal(before[:, :4], after[:, :4])
            np.testing.assert_array_equal(before[before[:, 0] > 5], after[after[:, 0] > 5])
            self.assertAlmostEqual(after[-1, 4], 372 * 8.314462618 * 288.2 / (48 * 101300))
            self.assertAlmostEqual(after[-6, 4], 5372 * 8.314462618 * 255.7 / (48 * 54050))

    def test_reject_bad_product_units_and_time(self):
        self.fake_download("", self.day, self.kind, self.root / "tmp.zip")
        path = self.root / "test.nc"
        with self.assertRaises(ValueError):
            cams.read_level(path, self.day, "validated_reanalysis")
        with self.assertRaises(ValueError):
            cams.read_level(path, self.day.replace(month=2), self.kind)
        with Dataset(path, "a") as nc:
            nc["o3"].units = "kg/kg"
        with self.assertRaises(ValueError):
            cams.read_level(path, self.day, self.kind)

    def test_failed_download_not_cached_or_logged(self):
        with patch.object(cams, "product_type", return_value=self.kind), patch.object(cams, "client") as make:
            make.return_value.submit.side_effect = ValueError("private URL")
            with self.assertRaisesRegex(RuntimeError, "falló la descarga") as error:
                cams.resolve(self.inputs, self.day)
            self.assertNotIn("private", str(error.exception))
            self.assertFalse(cams.cache_file(self.inputs, self.day, self.kind).exists())

    def test_no_download_without_session_or_with_explicit_file(self):
        with patch.object(cams, "product_type") as discover:
            with patch.dict(os.environ, ARTDECO_CAMS_FILE="legacy.nc"):
                self.assertIsNone(cams.resolve(self.inputs, self.day))
            cams.set_session()
            self.assertIsNone(cams.resolve(self.inputs, self.day))
            discover.assert_not_called()
