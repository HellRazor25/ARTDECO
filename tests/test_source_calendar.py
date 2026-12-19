from datetime import date
from pathlib import Path
import tempfile
import sys
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

APP = Path(__file__).resolve().parents[1] / "APP"
sys.path.insert(0, str(APP))
import source_calendar as sc
import atmosphere_artdeco as atm


class CalendarTests(unittest.TestCase):
    def setUp(self):
        self.days = sc.month_days(2025, 1)
        self.day = self.days[15]

    def test_calendar_keeps_error_distinct_from_absence(self):
        result = sc.legend(self.day, {}, {sc.MPL}, {sc.AER_SW}, False, False)
        self.assertIn(sc.STANDARD_PROFILE, result[sc.UPC].detail)
        self.assertEqual(result[sc.CAMS].detail, sc.STANDARD_PROFILE)
        self.assertIn("0,0157", result[sc.CERES].detail)
        self.assertEqual(result[sc.AER_SW].status, "Sin verificar")
        self.assertEqual(result[sc.MPL].status, "Consultando")
        self.assertEqual(result[sc.CLOUD].status, "Sin datos")
        self.assertEqual(sc.legend(self.day, {}, set(), set(), True, True)[sc.CERES].status, "Sin datos")

    def test_catalog_is_not_a_local_observation(self):
        with patch.object(sc.requests, "get") as get:
            get.return_value.json.return_value = {"feed": {"entry": [
                {"time_start": "2025-01-16T11:00:00Z",
                 "links": [{"href": sc.noaa20.HOST + "data.nc"}]}
            ]}}
            data = {sc.CERES: sc.ceres_calendar(self.days)}
        self.assertEqual(sc.legend(self.day, data, set(), set(), False, True)[sc.CERES].status, "Catálogo")
        self.assertEqual(sc.legend(self.day, data, set(), set(), False, False)[sc.CERES].status, "Respaldo")

    def test_upc_exact_hour_and_year(self):
        with patch.object(sc.requests, "request") as query:
            query.return_value.status_code = 207
            query.return_value.content = b"""<multistatus xmlns="DAV:">
            <href>/DORSBCNT0001_0020250115</href><href>/DORSBCNT0001_1220250116</href>
            <href>/DORSBCNT0001_1220240117</href></multistatus>"""
            self.assertEqual(set(sc.upc_calendar(self.days, ("test", "dummy"))), {self.day})
            self.assertFalse(query.call_args.kwargs["allow_redirects"])

    def test_inversion_window_vs_seasonal_albedo(self):
        row = {"Date(dd:mm:yyyy)": "16:01:2025", "Time(hh:mm:ss)": "09:00:00", "Site": "Barcelona"}
        for nm in (440, 675, 870, 1020):
            row[f"Surface_Albedo[{nm}nm]"] = 0.1
            row[f"AOD_Coincident_Input[{nm}nm]"] = 0.2
        data = sc.aeronet_table_days(pd.DataFrame([row]), "local.all", self.days)
        self.assertEqual(len(data[sc.ALBEDO]), 31)
        self.assertEqual(set(data[sc.AER_LW]), {self.days[14], self.day})
        self.assertFalse(data[sc.AER_SW])  # Faltan SSA y g.

    def test_standard_profile_matches_cristina_and_serializes_ppmv(self):
        inputs = APP / "INPUTS"
        values, source = atm.read_standard_atmosphere(inputs)
        self.assertEqual(source.name, "thermo_profil_us67.txt")
        self.assertEqual(values.shape, (50, 5))
        self.assertAlmostEqual(values[-1, 3], 7751.638)
        self.assertAlmostEqual(values[-1, 4], 0.02662280)
        with tempfile.TemporaryDirectory() as tmp:
            for band in ("SW", "LW"):
                folder = Path(tmp) / f"{band}_2025011612" / "config"
                info = atm.use_standard_atmosphere(inputs, folder)
                self.assertTrue(info["in_ppmv"])
                self.assertNotIn("afgl_us62", (folder / "atmosphere.py").read_text(encoding="utf-8"))
                written = np.loadtxt(folder / f"atm_2025011612_{band.lower()}_ppmv.dat", skiprows=10)
                np.testing.assert_allclose(written, values)

    def test_local_reference_data(self):
        data, errors = sc.local_calendar(APP / "INPUTS", self.days)
        self.assertNotIn(sc.STANDARD_PROFILE, errors)
        self.assertEqual(data[sc.CERES][self.day].detail, "NOAA20_20250116.nc")
        self.assertEqual(data[sc.OPT][self.day].detail, "opt_aerosol_lw.dat")
        self.assertEqual(len(sc.month_days(2024, 2)), 29)
