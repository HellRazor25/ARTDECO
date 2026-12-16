"""Offline contract checks; real NetCDF checks run when netCDF4 is installed."""
from datetime import date, datetime, timedelta, timezone
import importlib.util
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

PROJECT_ROOT = Path(__file__).resolve().parents[1]
APP_ROOT = PROJECT_ROOT / "APP"
if not (APP_ROOT / "mplnet.py").is_file():
    APP_ROOT = PROJECT_ROOT
sys.path.insert(0, str(APP_ROOT))
import mplnet


class _Variable:
    def __init__(self, values, units="hours since 2025-02-11 00:00:00"):
        self.values = values
        if units is not None:
            self.units = units

    def __getitem__(self, item):
        return self.values[item]


class _Dataset:
    def __init__(self, variables=None, site=None):
        self.variables = variables if variables is not None else {
            "extinction": object(), "time": _Variable([12.0, 12.5])}
        if site is not None:
            self.site = site

    def __enter__(self):
        return self

    def __exit__(self, *args):
        return False


def _decode_times(values, units, calendar):
    if units != "hours since 2025-02-11 00:00:00":
        raise ValueError("Invalid CF units")
    return [datetime(2025, 2, 11) + timedelta(hours=value) for value in values]


class LocalMPLNETContractTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.directory = Path(self.temporary.name)
        self.canonical_name = "MPLNET_V3_L15_AER_20250211_MPL44263_Barcelona.nc4"

    def _file(self, name=None, signature=b"CDF\x01"):
        path = self.directory / (name or self.canonical_name)
        path.write_bytes(signature + b"mocked netCDF body")
        return path

    def _validate(self, path, dataset=None, target="20250211", **kwargs):
        fake_netcdf = SimpleNamespace(
            Dataset=Mock(return_value=dataset or _Dataset()),
            num2date=Mock(side_effect=_decode_times),
        )
        with patch.dict(sys.modules, {"netCDF4": fake_netcdf}), \
                patch.object(mplnet, "_request", side_effect=AssertionError("Network access")), \
                patch.object(mplnet, "get_mplnet_available_dates",
                             side_effect=AssertionError("Availability access")):
            return mplnet.validate_local_mplnet_file(path, target, **kwargs)

    def test_canonical_name_proves_station_and_preserves_file(self):
        path = self._file()
        original = path.read_bytes()
        self.assertEqual(self._validate(str(path)), path)
        self.assertEqual(path.read_bytes(), original)

    def test_site_attribute_allows_noncanonical_filename(self):
        path = self._file("observation.nc")
        self.assertEqual(self._validate(path, _Dataset(site=" Barcelona ")), path)

    def test_utc_target_day_is_normalized(self):
        target = datetime(2025, 2, 12, 0, 30, tzinfo=timezone(timedelta(hours=1)))
        self.assertEqual(self._validate(self._file(), target=target).name, self.canonical_name)

    def test_missing_station_evidence_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "comprobar la estación"):
            self._validate(self._file("observation.nc"))

    def test_station_conflicts_are_rejected(self):
        with self.assertRaisesRegex(ValueError, "otra estación"):
            self._validate(self._file(), _Dataset(site="Madrid"))
        with self.assertRaisesRegex(ValueError, "otra estación"):
            self._validate(self._file(self.canonical_name.replace("Barcelona", "Madrid")),
                           _Dataset(site="Barcelona"))

    def test_canonical_filename_day_must_match(self):
        with self.assertRaisesRegex(ValueError, "nombre.*día solicitado"):
            self._validate(self._file(self.canonical_name.replace("20250211", "20250210")),
                           _Dataset(site="Barcelona"))

    def test_cf_day_must_match(self):
        dataset = _Dataset({"extinction": object(), "time": _Variable([23.5, 24.0])})
        with self.assertRaisesRegex(ValueError, "fechas CF"):
            self._validate(self._file(), dataset)

    def test_requested_variables_are_required(self):
        with self.assertRaisesRegex(ValueError, "variables solicitadas"):
            self._validate(self._file(), _Dataset({"time": _Variable([12.0])}))
        dataset = _Dataset({"extinction": object(), "backscatter": object(),
                            "time": _Variable([12.0])})
        self.assertEqual(self._validate(self._file(), dataset,
                                       var="extinction,backscatter").name, self.canonical_name)

    def test_times_and_cf_units_are_required(self):
        for variables, message in (
                ({"extinction": object()}, "tiempos de observación"),
                ({"extinction": object(), "time": _Variable([12.0], units=None)}, "unidades CF"),
                ({"extinction": object(), "time": _Variable([])}, "tiempos válidos"),
                ({"extinction": object(), "time": _Variable([float("nan"), float("inf")])},
                 "tiempos válidos")):
            with self.subTest(message=message), self.assertRaisesRegex(ValueError, message):
                self._validate(self._file(), _Dataset(variables))
        with self.assertRaises(ValueError):
            self._validate(self._file(), _Dataset({
                "extinction": object(), "time": _Variable([12.0], units="bad units")}))

    def test_netcdf_signature_is_required(self):
        with self.assertRaisesRegex(ValueError, "formato netCDF"):
            self._validate(self._file(signature=b"Fail: no data"))
        for signature in (b"CDF\x01", b"CDF\x02", b"CDF\x05", mplnet._HDF5_MAGIC):
            with self.subTest(signature=signature):
                self.assertEqual(self._validate(self._file(signature=signature)).name,
                                 self.canonical_name)

    def test_missing_files_and_invalid_parameters_fail(self):
        with self.assertRaises(FileNotFoundError):
            self._validate(self.directory / "missing.nc4")
        with self.assertRaises(FileNotFoundError):
            self._validate(self.directory)
        for kwargs in ({"site": "../Barcelona"}, {"var": "extinction;"}, {"var": ""}):
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                self._validate(self._file(), **kwargs)
        with self.assertRaises(ValueError):
            self._validate(self._file(), target="20250230")


@unittest.skipUnless(importlib.util.find_spec("netCDF4") is not None,
                     "Scientific NetCDF checks require netCDF4")
class LocalMPLNETNetCDFTests(unittest.TestCase):
    def test_real_netcdf_coordinates_station_and_day(self):
        from netCDF4 import Dataset

        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "MPLNET_V3_L15_AER_20250211_MPL44263_Barcelona.nc4"
            with Dataset(path, "w", format="NETCDF4") as dataset:
                dataset.createDimension("time", 2)
                dataset.createDimension("altitude", 2)
                time = dataset.createVariable("time", "f8", ("time",))
                time.units = "hours since 2025-02-11 00:00:00"
                time[:] = [12.0, 12.5]
                altitude = dataset.createVariable("altitude", "f8", ("altitude",))
                altitude.units = "km"
                altitude[:] = [0.5, 1.0]
                extinction = dataset.createVariable("extinction", "f8", ("time", "altitude"))
                extinction.units = "km-1"
                extinction[:] = [[0.10, 0.05], [0.12, 0.06]]
            self.assertEqual(mplnet.validate_local_mplnet_file(path, date(2025, 2, 11)), path)
            generic = path.with_name("observation.nc4")
            path.rename(generic)
            with self.assertRaisesRegex(ValueError, "comprobar la estación"):
                mplnet.validate_local_mplnet_file(generic, "20250211")
            with Dataset(generic, "r+") as dataset:
                dataset.site = "Barcelona"
            self.assertEqual(mplnet.validate_local_mplnet_file(generic, "20250211"), generic)
            with Dataset(generic, "r+") as dataset:
                dataset.variables["time"][:] = [12.0, 24.0]
            with self.assertRaisesRegex(ValueError, "fechas CF"):
                mplnet.validate_local_mplnet_file(generic, "20250211")


if __name__ == "__main__":
    unittest.main()
