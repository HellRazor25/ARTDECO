import shutil
import sys
import unittest
from datetime import datetime
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

APP = Path(__file__).resolve().parents[1] / "APP"
sys.path.insert(0, str(APP))
import noaa20

CGD = APP / "INPUTS/resources/NOAA20.nc"
DATE = datetime(2018, 11, 4, 12)


class NOAA20Tests(unittest.TestCase):
    def test_cgd_reference(self):
        stamp, temp, emiss = noaa20.nearest(CGD, DATE, 41.38, 2.11)
        self.assertTrue(stamp.startswith("2018-11-04T11:48"))
        self.assertEqual(round(temp, 4), 291.0193)
        self.assertEqual(round(1 - emiss, 4), 0.0134)

    def test_local_data_skips_authentication(self):
        with patch.object(noaa20, "get_token") as auth:
            self.assertEqual(noaa20.resource(CGD.parent, DATE), CGD)
            with TemporaryDirectory() as tmp:
                daily = Path(tmp) / "NOAA20_20181104.nc"
                daily.touch()
                self.assertEqual(noaa20.resource(Path(tmp), DATE), daily)
            auth.assert_not_called()

    def test_automatic_login_for_missing_day(self):
        with TemporaryDirectory() as tmp, patch.object(noaa20, "get_token", return_value="new") as auth, patch.object(
            noaa20, "granules", return_value=["example"]
        ), patch.object(noaa20, "download", side_effect=lambda url, session, dest: shutil.copyfile(CGD, dest)) as fetch:
            self.assertTrue(noaa20.resource(Path(tmp), DATE).is_file())
            auth.assert_called_once()
            self.assertEqual(fetch.call_args.args[1].headers["Authorization"], "Bearer new")

    def test_daily_cache(self):
        with TemporaryDirectory() as tmp, patch.object(noaa20, "granules", return_value=["example"]), patch.object(
            noaa20, "download", side_effect=lambda url, token, dest: shutil.copyfile(CGD, dest)
        ) as fetch:
            folder = Path(tmp)
            daily = noaa20.resource(folder, DATE, "test")
            self.assertEqual(noaa20.nearest(daily, DATE, 41.38, 2.11),
                             noaa20.nearest(CGD, DATE, 41.38, 2.11))
            self.assertEqual(noaa20.resource(folder, DATE, ""), daily)
            self.assertEqual(noaa20.resource(folder, DATE, "test"), daily)
            fetch.assert_called_once()

    def test_incomplete_download_not_cached(self):
        with TemporaryDirectory() as tmp, patch.object(noaa20, "granules", return_value=["example"]), patch.object(
            noaa20, "download", side_effect=ValueError("denied")
        ):
            with self.assertRaisesRegex(ValueError, "denied"):
                noaa20.resource(Path(tmp), DATE, "test")
            self.assertFalse(list(Path(tmp).iterdir()))

    def test_redirect_auth_only_for_nasa(self):
        with noaa20.EarthdataSession() as session:
            session.trust_env = False
            session.headers["Authorization"] = "Bearer prueba"
            for host, expected in [("urs.earthdata.nasa.gov", True),
                                   ("example.org", False)]:
                req = session.prepare_request(noaa20.requests.Request("GET", "https://" + host + "/"))
                response = noaa20.requests.Response()
                response.request = session.prepare_request(noaa20.requests.Request("GET", noaa20.HOST))
                session.rebuild_auth(req, response)
                self.assertEqual("Authorization" in req.headers, expected)

    def test_time_inside_group(self):
        with TemporaryDirectory() as tmp:
            file = Path(tmp) / "granule.nc"
            with noaa20.Dataset(file, "w") as nc:
                nc.createDimension("obs", 1)
                time = nc.createVariable("Time_and_Position/time", "f8", ("obs",))
                time.units = "days since 1970-01-01 00:00:00"
                time[:] = noaa20.date2num(DATE, time.units)
                for key, value in zip(noaa20.FIELDS, (2.1, 41.4, 291, .99)):
                    nc.createVariable(key, "f8", ("obs",))[:] = value
            self.assertEqual(noaa20.nearest(file, DATE, 41.38, 2.11)[1:], (291, .99))

    @patch("noaa20.time.sleep")
    def test_resume_after_interruption(self, sleep):
        with TemporaryDirectory() as tmp, patch.object(noaa20, "granules", return_value=["a", "b"]):
            folder = Path(tmp)
            def interrupted(url, session, target):
                if url == "b":
                    raise ValueError("offline")
                shutil.copyfile(CGD, target)
            with patch.object(noaa20, "download", side_effect=interrupted):
                with self.assertRaisesRegex(ValueError, "offline"):
                    noaa20.resource(folder, DATE, "test")
            self.assertFalse(list(folder.glob("*.nc")))
            with patch.object(noaa20, "download", side_effect=lambda url, session, target: shutil.copyfile(CGD, target)) as fetch:
                daily = noaa20.resource(folder, DATE, "test")
                self.assertEqual([call.args[0] for call in fetch.call_args_list], ["b"])
                self.assertEqual(list(folder.iterdir()), [daily])

    def test_expired_token_replaced_before_download(self):
        def fetch(url, session, target):
            self.assertEqual(session.headers["Authorization"], "Bearer new")
            shutil.copyfile(CGD, target)
        with TemporaryDirectory() as tmp, patch.object(noaa20, "granules", return_value=["a"]), patch.object(
            noaa20, "renew_token", return_value="new"
        ) as renew, patch.object(noaa20, "download", side_effect=fetch):
            noaa20.resource(Path(tmp), DATE, "test.eyJleHAiOjF9.expired")
            renew.assert_called_once()

    @patch("noaa20.time.sleep")
    def test_session_reused_on_401(self, sleep):
        sessions = []
        def fetch(url, session, target):
            sessions.append(session)
            if len(sessions) < 3:
                raise noaa20.AccessDenied("401")
            shutil.copyfile(CGD, target)
        with TemporaryDirectory() as tmp, patch.object(noaa20, "granules", return_value=["a","b"]), patch.object(
            noaa20, "renew_token", return_value="new"
        ) as renew, patch.object(noaa20, "download", side_effect=fetch):
            noaa20.resource(Path(tmp), DATE, "test")
            renew.assert_called_once_with("test")
            self.assertEqual(len(set(sessions)), 1)
