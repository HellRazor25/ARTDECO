"""Pruebas sin cuenta real ni acceso a NASA."""
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

APP = Path(__file__).resolve().parents[1] / "APP"
sys.path.insert(0, str(APP))
import earthdata_credentials as credentials


class EarthdataTests(unittest.TestCase):
    def setUp(self):
        self.folder = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.file = self.folder / "ceres_login.py"
        self.enterContext(patch.object(credentials, "LOCAL", self.file))
        self.enterContext(patch.object(credentials, "_token", ""))
        self.enterContext(patch.object(credentials, "runtime_data", return_value={}))
        self.enterContext(patch.dict(os.environ, {}, clear=True))
        self.post = self.enterContext(patch("requests.post"))

    def test_local_mode(self):
        self.assertFalse(credentials.enabled())
        self.file.write_bytes((APP / "ceres_login.example.py").read_bytes())
        self.assertEqual(credentials.get_token(), "")
        self.post.assert_not_called()

    def test_login_then_reuse_token(self):
        self.file.write_text('EARTHDATA_USER = "demo"\nEARTHDATA_PASSWORD = "dummy"')
        self.assertTrue(credentials.enabled())
        self.post.assert_not_called()
        self.post.return_value.status_code = 201
        self.post.return_value.json.return_value = {"access_token": "new"}
        self.assertEqual(credentials.get_token(), "new")
        self.assertEqual(credentials.get_token(), "new")
        self.post.assert_called_once()
        self.assertEqual(self.post.call_args.kwargs["auth"], ("demo", "dummy"))
        self.assertFalse(self.post.call_args.kwargs["allow_redirects"])

    def test_only_literal_values(self):
        self.file.write_text('EARTHDATA_USER = "demo"\nEARTHDATA_PASSWORD = input()')
        with self.assertRaisesRegex(ValueError, "ceres_login"):
            credentials.get_login()
        self.post.assert_not_called()

    def test_partial_login(self):
        os.environ["EARTHDATA_USER"] = "demo"
        with self.assertRaisesRegex(ValueError, "Completa"):
            credentials.get_token()
        self.post.assert_not_called()

    def test_docker_refresh(self):
        credentials.runtime_data.return_value = {
            "token": "test.eyJleHAiOjF9.expired", "login": ["demo", "dummy"]
        }
        self.post.return_value.status_code = 200
        self.post.return_value.json.return_value = {"access_token": "renewed"}
        self.assertEqual(credentials.get_token(), "renewed")
        self.assertEqual(self.post.call_args.kwargs["auth"], ("demo", "dummy"))

    def test_rejected_login_does_not_log_password(self):
        os.environ.update(EARTHDATA_USER="demo", EARTHDATA_PASSWORD="dummy")
        self.post.return_value.status_code = 401
        with self.assertRaisesRegex(RuntimeError, "401") as failure:
            credentials.get_token()
        self.assertNotIn("dummy", str(failure.exception))
        self.post.assert_called_once()
