"""Verify session isolation and the real Tk controls without contacting NASA or UPC."""
import os
from pathlib import Path
import sys
import time
import tkinter as tk
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "APP"))
import access_dialog as ui


class AccessTests(unittest.TestCase):
    def setUp(self):
        self.enterContext(patch.object(ui.earthdata, "_session_login", ()))
        self.enterContext(patch.object(ui.earthdata, "_token", ""))
        self.enterContext(patch.object(ui.radiosoun, "_session_login", ()))
        self.enterContext(patch.object(ui.cams, "_session", ""))

    def test_isolated_sessions_and_logout(self):
        with patch.dict(os.environ, EARTHDATA_TOKEN="external", ARTDECO_UPC_USER="external",
                        ARTDECO_UPC_PASSWORD="external"):
            ui.earthdata.set_session(("demo", "dummy"), "verified")
            ui.radiosoun.set_session(("upc", "dummy"))
            self.assertEqual(ui.earthdata.get_token(), "verified")
            with patch.object(ui.earthdata, "request_token", return_value="new") as refresh:
                self.assertEqual(ui.earthdata.renew_token("verified"), "new")
                refresh.assert_called_once_with("demo", "dummy")
            ui.earthdata.set_session()
            self.assertEqual(ui.earthdata.get_token(), "")
            self.assertFalse(ui.earthdata.enabled())
            self.assertEqual(ui.radiosoun.get_login(), ("upc", "dummy"))
            ui.radiosoun.set_session()
            self.assertIsNone(ui.radiosoun.get_login())

    def test_forms_and_rejected_account_switch(self):
        try:
            root = tk.Tk()
        except tk.TclError as exc:
            self.skipTest(f"No Tk display: {exc}")
        root.withdraw()
        self.addCleanup(root.destroy)
        menu = ui.install_access_menu(root)

        def verify(dialog):
            dialog.user.delete(0, tk.END)
            dialog.user.insert(0, "demo")
            dialog.password.insert(0, "dummy")
            self.assertTrue(dialog.password.cget("show"))
            dialog.check.invoke()
            end = time.monotonic() + 5
            while dialog.check.instate(["disabled"]):
                self.assertLess(time.monotonic(), end)
                root.update()
                time.sleep(0.01)
            self.assertEqual(dialog.password.get(), "")

        for index, name in enumerate(("CERES", "UPC", "CAMS")):
            self.assertEqual(menu.entrycget(index, "label"), f"Acceso {name}")
            menu.invoke(index)
            dialog = next(w for w in root.winfo_children() if isinstance(w, ui.AccessDialog))
            with patch.object(ui.earthdata, "request_token", return_value="verified"), \
                    patch.object(ui.cams, "verify", return_value=None), \
                    patch.object(ui.radiosoun, "verify_upc", return_value=(True, "OK")):
                verify(dialog)
            if name == "CAMS":
                self.assertEqual(ui.cams.access_key(), "dummy")
                with patch.object(ui.cams, "verify", side_effect=RuntimeError("Licencia")):
                    verify(dialog)
                self.assertEqual(dialog.status.cget("text"), "Licencia")
                self.assertEqual(ui.cams.access_key(), "dummy")
            else:
                self.assertEqual(dialog.backend.get_login(), ("demo", "dummy"))
            self.assertIn("✓", menu.entrycget(index, "label"))
            if name == "CERES":
                with patch.object(ui.earthdata, "request_token", side_effect=RuntimeError("401")):
                    verify(dialog)
                self.assertEqual(dialog.status.cget("text"), "401")
                self.assertEqual(ui.earthdata.get_token(), "verified")
            dialog.logout.invoke()
            if name == "CAMS":
                self.assertFalse(ui.cams.access_key())
            else:
                self.assertIsNone(dialog.backend.get_login())
            self.assertEqual(menu.entrycget(index, "label"), f"Acceso {name}")
            dialog.destroy()
