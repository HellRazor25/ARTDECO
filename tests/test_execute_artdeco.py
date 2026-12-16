"""Regresiones sin Docker ni dependencias científicas.

Ejecutar: PYTHONDONTWRITEBYTECODE=1 python3 -m unittest discover -s tests -v
"""
import contextlib
from datetime import date
import importlib.util
import io
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import textwrap
import types
import unittest
from unittest import mock


PROJECT_ROOT = Path(__file__).resolve().parents[1]
APP_ROOT = PROJECT_ROOT / "APP"
if not (APP_ROOT / "execute_ARTDECO.py").is_file():
    APP_ROOT = PROJECT_ROOT
MODULE_SPEC = importlib.util.spec_from_file_location(
    "execute_artdeco_regression", APP_ROOT / "execute_ARTDECO.py")
runner = importlib.util.module_from_spec(MODULE_SPEC)
MODULE_SPEC.loader.exec_module(runner)


class ExecuteArtdecoTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="artdeco_runner_test_")
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.workdir = self.root / "ARTDECO-1.2.0"
        self.workdir.mkdir()
        self.config = self.root / "INPUTS/CLD/LW/LW_2025021112/config"
        self.config.mkdir(parents=True)
        self.output = self.workdir / "out/CLD/LW/LW_2025021112"
        self.output.mkdir(parents=True)
        self.write_config()

    def write_config(self, **options):
        case = self.config.parent.relative_to(self.root / "INPUTS").as_posix()
        values = dict(Mode="kdis", RTE_solver="disort", With_particles=False,
                      With_atmosphere=False, Verbose=True, Output_format="ascii",
                      Log_file="logfile.txt",
                      Prefix_of_input_files=case, Output_directory=case)
        values.update(options)
        self.config.joinpath("main.py").write_text(
            "".join(f"{name} = {value!r}\n" for name, value in values.items()),
            encoding="utf-8")

    def write_result(self, name, columns=5, token="0.5"):
        path = self.output / f"ARTDECO_{name}.dat"
        path.write_text("# ARTDECO result\n# number of values\n1\n"
                        + " ".join(["1.0"] * (columns - 1) + [token]) + "\n",
                        encoding="utf-8")
        return path

    def write_kdis_results(self):
        for name, columns in (("Integrated_flux", 5), ("Kdis_bands_flux", 5),
                              ("Incoming_radiation_flux", 2), ("Warming_rate", 3),
                              ("Net_radiative_heating_rate", 3)):
            self.write_result(name, columns)

    def run_case(self, results, **options):
        self.write_config(**options)
        driver = self.workdir / "Artdeco.py"
        driver.write_text(textwrap.dedent("""\
            from pathlib import Path
            import runpy
            import sys
            Path("solver_started").write_text("yes")
            settings = runpy.run_path(str(Path(sys.argv[2]) / "main.py"))
            output = Path("out") / settings["Output_directory"]
            output.mkdir(parents=True, exist_ok=True)
            Path(settings["Log_file"]).write_text("Exit ARTDECO OK\\n")
            """) + f"results = {results!r}\n"
            + "for filename, data in results.items():\n"
            + "    (output / filename).write_text(data)\n", encoding="utf-8")
        with contextlib.ExitStack() as stack:
            stack.enter_context(mock.patch.object(runner, "ARTDECO_ROOT", self.workdir))
            stack.enter_context(mock.patch.object(runner, "ARTDECO_RUNNER", driver))
            stack.enter_context(mock.patch.object(runner, "ensure_reference_disort_py"))
            stack.enter_context(mock.patch.object(runner, "ensure_reference_surface_sw"))
            stack.enter_context(contextlib.redirect_stdout(io.StringIO()))
            runner.run_artdeco_for_case(self.config, "2025021112", self.config.parents[1].name)

    def use_scene(self, scene, band="LW"):
        case = Path(scene) / band / f"{band}_2025021112"
        self.config = self.root / "INPUTS" / case / "config"
        self.config.mkdir(parents=True, exist_ok=True)
        self.output = self.workdir / "out" / case
        self.output.mkdir(parents=True, exist_ok=True)

    def fake_mplnet(self):
        module = types.ModuleType("mplnet")
        module.get_mplnet_available_dates = mock.Mock(return_value={date(2025, 2, 11)})
        module.validate_local_mplnet_file = mock.Mock(return_value=self.root / "profile.nc4")
        return module

    def test_copied_module_same_timestamp_and_size_uses_new_case(self):
        inputs = self.workdir / "input"
        inputs.mkdir()
        module = inputs / "main.py"
        stamp = 1700000000
        child_env = os.environ.copy()
        child_env.pop("PYTHONDONTWRITEBYTECODE", None)

        def imported_case():
            return subprocess.check_output(
                [sys.executable, "-c", "import main; print(main.CASE)"],
                cwd=inputs, env=child_env, text=True).strip()

        module.write_text('CASE = "AER"\n')
        os.utime(module, (stamp, stamp))
        self.assertEqual(imported_case(), "AER")
        self.assertTrue(list(inputs.glob("__pycache__/main.*.pyc")))
        module.unlink()
        module.write_text('CASE = "CLD"\n')
        os.utime(module, (stamp, stamp))
        with contextlib.redirect_stdout(io.StringIO()):
            runner.clean_config_cache(self.workdir, self.config)
        self.assertEqual(imported_case(), "CLD")

    def test_all_configuration_caches_removed_and_engine_cache_preserved(self):
        self.config.joinpath("custom_solver.py").write_text("VALUE = 1\n")
        names = ("main", "kdis", "mono", "atmosphere", "geometrics", "surface",
                 "particles", "disort", "doad", "mcrad1d", "custom_solver")
        caches = []
        for directory in (self.workdir, self.workdir / "input"):
            cache_dir = directory / "__pycache__"
            cache_dir.mkdir(parents=True)
            for name in names:
                for path in (directory / f"{name}.pyc", directory / f"{name}.pyo",
                             cache_dir / f"{name}.cpython-312.pyc"):
                    path.write_bytes(b"old bytecode")
                    caches.append(path)
        engine_cache = self.workdir / "__pycache__/ArtdecoClass.cpython-312.pyc"
        engine_cache.write_bytes(b"engine bytecode")
        with contextlib.redirect_stdout(io.StringIO()):
            runner.clean_config_cache(self.workdir, self.config)
        self.assertTrue(engine_cache.is_file())
        self.assertTrue(all(not path.exists() for path in caches))

    def test_cache_is_cleaned_with_solver_none(self):
        cache = self.workdir / "input/__pycache__/main.cpython-312.pyc"
        cache.parent.mkdir(parents=True)
        cache.write_bytes(b"stale main")
        self.run_case({}, RTE_solver="none")
        self.assertFalse(cache.exists())

    def test_valid_kdis_results(self):
        self.write_kdis_results()
        runner.validate_case_outputs(self.config, self.output)

    def test_ascii_tables_are_checked_for_every_output_format(self):
        self.write_kdis_results()
        for output_format in ("ascii", "netcdf", "hdf5", "all"):
            with self.subTest(output_format=output_format):
                self.write_config(Output_format=output_format)
                runner.validate_case_outputs(self.config, self.output)

    def test_missing_required_kdis_result(self):
        self.write_kdis_results()
        self.output.joinpath("ARTDECO_Warming_rate.dat").unlink()
        with self.assertRaisesRegex(RuntimeError, "Warming_rate"):
            runner.validate_case_outputs(self.config, self.output)

    def test_mono_uses_flux_without_kdis_files(self):
        self.write_config(Mode="mono")
        self.write_result("Flux")
        runner.validate_case_outputs(self.config, self.output)

    def test_instrumental_filters_do_not_require_heating_results(self):
        self.config.joinpath("kdis.py").write_text('Instrumental_filters_list = ["parasol565"]\n')
        for name, columns in (("Incoming_radiation_flux", 2), ("Kdis_bands_flux", 5),
                              ("Integrated_flux_parasol565", 5)):
            self.write_result(name, columns)
        runner.validate_case_outputs(self.config, self.output)

    def test_requested_radiances_must_exist(self):
        self.write_config(Mode="mono")
        self.config.joinpath("disort.py").write_text(
            "Compute_radiance = True\nPrint_downward_radiance = True\n")
        self.write_result("Flux")
        with self.assertRaisesRegex(RuntimeError, "Upward_radiance"):
            runner.validate_case_outputs(self.config, self.output)
        self.write_result("Upward_radiance", 6)
        with self.assertRaisesRegex(RuntimeError, "Downward_radiance"):
            runner.validate_case_outputs(self.config, self.output)
        self.write_result("Downward_radiance", 6)
        runner.validate_case_outputs(self.config, self.output)

    def test_none_allows_no_new_output_tables(self):
        self.write_config(RTE_solver="none")
        runner.validate_case_outputs(self.config, self.output)

    def test_missing_output_directory(self):
        with self.assertRaisesRegex(RuntimeError, "directorio de resultados"):
            runner.validate_case_outputs(self.config, self.workdir / "out/missing")

    def test_nonfinite_numeric_values_fail_with_filename_and_line(self):
        for token in ("NaN", "-NaN", "+Inf", "-Infinity", "1e309", "1D309"):
            with self.subTest(token=token):
                path = self.write_result("Flux", token=token)
                with self.assertRaisesRegex(RuntimeError, r"ARTDECO_Flux.dat:4"):
                    runner.validate_ascii_output(path, 5)

    def test_fortran_overflow_field_fails(self):
        path = self.write_result("Flux", token="**********")
        with self.assertRaisesRegex(RuntimeError, "Desbordamiento"):
            runner.validate_ascii_output(path, 5)

    def test_comments_and_model_labels_are_not_numeric_errors(self):
        path = self.output / "ARTDECO_Betal_hg_example.dat"
        path.write_text("# NaN and Infinity in a descriptive comment\n"
                        "dm\nInfinity approximation 1\nmodel * approximation\n"
                        "0 1.0D+00 -2.0d-03 1.234567890+100\n")
        runner.validate_ascii_output(path)

    def test_header_only_table_is_rejected(self):
        path = self.output / "ARTDECO_Flux.dat"
        path.write_text("# number of wavelengths\n1\n# number of altitudes\n2\n")
        with self.assertRaisesRegex(RuntimeError, "filas de resultados"):
            runner.validate_ascii_output(path, 5)

    def test_archived_config_is_not_scanned_as_a_result(self):
        self.write_config(Mode="mono")
        self.write_result("Flux")
        archived = self.output / "config"
        archived.mkdir()
        archived.joinpath("optional.dat").write_text("1 NaN\n")
        runner.validate_case_outputs(self.config, self.output)

    def test_real_distributed_flux_format_is_accepted(self):
        path = APP_ROOT / ("ARTDECO-1.2.0/out/"
                               "kokhanovsky_rayleigh_disort/ARTDECO_Flux.dat")
        runner.validate_ascii_output(path, 5)

    def test_real_distributed_radiance_formats_are_accepted(self):
        directory = APP_ROOT / "ARTDECO-1.2.0/out/kokhanovsky_rayleigh_disort"
        for filename in ("ARTDECO_Upward_radiance.dat", "ARTDECO_Downward_radiance.dat"):
            with self.subTest(filename=filename):
                runner.validate_ascii_output(directory / filename, 6)

    def test_real_distributed_kdis_and_betal_formats_are_accepted(self):
        directory = APP_ROOT / "ARTDECO-1.2.0/out/kdis_opac+cirrus"
        # Incluye las etiquetas no comentadas de las dos tablas Betal.
        runner.validate_case_outputs(self.config, directory)

    def test_driver_successful_log_cannot_hide_nonfinite_results(self):
        with self.assertRaisesRegex(RuntimeError, "NaN/Inf"):
            self.run_case({"ARTDECO_Flux.dat": "0.35 100 1 NaN Inf\n"}, Mode="mono")

    def test_driver_successful_log_cannot_hide_missing_results(self):
        with self.assertRaisesRegex(RuntimeError, "resultado requerido"):
            self.run_case({}, Mode="mono")

    def test_driver_finite_results_are_successful(self):
        self.run_case({"ARTDECO_Flux.dat": "0.35 100 1 0.25 0.75\n"}, Mode="mono")

    def test_driver_real_flux_table_with_infinity_fails_despite_successful_log(self):
        path = APP_ROOT / ("ARTDECO-1.2.0/out/"
                               "kokhanovsky_rayleigh_disort/ARTDECO_Flux.dat")
        table = path.read_text().replace("0.500000000", "Infinity", 1)
        self.assertIn("Infinity", table)
        with self.assertRaisesRegex(RuntimeError, r"NaN/Inf.*ARTDECO_Flux.dat"):
            self.run_case({"ARTDECO_Flux.dat": table}, Mode="mono")
        self.assertEqual(self.workdir.joinpath("logfile.txt").read_text(), "Exit ARTDECO OK\n")

    def test_local_mplnet_calls_validator_without_public_lookup(self):
        local_file = self.root / "profile.nc4"
        local_file.write_bytes(b"file validated by fake MPLNET helper")
        for scene, band in (("AER", "SW"), ("AER", "LW"), ("GAC", "SW"), ("GAC", "LW")):
            with self.subTest(scene=scene, band=band):
                self.use_scene(scene, band)
                mplnet = self.fake_mplnet()
                with mock.patch.dict(sys.modules, {"mplnet": mplnet}), mock.patch.dict(
                        os.environ, {"ARTDECO_MPLNET_FILE": str(local_file)}):
                    self.run_case({"ARTDECO_Flux.dat": "0.35 100 1 0.25 0.75\n"}, Mode="mono")
                mplnet.validate_local_mplnet_file.assert_called_once_with(
                    str(local_file), date(2025, 2, 11))
                mplnet.get_mplnet_available_dates.assert_not_called()
                self.assertTrue(self.workdir.joinpath("solver_started").is_file())

    def test_invalid_local_mplnet_stops_before_solver_without_public_fallback(self):
        self.use_scene("AER")
        for error in (ValueError("Invalid local MPLNET"), FileNotFoundError("Missing local MPLNET")):
            with self.subTest(error=type(error).__name__):
                mplnet = self.fake_mplnet()
                mplnet.validate_local_mplnet_file.side_effect = error
                with mock.patch.dict(sys.modules, {"mplnet": mplnet}), mock.patch.dict(
                        os.environ, {"ARTDECO_MPLNET_FILE": "invalid.nc4"}):
                    with self.assertRaises(type(error)):
                        self.run_case({}, Mode="mono")
                mplnet.validate_local_mplnet_file.assert_called_once_with(
                    "invalid.nc4", date(2025, 2, 11))
                mplnet.get_mplnet_available_dates.assert_not_called()
                self.assertFalse(self.workdir.joinpath("solver_started").exists())

    def test_empty_local_mplnet_setting_stops_before_validator_and_solver(self):
        self.use_scene("GAC")
        for value in ("", " \t\n"):
            with self.subTest(value=repr(value)):
                mplnet = self.fake_mplnet()
                with mock.patch.dict(sys.modules, {"mplnet": mplnet}), mock.patch.dict(
                        os.environ, {"ARTDECO_MPLNET_FILE": value}):
                    with self.assertRaisesRegex(ValueError, "ARTDECO_MPLNET_FILE"):
                        self.run_case({}, Mode="mono")
                mplnet.validate_local_mplnet_file.assert_not_called()
                mplnet.get_mplnet_available_dates.assert_not_called()
                self.assertFalse(self.workdir.joinpath("solver_started").exists())

    def test_without_local_setting_public_mplnet_check_is_kept(self):
        for scene, band in (("AER", "SW"), ("AER", "LW"), ("GAC", "SW"), ("GAC", "LW")):
            with self.subTest(scene=scene, band=band):
                self.use_scene(scene, band)
                mplnet = self.fake_mplnet()
                with mock.patch.dict(sys.modules, {"mplnet": mplnet}), mock.patch.dict(os.environ):
                    os.environ.pop("ARTDECO_MPLNET_FILE", None)
                    self.run_case({"ARTDECO_Flux.dat": "0.35 100 1 0.25 0.75\n"}, Mode="mono")
                mplnet.get_mplnet_available_dates.assert_called_once_with(
                    site="Barcelona", version="V3", level="L1", product="AER", var="extinction")
                mplnet.validate_local_mplnet_file.assert_not_called()
                self.assertTrue(self.workdir.joinpath("solver_started").is_file())

    def test_public_mplnet_unavailable_stops_before_solver(self):
        self.use_scene("AER")
        mplnet = self.fake_mplnet()
        mplnet.get_mplnet_available_dates.return_value = set()
        with mock.patch.dict(sys.modules, {"mplnet": mplnet}), mock.patch.dict(os.environ):
            os.environ.pop("ARTDECO_MPLNET_FILE", None)
            with self.assertRaisesRegex(ValueError, "no tiene extinction disponible"):
                self.run_case({}, Mode="mono")
        mplnet.get_mplnet_available_dates.assert_called_once()
        mplnet.validate_local_mplnet_file.assert_not_called()
        self.assertFalse(self.workdir.joinpath("solver_started").exists())


if __name__ == "__main__":
    unittest.main()
