"""Headless CGD campaign. Run under Linux/Docker, not from Tk."""

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import signal
import subprocess
import sys
import threading
import uuid

from cgd_physics import APP, RANGES, sha, sza_computation
from cgd_report import SCENES, BANDS, load, save, evaluate, publish
from cgd_catalog import (
    RES,
    candidates,
    inputs,
    selected_hashes,
    archive_daily,
    cloud_archive,
)


def fingerprint(version, scene, band, stamp, env):
    from earthdata_credentials import enabled

    data = dict(
        version=version,
        scene=scene,
        band=band,
        stamp=stamp,
        limits=RANGES[band],
        daytime=env.get("ARTDECO_CGD_DAYTIME"),
        files=selected_hashes(stamp, env),
        upc=bool(os.getenv("ARTDECO_UPC_USER") and os.getenv("ARTDECO_UPC_PASSWORD")),
        earthdata_enabled=enabled(),
    )
    return hashlib.sha256(json.dumps(data, sort_keys=True).encode()).hexdigest()


def code_version():
    engine = APP / "ARTDECO-1.2.0"
    files = [
        *APP.glob("*.py"),
        *Path(__file__).parent.glob("*.py"),
        engine / "src/artdeco",
        engine / "Artdeco.py",
        APP / "INPUTS/opt_X.dat",
        *RES.glob("*.txt"),
        *RES.glob("*.dat"),
        RES / "NOAA20.nc",
        RES / "CAMS_O3.nc",
        *RES.glob("*AERONET_INVERSION_L15*"),
    ]
    for folder in (engine / "lib", engine / "config", APP / "INPUTS/templates"):
        files.extend(folder.rglob("*"))
    h = hashlib.sha256()
    for f in sorted(files):
        if f.is_file() and f.suffix != ".pyc" and f.name not in {"earthdata_local.py", "ceres_login.py"}:
            h.update(str(f).encode() + b"\0" + sha(f).encode())
    return h.hexdigest()


def positive(v):
    if int(v) < 1:
        raise argparse.ArgumentTypeError("se requiere un entero positivo")
    return int(v)


def arguments(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--years", nargs="+", default=list(map(str, range(2022, 2027))))
    p.add_argument("--scenes", nargs="+", choices=SCENES, default=SCENES)
    p.add_argument("--bands", nargs="+", choices=BANDS, default=BANDS)
    p.add_argument("--dates", nargs="+", help="Restringir a YYYYMMDD12 UTC")
    p.add_argument(
        "--days", type=positive, default=5, help="mínimo por combinación y año"
    )
    p.add_argument(
        "--attempts",
        type=positive,
        default=12,
        help="máximo de fechas por combinación y año",
    )
    p.add_argument("--workers", type=positive, default=2)
    p.add_argument("--timeout", type=positive, default=7200, help="segundos por motor")
    p.add_argument("--out", type=Path, default=APP / "OUTPUTS/validation")
    p.add_argument("--sources", type=Path)
    p.add_argument("--resume", action="store_true")
    p.add_argument(
        "--cams",
        action="store_true",
        help="Consultar EAC4 a las 12 UTC cuando haya sondeo local o acceso UPC",
    )
    p.add_argument(
        "--reconstruct-clouds",
        action="store_true",
        help="ensayo separado: CGD data754 + temperatura IGRA",
    )
    a = p.parse_args(argv)
    a.out = a.out.resolve()
    a.sources = (a.sources or a.out / "sources").resolve()
    for k in ("years", "scenes", "bands"):
        setattr(a, k, list(dict.fromkeys(getattr(a, k))))
    if not all(re.fullmatch(r"[1-9]\d{3}", y) for y in a.years):
        p.error("año no válido")
    for t in a.dates or []:
        try:
            datetime.strptime(t, "%Y%m%d%H")
        except ValueError:
            p.error("fecha UTC no válida: " + t)
        if len(t) != 10 or t[8:] != "12" or t[:4] not in a.years:
            p.error("fechas a las 12 UTC de los años solicitados")
    return a


class Campaign:
    def __init__(self, a):
        self.a = a
        for d in (a.out / "jobs", a.out / "acquisition_failures", a.sources):
            d.mkdir(parents=True, exist_ok=True)
        self.version = code_version()
        # HDF5/netCDF4 must not execute concurrently in one interpreter.
        self.lock = threading.RLock()
        self.dates = defaultdict(threading.Lock)
        self.stop = threading.Event()
        self.running = set()
        self.rows = {}
        self.cache = {}
        self.cams_checked = set()
        for f in sorted((a.out / "jobs").glob("*.json")):
            try:
                job = load(f)
            except (OSError, ValueError) as exc:
                print("Índice de reanudación ilegible:", f, exc, flush=True)
                continue
            if (
                job.get("manifest")
                and job.get("status") == "PASS"
                and job.get("exit_code") == 0
            ):
                self.cache[job.get("fingerprint")] = job
        # History survives both a clean restart and a crash before publishing.
        for f in sorted((a.out / "acquisition_failures").glob("*.json")):
            row = load(f)
            self.rows[row["id"]] = row
        for f in sorted(a.out.glob("*/*/runs/*/*/run_manifest.json")):
            row = evaluate(f, a.out, a.sources)
            row["superseded"] = True
            self.rows[row["id"]] = row

    def publish(self):
        a = self.a
        selected = [
            r
            for r in self.rows.values()
            if r["scene"] in a.scenes and r["band"] in a.bands and r["year"] in a.years
        ]
        return publish(a.out, selected, a.years, a.days, a.scenes, a.bands)

    def attempt(self, scene, band, stamp):
        a = self.a
        uid = uuid.uuid4().hex
        name = f"{scene}_{band}_{stamp}_{uid}"
        log = a.out / "jobs" / (name + ".log")
        job = log.with_suffix(".json")
        target = datetime.strptime(stamp, "%Y%m%d%H")
        rec = dict(
            id=uid,
            scene=scene,
            band=band,
            stamp=stamp,
            year=stamp[:4],
            combination=scene + "_" + band,
            code_sha256=self.version,
            coordinates=[41.38, 2.11],
            sza_degrees=sza_computation(target, 41.38, 2.11),
            status="INCOMPLETE",
            return_state="PENDING",
            artdeco="1.2.0",
            requested_range_um=RANGES[band],
            started=datetime.now(timezone.utc).isoformat(),
            fallbacks=[],
            errors=[],
            warnings=[],
            evidence_class="operational",
            log=log.relative_to(a.out).as_posix(),
        )
        failure = a.out / "acquisition_failures" / (uid + ".json")
        save(job, rec)
        path = None
        proc = None
        try:
            with self.lock:
                day = stamp[:8]
                if (
                    a.cams
                    and day not in self.cams_checked
                    and (
                        (RES / "Radiosoundings" / f"DORSBCNT0001_12{day}").exists()
                        or (
                            os.getenv("ARTDECO_UPC_USER")
                            and os.getenv("ARTDECO_UPC_PASSWORD")
                        )
                    )
                ):
                    self.cams_checked.add(day)
                    if not (a.sources / f"eac4_{day}.nc").is_file():
                        try:
                            subprocess.run(
                                [
                                    sys.executable,
                                    str(Path(__file__).with_name("probe_ads.py")),
                                    str(a.sources),
                                    day,
                                ],
                                timeout=300,
                                check=True,
                            )
                        except (
                            subprocess.TimeoutExpired,
                            subprocess.CalledProcessError,
                        ) as exc:
                            print(
                                "CAMS no disponible; se comprobará el perfil de referencia CGD:",
                                exc,
                                flush=True,
                            )
                selected = inputs(a.sources, scene, band, stamp, a.reconstruct_clouds)
                key = fingerprint(self.version, scene, band, stamp, selected)
                old = self.cache.get(key) if a.resume else None
                if old and old.get("run_id") in self.rows:
                    row = self.rows[old["run_id"]]
                    if (
                        row["status"] == "PASS"
                        and row["manifest_sha256"] == old.get("manifest_sha256")
                        and row["log_hashes"] == old.get("log_hashes")
                    ):
                        row["superseded"] = False
                        job.unlink()
                        print(scene, band, stamp, "REUTILIZADO", row["id"], flush=True)
                        self.publish()
                        return True
                rec.update(
                    fingerprint=key,
                    inputs=selected_hashes(stamp, selected),
                    return_state="PREPARING",
                )
                save(job, rec)
                env = dict(os.environ)
                for k in (
                    "AERONET_FILE",
                    "CAMS_FILE",
                    "MPLNET_FILE",
                    "MPLNET_ABSENCE",
                    "CLOUD_FILE",
                    "CGD_DAYTIME",
                    "AEROSOL_LW",
                ):
                    env.pop("ARTDECO_" + k, None)
                env.update(
                    selected,
                    ARTDECO_OUTPUTS_DIR=str(a.out),
                    ARTDECO_TIMEOUT=str(a.timeout),
                    ARTDECO_SHARE_TABLES="1",
                    OMP_NUM_THREADS="1",
                    OPENBLAS_NUM_THREADS="1",
                )
                if self.stop.is_set():
                    raise InterruptedError("Campaña interrumpida")
                folder = a.out / scene / band / "runs" / f"{band}_{stamp}"
                previous = set(folder.glob("*/run_manifest.json"))
                print(scene, band, stamp, "INICIO", flush=True)
                with log.open("wb") as stream:
                    proc = subprocess.Popen(
                        [
                            sys.executable,
                            "-u",
                            str(APP / "execute_ARTDECO.py"),
                            scene,
                            stamp,
                            band,
                        ],
                        cwd=APP,
                        env=env,
                        stdout=stream,
                        stderr=subprocess.STDOUT,
                        start_new_session=True,
                    )
                self.running.add(proc)
            try:
                rc = proc.wait()
            finally:
                with self.lock:
                    self.running.discard(proc)
            with self.lock:
                matches = re.findall(
                    r"^\S+: \w+ (.+run_manifest.json)$",
                    log.read_text(errors="replace"),
                    re.M,
                )
                fresh = set(folder.glob("*/run_manifest.json")) - previous
                path = (
                    Path(matches[-1])
                    if matches
                    else next(iter(fresh))
                    if len(fresh) == 1
                    else None
                )
                if path not in fresh:
                    raise RuntimeError(
                        "Sin manifiesto nuevo inequívoco; véase " + log.name
                    )
                row = evaluate(path, a.out, a.sources)
                if rc and row["status"] == "PASS":
                    row["status"] = "FAILED"
                    row["errors"].append(f"El controlador devolvió {rc}")
                archive_daily(a.sources, stamp)
                after = selected_hashes(stamp, selected)
                for source, before in rec["inputs"].items():
                    if before != after[source] and not (
                        source.startswith("NOAA20_") and before is None
                    ):
                        row["errors"].append(
                            f"El recurso {source} cambió durante la simulación"
                        )
                        row["status"] = "FAILED"
                rec["inputs"] = after
                rec.update(
                    status=row["status"],
                    return_state=row["return_state"],
                    run_id=row["id"],
                    fingerprint=fingerprint(self.version, scene, band, stamp, selected),
                    manifest=row["manifest"],
                    manifest_sha256=row["manifest_sha256"],
                    log_hashes=row["log_hashes"],
                    exit_code=rc,
                )
        except Exception as exc:
            rec["status"] = (
                "CANCELLED" if self.stop.is_set() else "FAILED" if proc else "BLOCKED"
            )
            rec["errors"].append(f"{type(exc).__name__}: {exc}")
            rec["manifest"] = failure.relative_to(a.out).as_posix()
            with log.open("a", encoding="utf8") as stream:
                print(rec["errors"][-1], file=stream)
            save(failure, rec)
            row = rec
        with self.lock:
            save(job, rec)
            self.rows[row["id"]] = row
            summary = self.publish()
            print(
                scene,
                band,
                stamp,
                row["status"],
                f"{summary['quota']}/{summary['required']}",
                *row["errors"],
                flush=True,
            )
        return row["status"] == "PASS"

    def series(self, pair):
        year, scene = pair
        a = self.a
        with self.lock:
            dates = (
                [s for s in a.dates if s[:4] == year]
                if a.dates
                else candidates(
                    a.sources, year, scene, a.attempts, a.reconstruct_clouds
                )
            )
        passed = {b: set() for b in a.bands}
        for stamp in list(dict.fromkeys(dates))[: a.attempts]:
            if self.stop.is_set() or all(len(d) >= a.days for d in passed.values()):
                break
            # One writer per day for the shared NOAA daily cache.
            with self.dates[stamp[:8]]:
                for band, days in passed.items():
                    if self.stop.is_set():
                        return
                    if (
                        stamp[:8] not in days
                        and len(days) < a.days
                        and self.attempt(scene, band, stamp)
                    ):
                        days.add(stamp[:8])

    def cancel(self, *_):
        self.stop.set()
        for proc in tuple(self.running):
            if proc.poll() is None:
                try:
                    proc.send_signal(signal.SIGINT)
                except ProcessLookupError:
                    pass

    def run(self):
        a = self.a
        if (
            a.reconstruct_clouds
            and set(a.scenes) & {"CLD", "GAC"}
            and "2022" in a.years
        ):
            try:
                cloud_archive(a.sources)
            except Exception as exc:
                print("Archivo parcial de cirros:", exc, flush=True)
        for sig in (signal.SIGINT, signal.SIGTERM):
            signal.signal(sig, self.cancel)
        with ThreadPoolExecutor(a.workers) as pool:
            jobs = [pool.submit(self.series, (y, c)) for c in a.scenes for y in a.years]
            for j in jobs:
                try:
                    j.result()
                except Exception as exc:
                    print("Error de serie:", exc, file=sys.stderr, flush=True)
        summary = self.publish()
        print(
            summary["global_status"],
            summary["quota"],
            "/",
            summary["required"],
            flush=True,
        )
        return (
            130 if self.stop.is_set() else int(summary["global_status"] != "VALIDATED")
        )


if __name__ == "__main__":
    sys.exit(Campaign(arguments()).run())
