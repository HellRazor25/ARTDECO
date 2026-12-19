"""Barcelona: discovery and observation selection, serial (netCDF/HDF5)."""

import hashlib
import os
from datetime import datetime, timedelta
from pathlib import Path
import shutil
import requests
from cgd_physics import APP, sha
from cgd_report import load, save, aeronet_url

RES = APP / "INPUTS/resources"
CLOUD_SCENES = ("CLD", "GAC")
AER_SCENES = ("AER", "GAC")


def seasonal(days, year, limit):
    pool = set(days)
    result = []
    months = (1, 4, 6, 8, 10, 2, 5, 7, 9, 11, 3, 12)
    while pool and len(result) < limit:
        mid = datetime(int(year), months[len(result) % 12], 16).date()
        day = min(pool, key=lambda d: (abs((mid - d).days), d))
        pool.remove(day)
        result.append(day.strftime("%Y%m%d12"))
    return result


def annual(src, year):
    from prop_rad_aer_artdeco import _aeronet_table, _download_aeronet_inversion

    f = src / f"{year}.json"
    if f.exists():
        meta = load(f)
        path = src / Path(meta["path"]).name
        if path.is_file() and (not meta.get("sha256") or meta["sha256"] == sha(path)):
            return _aeronet_table(path.read_text(encoding="utf-8-sig"), path), path
    os.environ["ARTDECO_CACHE"] = str(src)
    table, name = _download_aeronet_inversion(
        datetime(int(year), 7, 1), "Barcelona", timedelta(days=216)
    )
    path = Path(name)
    save(
        f,
        dict(path=str(path), url=aeronet_url(year), rows=len(table), sha256=sha(path)),
    )
    return table, path


def cloud_archive(src):
    """Acquire the original published files, never replace local observations."""
    from cgd_cirrus import derive

    folder = src / "CGD"
    folder.mkdir(exist_ok=True)
    metadata = src / "data754.json"
    if not metadata.is_file():
        res = requests.get(
            "https://dataverse.csuc.cat/api/datasets/:persistentId/",
            params={"persistentId": "doi:10.34810/data754"},
            timeout=(12, 45),
        )
        res.raise_for_status()
        save(metadata, res.json())
    for item in load(metadata)["data"]["latestVersion"]["files"]:
        data = item["dataFile"]
        name = data["filename"]
        if name not in (
            "dataset.mat",
            "b_par_z.mat",
            "lr_par_z.mat",
            "delta_par_z.mat",
            "README.txt",
        ):
            continue
        dest = folder / name
        if not dest.exists():
            res = requests.get(
                f"https://dataverse.csuc.cat/api/access/datafile/{int(data['id'])}?format=original",
                timeout=(15, 60),
            )
            res.raise_for_status()
            if hashlib.md5(res.content).hexdigest() != data["md5"]:
                raise ValueError(f"MD5 Dataverse: {name}")
            dest.write_bytes(res.content)
        if hashlib.md5(dest.read_bytes()).hexdigest() != data["md5"]:
            raise ValueError(f"MD5 local: {name}")
    dest = src / "SPM00008190-data.txt.zip"
    if not dest.is_file():
        res = requests.get(
            "https://www.ncei.noaa.gov/pub/data/igra/data/data-por/" + dest.name,
            timeout=(15, 90),
        )
        res.raise_for_status()
        tmp = dest.with_suffix(".part")
        tmp.write_bytes(res.content)
        import zipfile

        with zipfile.ZipFile(tmp) as z:
            if z.testzip():
                raise ValueError("ZIP IGRA corrupto")
        tmp.replace(dest)
    derive(src)


def candidates(src, year, scene, limit, reconstruct=False):
    """The discovery calendar is not a substitute for the V3 L1.5 product."""
    import pandas as pd
    import mplnet

    preferred = []
    if scene in CLOUD_SCENES:
        for folder in (RES, src / "cloud"):
            for p in sorted(folder.glob(f"cloud_{year}*12.json")):
                if reconstruct or not load(p).get("reconstruction"):
                    preferred.append(p.stem.split("_")[1])
    dates = src / f"dates{year}.json"
    if dates.is_file() and len(load(dates)) >= limit:
        more = load(dates)
    else:
        try:
            frame, _ = annual(src, year)
            d = pd.to_datetime(
                frame["Date(dd:mm:yyyy)"], format="%d:%m:%Y", errors="coerce"
            )
            pool = set(d[d.dt.year == int(year)].dt.date)
            calendar = src / "calendar.json"
            if not calendar.is_file():
                try:
                    cal = mplnet._calendar_dates(
                        mplnet._parameters(
                            "Barcelona", "V3", "L1", "AER", "extinction"
                        ),
                        True,
                    )
                    save(calendar, sorted(map(str, cal)))
                except Exception as exc:
                    print(
                        "Calendario de descubrimiento MPLNET no disponible:",
                        exc,
                        flush=True,
                    )
            cal = (
                {datetime.fromisoformat(x).date() for x in load(calendar)}
                if calendar.is_file()
                else set()
            )
            more = seasonal(pool & cal, year, limit) + seasonal(pool - cal, year, limit)
            if more:
                save(dates, more[:limit])
        except Exception as exc:
            print(f"{year} sin índice AERONET: {exc}", flush=True)
            more = load(dates) if dates.exists() else []
    # GAS LW does not require AERONET. Prefer real local soundings and
    # cached satellite passes over arbitrary calendar dates.
    if scene not in CLOUD_SCENES:
        preferred.extend(
            p.name[-8:] + "12"
            for p in sorted((RES / "Radiosoundings").glob(f"DORSBCNT0001_12{year}????"))
        )
    if not more:
        more = [
            p.stem[-8:] + "12"
            for folder in (RES, src / "noaa")
            for p in sorted(folder.glob(f"NOAA20_{year}????.nc"))
        ]
    if not more and not preferred:
        more = [
            datetime(int(year), m, 16).strftime("%Y%m%d12")
            for m in (1, 4, 6, 8, 10, 2, 5, 7, 9, 11, 3, 12)
        ]
    return list(dict.fromkeys(preferred + more))[:limit]


def inputs(src, scene, band, stamp, reconstruct):
    from check_lidar import probe
    from cgd_pbl import validate_absence
    from mplnet import validate_local_mplnet_file

    env = {}
    day = datetime.strptime(stamp, "%Y%m%d%H")
    if scene in CLOUD_SCENES:
        name = f"cloud_{stamp}.json"
        f = RES / name
        if not f.exists():
            f = src / "cloud" / name
        if not f.is_file() or (load(f).get("reconstruction") and not reconstruct):
            raise FileNotFoundError(
                f"Cirro CGD {stamp}: sin perfil observado de altura, temperatura y extinción. No se sustituye por CLD de MPLNET."
            )
        env["ARTDECO_CLOUD_FILE"] = str(f)
    if band == "SW" or scene in AER_SCENES:
        env["ARTDECO_AERONET_FILE"] = str(annual(src, stamp[:4])[1])
    if scene in AER_SCENES:
        f = src / f"L15{stamp}.json"
        meta = load(f) if f.exists() else {}

        def local():
            return src / "L15" / Path(meta.get("path", "")).name

        if not local().is_file() and meta.get("state") != "NO_DATA":
            meta = probe(src, stamp)
        if meta.get("state") == "NO_DATA":
            validate_absence(meta, stamp)
            env["ARTDECO_MPLNET_ABSENCE"] = str(f)
        elif local().is_file():
            if meta.get("sha256") and sha(local()) != meta["sha256"]:
                raise ValueError("Checksum MPLNET")
            validate_local_mplnet_file(local(), day)
            env.update(ARTDECO_MPLNET_FILE=str(local()), ARTDECO_CGD_DAYTIME="1")
        else:
            raise ValueError(
                "MPLNET L1.5: " + meta.get("error", "sin prueba de ausencia")
            )
    cams = src / f"eac4_{stamp[:8]}.nc"
    if cams.exists():
        env["ARTDECO_CAMS_FILE"] = str(cams)
    daily = RES / f"NOAA20_{stamp[:8]}.nc"
    cached = src / "noaa" / daily.name
    if not daily.exists() and cached.exists():
        from noaa20 import nearest

        nearest(cached, day, 41.38, 2.11)
        shutil.copyfile(cached, daily)
    return env


def selected_hashes(stamp, env):
    files = {k: Path(v) for k, v in env.items() if k.endswith(("_FILE", "_ABSENCE"))}
    for path in (
        RES / f"NOAA20_{stamp[:8]}.nc",
        RES / "Radiosoundings" / f"DORSBCNT0001_{stamp[8:]}{stamp[:8]}",
    ):
        files[path.name] = path
    return {k: sha(f) if f.is_file() else None for k, f in files.items()}


def archive_daily(src, stamp):
    daily = RES / f"NOAA20_{stamp[:8]}.nc"
    if daily.is_file():
        cached = src / "noaa" / daily.name
        cached.parent.mkdir(exist_ok=True)
        if not cached.exists():
            shutil.copyfile(daily, cached)
