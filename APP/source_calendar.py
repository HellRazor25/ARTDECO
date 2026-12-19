"""Calendario de Barcelona a las 12 UTC. Un catálogo no es una observación validada."""
from calendar import monthrange
from dataclasses import dataclass
from datetime import date, datetime, timedelta
import os
from pathlib import Path
from urllib.parse import unquote
from xml.etree import ElementTree

from netCDF4 import Dataset, num2date
import numpy as np
import requests

from atmosphere_artdeco import STANDARD_PROFILE, read_standard_atmosphere, read_sounding_file
import cams
from mplnet import get_mplnet_available_dates, validate_local_mplnet_file
import noaa20
from preparation import cloud_input
from prop_rad_aer_artdeco import _aeronet_table, _download_aeronet_inversion, inversion_observations
from radiosoun import UPC_URL, sounding_name as upc_name
from surface_artdeco import albedo_observations, season_bounds

UPC = "Radiosondeo UPC"
CAMS = "Ozono CAMS"
CERES = "CERES / NOAA-20"
ALBEDO = "AERONET · albedo SW"
AER_SW = "AERONET · aerosol SW"
AER_LW = "AERONET · aerosol LW"
MPL = "MPLNET"
CLOUD = "Cirro observado"
OPT = "Óptica aerosol LW"
SOURCES = (UPC, CAMS, CERES, ALBEDO, AER_SW, AER_LW, MPL, CLOUD, OPT)
AERONET = (ALBEDO, AER_SW, AER_LW)


@dataclass(frozen=True)
class Entry:
    status: str
    detail: str
    product: str = ""


def month_days(year, month):
    return [date(year, month, day) for day in range(1, monthrange(year, month)[1] + 1)]


def sounding_name(day):
    return upc_name(datetime(day.year, day.month, day.day, 12))


def upc_calendar(days, login):
    response = requests.request(
        "PROPFIND", f"{UPC_URL}/{days[0].year}/", headers={"Depth": "1"},
        auth=login, timeout=(5, 15), allow_redirects=False,
    )
    if response.status_code == 404:
        return {}
    if response.status_code != 207:
        raise ValueError(f"UPC HTTP {response.status_code}")
    names = {Path(unquote(node.text or "")).name
             for node in ElementTree.fromstring(response.content).iter("{DAV:}href")}
    return {day: Entry("Catálogo", sounding_name(day)) for day in days if sounding_name(day) in names}


def ceres_calendar(days):
    params = {
        "collection_concept_id": noaa20.COLLECTION, "page_size": 2000,
        "temporal": f"{days[0]}T00:00:00Z,{days[-1]}T23:59:59Z",
        "bounding_box": "1.899,41.1,2.399,41.6",
    }
    response = requests.get(noaa20.CMR, params=params, timeout=(5, 20))
    response.raise_for_status()
    result = {}
    for item in response.json()["feed"]["entry"]:
        if not any(link.get("href", "").startswith(noaa20.HOST) and link["href"].endswith(".nc")
                   for link in item.get("links", [])):
            continue
        start = date.fromisoformat(item["time_start"][:10])
        end = date.fromisoformat((item.get("time_end") or item["time_start"])[:10])
        for day in days:
            if start <= day <= end:
                result[day] = Entry("Catálogo", f"NOAA20_{day:%Y%m%d}.nc · huellas por verificar")
    return result


def mpl_calendar(days, refresh):
    dates = get_mplnet_available_dates(start_date=days[0], end_date=days[-1], refresh=refresh)
    return {d: Entry("Catálogo", "Barcelona · extinción L1 por verificar") for d in dates}


def aeronet_table_days(table, source, days, remote=False):
    """La media estacional SW y la inversión de aerosol ±24 h no son intercambiables."""
    data = {key: {} for key in AERONET}
    noon = datetime.combine(days[0], datetime.min.time()).replace(hour=12)
    label = "AERONET ALM15" if remote else Path(source).name
    status = "En línea" if remote else "Local"
    try:
        times, _ = albedo_observations(table, source, *season_bounds(noon))
        if len(times):
            data[ALBEDO] = dict.fromkeys(days, Entry(status, f"Media estacional · {label}"))
    except (KeyError, ValueError, StopIteration):
        pass
    for key in (AER_SW, AER_LW):
        parsed = inversion_observations(table, noon, "Barcelona", key == AER_SW)
        if parsed is None:
            continue
        times = parsed[0][parsed[4]].to_numpy(dtype="datetime64[s]")
        if not len(times):
            continue
        for day in days:
            delta = abs(times - np.datetime64(day) - np.timedelta64(12, "h"))
            idx = delta.argmin()
            if delta[idx] <= np.timedelta64(24, "h"):
                data[key][day] = Entry(status, f"{str(times[idx])[:16].replace('T', ' ')} · {label}")
    return data


def online_aeronet(days):
    start, end = season_bounds(datetime.combine(days[0], datetime.min.time()))
    half = (end - start) / 2
    table, source = _download_aeronet_inversion(start + half, "Barcelona", half + timedelta(days=1))
    return aeronet_table_days(table, source, days, remote=True)


def local_ceres(folder, days):
    result = {}
    historical = folder / "NOAA20.nc"
    if historical.is_file():
        rows = noaa20.footprints(historical, days[0], len(days))
        for seconds in np.unique(np.floor(rows[:, 0] / 86400)):
            day = date(1970, 1, 1) + timedelta(days=int(seconds))
            result[day] = Entry("Local", historical.name)
    for day in days:
        daily = folder / f"NOAA20_{day:%Y%m%d}.nc"
        if daily.is_file():
            try:
                noaa20.nearest(daily, datetime(day.year, day.month, day.day, 12), 41.38, 2.11)
                result[day] = Entry("Local", daily.name)
            except (OSError, ValueError, KeyError, RuntimeError):
                result[day] = Entry("Inválido", daily.name)
    return result


def cams_calendar(days):
    kind = cams.product_type(days[0])
    if not kind:
        return {}
    entry = Entry("Catálogo", f"MONARCH {cams.TYPES[kind]} · 10 niveles · 12 UTC por verificar", kind)
    return dict.fromkeys(days, entry)


def prefer_local_cams(local, remote):
    return local.product in ("validated_reanalysis", remote.product)


def local_cams(file, days):
    if not file.is_file():
        return {}
    with Dataset(file) as nc:
        t = nc["time" if "time" in nc.variables else "valid_time"]
        if "go3" not in nc.variables:
            raise ValueError("CAMS sin ozono")
        times = num2date(t[:], t.units, calendar=getattr(t, "calendar", "standard"))
        return {date(v.year, v.month, v.day): Entry("Local", file.name)
                for v in times if (v.year, v.month) == (days[0].year, days[0].month)
                and (v.hour, v.minute, v.second) == (12, 0, 0)}


def local_calendar(inputs, days):
    folder = inputs / "resources"
    data = {key: {} for key in SOURCES}
    errors = set()
    try:
        read_standard_atmosphere(inputs)
    except (OSError, ValueError):
        errors.add(STANDARD_PROFILE)
    for key, read in (
        (CERES, lambda: local_ceres(folder, days)),
        (CAMS, lambda: local_cams(Path(os.getenv("ARTDECO_CAMS_FILE", folder / "CAMS_O3.nc")), days)),
    ):
        try:
            data[key] = read()
        except (OSError, RuntimeError, KeyError, ValueError, IndexError):
            errors.add(key)
    if not os.getenv("ARTDECO_CAMS_FILE"):
        for kind in cams.TYPES:
            path = cams.cache_file(inputs, days[0], kind)
            if path.is_file():
                try:
                    cams.read_cache(path, days[0], kind)
                    data[CAMS] = dict.fromkeys(days, Entry("Local", path.name, kind))
                except (OSError, KeyError, TypeError, ValueError):
                    data[CAMS] = dict.fromkeys(days, Entry("Inválido", path.name, kind))
                break
    explicit = os.getenv("ARTDECO_AERONET_FILE")
    for file in ([Path(explicit)] if explicit else sorted(folder.glob("*AERONET_INVERSION_L15*"))):
        try:
            table = _aeronet_table(file.read_text(encoding="utf-8-sig"), file)
            for key, observations in aeronet_table_days(table, file, days).items():
                for day, entry in observations.items():
                    data[key].setdefault(day, entry)
        except (OSError, ValueError, KeyError):
            errors.update(AERONET)
    optics = Path(os.getenv("ARTDECO_AEROSOL_LW", folder / "opt_aerosol_lw.dat"))
    if optics.is_file() and optics.stat().st_size:
        data[OPT] = dict.fromkeys(days, Entry("Local", optics.name))
    for day in days:
        stamp = day.strftime("%Y%m%d12")
        soundings = sorted((folder / "Radiosoundings").glob(sounding_name(day) + "*"))
        if soundings:
            try:
                read_sounding_file(soundings[0])
                data[UPC][day] = Entry("Local", soundings[0].name)
            except (OSError, ValueError, IndexError):
                data[UPC][day] = Entry("Inválido", soundings[0].name)
        cloud = Path(os.getenv("ARTDECO_CLOUD_FILE", folder / f"cloud_{stamp}.json"))
        if cloud.is_file():
            try:
                meta, _ = cloud_input(cloud, stamp)
                suffix = " · reconstrucción CGD" if meta.get("reconstruction") else ""
                data[CLOUD][day] = Entry("Local", cloud.name + suffix)
            except (ValueError, KeyError, TypeError, OSError):
                data[CLOUD][day] = Entry("Inválido", cloud.name)
        explicit = os.getenv("ARTDECO_MPLNET_FILE")
        files = [Path(explicit)] if explicit else sorted(folder.glob(f"*/MPLNET_V3_L1_AER_{stamp[:8]}_*Barcelona.nc*"))
        for file in files:
            try:
                validate_local_mplnet_file(file, day)
                data[MPL][day] = Entry("Local", file.name)
                break
            except (OSError, ValueError, RuntimeError):
                if explicit:
                    data[MPL][day] = Entry("Inválido", file.name)
    return data, errors


def legend(day, data, pending, errors, upc, ceres):
    """Resolución prevista; la preparación sustituye las previsiones por procedencia real."""
    result = {}
    for key in SOURCES:
        if day in data.get(key, {}):
            result[key] = data[key][day]
        elif key in pending:
            result[key] = Entry("Consultando", "Pendiente de consulta")
        elif key in errors:
            result[key] = Entry("Sin verificar", "Consulta fallida · reintentar")
        else:
            result[key] = Entry("Sin datos", "Sin sustituto para este caso")
    standard = Entry("Respaldo", STANDARD_PROFILE) if STANDARD_PROFILE not in errors else Entry("Falta", STANDARD_PROFILE)
    if result[UPC].status == "Inválido":
        result[UPC] = Entry(standard.status, standard.detail + " · sondeo inválido")
    elif result[UPC].status == "Sin verificar":
        result[UPC] = Entry("Sin verificar", "Si el sondeo falla: " + standard.detail)
    elif result[UPC].status == "Sin datos":
        result[UPC] = Entry(standard.status, standard.detail + ("" if upc else " · sin sesión UPC"))
    ozone = result[CAMS]
    if ozone.product:
        if ozone.status == "Catálogo" and not cams.access_key():
            result[CAMS] = Entry(standard.status, f"{standard.detail} · {ozone.detail} · sin sesión CAMS")
        elif ozone.status != "Inválido":
            result[CAMS] = Entry(ozone.status, f"{ozone.detail} · >5 km: {STANDARD_PROFILE}")
    elif ozone.status == "Local" and result[UPC].status in ("Respaldo", "Falta"):
        result[CAMS] = Entry(standard.status, standard.detail + " · el CAMS de presión requiere sondeo")
    elif ozone.status == "Sin datos":
        result[CAMS] = standard
    if not ceres and result[CERES].status not in ("Local", "Consultando", "Inválido"):
        hint = {"Catálogo": "Catálogo · ", "Sin verificar": "Sin verificar · "}.get(result[CERES].status, "")
        result[CERES] = Entry("Respaldo", hint + "surface.py · 301,15 K / LW 0,0157")
    return result
