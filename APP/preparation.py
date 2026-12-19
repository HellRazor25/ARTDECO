"""Prepare independent Barcelona cases without importing Tk."""

import os
import json
import shutil
import warnings
from pathlib import Path
from execute_ARTDECO import requirements, inventory, digest, save, check

CGD_LIMITS = {"SW": (0.2, 4.0), "LW": (4.0, 50.0)}


def cloud_input(file, stamp):
    import numpy as np

    if not file.is_file():
        raise FileNotFoundError(
            f"Se necesita un perfil de cirro observado: {file} (ARTDECO_CLOUD_FILE)"
        )
    data = json.loads(file.read_text(encoding="utf-8"))
    check(
        data["kind"] == "observed"
        and data["stamp_utc"] == stamp
        and data["coordinates"] == [41.38, 2.11]
        and data["provider"].strip(),
        "Procedencia, lugar o fecha de nube invalidos",
    )
    z, t, e = [
        np.asarray(data[k], dtype=float)
        for k in ("height_km", "temperature_K", "extinction_m_inverse")
    ]
    base, top = data["base_km"], data["top_km"]
    check(
        z.ndim == 1
        and z.shape == t.shape == e.shape
        and len(z) >= 2
        and np.isfinite([z, t, e]).all()
        and np.all(np.diff(z) > 0)
        and 0 <= base < top
        and z[0] <= base < top <= z[-1]
        and np.all(t > 0)
        and np.all(e >= 0)
        and np.any((z >= base) & (z <= top) & (e > 0)),
        "Perfil de cirro invalido",
    )
    return data, ((base, top), z, t, e)


def generate(inputs, cfg, date, code, spec, report):
    import cams
    from atmosphere_artdeco import atmosphere_artdeco, use_standard_atmosphere
    from main_kdis_disort_artdeco import main_kdis_disort_artdeco
    from surface_artdeco import surface_artdeco
    from geometrics_artdeco import geometrics_artdeco
    from particles_artdeco import particles_artdeco
    from prop_rad_aer_artdeco import prop_rad_aer_artdeco

    rules = requirements(code, spec)
    stamp = date.strftime("%Y%m%d%H")
    root = cfg.parents[3]
    sources = report["sources"]
    sources.update(
        case=cfg.parent.relative_to(root).as_posix(),
        coordinates=report["coordinates"],
        cloud={"status": "NOT_REQUIRED"},
        aerosol={"status": "NOT_REQUIRED"},
    )
    cld, aer, sw = rules["cloud"], rules["aerosol"], rules["albedo"]
    flags = cld, aer, sw, not sw
    limits = CGD_LIMITS[spec]
    cloud = [None] * 4
    aerosol = [None] * 2
    if cld:
        from prop_rad_cirrus_artdeco import prop_rad_cirrus_artdeco

        file = Path(
            os.getenv(
                "ARTDECO_CLOUD_FILE", str(inputs / "resources" / f"cloud_{stamp}.json")
            )
        )
        sources["cloud"] = {"status": "NO_DATA", "source": str(file)}
        if file.is_file():
            sources["cloud"]["status"]="INVALID_DATA"
        data, args = cloud_input(file, stamp)
        sources["cloud"] = dict(
            data, status="AVAILABLE", source=str(file), sha256=digest(file)
        )

    root.mkdir(exist_ok=True, parents=True)
    shutil.copytree(
        inputs / "templates",
        root / "templates",
        ignore=shutil.ignore_patterns("__pycache__"),
    )
    resources = root / "resources"
    resources.mkdir()
    from noaa20 import resource

    from earthdata_credentials import enabled

    noaa_file = resource(inputs / "resources", date)
    if noaa_file.is_file():
        shutil.copy2(noaa_file, resources / "NOAA20.nc")
    regional = cams.resolve(inputs, date)
    if regional:
        monthly, kind = regional
        shutil.copy2(monthly, resources / monthly.name)
    for file in sorted((inputs / "resources").iterdir()):
        if file.is_file() and (
            file.suffix in (".txt", ".dat")
            or (not regional and file.name == "CAMS_O3.nc")
            or (sw or aer)
            and "AERONET_INVERSION_L15" in file.name
        ):
            shutil.copy2(file, resources / file.name)
    if os.getenv("ARTDECO_CAMS_FILE"):
        cams = Path(os.environ["ARTDECO_CAMS_FILE"])
        shutil.copy2(cams, resources / "CAMS_O3.nc")
        sources["CAMS"] = dict(path=str(cams), sha256=digest(cams))
    from atmosphere_artdeco import ConvertDate2String

    from radiosoun import sounding_name

    _, _, hour, adjusted = ConvertDate2String(date)
    for file in sorted(
        (inputs / "resources/Radiosoundings").glob(
            sounding_name(adjusted.replace(hour=int(hour))) + "*"
        )
    ):
        (resources / "Radiosoundings").mkdir(exist_ok=True)
        shutil.copy2(file, resources / "Radiosoundings" / file.name)
    if cld:
        cloud = [args[0], *prop_rad_cirrus_artdeco(root, *args)[:3]]
    if cld or (aer and sw):
        shutil.copy2(inputs / "opt_X.dat", root / "opt_X.dat")
    with warnings.catch_warnings(record=True) as captured:
        warnings.simplefilter("always")
        try:
            main_kdis_disort_artdeco(root, *limits, date, *flags)
            print("[ATMÓSFERA] Preparando el perfil vertical de Barcelona.", flush=True)
            sources["atmosphere"] = atmosphere_artdeco(
                str(root), date, *flags, *report["coordinates"]
            )
            atm = sources["atmosphere"]
            profile = cfg / f"atm_{stamp}_{spec.lower()}_ppmv.dat"
            if atm["kind"] == "sounding":
                import numpy as np

                values = np.loadtxt(profile, skiprows=10)
                if not (
                    np.all(np.diff(values[:, 0]) < 0)
                    and np.all(np.diff(values[:, 1]) > 0)
                ):
                    rejected = root / "rejected"
                    rejected.mkdir()
                    profile.replace(rejected / profile.name)
                    sources.setdefault("discarded", []).append(
                        dict(
                            atm,
                            sha256=digest(rejected / profile.name),
                            reason="INVALID_DATA: presion no monotona en el perfil generado",
                        )
                    )
                    atm = use_standard_atmosphere(
                        root, cfg, "Perfil generado con presion no monotona"
                    )
                    sources["atmosphere"] = atm
            if regional:
                cached = resources / monthly.name
                meta = cams.apply_ozone(root, profile, cached, date, kind)
                sources["CAMS"] = dict(meta, status="AVAILABLE", sha256=digest(cached))
                atm["ozone"] = monthly.name
                print(f"[CAMS] {monthly.name}: 0–5000 m; por encima, {meta['above_5000_m']}.", flush=True)
            atm["status"] = (
                "FALLBACK_USED" if atm["kind"] == "standard" else "AVAILABLE"
            )
            atm["sha256"] = digest(Path(atm["source"]))
            sources["surface"] = {
                "status": "UNAVAILABLE",
                "required": "AERONET" if sw else "NOAA20 or CGD",
            }
            print(f"[ATMÓSFERA] Perfil seleccionado: {atm['kind']}.", flush=True)
            print("[SUPERFICIE] " + ("Generando albedo espectral SW con AERONET." if sw
                  else "Calculando el albedo LW como 1 menos la emisividad."), flush=True)
            sources["surface"] = surface_artdeco(
                str(root), *limits, date, *flags, *report["coordinates"],
                noaa_file=resources / "NOAA20.nc",
            )
            if sw:
                surface = sources["surface"]["AERONET_surface"]
                if not surface["source"].startswith("https://"):
                    surface["sha256"] = digest(Path(surface["source"]))
                    surface["offset_seconds"] = [
                        (date.fromisoformat(t) - date).total_seconds()
                        for t in surface["observations_utc"]
                    ]
            noaa = sources["surface"]["NOAA20"]
            noaa["original_file"] = noaa_file.name
            if not noaa["observed_utc"] and enabled():
                raise ValueError(noaa["reason"])
            if noaa["observed_utc"]:
                noaa["offset_seconds"] = (
                    date.fromisoformat(noaa["observed_utc"]) - date
                ).total_seconds()
                print(f"[NOAA-20] {noaa_file.name}: observación {noaa['observed_utc']} UTC "
                      f"({noaa['offset_seconds']/60:+.1f} min); temperatura {noaa['temperature_K']:.4f} K, "
                      f"emisividad {noaa['emissivity']:.6f}, albedo LW {1-noaa['emissivity']:.6f}.", flush=True)
            else:
                print(f"[RESPALDO] {noaa['reason']}. Se usan 301.15 K y albedo LW 0.0157. "
                      "Para descargar datos, usa Acceso CERES o configura la cuenta Earthdata en la consola.", flush=True)
            geometrics_artdeco(str(root), date, *flags, *report["coordinates"])
            if aer:
                print("[AEROSOLES] Preparando propiedades ópticas y perfil vertical.", flush=True)
                sources["aerosol"] = {"status": "UNAVAILABLE"}
                local = os.getenv("ARTDECO_MPLNET_FILE")
                absent = os.getenv("ARTDECO_MPLNET_ABSENCE")
                if not local and not absent:
                    from mplnet import validate_local_mplnet_file

                    for candidate in sorted(
                        (inputs / "resources").glob(
                            f"*/MPLNET_V3_L1_AER_{stamp[:8]}_*Barcelona.nc*"
                        )
                    ):
                        try:
                            local = validate_local_mplnet_file(candidate, date)
                            break
                        except (OSError, ValueError) as exc:
                            sources.setdefault("discarded", []).append(str(exc))
                if local:
                    from mplnet import validate_local_mplnet_file

                    local = validate_local_mplnet_file(local, date)
                if absent and not local:
                    from cgd_pbl import uniform_profile
                    prof, spectrum, meta = uniform_profile(
                        root, date, sw, json.loads(Path(absent).read_bytes()), os.getenv("ARTDECO_AERONET_FILE")
                    )
                else:
                    prof, spectrum, meta = prop_rad_aer_artdeco(
                        root,
                        date,
                        return_metadata=True,
                        include_sw_optics=sw,
                        mplnet_file=local,
                        cgd_daytime=os.environ.get("ARTDECO_CGD_DAYTIME")=="1",
                        aeronet_file=os.getenv("ARTDECO_AERONET_FILE"),
                    )
                if meta.get("profile_fallback"):
                    report["fallbacks"].append("MPLNET CGD: " + meta["profile_fallback"])
                sources["aerosol"] = dict(meta, status="FALLBACK_USED" if meta.get("profile_fallback") else "AVAILABLE")
                for key in ("mplnet_file", "aeronet_file"):
                    if meta.get(key) and not str(meta[key]).startswith("https://"):
                        sources["aerosol"][key + "_sha256"] = digest(Path(meta[key]))
                aerosol = [prof, spectrum]
            particles_artdeco(
                root,
                date,
                *flags,
                cloud,
                aerosol,
                aerosol_lw_file=os.getenv("ARTDECO_AEROSOL_LW")
                if aer and not sw
                else None,
            )
        except (OSError, ValueError, RuntimeError) as exc:
            for source in sources.values():
                if isinstance(source, dict) and source.get("status") == "UNAVAILABLE":
                    source["reason"] = str(exc)
                    if isinstance(exc, ValueError):
                        source["status"] = "INVALID_DATA"
                    if isinstance(exc, FileNotFoundError) or "NO_DATA" in str(exc):
                        source["status"] = "NO_DATA"
            raise
        finally:
            report["warnings"] = [str(w.message) for w in captured]
    sources["files"] = {}
    for name, file in (
        ("albedo", sources["surface"].get("AERONET_surface", {}).get("source")),
        ("aerosol", sources["aerosol"].get("aeronet_file")),
        ("lidar", sources["aerosol"].get("mplnet_file")),
        ("profile", sources["atmosphere"].get("source")),
    ):
        if file and Path(file).is_file():
            source = Path(file)
            if not source.resolve().is_relative_to(root.resolve()):
                target = root / "observations" / name / source.name
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(source, target)
            else:
                target = source
            sources["files"][name] = dict(
                path=target.relative_to(root).as_posix(), sha256=digest(target)
            )
    sources["warnings"] = report["warnings"]
    sources["inputs"] = inventory(cfg)
    sources["resources"] = inventory(root / "resources")
    sources["templates"] = inventory(root / "templates")
    save(cfg / "sources.json", sources)
