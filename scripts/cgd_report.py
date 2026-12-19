"""Build a portable evidence ledger from fresh UUID archives, never from stdout alone."""

import argparse, csv, json, os, tempfile, re
from collections import Counter
from datetime import datetime, timedelta
from pathlib import Path
from urllib.parse import urlencode
from cgd_physics import audit, sha, sza_computation, RANGES

SCENES = ["GAS", "AER", "CLD", "GAC"]
BANDS = ["SW", "LW"]
SOURCES = {
    "AERONET": "https://aeronet.gsfc.nasa.gov/cgi-bin/print_web_data_inv_v3",
    "MPLNET": "https://mplnet.gsfc.nasa.gov/download",
    "UPC": "https://drive.tsc.upc.edu/remote.php/webdav/Lidar/upclidar_Data/Radiosoundings",
    "CAMS": "https://ads.atmosphere.copernicus.eu/datasets/cams-global-reanalysis-eac4",
    "CERES": "https://cmr.earthdata.nasa.gov/search/granules.json",
    "CGD": "https://doi.org/10.34810/data754",
}


def load(path):
    return json.loads(path.read_bytes())


def save(p, obj):
    p.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        "w", encoding="utf8", dir=p.parent, delete=False
    ) as f:
        json.dump(obj, f, ensure_ascii=False, indent=2, allow_nan=False)
    os.replace(f.name, p)


def aeronet_url(year):
    date = datetime(int(year), 7, 1)
    a, b = date - timedelta(days=216), date + timedelta(days=216)
    return (
        SOURCES["AERONET"]
        + "?"
        + urlencode(
            dict(
                site="Barcelona",
                year=a.year,
                month=a.month,
                day=a.day,
                year2=b.year,
                month2=b.month,
                day2=b.day,
                product="ALL",
                AVG=10,
                ALM15=1,
                if_no_html=1,
            )
        )
    )


def provenance(root, folder, m, stamp, srcdir=None):
    """Include actual files, not just listings. Historical URLs are not invented."""
    from netCDF4 import Dataset

    info = m.get("sources", {})
    links = {}
    catalog_root = srcdir or root / "sources"
    inputs = folder / "inputs"
    file = inputs / "resources/NOAA20.nc"
    if file.exists():
        with Dataset(file) as nc:
            raw = getattr(nc, "source", "")
            links["CERES"] = dict(
                product="SSF NOAA20-FM6-VIIRS",
                collection=getattr(nc, "collection", None),
                urls=[x for x in raw.splitlines() if x.startswith("https://")]
                or ["https://ceres.larc.nasa.gov/data/"],
                historical_subset=not hasattr(nc, "collection"),
                sha256=sha(file),
            )
    aer = info.get("aerosol", {})
    surf = info.get("surface", {})
    if surf.get("AERONET_surface") or aer.get("aeronet_file"):
        f = catalog_root / f"{stamp[:4]}.json"
        catalog = Path(load(f)["path"]).name if f.is_file() else None
        files = [
            Path(v["path"]).name
            for k, v in info.get("files", {}).items()
            if k in ("albedo", "aerosol")
        ]
        links["AERONET"] = dict(
            version="V3 ALM15 ALL",
            url=aeronet_url(stamp[:4])
            if catalog and catalog in files
            else SOURCES["AERONET"],
            files=files,
        )
    if "mplnet_absence" in aer:
        links["MPLNET"] = aer["mplnet_absence"]
    elif aer.get("mplnet_file"):
        key = "L15" if "_L15_" in aer["mplnet_file"] else "lidar"
        f = catalog_root / f"{key}{stamp}.json"
        links["MPLNET"] = dict(
            product="V3 " + key + " AER",
            url=load(f).get("url", SOURCES["MPLNET"])
            if f.exists()
            else SOURCES["MPLNET"],
        )
    if info.get("atmosphere"):
        links["UPC"] = dict(
            url=f"{SOURCES['UPC']}/{stamp[:4]}/DORSBCNT0001_{stamp[8:]}{stamp[:8]}",
            state=info["atmosphere"].get("status"),
            reason=info["atmosphere"].get("reason"),
        )
    if info.get("CAMS"):
        dataset = info["CAMS"].get("dataset")
        url = "https://ads.atmosphere.copernicus.eu/datasets/" + dataset if dataset else SOURCES["CAMS"]
        links["CAMS"] = dict(url=url, **info["CAMS"])
    if info.get("cloud", {}).get("kind") == "observed":
        cloud = info["cloud"]
        links["cloud"] = dict(
            provider=cloud["provider"],
            url=cloud.get("source"),
            temperature=cloud.get("temperature_source"),
            sha256=cloud["sha256"],
        )
    return links


def evaluate(path, root, srcdir=None):
    try:
        return evaluate_manifest(path, root, srcdir)
    except (
        OSError,
        ValueError,
        TypeError,
        KeyError,
        AttributeError,
        IndexError,
    ) as exc:
        # A corrupt UUID should not prevent auditing other dates and bands.
        scene, band = path.parents[4].name, path.parents[3].name
        stamp = path.parents[1].name.split("_")[-1]
        return dict(
            id=path.parent.name,
            scene=scene,
            band=band,
            stamp=stamp,
            year=stamp[:4],
            combination=scene + "_" + band,
            status="FAILED",
            return_state="UNREADABLE",
            manifest=path.relative_to(root).as_posix(),
            warnings=[],
            fallbacks=[],
            errors=[f"Manifiesto ilegible: {type(exc).__name__}: {exc}"],
            evidence_class="unverified",
        )


def evaluate_manifest(path, root, srcdir=None):
    m = load(path)
    stamp = datetime.fromisoformat(m["target_utc"].rstrip("Z")).strftime("%Y%m%d%H")
    key = m["scene"] + "_" + m["band"]
    r = dict(
        id=m["id"],
        scene=m["scene"],
        band=m["band"],
        stamp=stamp,
        year=stamp[:4],
        combination=key,
        manifest=path.relative_to(root).as_posix(),
        manifest_sha256=sha(path),
        solver=m.get("solver_sha256"),
        status=m["status"],
        return_state=m["status"],
        errors=list(m.get("errors", [])),
        fallbacks=m.get("fallbacks", []),
        warnings=m.get("warnings", []),
        requested_range_um=RANGES[m["band"]],
        coordinates=m["coordinates"],
        sza_degrees=sza_computation(
            datetime.strptime(stamp, "%Y%m%d%H"), *m["coordinates"]
        ),
        effective=m.get("parameters"),
        artdeco=m.get("artdeco"),
        code_sha256=m.get("code_sha256"),
        started=m.get("started"),
        replay=bool(m.get("replay_from")),
        source_details=m.get("sources", {}),
    )
    r["evidence_class"] = (
        "cloud_reconstruction"
        if r["source_details"].get("cloud", {}).get("reconstruction")
        else "operational"
    )
    if not m["status"].startswith("SUCCESS") and m["status"] not in (
        "FAILED",
        "BLOCKED",
        "CANCELLED",
    ):
        r["status"] = "INCOMPLETE"
    try:
        original = None
        if r["replay"]:
            match = re.search(r"/([a-f0-9]{32})/inputs/", m["replay_from"])
            if not match:
                raise ValueError("Replay sin UUID de referencia")
            original = path.parent.parent / match[1]
            source = load(original / "run_manifest.json")
            if (
                source["id"] != match[1]
                or source["inputs"] != m["inputs"]
                or source.get("replay_from")
                or not source["status"].startswith("SUCCESS")
            ):
                raise ValueError("Referencia o inputs de replay incoherentes")
            r["control"] = dict(
                original=source["id"],
                solver=source["solver_sha256"],
                identical={
                    f: source["results"][f] == m["results"].get(f)
                    for f in source["results"]
                    if f.startswith("ARTDECO_")
                },
            )
        r["source_links"] = provenance(root, original or path.parent, m, stamp, srcdir)
        if m["status"].startswith("SUCCESS"):
            r["physics"] = audit(
                path.parent, m, source_inputs=original / "inputs" if original else None
            )
            r["status"] = "REPLAY" if r["replay"] else "PASS"
    except Exception as e:
        r["errors"].append(f"{type(e).__name__}: {e}")
        if m["status"].startswith("SUCCESS"):
            r["status"] = "FAILED"
    r["log_hashes"] = {
        p.name: sha(p)
        for p in (path.parent / "logfile.txt", path.parent / "execute_ARTDECO.log")
        if p.is_file()
    }
    return r


def count_days(rows):
    for r in rows:
        # Some early manifests record the fallback only in aerosol metadata.
        policy = r.get("source_details", {}).get("aerosol", {}).get("profile_fallback")
        if policy and not any(x.startswith("MPLNET CGD:") for x in r["fallbacks"]):
            r["fallbacks"] = [*r["fallbacks"], "MPLNET CGD: " + policy]
        r["counted"] = False
    best = {}
    for r in rows:
        if r["status"] != "PASS" or r.get("superseded"):
            continue
        k = (r["combination"], r["stamp"][:8])

        def rank(row):
            return (
                row.get("evidence_class") == "cloud_reconstruction",
                len(row["fallbacks"]),
                row["started"],
            )

        if k not in best or rank(r) < rank(best[k]):
            best[k] = r
    for r in best.values():
        r["counted"] = True
    return list(best.values())


def summarize(rows, years, minimum, scenes=SCENES, bands=BANDS):
    rows = [
        r
        for r in rows
        if r["year"] in years and r["scene"] in scenes and r["band"] in bands
    ]
    unique = count_days(rows)
    matrix = {}
    for scene in scenes:
        for band in bands:
            key = scene + "_" + band
            series = [r for r in rows if r["combination"] == key and r["year"] in years]
            by_year = {}
            for y in years:
                group = [r for r in series if r["year"] == y]
                valid = [r for r in group if r["counted"]]
                states = Counter(r["status"] for r in group)
                by_year[y] = dict(
                    required=minimum,
                    days=len(valid),
                    fallback=sum(bool(r["fallbacks"]) for r in valid),
                    non_reconstructed=sum(
                        r["evidence_class"] != "cloud_reconstruction" for r in valid
                    ),
                    sources=sorted({x for r in valid for x in used_sources(r)}),
                    causes=dict(
                        Counter(
                            re.sub(r"cloud_\d{10}.json", "cloud_FECHA.json", e)
                            for r in group
                            for e in r["errors"]
                        )
                    ),
                    failed=states["FAILED"],
                    blocked=states["BLOCKED"],
                    cancelled=states["CANCELLED"] + states["INCOMPLETE"],
                    dates=sorted(r["stamp"] for r in valid),
                )
            n = sum(i["days"] for i in by_year.values())
            state = (
                "VALIDATED"
                if all(i["non_reconstructed"] >= minimum for i in by_year.values())
                else "PARTIALLY_VALIDATED"
                if n
                else "BLOCKED"
                if series and all(r["status"] == "BLOCKED" for r in series)
                else "NOT_VALIDATED"
            )
            strict = all(i["non_reconstructed"] >= minimum for i in by_year.values())
            matrix[key] = dict(
                status=state,
                years=by_year,
                accepted_days=n,
                attempts=len(series),
                without_reconstruction_validated=strict,
            )
    return dict(
        matrix=matrix,
        global_status="VALIDATED"
        if all(m["without_reconstruction_validated"] for m in matrix.values())
        else "NOT_VALIDATED",
        unique=len(unique),
        quota=sum(
            min(minimum, cell["days"])
            for m in matrix.values()
            for cell in m["years"].values()
        ),
        quota_without_reconstruction=sum(
            min(minimum, cell["non_reconstructed"])
            for m in matrix.values()
            for cell in m["years"].values()
        ),
        required=len(years) * len(matrix) * minimum,
        states=dict(Counter(r["status"] for r in rows)),
        fallback_counts=dict(Counter(x for r in unique for x in set(r["fallbacks"]))),
        with_fallback=sum(bool(r["fallbacks"]) for r in unique),
        reconstructions=sum(
            r["evidence_class"] == "cloud_reconstruction" for r in unique
        ),
    )


def used_sources(row):
    sources = set(row.get("source_links", {}))
    details = row.get("source_details", {})
    if details.get("atmosphere", {}).get("kind") == "standard":
        sources.discard("UPC")
        if details.get("CAMS", {}).get("dataset"):
            sources.add(details["CAMS"]["above_5000_m"])
        else:
            sources.add(details["atmosphere"].get("ozone") or "AFGL US62")
            sources.discard("CAMS")
    if details.get("aerosol", {}).get("mplnet_absence"):
        sources.discard("MPLNET")
        sources.add("PBL CGD 1.5 km")
    if details.get("cloud", {}).get("reconstruction"):
        sources.add("IGRA")
    return sources


def publish(root, rows, years, minimum, scenes=SCENES, bands=BANDS):
    summary = summarize(rows, years, minimum, scenes, bands)
    save(root / "matrix.json", summary)
    with tempfile.NamedTemporaryFile("w", encoding="utf8", dir=root, delete=False) as f:
        for r in rows:
            f.write(json.dumps(r, ensure_ascii=False, allow_nan=False) + "\n")
    os.replace(f.name, root / "attempts.jsonl")
    with tempfile.NamedTemporaryFile(
        "w", encoding="utf-8-sig", newline="", dir=root, delete=False
    ) as f:
        fields = [
            "stamp",
            "scene",
            "band",
            "status",
            "counted",
            "id",
            "evidence_class",
            "sza_degrees",
            "fallbacks",
            "errors",
            "manifest",
        ]
        fluxes = [
            (loc, key)
            for loc in ("TOA", "BOA")
            for key in ("z_km", "down", "up", "direct", "diffuse", "net")
        ]
        stats = [
            "absorption_Wm2",
            "heating_integral_Wm2",
            "warming_min_K_day",
            "warming_max_K_day",
            "spectral_error_Wm2",
            "surface_error_Wm2",
            "temperature_K",
        ]
        writer = csv.writer(f)
        writer.writerow(
            fields
            + [f"{a}_{b}" for a, b in fluxes]
            + stats
            + ["NOAA_UTC", "AERONET_UTC", "MPLNET_UTC"]
        )
        for r in rows:
            a = r.get("physics", {})
            sources = r.get("source_details", {})
            warm = a.get("warming_K_day", [None, None])
            flat = dict(a, warming_min_K_day=warm[0], warming_max_K_day=warm[1])
            writer.writerow(
                [r.get(k) for k in fields]
                + [a.get(x, {}).get(y) for x, y in fluxes]
                + [flat.get(k) for k in stats]
                + [
                    sources.get("surface", {}).get("NOAA20", {}).get("observed_utc"),
                    sources.get("aerosol", {}).get("aeronet_measured_utc"),
                    sources.get("aerosol", {}).get("mplnet_center_utc"),
                ]
            )
    os.replace(f.name, root / "fluxes.csv")
    write_summary(root, summary, rows)
    return summary


def write_summary(root, summary, rows):
    valid = [r for r in rows if r.get("counted")]
    n = len(valid)
    lines = [
        "# Evidencia funcional · Barcelona · 12 UTC",
        "",
        f"Estado del alcance solicitado: **{summary['global_status']}**. Días por combinación sin duplicados: **{n}**. "
        f"Cuota cubierta sin reconstrucciones: **{summary['quota_without_reconstruction']}/{summary['required']}**; "
        f"incluyendo los ensayos de sensibilidad: **{summary['quota']}/{summary['required']}**.",
        "",
        "Una fecha puede contar una vez por combinación. Los días sobrantes no compensan otros años. "
        "Los ensayos con T de cirro reconstruida se desglosan; no habilitan la aceptación global.",
        "",
        "| Caso | Año | Meta | Días | Con respaldo | T reconstruida | Fallidos | Bloqueados | Interrumpidos | Fechas UTC (MM-DD) |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    for key, series in summary["matrix"].items():
        for year, c in series["years"].items():
            dates = ", ".join(t[4:6] + "-" + t[6:8] for t in c["dates"]) or "—"
            lines.append(
                f"| {key} | {year} | {c['required']} | {c['days']} | {c['fallback']} | "
                f"{c['days'] - c['non_reconstructed']} | {c['failed']} | {c['blocked']} | {c['cancelled']} | {dates} |"
            )
    lines += [
        "",
        "## Fuentes utilizadas y respaldos",
        "",
        "| Fuente o respaldo | Casos | % de días por combinación |",
        "|---|---:|---:|",
    ]
    if n:
        totals = Counter(s for r in valid for s in used_sources(r))
        totals.pop("AFGL US62",None)
        totals.pop("PBL CGD 1.5 km",None)
        for key, value in sorted({**totals, **summary["fallback_counts"]}.items()):
            lines.append(f"| {key} | {value} | {100 * value / n:.2f} % |")
    lines += [
        "",
        "Los porcentajes se solapan. Los motivos y las fuentes consultadas están en "
        "[matrix.json](matrix.json) y [attempts.jsonl](attempts.jsonl). "
        "En [fluxes.csv](fluxes.csv), los flujos se expresan en W/m² y el neto es descendente menos ascendente.",
        "",
    ]
    (root / "acceptance.md").write_text("\n".join(lines), encoding="utf8")


def controls(root, rows):
    save(
        root / "equivalence.json",
        [
            dict(
                id=r["id"],
                band=r["band"],
                status=r["status"],
                replay_solver=r["solver"],
                **r["control"],
            )
            for r in rows
            if "control" in r
        ],
    )


def rebuild(root, years, minimum, scenes=SCENES, bands=BANDS, include=()):
    bases = [root, root / "native", *(root / d for d in include)]
    paths = sorted(
        p for base in bases for p in base.glob("*/*/runs/*/*/run_manifest.json")
    )
    rows = []
    for p in paths:
        r = evaluate(p, root)
        if r["year"] not in years or r["scene"] not in scenes or r["band"] not in bands:
            continue
        rows.append(r)
        if r["return_state"].startswith("SUCCESS") and r["status"] == "FAILED":
            print("AUDIT", r["id"], r["errors"], flush=True)
        if len(rows) % 20 == 0:
            print(f"{len(rows)}/{len(paths)}", flush=True)
    for p in sorted(
        p for base in bases for p in (base / "acquisition_failures").glob("*.json")
    ):
        r = load(p)
        r["manifest"] = p.relative_to(root).as_posix()
        if r["year"] in years and r["scene"] in scenes and r["band"] in bands:
            rows.append(r)
    summary = publish(root, rows, years, minimum, scenes, bands)
    controls(root, rows)
    print({k: v for k, v in summary.items() if k != "matrix"}, flush=True)
    for k, v in summary["matrix"].items():
        print(k, [x["days"] for x in v["years"].values()])
    return summary


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("out", type=Path)
    p.add_argument("--years", nargs="+", default=list(map(str, range(2022, 2027))))
    p.add_argument("--days", type=int, default=5)
    p.add_argument(
        "--include", nargs="+", default=[], help="Subcampañas dentro del archivo"
    )
    opts = p.parse_args()
    rebuild(opts.out, opts.years, opts.days, include=opts.include)
