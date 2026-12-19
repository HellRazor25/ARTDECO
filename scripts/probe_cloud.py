import requests, json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

out = Path("validation/cgd5/sources")


def probe(args):
    label, url, params = args
    try:
        with requests.get(
            url, params=params, timeout=22, stream=True, allow_redirects=False
        ) as r:
            info = {
                "url": r.url,
                "status": r.status_code,
                "format": r.headers.get("Content-Type", ""),
                "name": r.headers.get("Content-Disposition", ""),
            }
            if label == "datacite" and r.ok:
                info["datasets"] = [
                    dict(
                        doi=x["id"],
                        title=x["attributes"]["titles"][0]["title"],
                        url=x["attributes"]["url"],
                    )
                    for x in r.json()["data"][:6]
                ]
            if (
                label.startswith("CLD")
                and r.ok
                and "fail" not in info["name"].lower()
                and ".nc" in info["name"].lower()
            ):
                (out / (label + ".nc4")).write_bytes(r.content)
            if "fail" in info["name"].lower():
                info["reason"] = r.content[:180].decode("utf8", "replace")
    except Exception as e:
        info = {"url": url, "error": type(e).__name__}
    print(label, info, flush=True)
    (out / (label + ".json")).write_text(json.dumps(info, indent=2))


if __name__ == "__main__":
    queries = [
        (
            "datacite",
            "https://api.datacite.org/dois",
            {
                "query": 'titles.title:"Geometrical and optical properties of cirrus clouds"'
            },
        )
    ]
    for y in range(2022, 2027):
        stamps = json.loads((out / f"dates{y}.json").read_text())
        stamp = next(
            (
                t
                for t in stamps
                if "path" in json.loads((out / f"L15{t}.json").read_text())
            ),
            stamps[0],
        )
        queries.append(
            (
                "UPC" + stamp,
                f"https://drive.tsc.upc.edu/remote.php/webdav/Lidar/upclidar_Data/Radiosoundings/{y}/DORSBCNT0001_12{stamp[:8]}",
                {},
            )
        )
        queries.append(
            (
                "CLD" + stamp,
                "https://mplnet.gsfc.nasa.gov/download",
                dict(
                    site="Barcelona",
                    version="V3",
                    level="L15",
                    product="CLD",
                    year=y,
                    month=int(stamp[4:6]),
                    day=int(stamp[6:8]),
                    var="cloud_base,cloud_top,extinction_lo,extinction_hi,profile_to_layer_index",
                ),
            )
        )
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(probe, queries))
