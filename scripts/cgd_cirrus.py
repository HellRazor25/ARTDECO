from pathlib import Path
import numpy as np, zipfile, datetime as dt, json, h5py, sys
from scipy.io import loadmat
from scipy.integrate import trapezoid


def read_launch(raw, when):
    head = "#SPM00008190 " + when.strftime("%Y %m %d %H")
    if head not in raw:
        raise ValueError("Sin lanzamiento WMO 08190")
    sounding = raw.split(head, 1)[1].split("#", 1)[0].splitlines()
    # NOAA IGRA 2: altura geopotencial en metros y temperatura en décimas de grado.
    levels = [
        (int(l[16:21]) / 1000, int(l[22:27]) / 10)
        for l in sounding[1:]
        if int(l[16:21]) > 0 and int(l[22:27]) > -9000 and l[21] != "X" and l[27] != "X"
    ]
    z, t = np.array(levels).T
    if len(z) < 2 or np.any(np.diff(z) <= 0):
        raise ValueError("Niveles IGRA incorrectos")
    return z, t


def derive(src):
    out = src / "cloud"
    out.mkdir(exist_ok=True)
    d = loadmat(src / "CGD/dataset.mat")["dataset"].astype(float)
    with zipfile.ZipFile(src / "SPM00008190-data.txt.zip") as archive:
        raw = archive.read("SPM00008190-data.txt").decode("ascii")
    with (
        h5py.File(src / "CGD/b_par_z.mat") as f,
        h5py.File(src / "CGD/lr_par_z.mat") as g,
    ):
        for i, c in enumerate(d.T):
            when = (
                dt.datetime.fromordinal(int(c[0]))
                - dt.timedelta(days=366)
                + dt.timedelta(days=c[0] % 1)
            )
            if when.year < 2022 or c[-1] != 1 or when.hour != 12:
                continue
            stamp = when.strftime("%Y%m%d%H")
            b = f[f["b_par_z"][i, 0]][:].ravel().astype(float)
            lr = g[g["lr_par_z"][i, 0]][:].ravel().astype(float)
            z = np.linspace(c[1], c[2], len(b))
            ext = b * lr * 1e-6
            cod = trapezoid(ext, z * 1000)
            if not (
                c[1] > 7
                and c[4] < -37
                and np.all(ext > 0)
                and np.isclose(cod, c[5], rtol=1e-5)
            ):
                raise ValueError(
                    f"No se reproduce la COD de {stamp}: {cod} frente a {c[5]}"
                )
            levels, temp = read_launch(raw, when)
            if not levels[0] <= z[0] < z[-1] <= levels[-1]:
                raise ValueError("Sin cobertura vertical")
            tc = np.interp(z, levels, temp)
            if tc[-1] >= -37:
                raise ValueError("No se confirma temperatura de cirro")
            result = dict(
                kind="observed",
                stamp_utc=stamp,
                coordinates=[41.38, 2.11],
                provider="Gil-Díaz 10.34810/data754 + IGRA v2 SPM00008190 (misma estación y hora nominal)",
                case_index_matlab=i + 1,
                source="https://doi.org/10.34810/data754",
                temperature_source="https://www.ncei.noaa.gov/pub/data/igra/data/data-por/SPM00008190-data.txt.zip",
                processing="sigma=b_par_z*lr_par_z*1e-6; z equiespaciada entre CBH y CTH; T de sondeo IGRA interpolada linealmente a z, sin extrapolación",
                reconstruction=True,
                base_km=c[1],
                top_km=c[2],
                cod_published=c[5],
                cod_reconstructed=cod,
                cgd_boundary_C=c[3:5].tolist(),
                igra_boundary_C=tc[[0, -1]].tolist(),
                height_km=z.tolist(),
                temperature_K=(tc + 273.15).tolist(),
                extinction_m_inverse=ext.tolist(),
            )
            path = out / f"cloud_{stamp}.json"
            if not path.exists():
                path.write_text(json.dumps(result, indent=2))
            print(stamp, round(cod, 6), len(z), np.round(tc[[0, -1]] - c[3:5], 2))


if __name__ == "__main__":
    derive(Path(sys.argv[1]))
