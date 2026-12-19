"""Replay the archived CGD GAC case, not a reconstruction from observations."""

from pathlib import Path
import shutil
import sys
import tempfile
import uuid

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "APP"))
import execute_ARTDECO as runner

CGD = ROOT / "Automatizaci\u00f3n_CGD"
STAMP = "2018110412"


def replay(band, engine, archive):
    case = f"GAC/{band}/{band}_{STAMP}"
    original = CGD / "OUTPUTS" / band / f"{band}_{STAMP}"
    cfg = archive / case / "config"
    shutil.copytree(
        original / "config", cfg, ignore=shutil.ignore_patterns("*.pyc", "__pycache__")
    )
    differences = [
        name
        for name in runner.requirements("GAC", band)["config"]
        if (cfg / name).read_bytes().split()
        != (CGD / "INPUTS/EXAMPLES" / case / "config" / name).read_bytes().split()
    ]
    for path in (CGD / "INPUTS/LIB").rglob("*.dat"):
        if path.name.endswith(f"_{band.lower()}.dat") or path.name.endswith(
            f"_{band.lower()}_ppmv.dat"
        ):
            shutil.copy2(path, cfg / path.name)
    if band == "LW":
        shutil.copy2(CGD / "INPUTS/opt_aerosol_lw.dat", cfg)
    report = dict(
        example_differences=differences,
        case=case,
        inputs=runner.inventory(cfg),
        solver=runner.digest(engine / "src/artdeco"),
        status="VALIDATING",
        tables={},
    )
    manifest = cfg.parent / "run_manifest.json"
    runner.save(manifest, report)
    try:
        for name in ("logfile.txt", "execute_ARTDECO.log"):
            (engine / name).unlink(missing_ok=True)
        runner.check(
            runner.case_main_value(cfg, "Output_directory", None) == case,
            "Caso incorrecto",
        )
        runner.check(
            (cfg / f"atm_{STAMP}_{band.lower()}_ppmv.dat").is_file(), "Falta perfil CGD"
        )
        runner.run_artdeco_for_case(cfg, STAMP, band, engine=engine)
        result = cfg.parent / "results"
        shutil.copytree(engine / "out" / case, result)
        runner.validate_case_outputs(cfg, original)
        for file in sorted(original.glob("ARTDECO_*.dat")):
            new = result / file.name
            columns = 3 if file.name.endswith("_rate.dat") else 5

            def values(path):
                return [
                    [runner._fortran_float(v) for v in line.split()]
                    for line in path.read_text().splitlines()
                    if not line.lstrip().startswith("#")
                    and len(line.split()) == columns
                ]

            a, b = values(file), values(new)
            comparison = {}
            if a and len(a) == len(b):
                comparison["max_abs_by_column"] = [
                    max(abs(x[i] - y[i]) for x, y in zip(a, b)) for i in range(columns)
                ]
                if file.name == "ARTDECO_Integrated_flux.dat":
                    comparison["TOA_BOA"] = {
                        "reference": [a[0], a[-1]],
                        "actual": [b[0], b[-1]],
                    }
            report["tables"][file.name] = dict(
                **comparison,
                original=runner.digest(file),
                actual=runner.digest(new),
                equal=file.read_bytes().split() == new.read_bytes().split(),
            )
        report["status"] = (
            "MATCH"
            if report["tables"] and all(t["equal"] for t in report["tables"].values())
            else "DIFFERENT"
        )
    except Exception as exc:
        report.update(status="FAILED", error=str(exc))
    finally:
        for name in ("logfile.txt", "execute_ARTDECO.log"):
            if (engine / name).is_file():
                shutil.copy2(engine / name, cfg.parent / name)
        runner.save(manifest, report)
    print(manifest, report["status"], report.get("error", ""), flush=True)
    return report["status"] == "MATCH"


if __name__ == "__main__":
    archive = ROOT / "APP/OUTPUTS/regression" / uuid.uuid4().hex
    with tempfile.TemporaryDirectory() as tmp:
        engine = Path(tmp) / "ARTDECO-1.2.0"
        shutil.copytree(
            runner.ARTDECO_ROOT,
            engine,
            ignore=shutil.ignore_patterns(
                "__pycache__", "logfile.txt", "input", "out", "execute_ARTDECO.log"
            ),
        )
        (engine / "input").mkdir(exist_ok=True)
        results = [replay(b, engine, archive) for b in ("SW", "LW")]
    sys.exit(int(not all(results)))
