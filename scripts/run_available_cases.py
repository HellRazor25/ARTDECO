"""Batch Barcelona using the same preparation and isolation as the GUI."""

import argparse
import os
from pathlib import Path
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--date", required=True)
    parser.add_argument(
        "--app-root", type=Path, default=Path(__file__).resolve().parents[1] / "APP"
    )
    for option in ("mplnet", "aeronet", "aerosol-lw", "cloud"):
        parser.add_argument("--" + option, type=Path)
    parser.add_argument("--validate-only", action="store_true")
    args = parser.parse_args()
    for field, key in (
        ("mplnet", "MPLNET_FILE"),
        ("aeronet", "AERONET_FILE"),
        ("aerosol_lw", "AEROSOL_LW"),
        ("cloud", "CLOUD_FILE"),
    ):
        if getattr(args, field):
            os.environ["ARTDECO_" + key] = str(getattr(args, field).resolve())
    os.environ["ARTDECO_APP_ROOT"] = str(args.app_root.resolve())
    sys.path.insert(0, str(args.app_root.resolve()))
    import execute_ARTDECO as runner

    files = [
        runner.run_one(
            scene, band, args.date, prepare=True, validate_only=args.validate_only
        )
        for scene in ("GAS", "CLD", "AER", "GAC")
        for band in ("SW", "LW")
    ]
    return runner.summarize(files)


if __name__ == "__main__":
    sys.exit(main())
