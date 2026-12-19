#!/usr/bin/env bash
# Run from WSL/Linux. Never put Earthdata credentials on the command line.
set -euo pipefail
cd "$(dirname "$0")/.."
dest="${ARTDECO_ARCHIVE:-$PWD/validation/campaign}"
image="${ARTDECO_IMAGE:-artdeco-validation}"
mkdir -p "$dest"
dest="$(cd "$dest" && pwd)"
bridge=python3
if command -v python.exe >/dev/null; then bridge=python.exe; fi
if [[ "${ARTDECO_BUILD:-1}" == 1 ]]; then
    docker build --build-arg UID="$(id -u)" --build-arg GID="$(id -g)" -t "$image" .
fi
extra=()
if [[ -f "$HOME/.cdsapirc" ]]; then
    extra+=(--volume "$HOME/.cdsapirc:/home/myNewUserName/.cdsapirc:ro")
fi
"$bridge" scripts/earthdata_pipe.py | docker run --rm -i \
    --volume "$dest:/APP/OUTPUTS" \
    --env ARTDECO_UPC_USER --env ARTDECO_UPC_PASSWORD \
    "${extra[@]}" "$image" sh -ec \
    'python3 earthdata_credentials.py; exec python3 -u /scripts/validate_cgd.py --out /APP/OUTPUTS "$@"' sh "$@"
