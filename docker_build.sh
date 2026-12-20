#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

# El acceso se comprueba en la sesión actual, sin modificar grupos del sistema.
if ! docker info >/dev/null; then
    echo "No hay acceso a Docker. Comprueba Docker Desktop y la integración WSL de esta distribución." >&2
    exit 1
fi
if [[ -z "${DISPLAY:-}" ]]; then
    echo "La interfaz de ARTDECO requiere DISPLAY. Abre una terminal con WSLg o X11." >&2
    exit 1
fi

docker build --build-arg UID="$(id -u)" --build-arg GID="$(id -g)" -t app1 .
base="$HOME/app1_outputs"
outputs="${ARTDECO_OUTPUTS_DIR:-$base/OUTPUTS}"
mkdir -p "$base"/{GAS,GAC,CLD,AER} "$outputs"
outputs="$(realpath -- "$outputs")"
host_outputs="$outputs"
if command -v wslpath >/dev/null && windows_outputs="$(wslpath -w "$outputs")"; then
    host_outputs="$windows_outputs"
fi
printf 'Resultados en el ordenador: %s\n' "$host_outputs"

# WSLg suele ofrecer el socket sin cookie. No crear un Xauthority ficticio.
x11=(--env DISPLAY --volume /tmp/.X11-unix:/tmp/.X11-unix:ro)
if [[ -f "${XAUTHORITY:-$HOME/.Xauthority}" ]]; then
    auth_file="$(mktemp /tmp/artdeco-xauth.XXXXXXXX)"
    trap 'rm -f -- "$auth_file"' EXIT
    xauth nlist "$DISPLAY" | sed 's/^..../ffff/' | xauth -f "$auth_file" nmerge -
    if [[ -s "$auth_file" ]]; then
        x11+=(--env XAUTHORITY=/tmp/artdeco.xauth --volume "$auth_file:/tmp/artdeco.xauth:ro")
    fi
fi

docker run --rm "${x11[@]}" \
    --volume "$base/GAS:/APP/INPUTS/GAS" \
    --volume "$base/GAC:/APP/INPUTS/GAC" \
    --volume "$base/CLD:/APP/INPUTS/CLD" \
    --volume "$base/AER:/APP/INPUTS/AER" \
    --volume "$outputs:/APP/OUTPUTS" \
    --env "ARTDECO_HOST_OUTPUTS=$host_outputs" \
    app1:latest
