#!/bin/sh
set -eu

: "${WM_PROJECT_DIR:?Activa el entorno de OpenFOAM 10.}"
. "$WM_PROJECT_DIR/bin/tools/RunFunctions"

if [ "$#" -lt 4 ] || [ "$#" -gt 5 ]; then
    printf 'Uso: %s caso_origen caso_nuevo procesos tiempo_final [Courant_maximo]\n' "$0" >&2
    exit 2
fi

source_case=$(cd "$1" && pwd)
target_case=$2
processes=$3
end_time=$4
courant=${5:-}

if [ -n "$courant" ] && ! awk -v value="$courant" 'BEGIN {
    exit !(value ~ /^[0-9]+([.][0-9]+)?$/ && value > 0)
}'; then
    printf 'El Courant maximo debe ser un numero positivo.\n' >&2
    exit 2
fi

case "$processes" in
    2) layout="2 1 1" ;;
    4) layout="2 2 1" ;;
    *) printf 'El numero de procesos debe ser 2 o 4.\n' >&2; exit 2 ;;
esac

latest=$(foamListTimes -case "$source_case" -latestTime)
if [ -z "$latest" ] || [ "$latest" = 0 ] || [ ! -f "$source_case/$latest/U" ]; then
    printf 'No se encuentra un estado positivo reconstruido para continuar.\n' >&2
    exit 1
fi

mkdir -- "$target_case"
cp -a "$source_case"/0 "$source_case/$latest" "$source_case"/constant \
    "$source_case"/system "$source_case"/quemador.foam "$source_case"/Allrun \
    "$source_case"/postProcessing "$target_case"/
cd "$target_case"

mkdir etapas_anteriores
if [ -d "$source_case/etapas_anteriores" ]; then
    cp -a "$source_case/etapas_anteriores" etapas_anteriores/previas
fi
cp -a "$source_case"/log.* etapas_anteriores/
cp -a "$source_case"/system/controlDict etapas_anteriores/controlDict
printf '%s\n' "$source_case" > etapas_anteriores/caso_origen.txt

foamDictionary system/controlDict -entry startFrom -set latestTime
foamDictionary system/controlDict -entry stopAt -set endTime
foamDictionary system/controlDict -entry endTime -set "$end_time"
if [ -n "$courant" ]; then
    foamDictionary system/controlDict -entry maxCo -set "$courant"
fi
cat > system/decomposeParDict <<EOF
FoamFile
{
    version 2.0;
    format ascii;
    class dictionary;
    object decomposeParDict;
}
numberOfSubdomains $processes;
method simple;
simpleCoeffs
{
    n ($layout);
    delta 0.001;
}
EOF

runApplication checkMesh
if ! grep -Fxq 'Mesh OK.' log.checkMesh; then
    printf 'La malla no supero checkMesh. Revisa log.checkMesh.\n' >&2
    exit 1
fi

application=$(getApplication)
command -v "$application" >/dev/null
export OMPI_MCA_mpi_yield_when_idle=1
runApplication decomposePar -latestTime
runParallel "$application"
runApplication reconstructPar -newTimes
