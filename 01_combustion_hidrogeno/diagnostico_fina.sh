#!/bin/bash
# Continuación de la malla fina desde 2,20 s. Requiere el campo reconstruido.
set -e
: "${WM_PROJECT_DIR:?Activa OpenFOAM 10}"
if [ "$#" -lt 2 ] || [ "$#" -gt 4 ]; then
    echo "Uso: bash diagnostico_fina.sh origen destino [iteraciones_exteriores] [fin_s]" >&2
    exit 2
fi
origen=$(cd "$1" && pwd)
destino=$2
externos=${3:-1}
fin=${4:-2.8}
case "$externos" in 1|2) ;; *) echo "Usa 1 o 2 iteraciones exteriores." >&2; exit 2 ;; esac
awk -v t="$fin" 'BEGIN {exit !(t ~ /^[0-9]+([.][0-9]+)?$/ && t > 2.2)}'
test -f "$origen/2.2/U"
test -f "$origen/system/decomposeParDict"
mkdir -- "$destino"
cp -a "$origen"/{0,2.2,system,constant,quemador.foam} "$destino"/
cd "$destino"
foamDictionary system/controlDict -entry startFrom -set latestTime
foamDictionary system/controlDict -entry stopAt -set endTime
foamDictionary system/controlDict -entry endTime -set "$fin"
foamDictionary system/controlDict -entry maxCo -set 0.4
foamDictionary system/controlDict -entry purgeWrite -set 0
foamDictionary system/fvSolution -entry PIMPLE/nOuterCorrectors -set "$externos"
sed -i -E 's/((write|execute)Interval[[:space:]]+)5;/\11;/' system/controlDict
foamDictionary system/controlDict -entry functions/masa -add '{ type volFieldValue; libs ("libfieldFunctionObjects.so"); writeControl timeStep; writeInterval 1; log false; writeFields false; regionType all; operation volIntegrate; fields (rho); }'
cat >Allrun <<'SH'
#!/bin/sh
set -e
cd -- "$(dirname -- "$0")"
. "$WM_PROJECT_DIR/bin/tools/RunFunctions"
application="$(getApplication)"
command -v "$application" >/dev/null
runApplication checkMesh
grep -Fxq 'Mesh OK.' log.checkMesh
runApplication decomposePar -latestTime
export OMPI_MCA_mpi_yield_when_idle=1
runParallel "$application"
runApplication reconstructPar -newTimes
SH
chmod +x Allrun
./Allrun
