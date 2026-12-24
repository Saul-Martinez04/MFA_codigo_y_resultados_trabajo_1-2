# Mecánica de Fluidos Avanzadas

**Fecha de entrega** 24/12/2026

Código y resultados de los trabajos 1 y 2 de la asignatura Mecánica de Fluidos Avanzadas (MFA) de la Universidade de Vigo. Las simulaciones se hicieron con OpenFOAM Foundation 10.

| Trabajo | Caso de referencia | Datos |
|---|---|---|
| [1. Combustión de hidrógeno en aire](01_combustion_hidrogeno/) | 6 000 celdas, Co 0,4 | [Sensibilidad a la malla y al Courant](01_combustion_hidrogeno/datos/resumen_casos.csv) |
| [2. Toma de aire supersónica](02_toma_supersonica/) | Mach 1,50, Co 0,20 | [Caudal hacia el motor](02_toma_supersonica/datos/resumen_casos.csv) |

En cada carpeta he dejado el caso que corresponde a la entrega, con la malla y los campos iniciales y finales. Los resultados de las demás simulaciones están en `datos/`. Los pasos para repetirlas se recogen en el [LEEME del quemador](01_combustion_hidrogeno/LEEME.md) y el [LEEME de la toma](02_toma_supersonica/LEEME.md).

## Visualización en ParaView

Los dos casos se pueden abrir directamente desde la raíz del repositorio.

**Quemador**

```bash
paraview 01_combustion_hidrogeno/Caso2_dx15_dr05_Co04/quemador.foam
```

**Toma de aire**

```bash
paraview 02_toma_supersonica/M150_malla_media_Co020/toma.foam
```

Después de pulsar **Apply**, se selecciona el último instante guardado. En el quemador son 5 s de tiempo físico. En la toma, el valor 10 000 es el número de iteraciones del cálculo con paso local (`localEuler`).

## Repetir un cálculo

Los casos ya calculados conservan los archivos `log.*`. Si se ejecuta `Allrun` sobre ellos, OpenFOAM puede saltarse pasos. Para evitarlo, estos comandos crean una carpeta nueva en `$FOAM_RUN/Trabajos_MFA` para cada cálculo. Se ejecutan desde la raíz del repositorio en Bash, con Python 3.10 o posterior y OpenFOAM 10 instalado en `/opt/openfoam10`.

**Trabajo 1**

```bash
source /opt/openfoam10/etc/bashrc &&
mkdir -p "$FOAM_RUN/Trabajos_MFA" &&
destino=$(mktemp -d "$FOAM_RUN/Trabajos_MFA/quemador.XXXXXX") &&
python3 01_combustion_hidrogeno/preparar_casos.py --destino "$destino" --caso Caso2_dx15_dr05_Co04 &&
"$destino/Caso2_dx15_dr05_Co04/Allrun"
```

**Trabajo 2**

```bash
source /opt/openfoam10/etc/bashrc &&
mkdir -p "$FOAM_RUN/Trabajos_MFA" &&
destino=$(mktemp -d "$FOAM_RUN/Trabajos_MFA/toma.XXXXXX") &&
python3 02_toma_supersonica/preparar_casos.py --destino "$destino" --caso M150_malla_media_Co020 &&
"$destino/M150_malla_media_Co020/Allrun"
```

En los dos casos, `Allrun` ejecuta `blockMesh` y `checkMesh` antes de lanzar el solver. Los resultados se guardan en la carpeta nueva.
