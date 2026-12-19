# Toma supersónica axisimétrica en OpenFOAM 10

El caso de entrega está en `M150_malla_media_Co020/`. Contiene las condiciones iniciales de la práctica, los diccionarios de OpenFOAM, la malla generada, los campos de los dos últimos estados guardados y los registros de la simulación. `postProcessing/` contiene los caudales firmados de la cuña para las tres fronteras abiertas. Los CSV de `datos/` usan el factor 72 para expresar el caudal del anillo completo.

## Abrir los resultados

Para abrir la simulación en ParaView, estos comandos se ejecutan en Linux desde `M150_malla_media_Co020/`.

```sh
source /opt/openfoam10/etc/bashrc
cd M150_malla_media_Co020
paraFoam -builtin
```

Tras pulsar **Apply**, se puede avanzar hasta la última pseudoiteración (10 000). Los campos `Ma`, `U`, `p`, `T` y `rho` corresponden al sector de 5°. La réplica anular se aplica al caudal. Los nombres de las carpetas numéricas indican pseudoiteraciones de `localEuler`.

Para ver el corte meridional del número de Mach se puede ejecutar este script desde `02_toma_supersonica/`. El script selecciona el último campo guardado.

```sh
OPENFOAM_VISTA="$PWD/M150_malla_media_Co020/toma.foam" paraview --script="$PWD/posproceso/vista_paraview.py"
```

## Repetir el caso

Desde `02_toma_supersonica/`, los siguientes comandos crean una carpeta nueva con los campos iniciales y los diccionarios del caso de referencia.

```sh
source /opt/openfoam10/etc/bashrc
base=M150_malla_media_Co020
mkdir repeticion
cp -r "$base/0" "$base/system" "$base/Allrun" "$base/toma.foam" repeticion/
mkdir repeticion/constant
cp "$base/constant/physicalProperties" "$base/constant/momentumTransport" repeticion/constant/
chmod u+x repeticion/Allrun
repeticion/Allrun
```

`Allrun` genera la malla, ejecuta `checkMesh` y arranca `rhoCentralFoam`. Los registros se guardan en la nueva carpeta.

## Variantes y posproceso

`preparar_casos.py` genera todos los casos de sensibilidad a partir de `blockMeshDict_original` y `Allrun.plantilla`. Usa `python3 preparar_casos.py --help` para consultar la selección de variante, el número de pseudoiteraciones y la contrapresión. La columna `avance_final` de `datos/resumen_casos.csv` recoge el fin de cada corrida. La matriz utiliza esas pseudoiteraciones por defecto. Para la prueba adicional de contrapresión, genera una copia aparte con `python3 preparar_casos.py --destino casos_p270 --caso M150_malla_media_Co020 --presion-motor 270000`.

`posproceso/postprocesar.py` reconstruye los campos meridionales y las tablas desde la malla, los campos ASCII, los registros y los archivos `surfaceFieldValue.dat`. Con NumPy y Matplotlib disponibles, el comando siguiente extrae el caso de referencia.

```sh
python3 posproceso/postprocesar.py --referencia M150_malla_media_Co020 --salida figuras_ref
```

Al incluir los casos de Mach se crea `comprobacion_frentes.csv` en el directorio de salida elegido. La tabla calculada se conserva en `datos/`. Registra el Mach y la presión de las celdas contiguas al máximo gradiente en los dos últimos campos disponibles. A Mach 1,25 se observan compresiones subsónicas en el corte.

El programa admite las opciones repetibles `--malla FACTOR=DIRECTORIO`, `--courant CO=DIRECTORIO`, `--mach MACH=DIRECTORIO` y `--presion KPA=DIRECTORIO` para reproducir las tablas de comparación. Incluye el caso base en cada serie donde figure en la memoria. El caudal conservativo se obtiene de `phi`. La integración de `rho Ux` en la sección final se incluye como comprobación independiente.

Esta llamada reconstruye la comparación principal tras ejecutar las siete variantes en `casos/`.

```sh
casos=casos
base="$casos/M150_malla_media_Co020"
python3 posproceso/postprocesar.py --referencia "$base" --salida comparaciones \
  --malla "1=$casos/M150_malla_gruesa_Co020" --malla "1.5=$base" \
  --malla "2=$casos/M150_malla_fina_Co020" \
  --courant "0.1=$casos/M150_malla_media_Co010" --courant "0.2=$base" \
  --courant "0.4=$casos/M150_malla_media_Co040" \
  --mach "1.25=$casos/M125_malla_media_Co020" --mach "1.5=$base" \
  --mach "1.6=$casos/M160_malla_media_Co020"
```

La carpeta `datos/` contiene los historiales de las corridas utilizadas en la memoria y las tablas derivadas. El promedio de caudal usa el último 20 % del avance nominal. La deriva diferencia la segunda media de la primera al dividir esa ventana en dos mitades. El desbalance es el cociente absoluto entre la suma algebraica de los tres caudales de frontera y el caudal de entrada, a partir de las medias de la ventana.

`posproceso/taylor_maccoll.py` reproduce la posición analítica del choque débil para el cono aislado.
