# Combustión laminar de hidrógeno en aire

El caso de entrega es `Caso2_dx15_dr05_Co04/`. En él se guardan las condiciones iniciales, los diccionarios, la malla, el estado final, los registros y las series de `postProcessing/`. La sonda P está en (0,05, 0,004875, 0) m.

## Abrir el caso en ParaView

El caso se abre con el lector integrado de ParaView. Estos comandos se ejecutan dentro de `Caso2_dx15_dr05_Co04/`.

```bash
source /opt/openfoam10/etc/bashrc
paraFoam -builtin
```

Tras pulsar **Apply**, el último instante disponible es 5 s. Para ver el corte meridional de temperatura se puede ejecutar este script desde `01_combustion_hidrogeno/`.

```bash
OPENFOAM_VISTA="$PWD/Caso2_dx15_dr05_Co04/quemador.foam" paraview --script="$PWD/posproceso/vista_paraview.py"
```

## Repetir el cálculo

Para repetir el cálculo sin sobrescribir los resultados, estos comandos crean una copia con los archivos de entrada. Se ejecutan desde `01_combustion_hidrogeno/` en Linux.

```bash
source /opt/openfoam10/etc/bashrc
base=Caso2_dx15_dr05_Co04
mkdir repeticion
cp -r "$base/0" "$base/system" "$base/Allrun" repeticion/
mkdir repeticion/constant
find "$base/constant" -maxdepth 1 -type f -exec cp {} repeticion/constant/ \;
chmod u+x repeticion/Allrun
repeticion/Allrun
```

`Allrun` ejecuta la generación con `blockMesh`, comprueba la malla e inicia `reactingFoam`. El tiempo físico máximo y el Courant objetivo se fijan en `system/controlDict`.

## Reproducir las tablas y las figuras

El posproceso requiere Python 3.10 o posterior con las dependencias de `posproceso/requirements.txt`. Ejecuta el comando siguiente desde la carpeta que contiene el caso de entrega.

```bash
python3 posproceso/postprocesar.py --caso 2=Caso2_dx15_dr05_Co04 --salida figuras_ref
```

Añade una opción `--caso ID=DIRECTORIO` por variante. El identificador coincide con el de las tablas del enunciado. El CSV de cada sonda conserva el tiempo físico, las fracciones másicas, la magnitud y componentes de velocidad, y la temperatura. Las estadísticas de estabilidad de `resumen_casos.csv` corresponden al último 20 % del tiempo físico guardado. `campos_referencia.csv` contiene los extremos y el cambio entre los dos últimos campos. Los monitores globales se expresan para el anillo completo con el factor nominal 72.

`preparar_casos.py` genera las cinco variantes con sus condiciones iniciales de nitrógeno. El valor por defecto de la malla fina es 0,3 s para reproducir su tramo serial. Para generar los casos en una carpeta nueva, ejecuta `python3 preparar_casos.py --destino casos_nuevos`. Con OpenFOAM 10 activo, se ejecuta el `Allrun` de cada variante. En la malla fina, el cálculo continúa en paralelo con cuatro procesos.

```bash
sh continuar_paralelo.sh casos_nuevos/Caso3_dx075_dr025_Co04 casos_nuevos/Caso3_paralelo 4 2.2
```

El tiempo físico se conserva al pasar de serial a paralelo. El script reúne los historiales por etapa y reconstruye los campos para su lectura en ParaView. Para reconstruir la comparación de la memoria, utiliza las cinco rutas y la misma ventana física.

```bash
casos=casos_nuevos
python3 posproceso/postprocesar.py --salida comparaciones --ventana-comparacion 1.24 2.2 \
  --caso "1=$casos/Caso1_dx3_dr1_Co04" --caso "2=$casos/Caso2_dx15_dr05_Co04" \
  --caso "3=$casos/Caso3_paralelo" --caso "4=$casos/Caso4_dx15_dr05_Co08" \
  --caso "5=$casos/Caso5_dx15_dr05_Co02"
```

El comando siguiente calcula el balance adicional de hidrógeno a partir de los campos finales.

```bash
python3 posproceso/balance_h2.py Caso2_dx15_dr05_Co04 --salida balance_h2.csv
```

El script compara la potencia deducida de los flujos de hidrógeno con la integral de `Qdot` en la cuña. El balance de referencia incluye el flujo difusivo en las entradas.

## Comprobación adicional del paso temporal

El quinto argumento de `continuar_paralelo.sh` permite cambiar el Courant al continuar una copia del caso. Desde el campo de 2,20 s de la malla fina que se calculó con Co 0,40, el bloque siguiente reproduce la continuación con Co 0,20.

```bash
fina=casos_nuevos/Caso3_paralelo
control=casos_nuevos/Caso3_fina_Co02_control
sh continuar_paralelo.sh "$fina" "$control" 4 2.9 0.2
python3 posproceso/comparar_courant_fina.py "$fina" "$control" --salida control_courant
```

La corrida usada en la memoria se reanudó desde el campo recuperado a 2,30 s tras una interrupción de la máquina virtual. Los registros de la continuación original y de la reanudación se conservan en el directorio de trabajo. Los CSV `datos/fina_courant_*.csv` contienen los estadísticos, la sonda y los monitores globales de la prueba a Co 0,20.

## Comprobaciones con las series guardadas

Desde la carpeta que contiene este archivo, estos comandos permiten repetir las comprobaciones sin ejecutar el solver. Instala las dependencias de `posproceso/requirements.txt` en el entorno de Python del posproceso.

```bash
python3 posproceso/ventanas.py --datos datos --salida comprobaciones
python3 posproceso/control_pimple.py --datos datos --salida comprobaciones
```

El primer programa usa las series de caudal y potencia y la sonda de la malla fina. Genera `potencia_ventanas.csv` y `ventanas_malla_fina.csv`. Para calcular la desviación de potencia integra el primer y segundo momento de la señal en el tiempo. En los intervalos que terminan una fracción de muestreo después del último registro se mantiene el último valor.

El segundo programa usa `pasos_pimple_1.csv` y `pasos_pimple_2.csv`. En ambos archivos la masa y los flujos corresponden a la cuña y la potencia al quemador completo. El primer valor nulo de Qdot corresponde al reinicio y queda fuera de su estadística. Los caudales tienen signo positivo hacia fuera. El cierre de continuidad compara la variación de masa almacenada con el flujo neto entrante acumulado por Euler implícito. Se normaliza la diferencia absoluta con la masa admitida por las dos entradas en el mismo intervalo. Los periodos se miden entre cruces ascendentes de Y(H₂) = 0,01, interpolando entre pasos.

## Continuaciones de la malla fina con registro a cada paso

La simulación completa de la malla fina requiere primero el caso 3 calculado y reconstruido a 2,20 s, según el apartado de variantes. Esta carpeta incluye el caso 2 solicitado y las series del resto de pruebas. Para rehacer las continuaciones en directorios nuevos, usa cuatro procesos con OpenFOAM Foundation 10 activo.

```bash
fina=casos_nuevos/Caso3_paralelo
bash diagnostico_fina.sh "$fina" casos_nuevos/Caso3_Co04_paso 1 2.8
bash diagnostico_fina.sh "$fina" casos_nuevos/Caso3_Co04_PIMPLE2 2 2.4
python3 posproceso/control_pimple.py --casos casos_nuevos/Caso3_Co04_paso casos_nuevos/Caso3_Co04_PIMPLE2 --salida nuevas_series
```

Los dos cálculos parten de los mismos campos a 2,20 s con Courant máximo 0,4. El cuarto argumento fija el instante final. La comparación entre una y dos iteraciones exteriores utiliza solo el intervalo compartido, de 2,20 a 2,40 s. Las dos continuaciones conservan la malla y los campos de su propio directorio.
