# Trabajo 2. Toma de aire supersónica

**Fecha de entrega** 24/12/2026

En este trabajo estudié cómo cambian el caudal hacia el motor y la posición de las ondas al variar el Mach de vuelo. Mantuve fija la posición del cono y utilicé `rhoCentralFoam`.

El **caso de referencia** tiene 9 095 celdas y un Courant objetivo de 0,20. A Mach 1,50 y con 285 kPa a la salida, el caudal medio del anillo completo fue de 3,426 kg/s.

[Instrucciones de ejecución y posproceso](LEEME.md) · [Caso completo](M150_malla_media_Co020/)

## Archivos del trabajo

| Consulta | Archivo |
|---|---|
| Datos de entrada y contornos | [0/](M150_malla_media_Co020/0/) |
| Geometría y malla | [Diccionario de partida](blockMeshDict_original) · [Malla intermedia](M150_malla_media_Co020/system/blockMeshDict) |
| Campos finales | [Pseudoiteración 10 000](M150_malla_media_Co020/10000/) |
| Evolución del caudal de referencia | [Historial](datos/historial_M150_malla_media_Co020.csv) |
| Comparación de las variantes | [Resumen de casos](datos/resumen_casos.csv) |
| Posición y características de las compresiones | [Gradientes](datos/choques.csv) · [Mach a ambos lados](datos/comprobacion_frentes.csv) |
| Condiciones en la salida del motor | [Reflujo y presión de remanso](datos/frontera_motor.csv) · [Contrapresión](datos/contrapresion.csv) |

## Interpretación de los resultados

Los caudales de [postProcessing](M150_malla_media_Co020/postProcessing/) corresponden a una cuña de 5°. Para obtener el caudal del anillo completo multipliqué esos valores por 72. Los CSV de [datos](datos/) ya incluyen este factor.

A Mach 1,25 se observó reflujo en el 13,1 % del área de salida hacia el motor. En el corte a 24 mm del eje, el flujo era subsónico a ambos lados de los máximos de gradiente de presión, por lo que no identifiqué esos puntos como ondas de choque.

El [generador de casos](preparar_casos.py) permite variar la malla, el Courant, el Mach y la contrapresión. El [cálculo de Taylor–Maccoll](posproceso/taylor_maccoll.py) sirve para comparar la posición de la onda con la de un cono aislado.
