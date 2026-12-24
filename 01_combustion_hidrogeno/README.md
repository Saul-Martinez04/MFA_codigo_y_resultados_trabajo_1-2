# Trabajo 1. Combustión de hidrógeno en aire

**Fecha de entrega** 24/12/2026

El primer trabajo trata sobre la combustión laminar de hidrógeno en un quemador coaxial. Para simularla utilicé `reactingFoam` y una cuña de 5°. El hidrógeno entra por el centro y el aire por el anillo exterior.

El caso de entrega es el **caso 2**, con una malla de 1,5 × 0,5 mm y un número de Courant objetivo de 0,4. Los mapas de régimen estacionario de la memoria corresponden al **caso 5**, porque al reducir el Courant objetivo a 0,2 con la misma malla, la potencia de la llama se estabilizó.

[Instrucciones de ejecución y posproceso](LEEME.md) · [Caso completo](Caso2_dx15_dr05_Co04/)

## Archivos del trabajo

| Consulta | Archivo |
|---|---|
| Condiciones de entrada y campos iniciales | [0/](Caso2_dx15_dr05_Co04/0/) |
| Geometría y discretización | [blockMeshDict](Caso2_dx15_dr05_Co04/system/blockMeshDict) |
| Cinética de la reacción | [reactions](Caso2_dx15_dr05_Co04/constant/reactions) |
| Campos a 5 s | [5/](Caso2_dx15_dr05_Co04/5/) |
| Sonda P a 50 mm de la entrada | [Historial del caso 2](datos/punto_P_caso_2.csv) |
| Sensibilidad a malla y Courant | [Resumen de casos](datos/resumen_casos.csv) |
| Potencia y balance de hidrógeno | [Caso 2](datos/balance_h2_referencia.csv) · [Caso 5](datos/balance_h2_estacionario.csv) |
| Malla fina | [Control de Courant](datos/fina_courant_metricas.csv) · [Control de PIMPLE](datos/control_pimple.csv) · [Periodos medidos](datos/ciclos_fina.csv) |

## Comparación de las mallas

La sonda P está a 50 mm de la entrada y a 4,875 mm del eje. En la malla fina, la fracción másica de H₂ en P seguía oscilando al final del cálculo. Por ese motivo comparé las medias entre 1,24 y 2,20 s en las tres mallas. La media pasó de 0,010573 en la malla intermedia a 0,005350 en la fina. Estos valores figuran en la columna `H2_comun_media` del [resumen de casos](datos/resumen_casos.csv).

El [generador de casos](preparar_casos.py) contiene los cinco casos del enunciado. En [posproceso](posproceso/) están los programas para obtener las tablas y las gráficas de la memoria.
