# Validacion con el caso de vitamina D

Reproduccion del caso de estudio de NetMedPy (Aldana et al., *Bioinformatics*
2025, 41(9):btaf338, figura 1B y 1C) con `netmedr`.

Para reproducirlo:

```sh
Rscript inst/validation/vitamin_d.R <carpeta_de_datos> 1000 20
```

## Datos

Interactoma y conjuntos de genes tomados de
`examples/VitaminD/data` del repositorio de NetMedPy: 18.642 nodos y 354.650
aristas en una sola componente conexa, 15 dianas de vitamina D presentes en la
red y 13 enfermedades.

**Salvedad sobre las entradas.** El script `VitD_pipeline.py` del repositorio
carga `vitd_targets.pkl` y `disease_genes.pkl`, pero esos archivos no estan
publicados; los que si estan son `vitd_targets_cpie.pkl` y
`disease_genes_merge.pkl`, que son los que se han usado aqui. No se puede
afirmar, por tanto, que las entradas sean identicas a las del articulo.

## Rendimiento

Medido con un procesador de 20 nucleos y 31 GB de memoria.

| Operacion | Tiempo |
|---|---|
| Distancias entre los 18.642 nodos (una sola vez) | 1,88 s |
| Proximidad de 13 enfermedades x 1000 iteraciones | 0,26 s |
| Total | 2,14 s |

La matriz ocupa 1,3 GB en memoria.

## Resultado principal

El orden de las enfermedades reproduce la conclusion del articulo: la
inflamacion y las enfermedades relacionadas (arteriopatia coronaria, asma,
deficit de vitamina D) son las mas proximas a las dianas de la vitamina D,
mientras que las de la categoria de respaldo bajo quedan al final.

| Enfermedad | Genes | AMSPL | z | p | p ajustado |
|---|---|---|---|---|---|
| Inflammation | 608 | 0,400 | -8,50 | 0,001 | 0,003 |
| CAD | 986 | 0,600 | -6,07 | 0,001 | 0,003 |
| Vitamin D Def | 78 | 1,267 | -5,74 | 0,001 | 0,003 |
| Asthma | 1531 | 0,533 | -5,21 | 0,001 | 0,003 |
| Rickets | 45 | 1,600 | -3,74 | 0,003 | 0,006 |
| COPD | 481 | 1,067 | -3,40 | 0,003 | 0,006 |
| Beta Thalassemia | 17 | 2,067 | -1,89 | 0,053 | 0,098 |
| Rett Syn | 52 | 1,733 | -1,75 | 0,078 | 0,126 |
| Brain Neoplasms | 42 | 1,667 | -1,62 | 0,092 | 0,126 |
| Prader-Willi Syn | 63 | 1,733 | -1,62 | 0,097 | 0,126 |
| Factor VII Def | 4 | 2,600 | -0,93 | 0,241 | 0,285 |
| Fragile X Syn | 60 | 1,800 | -0,57 | 0,402 | 0,435 |
| Factor IX Def | 43 | 2,000 | -0,06 | 0,584 | 0,584 |

## Diferencias con los valores publicados

| Enfermedad | Publicado | netmedr | Diferencia |
|---|---|---|---|
| Inflammation | -7,64 | -8,50 | -0,86 |
| Factor IX Def | +1,34 | -0,06 | -1,40 |

Las dos diferencias tienen explicaciones distintas:

**Inflamacion.** El valor depende del modelo nulo. Con grado exacto se obtiene
-7,79, muy cerca del -7,64 publicado; con grupos de 100 nodos, -9,10; sin
control de grado, -6,69.

| Enfermedad | Grado exacto | bin=100 | bin=500 | Uniforme |
|---|---|---|---|---|
| Inflammation | -7,79 | -9,10 | -9,19 | -6,69 |
| CAD | -6,05 | -6,28 | -6,35 | -4,72 |
| Rickets | -3,76 | -3,92 | -3,64 | -3,51 |
| Factor IX Def | -0,03 | +0,01 | +0,08 | -0,62 |

**Deficit de factor IX.** Aqui ningun modelo nulo reproduce el +1,34
publicado: todos dan un valor proximo a cero. La AMSPL observada es
exactamente 2,000 y no hay ninguna diana entre los genes de la enfermedad, de
modo que la discrepancia apunta a que los conjuntos de entrada no son los
mismos, no al calculo. La conclusion cualitativa del articulo se mantiene: el
deficit de factor IX no se distingue del azar.

## Hallazgo: la senal procede del solapamiento de los conjuntos

Once de las quince dianas de la vitamina D estan anotadas tambien como genes de
inflamacion. Como la AMSPL incluye los pares de un nodo consigo mismo, esos
once pares aportan una distancia de 0 y reducen la media a 0,400.

Al excluir esos pares (`exclude_self = TRUE`), la medida pasa a cuantificar la
cercania al resto del modulo de enfermedad, y casi toda la significancia
desaparece:

| Enfermedad | Dianas solapadas | z | z sin los ceros | p sin los ceros |
|---|---|---|---|---|
| Inflammation | 11 | -8,50 | **-0,96** | 0,285 |
| CAD | 8 | -6,07 | **-0,49** | 0,452 |
| Asthma | 9 | -5,21 | **-0,16** | 0,593 |
| Rickets | 3 | -3,74 | **-0,52** | 0,407 |
| COPD | 5 | -3,40 | **-0,09** | 0,620 |
| Vitamin D Def | 4 | -5,74 | **-2,99** | 0,003 |
| Beta Thalassemia | 0 | -1,89 | -1,87 | 0,061 |
| Factor IX Def | 0 | -0,06 | -0,06 | 0,595 |

De las trece enfermedades, **solo el deficit de vitamina D sigue siendo
significativo** cuando se excluyen los pares de un nodo consigo mismo.

Esto no es un error de calculo: `netmedr` con el valor por defecto
`exclude_self = FALSE` reproduce la definicion de Guney et al. (2016) tal como
la implementa NetMedPy. Es una propiedad de la medida que conviene tener
presente al interpretarla, porque una diana que ya figura en la lista de genes
de la enfermedad confirma la anotacion de partida, no que el farmaco actue
cerca del modulo. Por eso `netmedr` avisa cuando los dos conjuntos se solapan e
informa de `n_overlap` en la salida del cribado.

---

# Comparacion de las cuatro metricas

Reproduccion de la figura 1D del articulo, sobre el mismo interactoma de 18.642
nodos. Script: `inst/validation/metrics.R`.

```sh
Rscript inst/validation/metrics.R <carpeta_de_datos> 1000 20
```

## Coste de cada metrica

| Metrica | Tiempo | Iteraciones o terminos |
|---|---|---|
| `shortest_path` | 1,90 s | — |
| `random_walk` | 45,5 s | 58 iteraciones |
| `biased_random_walk` | 48,1 s | 58 iteraciones |
| `communicability` | 1,22 s | 1 autovalor de 8 |
| `communicability_normalized` | 16,1 s | 12 terminos |

NetMedPy obtiene el paseo aleatorio invirtiendo una matriz densa y la
comunicabilidad exponenciandola, lo que para esta red supone 2,6 GB y del orden
de 6e12 operaciones. Aqui se resuelve por iteracion de punto fijo y por
desarrollo espectral, con el mismo resultado hasta la tolerancia pedida: las
pruebas del paquete contrastan las cuatro metricas contra el calculo denso en
redes pequenas.

## Las ordenaciones concuerdan, salvo una

Z de la proximidad entre la vitamina D y cada enfermedad:

| Enfermedad | Camino minimo | Paseo aleatorio | Paseo sesgado | Comunicabilidad | Comunicabilidad normalizada |
|---|---|---|---|---|---|
| Inflammation | -8,50 | -9,26 | -8,99 | **+2,24** | -8,32 |
| CAD | -6,07 | -6,15 | -6,71 | **+0,01** | -5,95 |
| Vitamin D Def | -5,74 | -6,92 | -7,36 | **+1,03** | -6,15 |
| Asthma | -5,21 | -5,60 | -5,42 | **+1,99** | -5,30 |
| Rickets | -3,74 | -5,17 | -4,98 | **+1,77** | -4,17 |
| COPD | -3,40 | -4,70 | -3,59 | **+3,50** | -3,61 |
| Beta Thalassemia | -1,89 | -0,62 | -0,70 | **+0,68** | -1,18 |
| Rett Syn | -1,75 | -2,43 | -2,05 | **+0,87** | -2,27 |
| Brain Neoplasms | -1,62 | -2,13 | -4,26 | **+2,49** | -2,74 |
| Prader-Willi Syn | -1,62 | -1,56 | -1,31 | **+2,77** | -1,55 |
| Factor VII Def | -0,93 | -3,10 | -1,91 | -0,23 | -1,98 |
| Fragile X Syn | -0,57 | +0,16 | -0,53 | **+0,04** | -0,05 |
| Factor IX Def | -0,06 | +0,05 | -1,65 | **+3,54** | -0,75 |

Correlacion de Spearman entre las ordenaciones de z:

| | Camino minimo | Paseo aleatorio | Paseo sesgado | Comunicabilidad | Comunic. normalizada |
|---|---|---|---|---|---|
| Camino minimo | 1,000 | 0,901 | 0,857 | **0,093** | 0,923 |
| Paseo aleatorio | 0,901 | 1,000 | 0,945 | **0,082** | 0,978 |
| Paseo sesgado | 0,857 | 0,945 | 1,000 | **-0,066** | 0,978 |
| Comunicabilidad | 0,093 | 0,082 | -0,066 | 1,000 | **-0,016** |
| Comunic. normalizada | 0,923 | 0,978 | 0,978 | -0,016 | 1,000 |

Cuatro de las cinco metricas coinciden, con correlaciones de 0,86 a 0,98, y en
las cuatro la inflamacion es la mas proxima. Eso confirma la conclusion del
articulo de que el resultado se sostiene bajo distintas nociones de distancia.

## La comunicabilidad cruda invierte la conclusion

La quinta no concuerda con ninguna: correlacion de 0,09 con el camino minimo, y
**z positiva para las trece enfermedades**, es decir «mas lejos de lo esperado
por azar» en todos los casos, incluida la inflamacion.

La causa esta en el espectro. Los ocho autovalores mayores del interactoma son
131,3, 92,7, 69,6, 63,7, 59,1, 55,8, 54,0 y 52,3; como `exp(A)` pondera cada
termino por `exp(lambda_k)`, el segundo pesa `exp(92,7 - 131,3) = 1,7e-17`
frente al primero, por debajo de la precision de un `double`. La matriz es
entonces de rango 1:

```
exp(A)_ij = exp(lambda_1) * v_i * v_j
```

y su logaritmo es la suma de dos terminos, uno por nodo. La medida deja de
depender de los caminos entre cada par y pasa a ser un producto de centralidades
de autovector: dos nodos resultan proximos por ser ambos centrales. Como las
dianas de la vitamina D incluyen nodos de centralidad alta y el modelo nulo
iguala el grado, el contraste da sistematicamente el signo contrario.

**Matiz importante.** La figura 1D del articulo no grafica la z, sino la AMSPL
normalizada, y ahi la comunicabilidad si acompana a las demas: la correlacion
de Spearman sobre las puntuaciones crudas es de 0,75 a 0,81 frente a 0,99 entre
las otras cuatro. La degeneracion no rompe el orden de las puntuaciones, sino
la conclusion estadistica que se obtiene al contrastarlas con el modelo nulo.

Por eso `netmedr` avisa cuando detecta el caso y ofrece
`communicability_normalized`, que es `exp(D^-1/2 A D^-1/2)`. Su radio espectral
es 1, de modo que todos los autovalores contribuyen (hicieron falta 12 terminos
de la serie), conserva la informacion de los pares y concuerda con el camino
minimo con una correlacion de 0,923.
