# netmedr

Medicina de redes en R: localizacion de un conjunto de genes, proximidad y
separacion entre conjuntos, y cribado masivo de pares de farmaco y enfermedad,
con significancia estadistica frente a modelos nulos que conservan el grado.

El nucleo esta en C++. Las distancias entre todos los pares de nodos se
calculan una sola vez y se reutilizan en cada iteracion del modelo nulo, que es
lo que hace viable el cribado a gran escala en un ordenador de sobremesa.

## Instalacion

```r
# install.packages("remotes")
remotes::install_github("Gustavo-Bruges/netmedr")
```

Para instalarlo con la vignette incluida:

```r
remotes::install_github("Gustavo-Bruges/netmedr", build_vignettes = TRUE)
```

Desde una copia local del codigo:

```sh
R CMD INSTALL netmedr
```

Necesita un compilador de C++ con OpenMP. Sin OpenMP el paquete funciona, pero
con un solo hilo: compruebelo con `nm_has_openmp()`.

## Uso

```r
library(netmedr)
options(netmedr.threads = parallel::detectCores())

ppi <- nm_largest_component(ppi)          # la proximidad exige una red conexa
d   <- nm_distances(ppi)                  # una sola vez, 4 bytes por par
nulo <- nm_null_model(ppi, "degree_binning", bin_size = 100)

# Otras metricas: random_walk, biased_random_walk, communicability,
# communicability_normalized
d_rw <- nm_distances(ppi, "random_walk")

# El conjunto de genes, se agrupa en una region de la red?
nm_lcc_significance(ppi, genes_enfermedad, null_model = nulo)

# Estan las dianas del farmaco mas cerca de la enfermedad de lo esperado?
nm_proximity(ppi, d, targets = dianas, sources = genes_enfermedad,
             null_model = nulo)

# Miles de pares de una vez, con correccion por comparaciones multiples
nm_screening(ppi, d, targets = lista_farmacos, sources = lista_enfermedades,
             null_model = nulo)
```

`nm_distances()` devuelve un puntero a memoria de C++ que no sobrevive al
cierre de la sesion. Para conservarlo use `nm_write_distances()` y
`nm_read_distances()`.

### Metricas

| Metrica | Que mide | Coste en 18.642 nodos |
|---|---|---|
| `shortest_path` | Saltos, o suma de pesos | 1,9 s |
| `random_walk` | Paseo aleatorio con reinicio | 45 s |
| `biased_random_walk` | Igual, penalizando los nodos muy conectados | 48 s |
| `communicability` | `exp(A)`, por desarrollo espectral | 1,2 s |
| `communicability_normalized` | `exp(D^-1/2 A D^-1/2)` | 16 s |

Para cualquier otra, calculela fuera y pasela con
`nm_distances_from_matrix()`.

**Cuidado con `communicability`.** En un interactoma dominado por nodos muy
conectados, `exp(A)` es numericamente de rango 1 y la medida degenera en un
producto de centralidades de autovector. El paquete avisa cuando ocurre; la
variante normalizada no tiene ese problema.

## Relacion con otros paquetes

[NetSci](https://cran.r-project.org/package=NetSci) (CRAN, GPL-2) ya calcula
LCC, proximidad y separacion en R. `netmedr` se diferencia en el nucleo
compilado, la reutilizacion de la matriz de distancias, la proximidad
simetrica, los modelos nulos por fuerza y definidos por el usuario, la
reproducibilidad a partir de una sola semilla y la correccion por comparaciones
multiples en el cribado.

El metodo procede de
[NetMedPy](https://github.com/menicgiulia/NetMedPy) (Python), que a su vez
implementa a Guney et al. (2016) y Menche et al. (2015). `netmedr` es una
reimplementacion a partir de las formulas publicadas, no una traduccion del
codigo, y se aparta de NetMedPy en cuatro puntos deliberados:

| Punto | NetMedPy | netmedr |
|---|---|---|
| Agrupamiento por grado | Un nodo cuyo grado cierra un intervalo se muestrea del intervalo siguiente | Cada nodo se asigna directamente a su grupo |
| Valor p | Sin correccion, puede valer exactamente 0 | Con correccion `+1`; `pseudocount = FALSE` reproduce el original |
| Semilla | Sin parametro; el cribado en paralelo no es reproducible | Semilla explicita; el resultado no depende del numero de hilos |
| Comparaciones multiples | No se corrigen | `p_adjusted` en `nm_screening()` |

Las dos primeras diferencias cambian los valores: compare siempre con
`pseudocount = FALSE` antes de atribuir una discrepancia a un error.

## Validacion

`inst/validation/vitamin_d.R` reproduce el caso de vitamina D del articulo de
NetMedPy, con el interactoma de 18.642 nodos y 354.650 aristas que publican los
autores. El informe completo esta en
[`inst/validation/RESULTS.md`](inst/validation/RESULTS.md).

Resumen: el orden de las 13 enfermedades reproduce la conclusion del articulo,
y el calculo entero tarda 2,1 s con 20 nucleos (1,9 s de distancias mas 0,3 s
de 13.000 iteraciones del modelo nulo).

Dos resultados que conviene conocer antes de usar la medida:

- El valor de z depende del modelo nulo. Para la inflamacion va de -6,7
  (sin control de grado) a -9,2 (grupos de 500 nodos); con grado exacto sale
  -7,8, frente al -7,64 publicado.
- Once de las quince dianas de la vitamina D estan anotadas tambien como genes
  de inflamacion. Como la AMSPL incluye los pares de un nodo consigo mismo, esos
  pares aportan distancia 0. Al excluirlos con `exclude_self = TRUE`, de las
  trece enfermedades solo el deficit de vitamina D sigue siendo significativo.

## Advertencia sobre la interpretacion

La proximidad mide topologia, no biologia. En una red construida por mineria de
literatura, un nodo con miles de vecinos acorta casi todas las rutas, y si la
enfermedad es un nodo de la propia red, medir la cercania de un farmaco a ella
refleja en parte lo que ya dice esa literatura. Para controlar el sesgo de
estudio, `nm_null_custom()` permite restringir el muestreo a nodos con un
numero comparable de publicaciones.

## Licencia

MIT.

## Referencias

- Guney E, Menche J, Vidal M, Barabasi A-L (2016). Network-based in silico drug
  efficacy screening. *Nature Communications* 7:10331.
- Menche J, Sharma A, Kitsak M, et al. (2015). Uncovering disease-disease
  relationships through the incomplete human interactome. *Science* 347:1257601.
- Aldana A, Sebek M, Ispirova G, et al. (2025). NetMedPy: a Python package for
  large-scale network medicine screening. *Bioinformatics* 41(9):btaf338.
