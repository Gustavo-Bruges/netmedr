# netmedr 0.2.0

* Nuevas metricas de distancia en `nm_distances()`: `random_walk`,
  `biased_random_walk`, `communicability` y `communicability_normalized`.
  Se calculan por iteracion de punto fijo y por desarrollo espectral sobre la
  matriz dispersa, en lugar de invertir o exponenciar una matriz densa, lo que
  las hace viables en redes de decenas de miles de nodos.
* `nm_distances()` avisa cuando `exp(A)` es numericamente de rango 1 y la
  comunicabilidad degenera en un producto de centralidades de autovector.
* `nm_proximity()` avisa cuando los dos conjuntos de nodos se solapan, y
  `nm_screening()` informa del solapamiento en la columna `n_overlap`.
* El primer argumento de metrica de `nm_distances()` pasa a ser `metric`;
  `weighted` queda en tercer lugar.
* Nueva vignette, `vignette("netmedr")`, con el flujo completo sobre una red de
  ejemplo y los dos resultados de la validacion que conviene tener presentes al
  interpretar: el solapamiento de los conjuntos y la degeneracion de la
  comunicabilidad cruda. Se construye con `knitr` y el paquete `markdown`, sin
  necesidad de pandoc ni de LaTeX.

# netmedr 0.1.0

* Primera version: `nm_distances()`, `nm_lcc_significance()`,
  `nm_proximity()`, `nm_separation()`, `nm_screening()` y los modelos nulos.
