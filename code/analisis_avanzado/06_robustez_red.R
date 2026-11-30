
# ANALISIS 06: ROBUSTEZ DE LA RED HPO
# HP:0012347 - Eliminacion de proteinas

suppressPackageStartupMessages(library(igraph))

set.seed(123)

dir_res <- "results/analisis_avanzado"

g <- readRDS(file.path(dir_res, "red_hpo.rds"))

stopifnot(
  !is_directed(g),
  is_simple(g),
  vcount(g) == 41,
  ecount(g) == 106
)

# Trabajamos con la red no ponderada
if ("weight" %in% edge_attr_names(g)) {
  g <- delete_edge_attr(g, "weight")
}

B <- 1000
max_eliminaciones <- 10
genes <- V(g)$name

# Funcion para evaluar la red despues de eliminar nodos
evaluar_red <- function(grafo, eliminar = character(0)) {

  restante <- delete_vertices(grafo, eliminar)

  if (vcount(restante) == 0) {
    return(data.frame(
      eliminados = length(eliminar),
      componentes = 0,
      componente_mayor = 0,
      proporcion_mayor = NA_real_
    ))
  }

  comp <- components(restante)

  data.frame(
    eliminados = length(eliminar),
    componentes = comp$no,
    componente_mayor = max(comp$csize),
    proporcion_mayor = max(comp$csize) / vcount(restante)
  )
}

# Estado inicial
inicial <- evaluar_red(g)

cat("RED ORIGINAL\n")
print(inicial)

# Ranking de grado e intermediacion, calculados
# una sola vez sobre la red original
ranking_grado <- names(sort(
  degree(g),
  decreasing = TRUE
))

ranking_intermediacion <- names(sort(
  betweenness(g, normalized = TRUE),
  decreasing = TRUE
))

# Evaluar la eliminacion individual de cada proteina
impacto_individual <- do.call(
  rbind,
  lapply(genes, function(gen) {

    res <- evaluar_red(g, gen)

    data.frame(
      gen = gen,
      grado = as.numeric(degree(g, v = gen)),
      intermediacion = as.numeric(
        betweenness(g, v = gen, normalized = TRUE)
      ),
      componentes = res$componentes,
      componente_mayor = res$componente_mayor,
      proporcion_mayor = res$proporcion_mayor,
      incremento_componentes =
        res$componentes - inicial$componentes
    )
  })
)

impacto_individual <- impacto_individual[
  order(
    -impacto_individual$incremento_componentes,
    impacto_individual$componente_mayor,
    -impacto_individual$intermediacion
  ),
]

write.csv(
  impacto_individual,
  file.path(dir_res, "robustez_impacto_individual.csv"),
  row.names = FALSE
)

cat("\nPROTEINAS CON MAYOR IMPACTO INDIVIDUAL\n")
print(head(impacto_individual, 12), row.names = FALSE)

# Eliminacion dirigida siguiendo rankings fijos
evaluar_estrategia <- function(orden, nombre) {

  do.call(
    rbind,
    lapply(0:max_eliminaciones, function(k) {

      eliminados <- if (k == 0) {
        character(0)
      } else {
        orden[seq_len(k)]
      }

      res <- evaluar_red(g, eliminados)
      res$estrategia <- nombre
      res
    })
  )
}

dirigida_grado <- evaluar_estrategia(
  ranking_grado, "Mayor grado"
)

dirigida_intermediacion <- evaluar_estrategia(
  ranking_intermediacion, "Mayor intermediacion"
)

# Eliminaciones aleatorias acumulativas
aleatorias <- do.call(
  rbind,
  lapply(seq_len(B), function(i) {

    orden <- sample(genes)

    res <- evaluar_estrategia(
      orden, "Aleatoria"
    )

    res$simulacion <- i
    res
  })
)

# Resumen de las simulaciones aleatorias
resumen_aleatorio <- aggregate(
  cbind(componentes, componente_mayor,
        proporcion_mayor) ~ eliminados,
  data = aleatorias,
  FUN = mean
)

resumen_aleatorio$estrategia <- "Aleatoria (media)"

# Unir los resultados
comparacion <- rbind(
  dirigida_grado,
  dirigida_intermediacion,
  resumen_aleatorio[, names(dirigida_grado)]
)

write.csv(
  comparacion,
  file.path(dir_res, "robustez_comparacion.csv"),
  row.names = FALSE
)

write.csv(
  aleatorias,
  file.path(dir_res, "robustez_simulaciones.csv"),
  row.names = FALSE
)

# Graficos de robustez
pdf(
  file.path(dir_res, "robustez_red.pdf"),
  width = 11,
  height = 5
)

par(mfrow = c(1, 2), mar = c(5, 4, 4, 1))

# Numero de componentes
plot(
  dirigida_grado$eliminados,
  dirigida_grado$componentes,
  type = "b", pch = 16, col = "red",
  ylim = range(comparacion$componentes),
  xlab = "Proteinas eliminadas",
  ylab = "Numero de componentes",
  main = "Fragmentacion de la red"
)

lines(
  dirigida_intermediacion$eliminados,
  dirigida_intermediacion$componentes,
  type = "b", pch = 17, col = "blue"
)

lines(
  resumen_aleatorio$eliminados,
  resumen_aleatorio$componentes,
  type = "b", pch = 15, col = "darkgreen"
)

legend(
  "topleft",
  legend = c("Mayor grado", "Mayor intermediacion",
             "Aleatoria (media)"),
  col = c("red", "blue", "darkgreen"),
  lty = 1, pch = c(16, 17, 15),
  bty = "n", cex = 0.8
)

# Proporcion en la componente mayor
plot(
  dirigida_grado$eliminados,
  dirigida_grado$proporcion_mayor,
  type = "b", pch = 16, col = "red",
  ylim = range(comparacion$proporcion_mayor),
  xlab = "Proteinas eliminadas",
  ylab = "Proporcion de nodos restantes",
  main = "Tamano relativo de la componente mayor"
)

lines(
  dirigida_intermediacion$eliminados,
  dirigida_intermediacion$proporcion_mayor,
  type = "b", pch = 17, col = "blue"
)

lines(
  resumen_aleatorio$eliminados,
  resumen_aleatorio$proporcion_mayor,
  type = "b", pch = 15, col = "darkgreen"
)

legend(
  "topright",
  legend = c("Mayor grado", "Mayor intermediacion",
             "Aleatoria (media)"),
  col = c("red", "blue", "darkgreen"),
  lty = 1, pch = c(16, 17, 15),
  bty = "n", cex = 0.8
)

dev.off()

cat("\nCOMPARACION DE ESTRATEGIAS\n")
print(comparacion, row.names = FALSE)

cat("\nAnalisis 06 finalizado.\n")
