
# ANALISIS 05: REDES ALEATORIZADAS
# HP:0012347 - Comparacion con modelo nulo

suppressPackageStartupMessages(library(igraph))

set.seed(123)

dir_res <- "results/analisis_avanzado"
g <- readRDS(file.path(dir_res, "red_hpo.rds"))

# Eliminar el atributo weight solo si existe
if ("weight" %in% edge_attr_names(g)) {
  g <- delete_edge_attr(g, "weight")
}

stopifnot(
  !is_directed(g),
  is_simple(g),
  vcount(g) == 41,
  ecount(g) == 106
)

B <- 1000
intercambios <- 20 * ecount(g)

# Metricas de la red original
trans_original <- transitivity(g, type = "global")

set.seed(123)
louvain_original <- cluster_louvain(g, weights = NA)
mod_original <- modularity(louvain_original)

# Guardar simulaciones
sim <- data.frame(
  simulacion = seq_len(B),
  transitividad = numeric(B),
  modularidad = numeric(B),
  componentes = integer(B)
)

cat("RED ORIGINAL\n")
cat("Nodos:", vcount(g), "\n")
cat("Aristas:", ecount(g), "\n")
cat("Transitividad:", trans_original, "\n")
cat("Modularidad:", mod_original, "\n")
cat("Componentes:", components(g)$no, "\n\n")

# Aleatorizacion conservando grado
for (i in seq_len(B)) {

  g_rand <- rewire(
    g,
    with = keeping_degseq(
      loops = FALSE,
      niter = intercambios
    )
  )

  # Comprobaciones
  stopifnot(
    is_simple(g_rand),
    vcount(g_rand) == vcount(g),
    ecount(g_rand) == ecount(g),
    identical(
      as.numeric(degree(g_rand)),
      as.numeric(degree(g))
    )
  )

  sim$transitividad[i] <- transitivity(
    g_rand, type = "global"
  )

  sim$modularidad[i] <- modularity(
    cluster_louvain(g_rand, weights = NA)
  )

  sim$componentes[i] <- components(g_rand)$no
}

# P-valores empiricos unilaterales
p_trans <- (
  1 + sum(sim$transitividad >= trans_original)
) / (B + 1)

p_mod <- (
  1 + sum(sim$modularidad >= mod_original)
) / (B + 1)

# Resumen estadistico
resumen <- data.frame(
  metrica = c("Transitividad", "Modularidad"),
  original = c(trans_original, mod_original),
  media_aleatoria = c(
    mean(sim$transitividad),
    mean(sim$modularidad)
  ),
  sd_aleatoria = c(
    sd(sim$transitividad),
    sd(sim$modularidad)
  ),
  p_empirico = c(p_trans, p_mod)
)

cat("RESULTADOS\n")
print(resumen, row.names = FALSE)

cat("\nComponentes de redes aleatorias:\n")
print(table(sim$componentes))

# Exportar CSV
write.csv(
  resumen,
  file.path(dir_res, "resumen_redes_aleatorizadas.csv"),
  row.names = FALSE
)

write.csv(
  sim,
  file.path(dir_res, "simulaciones_redes_aleatorizadas.csv"),
  row.names = FALSE
)

# Graficos

# Graficos: comparacion con el modelo nulo

pdf(
  file.path(dir_res, "redes_aleatorizadas.pdf"),
  width = 11,
  height = 5
)

par(mfrow = c(1, 2), mar = c(5, 4, 4, 1))

# Transitividad
hist(
  sim$transitividad,
  breaks = 25,
  xlim = c(0, 0.70),
  col = "lightblue",
  border = "white",
  main = "Transitividad",
  xlab = "Transitividad global"
)

abline(
  v = trans_original,
  col = "red",
  lwd = 3
)

legend(
  "topright",
  legend = "Red original",
  col = "red",
  lwd = 3,
  bty = "n"
)

# Modularidad
hist(
  sim$modularidad,
  breaks = 25,
  xlim = c(0.20, 0.65),
  col = "lightblue",
  border = "white",
  main = "Modularidad de Louvain",
  xlab = "Modularidad"
)

abline(
  v = mod_original,
  col = "red",
  lwd = 3
)

legend(
  "topright",
  legend = "Red original",
  col = "red",
  lwd = 3,
  bty = "n"
)

dev.off()

cat("\nAnalisis 05 finalizado.\n")
