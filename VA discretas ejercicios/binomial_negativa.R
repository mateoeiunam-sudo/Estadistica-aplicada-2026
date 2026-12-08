# =============================================================================
# Ejercicios propuestos: Distribución Binomial Negativa
# Fuente: cyebram/Estadistica_Aplicada_2026 -> 4_VA_Discretas/binomial_negativa.qmd
#
# Convención del curso (y de R): X = número de fracasos antes del r-ésimo éxito
#   f(x) = choose(r + x - 1, x) p^r (1 - p)^x,  x = 0, 1, 2, ...
#   E(X) = r(1 - p)/p,   Var(X) = r(1 - p)/p^2
# =============================================================================

library(tidyverse)
library(gridExtra)

set.seed(2026)

# -----------------------------------------------------------------------------
# Ejercicio 1. Función (r, p, n_sim) que compara la suma de r geométricas
#              independientes con la binomial negativa BinNeg(r, p).
# -----------------------------------------------------------------------------
comparar_geom_binneg <- function(r, p, n_sim = 10000) {
  stopifnot(r >= 1, r == round(r), p > 0, p <= 1, n_sim >= 1)

  # Suma de r geométricas independientes (cada una cuenta fracasos antes del 1er éxito)
  suma_geom <- replicate(n_sim, sum(rgeom(r, prob = p)))
  # Binomial negativa simulada directamente
  binneg_sim <- rnbinom(n_sim, size = r, prob = p)

  k_max <- max(c(suma_geom, binneg_sim, qnbinom(0.995, size = r, prob = p)))
  k_vals <- 0:k_max

  datos <- tibble(
    k = k_vals,
    `Suma de geométricas` = map_dbl(k_vals, \(v) mean(suma_geom == v)),
    `BinNeg simulada` = map_dbl(k_vals, \(v) mean(binneg_sim == v))
  ) |>
    pivot_longer(-k, names_to = "Fuente", values_to = "frec_rel")

  teorica <- tibble(k = k_vals, prob = dnbinom(k_vals, size = r, prob = p))

  media_teo <- r * (1 - p) / p
  var_teo <- r * (1 - p) / p^2

  resumen <- tibble(
    Fuente = c("Suma de geométricas", "BinNeg simulada", "Teórico"),
    Media = c(mean(suma_geom), mean(binneg_sim), media_teo),
    Varianza = c(var(suma_geom), var(binneg_sim), var_teo)
  )

  g_fp <- ggplot(datos, aes(x = k, y = frec_rel, fill = Fuente)) +
    geom_col(position = "dodge", alpha = 0.7) +
    geom_point(data = teorica, aes(x = k, y = prob), inherit.aes = FALSE,
               color = "black", size = 1.5) +
    geom_line(data = teorica, aes(x = k, y = prob), inherit.aes = FALSE,
              color = "black") +
    scale_fill_manual(values = c("Suma de geométricas" = "steelblue",
                                 "BinNeg simulada" = "orange")) +
    labs(title = sprintf("Suma de %d geométricas vs BinNeg(r = %d, p = %.2f)", r, r, p),
         subtitle = sprintf("n_sim = %d. Puntos negros: f(x) teórica", n_sim),
         x = "Número de fracasos", y = "Frecuencia relativa", fill = NULL) +
    theme_minimal() +
    theme(legend.position = "bottom")

  ecdf_datos <- tibble(valor = c(suma_geom, binneg_sim),
                       Fuente = rep(c("Suma de geométricas", "BinNeg simulada"),
                                    each = n_sim))
  g_fda <- ggplot(ecdf_datos, aes(x = valor, color = Fuente)) +
    stat_ecdf(geom = "step", linewidth = 0.9) +
    stat_function(fun = \(x) pnbinom(floor(x), size = r, prob = p),
                  aes(color = "Teórica"), linetype = "dashed", n = 1000) +
    scale_color_manual(values = c("Suma de geométricas" = "steelblue",
                                  "BinNeg simulada" = "orange",
                                  "Teórica" = "black")) +
    labs(title = "Funciones de distribución acumulada",
         x = "Número de fracasos", y = "F(x)", color = NULL) +
    theme_minimal() +
    theme(legend.position = "bottom")

  grafico <- arrangeGrob(g_fp, g_fda, ncol = 2)
  grid::grid.newpage()
  grid::grid.draw(grafico)

  invisible(list(resumen = resumen, grafico = grafico,
                 suma_geom = suma_geom, binneg = binneg_sim))
}

cat("\n--- Ejercicio 1: Suma de geométricas vs Binomial negativa ---\n")
res1 <- comparar_geom_binneg(r = 5, p = 0.4, n_sim = 10000)
print(res1$resumen)

# Prueba de Kolmogorov-Smirnov de dos muestras (orientativa por ser discretas)
ks <- suppressWarnings(ks.test(res1$suma_geom, res1$binneg))
cat("KS de dos muestras: D =", round(ks$statistic, 4),
    "(D pequeño => ambas muestras tienen la misma distribución)\n")

# Otro ejemplo con otros parámetros
res1b <- comparar_geom_binneg(r = 3, p = 0.25, n_sim = 5000)
print(res1b$resumen)

# -----------------------------------------------------------------------------
# Ejercicio 2. TCL: k = 1000 muestras de tamaño 50 de una BinNeg(r, p)
#   (No es la aproximación normal de la BinNeg: aquí se estudia la distribución
#    de la MEDIA MUESTRAL, que por el TCL es aprox. N(mu, sigma^2 / n).)
# -----------------------------------------------------------------------------
k_tcl <- 1000
n_tcl <- 50
r_tcl <- 3
p_tcl <- 0.3   # distribución original muy asimétrica a la derecha

mu_pob <- r_tcl * (1 - p_tcl) / p_tcl
sigma_pob <- sqrt(r_tcl * (1 - p_tcl) / p_tcl^2)
se_teo <- sigma_pob / sqrt(n_tcl)

medias <- replicate(k_tcl, mean(rnbinom(n_tcl, size = r_tcl, prob = p_tcl)))

cat("\n--- Ejercicio 2: TCL con BinNeg(r = 3, p = 0.3) ---\n")
cat("Media poblacional mu =", round(mu_pob, 4),
    " | media de las medias =", round(mean(medias), 4), "\n")
cat("sigma/sqrt(n) =", round(se_teo, 4),
    " | desv. est. de las medias =", round(sd(medias), 4), "\n")
sw <- shapiro.test(medias)
cat("Shapiro-Wilk sobre las medias: W =", round(sw$statistic, 4),
    ", p-valor =", round(sw$p.value, 4), "\n")

# Distribución original (asimétrica) vs distribución de las medias (normal)
pob <- tibble(x = 0:40, prob = dnbinom(0:40, size = r_tcl, prob = p_tcl))
g_pob <- ggplot(pob, aes(x = x, y = prob)) +
  geom_col(fill = "grey60") +
  labs(title = "Distribución original BinNeg(3, 0.3)",
       x = "Número de fracasos", y = "f(x)") +
  theme_minimal()

g_medias <- ggplot(tibble(media = medias), aes(x = media)) +
  geom_histogram(aes(y = after_stat(density)), bins = 30,
                 fill = "lightblue", color = "white") +
  stat_function(fun = dnorm, args = list(mean = mu_pob, sd = se_teo),
                color = "red", linewidth = 1) +
  labs(title = "Medias muestrales (n = 50, k = 1000)",
       subtitle = sprintf("Curva roja: N(%.2f, %.3f) del TCL", mu_pob, se_teo),
       x = "Media muestral", y = "Densidad") +
  theme_minimal()

g_qq <- ggplot(tibble(media = medias), aes(sample = media)) +
  stat_qq(color = "steelblue") +
  stat_qq_line(color = "red") +
  labs(title = "Q-Q normal de las medias", x = "Teóricos", y = "Muestrales") +
  theme_minimal()

grid.arrange(g_pob, g_medias, g_qq, ncol = 3)
