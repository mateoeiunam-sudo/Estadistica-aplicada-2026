# =============================================================================
# Ejercicios propuestos: Distribución Uniforme Discreta
# Fuente: cyebram/Estadistica_Aplicada_2026 -> 4_VA_Discretas/uniforme_discreta.qmd
#   X uniforme en {a, a+1, ..., b}:  f(x) = 1/(b - a + 1)
#   E(X) = (a + b)/2,   Var(X) = ((b - a + 1)^2 - 1)/12
# =============================================================================

library(tidyverse)
library(gridExtra)

set.seed(2026)

# -----------------------------------------------------------------------------
# Ejercicio 1. 500 observaciones de una uniforme discreta en {0, 1, 2, 3, 4}
# -----------------------------------------------------------------------------
valores <- 0:4
n_obs <- 500
sim_unif <- sample(valores, size = n_obs, replace = TRUE)

frecuencias <- tibble(x = valores) |>
  mutate(
    Observada = map_int(x, \(v) sum(sim_unif == v)),
    Esperada = n_obs / length(valores),
    Frec_rel_observada = Observada / n_obs,
    Prob_teorica = 1 / length(valores)
  )

cat("\n--- Ejercicio 1: Frecuencias observadas vs teóricas ---\n")
print(frecuencias)

cat("\nMedia observada:", mean(sim_unif), " | teórica:", mean(valores), "\n")
cat("Varianza observada:", round(var(sim_unif), 4),
    " | teórica:", (length(valores)^2 - 1) / 12, "\n")

chi <- chisq.test(frecuencias$Observada, p = rep(1 / 5, 5))
cat("Prueba chi-cuadrada de uniformidad: X^2 =", round(chi$statistic, 4),
    ", gl =", chi$parameter, ", p-valor =", round(chi$p.value, 4), "\n")
cat(ifelse(chi$p.value > 0.05,
           "No se rechaza H0: los datos son compatibles con la uniforme discreta.\n",
           "Se rechaza H0 al 5%.\n"))

g_frec <- frecuencias |>
  select(x, Observada, Esperada) |>
  pivot_longer(-x, names_to = "Tipo", values_to = "Frecuencia") |>
  ggplot(aes(x = factor(x), y = Frecuencia, fill = Tipo)) +
  geom_col(position = "dodge") +
  scale_fill_manual(values = c("Observada" = "steelblue", "Esperada" = "orange")) +
  labs(title = "Uniforme discreta en {0,...,4}: 500 observaciones",
       x = "x", y = "Frecuencia absoluta", fill = NULL) +
  theme_minimal()

# Frecuencia relativa acumulada a medida que crece el número de observaciones
convergencia <- map_dfr(valores, \(v) tibble(
  x = factor(v), n = 1:n_obs, frec_rel = cumsum(sim_unif == v) / (1:n_obs)
))
g_conv <- ggplot(convergencia, aes(x = n, y = frec_rel, color = x)) +
  geom_line() +
  geom_hline(yintercept = 0.2, linetype = "dashed") +
  labs(title = "Convergencia de las frecuencias relativas a 1/5",
       x = "Número de observaciones", y = "Frecuencia relativa", color = "x") +
  theme_minimal()

grid.arrange(g_frec, g_conv, ncol = 2)

# -----------------------------------------------------------------------------
# Ejercicio 2. TCL: k = 1000 muestras de tamaño n = 50 de una uniforme discreta
#              en {1, 2, ..., 10}
# -----------------------------------------------------------------------------
soporte <- 1:10
k_tcl <- 1000
n_tcl <- 50

mu_pob <- (min(soporte) + max(soporte)) / 2                  # 5.5
var_pob <- (length(soporte)^2 - 1) / 12                      # 8.25
se_teo <- sqrt(var_pob / n_tcl)

medias <- replicate(k_tcl, mean(sample(soporte, n_tcl, replace = TRUE)))

cat("\n--- Ejercicio 2: TCL con uniforme discreta en {1,...,10} ---\n")
cat("mu =", mu_pob, " | media de las medias =", round(mean(medias), 4), "\n")
cat("sigma/sqrt(n) =", round(se_teo, 4),
    " | desv. est. de las medias =", round(sd(medias), 4), "\n")
sw <- shapiro.test(medias)
cat("Shapiro-Wilk: W =", round(sw$statistic, 4), ", p-valor =", round(sw$p.value, 4), "\n")
cat("Proporción de medias en mu ± 1.96·SE:",
    mean(abs(medias - mu_pob) <= 1.96 * se_teo), "(esperado ≈ 0.95)\n")

g_pob <- ggplot(tibble(x = soporte, prob = 1 / 10), aes(x = factor(x), y = prob)) +
  geom_col(fill = "grey60") +
  labs(title = "Distribución original U{1,...,10}", x = "x", y = "f(x)") +
  theme_minimal()

g_medias <- ggplot(tibble(media = medias), aes(x = media)) +
  geom_histogram(aes(y = after_stat(density)), bins = 25,
                 fill = "lightblue", color = "white") +
  stat_function(fun = dnorm, args = list(mean = mu_pob, sd = se_teo),
                color = "red", linewidth = 1) +
  labs(title = "Medias muestrales (n = 50, k = 1000)",
       subtitle = sprintf("Curva roja: N(%.1f, %.3f)", mu_pob, se_teo),
       x = "Media muestral", y = "Densidad") +
  theme_minimal()

g_qq <- ggplot(tibble(media = medias), aes(sample = media)) +
  stat_qq(color = "steelblue") + stat_qq_line(color = "red") +
  labs(title = "Q-Q normal de las medias", x = "Teóricos", y = "Muestrales") +
  theme_minimal()

grid.arrange(g_pob, g_medias, g_qq, ncol = 3)
