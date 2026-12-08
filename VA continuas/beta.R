# =============================================================================
# Ejercicios propuestos: Distribución Beta
# Fuente: cyebram/Estadistica_Aplicada_2026 -> 5_VA_Continuas/beta.qmd
#   X ~ beta(a, b):  f(x) = x^(a-1) (1-x)^(b-1) / B(a, b),  0 < x < 1
#   E(X) = a/(a + b),  Var(X) = ab / ((a + b)^2 (a + b + 1))
# =============================================================================

library(tidyverse)
library(gridExtra)

set.seed(2026)

a <- 2; b <- 5
media_teo <- a / (a + b)                              # 0.2857
var_teo <- a * b / ((a + b)^2 * (a + b + 1))          # 0.02551

# -----------------------------------------------------------------------------
# Ejercicio 1. Muestras de tamaño 100 a 10000 de beta(2, 5)
# -----------------------------------------------------------------------------
tamanos <- seq(100, 10000, by = 100)

convergencia <- map_dfr(tamanos, \(n) {
  x <- rbeta(n, a, b)
  tibble(n = n, media = mean(x), varianza = var(x))
})

# Bandas de +-2 errores estándar para la media
convergencia <- convergencia |>
  mutate(li_media = media_teo - 2 * sqrt(var_teo / n),
         ls_media = media_teo + 2 * sqrt(var_teo / n))

# 1) Convergencia de la media
g_media <- ggplot(convergencia, aes(x = n)) +
  geom_ribbon(aes(ymin = li_media, ymax = ls_media), fill = "grey85") +
  geom_line(aes(y = media), color = "steelblue") +
  geom_hline(yintercept = media_teo, color = "red", linetype = "dashed") +
  labs(title = "Convergencia de la media muestral",
       subtitle = sprintf("Roja: E(X) = 2/7 = %.4f; gris: +-2 errores estándar", media_teo),
       x = "Tamaño de muestra", y = "Media muestral") +
  theme_minimal()

# 2) Convergencia de la varianza
g_var <- ggplot(convergencia, aes(x = n, y = varianza)) +
  geom_line(color = "darkgreen") +
  geom_hline(yintercept = var_teo, color = "red", linetype = "dashed") +
  labs(title = "Convergencia de la varianza muestral",
       subtitle = sprintf("Roja: Var(X) = 10/392 = %.5f", var_teo),
       x = "Tamaño de muestra", y = "Varianza muestral") +
  theme_minimal()

grid.arrange(g_media, g_var, ncol = 2)

cat("\n--- Ejercicio 1 ---\n")
cat("E(X) teórica =", round(media_teo, 5), "| Var(X) teórica =", round(var_teo, 5), "\n")
print(convergencia |> filter(n %in% c(100, 500, 1000, 5000, 10000)) |>
        select(n, media, varianza) |>
        mutate(err_media = abs(media - media_teo), err_var = abs(varianza - var_teo)))

# 3) Histograma de la muestra más grande con la densidad teórica
muestra_grande <- tibble(x = rbeta(10000, a, b))
g_hist <- ggplot(muestra_grande, aes(x = x)) +
  geom_histogram(aes(y = after_stat(density)), bins = 50, boundary = 0,
                 fill = "lightblue", color = "black", alpha = 0.7) +
  stat_function(fun = dbeta, args = list(shape1 = a, shape2 = b),
                color = "red", linewidth = 1.1, n = 400) +
  geom_vline(xintercept = media_teo, linetype = "dashed") +
  labs(title = "Muestra de tamaño 10,000 de beta(2, 5) y su densidad teórica",
       subtitle = "Línea punteada: media teórica 2/7", x = "x", y = "Densidad") +
  theme_minimal()
print(g_hist)

# -----------------------------------------------------------------------------
# Ejercicio 2. Verificación del TCL con beta(2, 5)
# -----------------------------------------------------------------------------
asimetria <- function(x) mean((x - mean(x))^3) / sd(x)^3
asim_pob <- 2 * (b - a) * sqrt(a + b + 1) / ((a + b + 2) * sqrt(a * b))  # 0.596

tamanos_tcl <- c(2, 5, 10, 30, 50, 100)
k <- 1000
medias <- map_dfr(tamanos_tcl, \(n) tibble(n = n, media = replicate(k, mean(rbeta(n, a, b))))) |>
  mutate(n_factor = factor(paste("n =", n), levels = paste("n =", tamanos_tcl)))

cat("\n--- Ejercicio 2: TCL con beta(2, 5) ---\n")
cat("Asimetría de beta(2, 5):", round(asim_pob, 4), "\n")
print(medias |> group_by(n) |>
        summarise(media_de_medias = mean(media), mu = media_teo,
                  sd_de_medias = sd(media), se_teorico = sqrt(var_teo / first(n)),
                  asimetria = asimetria(media), asim_teorica = asim_pob / sqrt(first(n)),
                  shapiro_p = shapiro.test(media)$p.value),
      width = Inf)

curvas <- map_dfr(tamanos_tcl, \(n) {
  se <- sqrt(var_teo / n)
  tibble(n_factor = factor(paste("n =", n), levels = paste("n =", tamanos_tcl)),
         x = seq(media_teo - 4 * se, media_teo + 4 * se, length.out = 200),
         y = dnorm(x, media_teo, se))
})

g_tcl <- ggplot(medias, aes(x = media)) +
  geom_histogram(aes(y = after_stat(density)), bins = 30,
                 fill = "lightblue", color = "black", alpha = 0.7) +
  geom_line(data = curvas, aes(x = x, y = y), color = "red", linewidth = 1) +
  facet_wrap(~ n_factor, scales = "free", ncol = 3) +
  labs(title = "TCL: medias muestrales de beta(2, 5)",
       subtitle = "Curva roja: N(2/7, Var(X)/n)", x = "Media muestral", y = "Densidad") +
  theme_minimal()
print(g_tcl)

g_qq <- ggplot(medias, aes(sample = media)) +
  stat_qq(size = 0.6, color = "steelblue") + stat_qq_line(color = "red") +
  facet_wrap(~ n_factor, scales = "free", ncol = 3) +
  labs(title = "Q-Q normal de las medias de beta(2, 5)", x = "Teóricos", y = "Muestrales") +
  theme_minimal()
print(g_qq)
