# =============================================================================
# Ejercicio propuesto: Distribución Exponencial
# Fuente: cyebram/Estadistica_Aplicada_2026 -> 5_VA_Continuas/exponencial.qmd
#   X ~ exp(lambda):  f(x) = lambda e^(-lambda x),  x > 0
#   E(X) = 1/lambda,  Var(X) = 1/lambda^2,  Mediana = ln(2)/lambda
# =============================================================================

library(tidyverse)

set.seed(2026)

lambda <- 0.8
tamanos <- c(10, 50, 100, 500, 1000)

media_teo <- 1 / lambda
var_teo <- 1 / lambda^2
mediana_teo <- log(2) / lambda

muestras <- map_dfr(tamanos, \(n) tibble(n = n, x = rexp(n, rate = lambda))) |>
  mutate(n_factor = factor(paste("n =", n), levels = paste("n =", tamanos)))

# 1) y 2) Media, varianza y mediana muestrales vs teóricas
resumen <- muestras |>
  group_by(n) |>
  summarise(Media = mean(x), Varianza = var(x), Mediana = median(x), .groups = "drop") |>
  mutate(Err_media_pct = abs(Media - media_teo) / media_teo * 100,
         Err_var_pct = abs(Varianza - var_teo) / var_teo * 100,
         Err_mediana_pct = abs(Mediana - mediana_teo) / mediana_teo * 100)

cat("\n--- Valores teóricos para exp(0.8) ---\n")
cat("E(X) =", media_teo, "| Var(X) =", var_teo, "| Mediana =", round(mediana_teo, 4), "\n")
cat("\n--- Estadísticos muestrales y error relativo (%) ---\n")
print(resumen |> mutate(across(-n, \(v) round(v, 4))), width = Inf)
cat("Conforme n crece los errores relativos tienden a disminuir (ley de los grandes números).\n")

g_est <- resumen |>
  select(n, Media, Varianza, Mediana) |>
  pivot_longer(-n, names_to = "Estadistico", values_to = "Muestral") |>
  mutate(Teorico = case_when(Estadistico == "Media" ~ media_teo,
                             Estadistico == "Varianza" ~ var_teo,
                             TRUE ~ mediana_teo)) |>
  ggplot(aes(x = n)) +
  geom_line(aes(y = Muestral), color = "steelblue") +
  geom_point(aes(y = Muestral), color = "steelblue", size = 2.5) +
  geom_hline(aes(yintercept = Teorico), color = "red", linetype = "dashed") +
  facet_wrap(~ Estadistico, scales = "free_y") +
  scale_x_log10(breaks = tamanos) +
  labs(title = "Estadísticos muestrales (azul) vs teóricos (rojo)",
       x = "Tamaño de muestra (escala log)", y = "Valor") +
  theme_minimal()
print(g_est)

# 3) Distribución de cada muestra con la densidad teórica
g_hist <- ggplot(muestras, aes(x = x)) +
  geom_histogram(aes(y = after_stat(density)), bins = 25, boundary = 0,
                 fill = "lightblue", color = "black", alpha = 0.7) +
  stat_function(fun = dexp, args = list(rate = lambda), color = "red", linewidth = 1, n = 300) +
  facet_wrap(~ n_factor, scales = "free_y", ncol = 3) +
  coord_cartesian(xlim = c(0, qexp(0.995, lambda))) +
  labs(title = "Muestras de exp(0.8) con la densidad teórica f(x) = 0.8 e^(-0.8x)",
       x = "x", y = "Densidad") +
  theme_minimal()
print(g_hist)

g_ecdf <- ggplot(muestras, aes(x = x, color = n_factor)) +
  stat_ecdf(linewidth = 0.7) +
  stat_function(fun = pexp, args = list(rate = lambda), color = "black",
                linetype = "dashed", linewidth = 1) +
  coord_cartesian(xlim = c(0, qexp(0.995, lambda))) +
  labs(title = "Funciones de distribución empíricas vs F(x) = 1 - e^(-0.8x) (negra)",
       x = "x", y = "F(x)", color = NULL) +
  theme_minimal()
print(g_ecdf)

# Prueba de Kolmogorov-Smirnov para cada muestra
cat("\n--- Prueba de Kolmogorov-Smirnov contra exp(0.8) ---\n")
print(muestras |> group_by(n) |>
        summarise(D = ks.test(x, "pexp", lambda)$statistic,
                  p_valor = ks.test(x, "pexp", lambda)$p.value))
