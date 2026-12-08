# =============================================================================
# Ejercicios propuestos: Distribución Uniforme Continua
# Fuente: cyebram/Estadistica_Aplicada_2026 -> 5_VA_Continuas/unif_continua.qmd
#   X ~ unif(a, b):  f(x) = 1/(b - a),  a < x < b
#   E(X) = (a + b)/2,  Var(X) = (b - a)^2 / 12
# =============================================================================

library(tidyverse)
library(gridExtra)

set.seed(2026)

# Asimetría y curtosis (curtosis en exceso: 0 para la normal)
asimetria <- function(x) mean((x - mean(x))^3) / sd(x)^3
curtosis_exceso <- function(x) mean((x - mean(x))^4) / sd(x)^4 - 3

# -----------------------------------------------------------------------------
# Ejercicio 1. Tiempo de carga de una página web: X ~ unif(2, 8) segundos
# -----------------------------------------------------------------------------
a <- 2; b <- 8; n <- 1000
tiempos <- tibble(Muestra = 1:n, Tiempo = runif(n, min = a, max = b))

# 1) Histograma de 1000 tiempos simulados con la densidad teórica 1/6
q75_muestral <- quantile(tiempos$Tiempo, probs = 0.75)
q75_teorico <- qunif(0.75, a, b)

g1 <- ggplot(tiempos, aes(x = Tiempo)) +
  geom_histogram(aes(y = after_stat(density)), fill = "#852AAA", color = "black",
                 boundary = 2, binwidth = 0.25) +
  geom_hline(yintercept = 1 / (b - a), color = "red", linewidth = 1, linetype = "dashed") +
  geom_vline(xintercept = q75_muestral, color = "green", linewidth = 1, linetype = "dashed") +
  geom_vline(xintercept = q75_teorico, color = "gold", linewidth = 1, linetype = "dashed") +
  labs(title = "Tiempo de carga ~ unif(2, 8): 1000 simulaciones",
       x = "Tiempo (s)", y = "Densidad",
       caption = "Rojo: densidad teórica 1/6 | Verde: P75 muestral | Amarillo: P75 teórico") +
  theme_bw()
print(g1)

# 2) Percentil 75: a + 0.75 (b - a) = 6.5 s
cat("\n--- Ejercicio 1 ---\n")
cat("Percentil 75 teórico:", q75_teorico, "s | muestral:", round(q75_muestral, 4), "s\n")

# 3) P(X < 4) = (4 - 2)/(8 - 2) = 1/3
cat("P(X < 4) teórica:", round(punif(4, a, b), 4),
    "| proporción simulada:", mean(tiempos$Tiempo < 4), "\n")
cat("Media muestral:", round(mean(tiempos$Tiempo), 4), "(teórica 5) | varianza muestral:",
    round(var(tiempos$Tiempo), 4), "(teórica 3)\n")

# -----------------------------------------------------------------------------
# Ejercicio 2. TCL con una uniforme "truncada"
#   Se generan valores unif(0, 1) y solo se conservan los > 0.3.
#   Nota: condicionar una uniforme a un intervalo da otra uniforme, así que la
#   distribución resultante es unif(0.3, 1): E = 0.65, Var = 0.7^2/12.
#   (Es simétrica; lo que cambia respecto a unif(0, 1) es la media y la varianza.)
# -----------------------------------------------------------------------------
generar_truncada <- function(n, corte = 0.3) {
  # Muestreo por rechazo: se generan uniformes hasta tener n valores > corte
  valores <- numeric(0)
  while (length(valores) < n) {
    u <- runif(2 * n)
    valores <- c(valores, u[u > corte])
  }
  valores[1:n]
}

# 1) Muestra de la distribución truncada
truncada <- tibble(x = generar_truncada(5000))
mu_tr <- (0.3 + 1) / 2
var_tr <- (1 - 0.3)^2 / 12

cat("\n--- Ejercicio 2.1: distribución truncada ---\n")
cat("Mínimo observado:", round(min(truncada$x), 4), "\n")
cat("Media:", round(mean(truncada$x), 4), "(teórica", mu_tr, ") | Varianza:",
    round(var(truncada$x), 5), "(teórica", round(var_tr, 5), ")\n")
cat("Asimetría:", round(asimetria(truncada$x), 4),
    "| Curtosis en exceso:", round(curtosis_exceso(truncada$x), 4), "(uniforme: -1.2)\n")

g_tr <- ggplot(truncada, aes(x = x)) +
  geom_histogram(aes(y = after_stat(density)), boundary = 0.3, binwidth = 0.05,
                 fill = "#852AAA", color = "black") +
  geom_hline(yintercept = 1 / 0.7, color = "red", linewidth = 1, linetype = "dashed") +
  labs(title = "unif(0, 1) conservando solo valores > 0.3",
       subtitle = "Línea roja: densidad de unif(0.3, 1) = 1/0.7", x = "x", y = "Densidad") +
  theme_bw()
print(g_tr)

# 2) 800 medias muestrales para n = 5, 15, 30, 60, 120
tamanos <- c(5, 15, 30, 60, 120)
num_medias <- 800

medias <- map_dfr(tamanos, \(n) tibble(
  n = n,
  media = replicate(num_medias, mean(generar_truncada(n)))
)) |>
  mutate(n_factor = factor(paste("n =", n), levels = paste("n =", tamanos)))

resumen <- medias |>
  group_by(n) |>
  summarise(media_de_medias = mean(media), mu = mu_tr,
            var_de_medias = var(media), var_teorica = var_tr / first(n),
            asimetria = asimetria(media), curtosis_exceso = curtosis_exceso(media),
            shapiro_p = shapiro.test(media)$p.value, .groups = "drop")
cat("\n--- Ejercicio 2.2: medias muestrales ---\n")
print(resumen, width = Inf)

curvas <- map_dfr(tamanos, \(n) {
  se <- sqrt(var_tr / n)
  tibble(n_factor = factor(paste("n =", n), levels = paste("n =", tamanos)),
         x = seq(mu_tr - 4 * se, mu_tr + 4 * se, length.out = 200),
         y = dnorm(x, mu_tr, se))
})

g_tcl <- ggplot(medias, aes(x = media)) +
  geom_histogram(aes(y = after_stat(density)), bins = 30,
                 fill = "lightblue", color = "black", alpha = 0.7) +
  geom_line(data = curvas, aes(x = x, y = y), color = "red", linewidth = 1) +
  facet_wrap(~ n_factor, scales = "free", ncol = 3) +
  labs(title = "TCL: medias muestrales de unif(0.3, 1)",
       subtitle = "Curva roja: N(0.65, Var/n)", x = "Media muestral", y = "Densidad") +
  theme_minimal()
print(g_tcl)

g_qq <- ggplot(medias, aes(sample = media)) +
  stat_qq(size = 0.6, color = "steelblue") + stat_qq_line(color = "red") +
  facet_wrap(~ n_factor, scales = "free", ncol = 3) +
  labs(title = "Q-Q normal de las medias", x = "Teóricos", y = "Muestrales") +
  theme_minimal()
print(g_qq)

# 3) ¿A partir de qué n se ve aproximadamente normal?
cat("\n--- Ejercicio 2.3 ---\n")
cat("La uniforme es simétrica (asimetría 0) y su curtosis en exceso es -1.2; para la media\n",
    "de n observaciones la curtosis en exceso es -1.2/n. Con n = 5 ya es -0.24 y el\n",
    "histograma/Q-Q son prácticamente normales; desde n = 15 la asimetría y la curtosis\n",
    "son indistinguibles de 0 y Shapiro-Wilk no rechaza la normalidad. Por eso, para esta\n",
    "distribución basta n de 5 a 15 (mucho menos que el n = 30 que se usa como regla general).\n")

# -----------------------------------------------------------------------------
# Ejercicio 3. Estimación de pi por Monte Carlo
#   (x, y) uniforme en el cuadrado [0, 1]^2. P(x^2 + y^2 <= 1) = pi/4.
# -----------------------------------------------------------------------------
N <- 100000
mc <- tibble(x = runif(N), y = runif(N)) |>
  mutate(Tipo = if_else(x^2 + y^2 <= 1, "Dentro", "Fuera"))
pi_aprox <- 4 * mean(mc$Tipo == "Dentro")
error_est <- 4 * sqrt((pi / 4) * (1 - pi / 4) / N)

cat("\n--- Ejercicio 3: Monte Carlo ---\n")
cat("pi estimado:", pi_aprox, "| error:", round(abs(pi_aprox - pi), 5),
    "| error estándar teórico:", round(error_est, 5), "\n")

g_pi <- ggplot(mc |> slice_head(n = 10000), aes(x, y, color = Tipo)) +
  geom_point(size = 0.4) +
  stat_function(fun = \(x) sqrt(1 - x^2), color = "black", linewidth = 0.9) +
  scale_color_manual(values = c("Dentro" = "steelblue2", "Fuera" = "firebrick3")) +
  annotate("label", x = 0.5, y = 0.5, label = paste0("pi ~ ", round(pi_aprox, 4)), size = 7) +
  coord_fixed() +
  labs(title = "Estimación de pi (se grafican 10,000 de los 100,000 puntos)") +
  theme_minimal()

# Convergencia de la estimación conforme crece el número de puntos
conv <- tibble(n = 1:N, est = 4 * cumsum(mc$Tipo == "Dentro") / (1:N)) |>
  filter(n %% 100 == 0)
g_conv <- ggplot(conv, aes(n, est)) +
  geom_line(color = "steelblue") +
  geom_hline(yintercept = pi, color = "red", linetype = "dashed") +
  geom_line(aes(y = pi + 2 * sqrt(pi * (4 - pi) / n)), linetype = "dotted") +
  geom_line(aes(y = pi - 2 * sqrt(pi * (4 - pi) / n)), linetype = "dotted") +
  scale_x_log10() +
  labs(title = "Convergencia de la estimación de pi", subtitle = "Punteado: +-2 errores estándar",
       x = "Número de puntos (escala log)", y = "Estimación") +
  theme_minimal()

grid.arrange(g_pi, g_conv, ncol = 2)
