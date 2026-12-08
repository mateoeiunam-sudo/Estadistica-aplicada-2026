# =============================================================================
# Ejercicios propuestos: Distribución Geométrica
# Fuente: cyebram/Estadistica_Aplicada_2026 -> 4_VA_Discretas/geometrica.qmd
#
# Convención del curso (y de R): X = número de ensayos (fracasos) ANTES del
# primer éxito.
#   f(x) = p (1 - p)^x,  x = 0, 1, 2, ...      F(x) = 1 - (1 - p)^(x + 1)
#   E(X) = (1 - p)/p,    Var(X) = (1 - p)/p^2
# =============================================================================

library(tidyverse)
library(gridExtra)

set.seed(2026)

# -----------------------------------------------------------------------------
# Ejercicio 1. Una máquina produce una pieza defectuosa con probabilidad 0.02.
#   X = número de piezas buenas producidas antes de la primera defectuosa
#   X ~ geo(0.02)
# -----------------------------------------------------------------------------
p_def <- 0.02

# a) Gráficas de la función de probabilidad y de la función de distribución
x_max <- qgeom(0.99, p_def)   # cubre el 99% de la probabilidad
datos_geo <- tibble(
  x = 0:x_max,
  prob = dgeom(x, prob = p_def),
  acumulada = pgeom(x, prob = p_def)
)

g_fp <- ggplot(datos_geo, aes(x = x, y = prob)) +
  geom_col(fill = "steelblue", width = 1) +
  labs(title = "Función de probabilidad: X ~ geo(0.02)",
       x = "Piezas buenas antes de la primera defectuosa", y = "P(X = x)") +
  theme_minimal()

g_fda <- ggplot(datos_geo, aes(x = x, y = acumulada)) +
  geom_step(color = "darkred", linewidth = 0.9) +
  geom_hline(yintercept = c(0.5, 0.9), linetype = "dotted", color = "grey40") +
  labs(title = "Función de distribución F(x) = 1 - 0.98^(x+1)",
       x = "Piezas buenas antes de la primera defectuosa", y = "P(X <= x)") +
  theme_minimal()

grid.arrange(g_fp, g_fda, ncol = 2)

# b) Esperanza, varianza y desviación estándar
esp_geo <- (1 - p_def) / p_def
var_geo <- (1 - p_def) / p_def^2
sd_geo  <- sqrt(var_geo)

cat("\n--- Ejercicio 1b: Valores teóricos ---\n")
cat("E(X)   =", esp_geo, "piezas buenas antes de la primera defectuosa\n")
cat("Var(X) =", var_geo, "\n")
cat("SD(X)  =", round(sd_geo, 4), "\n")

# c) Simulación de 10,000 ensayos y comparación con valores teóricos
n_sim <- 10000
sim_geo <- rgeom(n_sim, prob = p_def)

comparacion <- tibble(
  Medida = c("Esperanza", "Varianza", "Desviación estándar", "Mediana",
             "P(X <= 20)", "P(X > 100)"),
  Teorico = c(esp_geo, var_geo, sd_geo, qgeom(0.5, p_def),
              pgeom(20, p_def), 1 - pgeom(100, p_def)),
  Simulado = c(mean(sim_geo), var(sim_geo), sd(sim_geo), median(sim_geo),
               mean(sim_geo <= 20), mean(sim_geo > 100))
) |>
  mutate(Error_relativo_pct = abs(Simulado - Teorico) / Teorico * 100)

cat("\n--- Ejercicio 1c: Teórico vs simulado (10,000 ensayos) ---\n")
print(comparacion)

g_sim <- ggplot(tibble(x = sim_geo), aes(x = x)) +
  geom_histogram(aes(y = after_stat(density)), binwidth = 5, boundary = 0,
                 fill = "skyblue", color = "white") +
  geom_line(data = datos_geo, aes(x = x, y = prob), color = "red", linewidth = 1) +
  coord_cartesian(xlim = c(0, x_max)) +
  labs(title = "Simulación de 10,000 valores de geo(0.02)",
       subtitle = "Línea roja: función de probabilidad teórica",
       x = "x", y = "Densidad / probabilidad") +
  theme_minimal()

g_ecdf <- ggplot(tibble(x = sim_geo), aes(x = x)) +
  stat_ecdf(aes(color = "Empírica"), geom = "step", linewidth = 0.9) +
  geom_step(data = datos_geo, aes(x = x, y = acumulada, color = "Teórica"),
            linetype = "dashed", linewidth = 0.9) +
  coord_cartesian(xlim = c(0, x_max)) +
  scale_color_manual(values = c("Empírica" = "steelblue", "Teórica" = "red")) +
  labs(title = "F(x) empírica vs teórica", x = "x", y = "F(x)", color = NULL) +
  theme_minimal()

grid.arrange(g_sim, g_ecdf, ncol = 2)

# d) Propiedad de falta de memoria: P(X >= s + t | X >= s) = P(X >= t)
#    Ej.: si ya se produjeron s = 50 piezas buenas, la probabilidad de producir
#    al menos t = 30 más sin defecto es la misma que al inicio.
cat("\n--- Ejercicio 1d: Propiedad de falta de memoria ---\n")
pares <- expand_grid(s = c(10, 50, 100), t = c(10, 30, 60))

memoria <- pares |>
  mutate(
    # Teórico (P(X >= k) = 1 - pgeom(k - 1) = (1 - p)^k)
    P_cond_teo = (1 - pgeom(s + t - 1, p_def)) / (1 - pgeom(s - 1, p_def)),
    P_t_teo = 1 - pgeom(t - 1, p_def),
    # Simulado con los 10,000 valores
    P_cond_sim = map2_dbl(s, t, \(s, t) mean(sim_geo[sim_geo >= s] >= s + t)),
    P_t_sim = map_dbl(t, \(t) mean(sim_geo >= t))
  )
print(memoria, width = Inf)
cat("Las columnas P_cond_teo y P_t_teo son idénticas (falta de memoria),",
    "y las simuladas coinciden con ellas salvo error de muestreo.\n")

g_mem <- memoria |>
  mutate(par = paste0("s=", s, ", t=", t)) |>
  select(par, `P(X >= s+t | X >= s) simulada` = P_cond_sim,
         `P(X >= t) teórica` = P_t_teo) |>
  pivot_longer(-par, names_to = "Probabilidad", values_to = "valor") |>
  ggplot(aes(x = par, y = valor, fill = Probabilidad)) +
  geom_col(position = "dodge") +
  labs(title = "Falta de memoria en geo(0.02)", x = NULL, y = "Probabilidad", fill = NULL) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
print(g_mem)

# -----------------------------------------------------------------------------
# Ejercicio 2. TCL: k = 1000 muestras de tamaño n = 50 de una geo(p)
# -----------------------------------------------------------------------------
k_tcl <- 1000
n_tcl <- 50
p_tcl <- 0.2

mu_pob <- (1 - p_tcl) / p_tcl
sigma_pob <- sqrt((1 - p_tcl) / p_tcl^2)
se_teo <- sigma_pob / sqrt(n_tcl)

medias <- replicate(k_tcl, mean(rgeom(n_tcl, prob = p_tcl)))

cat("\n--- Ejercicio 2: TCL con geo(0.2) ---\n")
cat("mu =", mu_pob, " | media de las medias =", round(mean(medias), 4), "\n")
cat("sigma/sqrt(n) =", round(se_teo, 4),
    " | desv. est. de las medias =", round(sd(medias), 4), "\n")
sw <- shapiro.test(medias)
cat("Shapiro-Wilk: W =", round(sw$statistic, 4), ", p-valor =", format.pval(sw$p.value, digits = 3), "\n")
# Asimetría: la de geo(p) es (2 - p)/sqrt(1 - p) y la de la media muestral es esa
# cantidad dividida entre sqrt(n). Con n = 50 todavía queda algo de asimetría, que
# Shapiro-Wilk detecta con k = 1000 medias (es una prueba muy sensible con muestras
# grandes). Aun así, el histograma y el Q-Q muestran que la aproximación normal es buena,
# y la asimetría disminuye conforme n crece, como predice el TCL.
asim <- function(v) mean((v - mean(v))^3) / sd(v)^3
cat("Asimetría de geo(0.2):", round((2 - p_tcl) / sqrt(1 - p_tcl), 4),
    "| teórica de la media (n = 50):", round((2 - p_tcl) / sqrt(1 - p_tcl) / sqrt(n_tcl), 4),
    "| observada en las medias:", round(asim(medias), 4), "\n")

g_pob <- ggplot(tibble(x = 0:30, prob = dgeom(0:30, p_tcl)), aes(x, prob)) +
  geom_col(fill = "grey60") +
  labs(title = "Distribución original geo(0.2)", x = "x", y = "f(x)") +
  theme_minimal()

g_medias <- ggplot(tibble(media = medias), aes(x = media)) +
  geom_histogram(aes(y = after_stat(density)), bins = 30,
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
