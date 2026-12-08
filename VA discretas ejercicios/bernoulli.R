# =============================================================================
# Ejercicios propuestos: Distribución Bernoulli (y Binomial)
# Fuente: cyebram/Estadistica_Aplicada_2026 -> 4_VA_Discretas/bernoulli_binomial.qmd
# =============================================================================

library(tidyverse)
library(gridExtra)

set.seed(2026)

# -----------------------------------------------------------------------------
# Ejercicio 1. Medicamento con efectividad del 85% administrado a 20 pacientes
#              X ~ Binomial(20, 0.85)
# -----------------------------------------------------------------------------
n_med <- 20
p_med <- 0.85

# a) Gráfica de la función de probabilidad
datos_med <- tibble(
  x = 0:n_med,
  prob = dbinom(x, size = n_med, prob = p_med)
)

g_med <- ggplot(datos_med, aes(x = x, y = prob)) +
  geom_segment(aes(xend = x, yend = 0), color = "steelblue", linewidth = 1) +
  geom_point(color = "steelblue", size = 2.5) +
  scale_x_continuous(breaks = 0:n_med) +
  labs(title = "Función de probabilidad: X ~ Binomial(20, 0.85)",
       x = "Número de pacientes en los que el medicamento es efectivo",
       y = "P(X = x)") +
  theme_minimal()
print(g_med)

# b) Esperanza, varianza y desviación estándar
esp_med <- n_med * p_med
var_med <- n_med * p_med * (1 - p_med)
sd_med  <- sqrt(var_med)

cat("\n--- Ejercicio 1b: Valores teóricos ---\n")
cat("E(X)   =", esp_med, "\n")
cat("Var(X) =", var_med, "\n")
cat("SD(X)  =", round(sd_med, 4), "\n")

# c) Simulación de 1000 experimentos y comparación con valores teóricos
n_sim_med <- 1000
sim_med <- rbinom(n_sim_med, size = n_med, prob = p_med)

comparacion_med <- tibble(
  Medida = c("Esperanza", "Varianza", "Desviación estándar"),
  Teorico = c(esp_med, var_med, sd_med),
  Simulado = c(mean(sim_med), var(sim_med), sd(sim_med))
) |>
  mutate(Error_relativo_pct = abs(Simulado - Teorico) / Teorico * 100)

cat("\n--- Ejercicio 1c: Teórico vs simulado (1000 experimentos) ---\n")
print(comparacion_med)

frec_med <- tibble(x = sim_med) |>
  count(x) |>
  mutate(frec_rel = n / n_sim_med) |>
  right_join(datos_med, by = "x") |>
  mutate(frec_rel = replace_na(frec_rel, 0))

g_med_sim <- ggplot(frec_med, aes(x = x)) +
  geom_col(aes(y = frec_rel, fill = "Simulada"), alpha = 0.6) +
  geom_point(aes(y = prob, color = "Teórica"), size = 2.5) +
  geom_line(aes(y = prob, color = "Teórica")) +
  scale_fill_manual(values = c("Simulada" = "skyblue")) +
  scale_color_manual(values = c("Teórica" = "red")) +
  labs(title = "Binomial(20, 0.85): frecuencias simuladas vs probabilidades teóricas",
       x = "x", y = "Probabilidad / frecuencia relativa", fill = NULL, color = NULL) +
  theme_minimal()
print(g_med_sim)

# -----------------------------------------------------------------------------
# Ejercicio 2. Si X ~ bin(n, p) y Y ~ bin(m, p) independientes,
#              entonces X + Y ~ bin(n + m, p). Verificación por simulación.
# -----------------------------------------------------------------------------
n_x <- 8
m_y <- 12
p_xy <- 0.4
n_sim_suma <- 10000

X <- rbinom(n_sim_suma, size = n_x, prob = p_xy)
Y <- rbinom(n_sim_suma, size = m_y, prob = p_xy)
S <- X + Y

datos_suma <- tibble(k = 0:(n_x + m_y)) |>
  mutate(
    frec_sim = map_dbl(k, \(v) mean(S == v)),
    prob_teo = dbinom(k, size = n_x + m_y, prob = p_xy)
  )

cat("\n--- Ejercicio 2: X + Y vs Binomial(n + m, p) ---\n")
cat("Media simulada de X+Y:", round(mean(S), 4),
    " | Teórica (n+m)p:", (n_x + m_y) * p_xy, "\n")
cat("Varianza simulada de X+Y:", round(var(S), 4),
    " | Teórica (n+m)p(1-p):", (n_x + m_y) * p_xy * (1 - p_xy), "\n")
cat("Máxima diferencia |frec_sim - prob_teo|:",
    round(max(abs(datos_suma$frec_sim - datos_suma$prob_teo)), 4), "\n")

# Prueba de bondad de ajuste chi-cuadrada (p-valor por Monte Carlo, por las colas con valores esperados pequeños)
obs <- table(factor(S, levels = 0:(n_x + m_y)))
chi_suma <- chisq.test(obs, p = datos_suma$prob_teo, rescale.p = TRUE,
                        simulate.p.value = TRUE, B = 5000)
cat("Prueba chi-cuadrada: p-valor =", round(chi_suma$p.value, 4),
    "(p-valor grande => no se rechaza que X+Y ~ Binomial(n+m, p))\n")

g_suma <- ggplot(datos_suma, aes(x = k)) +
  geom_col(aes(y = frec_sim, fill = "Simulación X + Y"), alpha = 0.6) +
  geom_point(aes(y = prob_teo, color = "Binomial(n + m, p)"), size = 2.5) +
  geom_line(aes(y = prob_teo, color = "Binomial(n + m, p)")) +
  scale_fill_manual(values = c("Simulación X + Y" = "lightgreen")) +
  scale_color_manual(values = c("Binomial(n + m, p)" = "darkred")) +
  labs(title = sprintf("X ~ bin(%d, %.1f), Y ~ bin(%d, %.1f)  =>  X + Y ~ bin(%d, %.1f)",
                       n_x, p_xy, m_y, p_xy, n_x + m_y, p_xy),
       x = "k", y = "Probabilidad", fill = NULL, color = NULL) +
  theme_minimal()
print(g_suma)

# -----------------------------------------------------------------------------
# Ejercicio 3. Aproximación normal a la Binomial(100, 0.3)
# -----------------------------------------------------------------------------
n_an <- 100
p_an <- 0.3
mu_an <- n_an * p_an
sd_an <- sqrt(n_an * p_an * (1 - p_an))

cat("\n--- Ejercicio 3: Condiciones para la aproximación normal ---\n")
cat("np      =", n_an * p_an, ifelse(n_an * p_an >= 5, "(>= 5, se cumple)", "(< 5, NO se cumple)"), "\n")
cat("n(1-p)  =", n_an * (1 - p_an), ifelse(n_an * (1 - p_an) >= 5, "(>= 5, se cumple)", "(< 5, NO se cumple)"), "\n")
cat("np(1-p) =", n_an * p_an * (1 - p_an),
    ifelse(n_an * p_an * (1 - p_an) >= 10, "(>= 10, criterio más estricto también se cumple)", ""), "\n")
cat("Aproximación: X ~ N(mu =", mu_an, ", sigma =", round(sd_an, 4), ")\n")

datos_an <- tibble(x = 0:n_an) |>
  mutate(binomial = dbinom(x, n_an, p_an),
         normal = dnorm(x, mu_an, sd_an))

g_an <- ggplot(datos_an |> filter(x >= 10, x <= 50), aes(x = x)) +
  geom_col(aes(y = binomial, fill = "Binomial(100, 0.3)"), alpha = 0.6) +
  stat_function(fun = dnorm, args = list(mean = mu_an, sd = sd_an),
                aes(color = "Normal(30, 4.58)"), linewidth = 1) +
  scale_fill_manual(values = c("Binomial(100, 0.3)" = "steelblue")) +
  scale_color_manual(values = c("Normal(30, 4.58)" = "red")) +
  labs(title = "Binomial(100, 0.3) y su aproximación normal",
       x = "x", y = "Probabilidad / densidad", fill = NULL, color = NULL) +
  theme_minimal()
print(g_an)

# Comparación de probabilidades acumuladas (con corrección por continuidad)
valores_a <- c(20, 25, 30, 35, 40)
comparacion_an <- tibble(
  a = valores_a,
  Binomial_exacta = pbinom(a, n_an, p_an),
  Normal_sin_correccion = pnorm(a, mu_an, sd_an),
  Normal_con_correccion = pnorm(a + 0.5, mu_an, sd_an)
) |>
  mutate(Error_con_correccion = abs(Binomial_exacta - Normal_con_correccion))

cat("\nP(X <= a): binomial exacta vs aproximación normal\n")
print(comparacion_an)

# Comparación de funciones de distribución
datos_fda <- tibble(x = 0:n_an) |>
  mutate(Binomial = pbinom(x, n_an, p_an),
         Normal_corregida = pnorm(x + 0.5, mu_an, sd_an))

g_fda <- ggplot(datos_fda |> filter(x >= 10, x <= 50), aes(x = x)) +
  geom_step(aes(y = Binomial, color = "Binomial"), linewidth = 1) +
  geom_line(aes(y = Normal_corregida, color = "Normal (corrección por continuidad)"),
            linetype = "dashed", linewidth = 1) +
  scale_color_manual(values = c("Binomial" = "steelblue",
                                "Normal (corrección por continuidad)" = "red")) +
  labs(title = "Función de distribución: Binomial(100, 0.3) vs Normal",
       x = "x", y = "F(x)", color = NULL) +
  theme_minimal()
print(g_fda)

# -----------------------------------------------------------------------------
# Ejercicio 4. TCL: k = 1000 muestras de tamaño 30 de una Binomial(10, 0.7)
# -----------------------------------------------------------------------------
k_tcl <- 1000
n_tcl <- 30
size_tcl <- 10
p_tcl <- 0.7

mu_pob <- size_tcl * p_tcl
sigma_pob <- sqrt(size_tcl * p_tcl * (1 - p_tcl))
se_teo <- sigma_pob / sqrt(n_tcl)

medias <- replicate(k_tcl, mean(rbinom(n_tcl, size = size_tcl, prob = p_tcl)))

cat("\n--- Ejercicio 4: Teorema Central del Límite ---\n")
cat("Media de las medias muestrales:", round(mean(medias), 4),
    " | Teórica mu =", mu_pob, "\n")
cat("Desv. estándar de las medias:", round(sd(medias), 4),
    " | Teórica sigma/sqrt(n) =", round(se_teo, 4), "\n")
sw <- shapiro.test(medias)
cat("Prueba de Shapiro-Wilk: W =", round(sw$statistic, 4),
    ", p-valor =", round(sw$p.value, 4), "\n")

g_hist_tcl <- ggplot(tibble(media = medias), aes(x = media)) +
  geom_histogram(aes(y = after_stat(density)), bins = 30,
                 fill = "lightblue", color = "white") +
  stat_function(fun = dnorm, args = list(mean = mu_pob, sd = se_teo),
                color = "red", linewidth = 1) +
  labs(title = "Distribución de las medias muestrales (n = 30)",
       subtitle = "Curva roja: N(7, 0.2646) predicha por el TCL",
       x = "Media muestral", y = "Densidad") +
  theme_minimal()

g_qq_tcl <- ggplot(tibble(media = medias), aes(sample = media)) +
  stat_qq(color = "steelblue") +
  stat_qq_line(color = "red") +
  labs(title = "Gráfico Q-Q normal de las medias",
       x = "Cuantiles teóricos", y = "Cuantiles muestrales") +
  theme_minimal()

grid.arrange(g_hist_tcl, g_qq_tcl, ncol = 2)
