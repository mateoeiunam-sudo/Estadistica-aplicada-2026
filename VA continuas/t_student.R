# =============================================================================
# Ejercicios propuestos: Distribución t de Student
# Fuente: cyebram/Estadistica_Aplicada_2026 -> 5_VA_Continuas/dist_t.qmd
#   T ~ t(n):  E(T) = 0 (n > 1),  Var(T) = n/(n - 2) (n > 2)
# =============================================================================

library(tidyverse)

set.seed(2026)

# -----------------------------------------------------------------------------
# Ejercicio 1. Muestras de tamaño 100, 300 y 1000 de t(5)
# -----------------------------------------------------------------------------
gl <- 5
tamanos <- c(100, 300, 1000)
media_teo <- 0
var_teo <- gl / (gl - 2)   # 5/3

muestras <- map(tamanos, \(n) rt(n, df = gl))
names(muestras) <- tamanos

# 1) Media y varianza muestrales vs teóricas
cat("\n--- Ejercicio 1: t(5) ---\n")
cat("E(T) = 0 | Var(T) = 5/3 =", round(var_teo, 4), "\n")
print(tibble(n = tamanos,
             media = map_dbl(muestras, mean),
             varianza = map_dbl(muestras, var)) |>
        mutate(media_teo = media_teo, var_teo = var_teo,
               err_var_pct = abs(varianza - var_teo) / var_teo * 100))
cat("Nota: la t(5) tiene colas pesadas (curtosis en exceso 6/(n-4) = 6), por eso la\n",
    "varianza muestral converge despacio y puede variar bastante entre muestras.\n")

# 2) Histograma de la muestra de 1000 con densidades t(5) y N(0, 1)
g_t <- ggplot(tibble(x = muestras[["1000"]]), aes(x = x)) +
  geom_histogram(aes(y = after_stat(density)), bins = 50,
                 fill = "lightblue", color = "black", alpha = 0.7) +
  geom_function(fun = dt, args = list(df = gl), aes(color = "t(5)"), linewidth = 1.1) +
  geom_function(fun = dnorm, aes(color = "N(0, 1)"), linewidth = 1.1, linetype = "dashed") +
  scale_color_manual(values = c("t(5)" = "red", "N(0, 1)" = "darkblue"), name = NULL) +
  coord_cartesian(xlim = c(-6, 6)) +
  labs(title = "Muestra de tamaño 1000 de t(5)",
       subtitle = "La t(5) es más baja en el centro y con colas más pesadas que la normal",
       x = "x", y = "Densidad") +
  theme_minimal()
print(g_t)

cat("P(|T| > 3): t(5) =", round(2 * pt(-3, gl), 4), "| N(0,1) =", round(2 * pnorm(-3), 4),
    "| muestra =", mean(abs(muestras[["1000"]]) > 3), "\n")

# -----------------------------------------------------------------------------
# Ejercicio 2. X ~ N(0, 1), Y ~ chi^2(10) independientes => T = X / sqrt(Y/10) ~ t(10)
# -----------------------------------------------------------------------------
n2 <- 1000; gl2 <- 10
X <- rnorm(n2)
Y <- rchisq(n2, df = gl2)
T_sim <- X / sqrt(Y / gl2)

cat("\n--- Ejercicio 2: T = X / sqrt(Y/10) ---\n")
cat("Media:", round(mean(T_sim), 4), "(teórica 0) | Varianza:", round(var(T_sim), 4),
    "(teórica 10/8 = 1.25)\n")
ks2 <- ks.test(T_sim, "pt", df = gl2)
cat("Kolmogorov-Smirnov contra t(10): D =", round(ks2$statistic, 4),
    ", p-valor =", round(ks2$p.value, 4), "\n")

g_t2 <- ggplot(tibble(x = T_sim), aes(x = x)) +
  geom_histogram(aes(y = after_stat(density)), bins = 40,
                 fill = "lightgreen", color = "black", alpha = 0.7) +
  geom_function(fun = dt, args = list(df = gl2), color = "red", linewidth = 1.1) +
  labs(title = "T = X / sqrt(Y/10) con X ~ N(0,1), Y ~ chi^2(10)",
       subtitle = "Curva roja: densidad t(10)", x = "T", y = "Densidad") +
  theme_minimal()
print(g_t2)

# -----------------------------------------------------------------------------
# Ejercicio 3. Estadístico T = (Xbar - mu) / (S / sqrt(n)) ~ t(n - 1)
#   1000 muestras de tamaño 50 de N(0, 1)
# -----------------------------------------------------------------------------
k <- 1000; n3 <- 50; mu <- 0
estad <- map_dfr(1:k, \(i) {
  x <- rnorm(n3, mean = mu, sd = 1)
  tibble(media = mean(x), s = sd(x))
}) |>
  mutate(T = (media - mu) / (s / sqrt(n3)))

cat("\n--- Ejercicio 3: T = (Xbar - mu)/(S/sqrt(n)) con n = 50 ---\n")
cat("Media de T:", round(mean(estad$T), 4), "| Varianza de T:", round(var(estad$T), 4),
    "(teórica 49/47 =", round(49 / 47, 4), ")\n")
ks3 <- ks.test(estad$T, "pt", df = n3 - 1)
cat("Kolmogorov-Smirnov contra t(49): p-valor =", round(ks3$p.value, 4), "\n")
cat("Proporción con |T| > t_0.975(49) =", round(qt(0.975, n3 - 1), 4), ":",
    mean(abs(estad$T) > qt(0.975, n3 - 1)), "(esperado 0.05)\n")

g_t3 <- ggplot(estad, aes(x = T)) +
  geom_histogram(aes(y = after_stat(density)), bins = 40,
                 fill = "khaki", color = "black", alpha = 0.7) +
  geom_function(fun = dt, args = list(df = n3 - 1), aes(color = "t(49)"), linewidth = 1.1) +
  geom_function(fun = dnorm, aes(color = "N(0, 1)"), linewidth = 1, linetype = "dashed") +
  scale_color_manual(values = c("t(49)" = "red", "N(0, 1)" = "darkblue"), name = NULL) +
  labs(title = "Estadístico T de 1000 muestras de tamaño 50 de N(0, 1)",
       subtitle = "Con 49 gl la t(49) es casi idéntica a la normal estándar",
       x = "T", y = "Densidad") +
  theme_minimal()
print(g_t3)
