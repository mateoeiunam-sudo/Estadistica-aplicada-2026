# =============================================================================
# Ejercicios propuestos: Distribución Poisson
# Fuente: cyebram/Estadistica_Aplicada_2026 -> 4_VA_Discretas/poisson.qmd
#   f(x) = e^(-lambda) lambda^x / x!,  x = 0, 1, 2, ...
#   E(X) = Var(X) = lambda
# =============================================================================

library(tidyverse)
library(gridExtra)

set.seed(2026)

# -----------------------------------------------------------------------------
# Ejercicio 1. Verificación completa del TCL para una Poisson(lambda = 7)
#   Para varios tamaños de muestra n se generan k medias muestrales y se compara
#   su distribución con N(lambda, lambda / n).
# -----------------------------------------------------------------------------
lambda_tcl <- 7
k_tcl <- 1000
tamanos <- c(1, 5, 10, 30, 50, 100)

medias_tcl <- map_dfr(tamanos, \(n) tibble(
  n = n,
  media = replicate(k_tcl, mean(rpois(n, lambda_tcl)))
))

resumen_tcl <- medias_tcl |>
  group_by(n) |>
  summarise(
    media_de_medias = mean(media),
    mu_teorica = lambda_tcl,
    sd_de_medias = sd(media),
    se_teorico = sqrt(lambda_tcl / first(n)),
    asimetria = mean((media - mean(media))^3) / sd(media)^3,
    shapiro_p = shapiro.test(media)$p.value,
    .groups = "drop"
  )

cat("\n--- Ejercicio 1: TCL para Poisson(7) ---\n")
cat("Asimetría teórica de una Poisson(7): 1/sqrt(7) =", round(1 / sqrt(lambda_tcl), 4),
    "; la de la media de n observaciones es 1/sqrt(7n) -> 0\n")
print(resumen_tcl, width = Inf)
# Nota: la media de n Poisson solo toma valores múltiplos de 1/n (es discreta) y conserva
# una asimetría 1/sqrt(7n). Shapiro-Wilk, con k = 1000 valores, es muy sensible a ambos
# detalles y puede dar p-valores pequeños; lo que verifica el TCL es que la asimetría -> 0,
# que sd(medias) ~ sqrt(lambda/n) y que el histograma/Q-Q se ajustan cada vez mejor a la normal.

# Histogramas de las medias con la normal del TCL superpuesta
curvas_normal <- map_dfr(tamanos, \(n) {
  se <- sqrt(lambda_tcl / n)
  x <- seq(lambda_tcl - 4 * se, lambda_tcl + 4 * se, length.out = 200)
  tibble(n = n, x = x, densidad = dnorm(x, lambda_tcl, se))
})

g_tcl <- ggplot(medias_tcl, aes(x = media)) +
  geom_histogram(aes(y = after_stat(density)), bins = 30,
                 fill = "lightblue", color = "white") +
  geom_line(data = curvas_normal, aes(x = x, y = densidad), color = "red", linewidth = 0.9) +
  facet_wrap(~ n, scales = "free", labeller = label_both) +
  labs(title = "TCL: medias muestrales de Poisson(7) para distintos n",
       subtitle = "Curva roja: N(7, 7/n)", x = "Media muestral", y = "Densidad") +
  theme_minimal()
print(g_tcl)

g_qq <- ggplot(medias_tcl, aes(sample = media)) +
  stat_qq(color = "steelblue", size = 0.6) + stat_qq_line(color = "red") +
  facet_wrap(~ n, scales = "free", labeller = label_both) +
  labs(title = "Gráficos Q-Q normales de las medias", x = "Teóricos", y = "Muestrales") +
  theme_minimal()
print(g_qq)

# Convergencia del error estándar: sd(medias) vs sqrt(lambda/n)
g_se <- ggplot(resumen_tcl, aes(x = n)) +
  geom_line(aes(y = se_teorico, color = "Teórico sqrt(lambda/n)"), linewidth = 1) +
  geom_point(aes(y = sd_de_medias, color = "Simulado"), size = 3) +
  scale_color_manual(values = c("Teórico sqrt(lambda/n)" = "red", "Simulado" = "steelblue")) +
  labs(title = "Error estándar de la media muestral", x = "Tamaño de muestra n",
       y = "Desviación estándar de las medias", color = NULL) +
  theme_minimal()
print(g_se)

# Media muestral estandarizada para n = 30: Z = (Xbar - lambda) / sqrt(lambda/n)
z30 <- medias_tcl |> filter(n == 30) |> mutate(z = (media - lambda_tcl) / sqrt(lambda_tcl / 30))
cat("\nPara n = 30, proporciones de Z dentro de ±1, ±2, ±3 (normal: 0.683, 0.954, 0.997):\n")
print(round(sapply(1:3, \(c) mean(abs(z30$z) <= c)), 3))

# -----------------------------------------------------------------------------
# Ejercicio 2. Propiedad aditiva:
#   X1 ~ Poisson(3.5), X2 ~ Poisson(2.8) independientes => X1 + X2 ~ Poisson(6.3)
# -----------------------------------------------------------------------------
n_sim <- 10000

# a) Generar 10,000 muestras de cada distribución y calcular la suma
X1 <- rpois(n_sim, 3.5)
X2 <- rpois(n_sim, 2.8)
suma <- X1 + X2

# b) Comparar con una Poisson(6.3) directa
directa <- rpois(n_sim, 6.3)

comparar_estadisticas <- function(suma, directa, lambda) {
  tibble(
    Estadistica = c("Media", "Varianza", "P(S = 0)", "P(S <= 5)", "P(S >= 10)"),
    Suma_simulada = c(mean(suma), var(suma), mean(suma == 0),
                      mean(suma <= 5), mean(suma >= 10)),
    Poisson_directa = c(mean(directa), var(directa), mean(directa == 0),
                        mean(directa <= 5), mean(directa >= 10)),
    Teorico = c(lambda, lambda, dpois(0, lambda), ppois(5, lambda),
                1 - ppois(9, lambda))
  )
}

cat("\n--- Ejercicio 2b: X1 + X2 vs Poisson(6.3) ---\n")
print(comparar_estadisticas(suma, directa, 6.3))

prueba_chi <- function(valores, lambda) {
  k_max <- max(valores)
  obs <- table(factor(valores, levels = 0:k_max))
  p <- c(dpois(0:(k_max - 1), lambda), 1 - ppois(k_max - 1, lambda))
  chisq.test(obs, p = p, simulate.p.value = TRUE, B = 5000)$p.value
}
cat("Chi-cuadrada (suma vs Poisson(6.3)): p-valor =", round(prueba_chi(suma, 6.3), 4), "\n")

datos_suma <- tibble(k = 0:max(c(suma, directa))) |>
  mutate(`X1 + X2` = map_dbl(k, \(v) mean(suma == v)),
         `Poisson(6.3) directa` = map_dbl(k, \(v) mean(directa == v)),
         teorica = dpois(k, 6.3))

g_suma <- datos_suma |>
  pivot_longer(c(`X1 + X2`, `Poisson(6.3) directa`), names_to = "Fuente", values_to = "frec") |>
  ggplot(aes(x = k)) +
  geom_col(aes(y = frec, fill = Fuente), position = "dodge", alpha = 0.7) +
  geom_point(aes(y = teorica), color = "black", size = 1.5) +
  labs(title = "Propiedad aditiva: Poisson(3.5) + Poisson(2.8) = Poisson(6.3)",
       subtitle = "Puntos negros: f(x) teórica de Poisson(6.3)",
       x = "k", y = "Frecuencia relativa", fill = NULL) +
  theme_minimal() + theme(legend.position = "bottom")
print(g_suma)

# c) Extensión a la suma de 4 variables Poisson independientes
lambdas4 <- c(1.2, 2.5, 3.0, 0.8)
lambda_total <- sum(lambdas4)
suma4 <- rowSums(sapply(lambdas4, \(l) rpois(n_sim, l)))
directa4 <- rpois(n_sim, lambda_total)

cat("\n--- Ejercicio 2c: suma de 4 Poisson con lambdas", paste(lambdas4, collapse = ", "),
    "=> Poisson(", lambda_total, ") ---\n")
print(comparar_estadisticas(suma4, directa4, lambda_total))
cat("Chi-cuadrada (suma de 4 vs Poisson(", lambda_total, ")): p-valor =",
    round(prueba_chi(suma4, lambda_total), 4), "\n")

g_suma4 <- tibble(k = 0:max(suma4)) |>
  mutate(frec = map_dbl(k, \(v) mean(suma4 == v)), teorica = dpois(k, lambda_total)) |>
  ggplot(aes(x = k)) +
  geom_col(aes(y = frec), fill = "lightgreen", alpha = 0.8) +
  geom_point(aes(y = teorica), color = "darkred", size = 2) +
  geom_line(aes(y = teorica), color = "darkred") +
  labs(title = sprintf("Suma de 4 Poisson independientes vs Poisson(%.1f)", lambda_total),
       x = "k", y = "Probabilidad") +
  theme_minimal()
print(g_suma4)

# -----------------------------------------------------------------------------
# Ejercicio 3. Inventarios: ventas diarias D ~ Poisson(8)
# -----------------------------------------------------------------------------
lambda_inv <- 8

# a) Inventario inicial de 12 unidades: P(quedarse sin existencias)
#    Se agota si la demanda es al menos 12: P(D >= 12).
#    (Si se interpreta como "demanda insatisfecha", es P(D > 12).)
p_agota_12 <- 1 - ppois(11, lambda_inv)
p_insatisf_12 <- 1 - ppois(12, lambda_inv)
cat("\n--- Ejercicio 3a ---\n")
cat("P(D >= 12) (se venden las 12 y se agota) =", round(p_agota_12, 4), "\n")
cat("P(D > 12)  (queda demanda sin atender)     =", round(p_insatisf_12, 4), "\n")

# b) Mínimo inventario S tal que P(agotarse) < 0.05
S_vals <- 0:30
tabla_S <- tibble(S = S_vals,
                  P_D_mayor_igual_S = 1 - ppois(S - 1, lambda_inv),
                  P_D_mayor_S = 1 - ppois(S, lambda_inv))
S_b_agota <- tabla_S |> filter(P_D_mayor_igual_S < 0.05) |> slice_min(S) |> pull(S)
S_b_insat <- tabla_S |> filter(P_D_mayor_S < 0.05) |> slice_min(S) |> pull(S)
cat("\n--- Ejercicio 3b ---\n")
cat("Con 'agotarse' = P(D >= S) < 0.05: S =", S_b_agota,
    " (P =", round(1 - ppois(S_b_agota - 1, lambda_inv), 4), ")\n")
cat("Con 'demanda insatisfecha' = P(D > S) < 0.05: S =", S_b_insat,
    " (P =", round(1 - ppois(S_b_insat, lambda_inv), 4), ")\n")

# c) Costo esperado diario para un inventario S:
#    C(S) = 10*S + 2*E[(S - D)+] + 15*E[(D - S)+]
#    (adquisición + mantener unidades sobrantes + ventas perdidas)
costo_esperado <- function(S, lambda = lambda_inv, c_adq = 10, c_mant = 2, c_perd = 15) {
  d <- 0:(qpois(1 - 1e-12, lambda) + S)   # soporte truncado (prob. omitida < 1e-12)
  f <- dpois(d, lambda)
  sobrante <- sum(pmax(S - d, 0) * f)
  faltante <- sum(pmax(d - S, 0) * f)
  tibble(S = S,
         E_sobrante = sobrante,
         E_ventas_perdidas = faltante,
         Costo_adquisicion = c_adq * S,
         Costo_mantenimiento = c_mant * sobrante,
         Costo_ventas_perdidas = c_perd * faltante,
         Costo_total = c_adq * S + c_mant * sobrante + c_perd * faltante)
}

costos <- map_dfr(0:20, costo_esperado)

cat("\n--- Ejercicio 3c: costo esperado diario por nivel de inventario ---\n")
print(costos |> mutate(across(-S, \(x) round(x, 3))), n = Inf, width = Inf)
cat("Costo esperado con S = 12:", round(costo_esperado(12)$Costo_total, 3), "\n")

# Verificación por simulación del costo con S = 12
D_sim <- rpois(100000, lambda_inv)
costo_sim_12 <- mean(10 * 12 + 2 * pmax(12 - D_sim, 0) + 15 * pmax(D_sim - 12, 0))
cat("Costo simulado con S = 12 (100,000 días):", round(costo_sim_12, 3), "\n")

# d) Nivel óptimo de inventario
S_opt <- costos |> slice_min(Costo_total) |> pull(S)
cat("\n--- Ejercicio 3d ---\n")
cat("Inventario óptimo S* =", S_opt, "con costo esperado =",
    round(min(costos$Costo_total), 3), "\n")
# Comprobación con la razón crítica (modelo del vendedor de periódicos):
#   Agregar una unidad cuesta 10 + 2*P(D <= S) y ahorra 15*P(D > S).
#   S* es el menor S con F(S) >= (15 - 10)/(15 + 2) = 5/17.
razon_critica <- (15 - 10) / (15 + 2)
cat("Razón crítica 5/17 =", round(razon_critica, 4),
    "-> menor S con F(S) >= 5/17:", qpois(razon_critica, lambda_inv), "\n")

g_costos <- costos |>
  select(S, `Adquisición` = Costo_adquisicion, Mantenimiento = Costo_mantenimiento,
         `Ventas perdidas` = Costo_ventas_perdidas, Total = Costo_total) |>
  pivot_longer(-S, names_to = "Componente", values_to = "Costo") |>
  ggplot(aes(x = S, y = Costo, color = Componente)) +
  geom_line(linewidth = 1) + geom_point() +
  geom_vline(xintercept = S_opt, linetype = "dashed") +
  annotate("text", x = S_opt, y = max(costos$Costo_total), label = paste("S* =", S_opt),
           hjust = -0.1) +
  labs(title = "Costo esperado diario según el inventario inicial (D ~ Poisson(8))",
       x = "Inventario inicial S", y = "Costo esperado ($)", color = NULL) +
  theme_minimal()
print(g_costos)
