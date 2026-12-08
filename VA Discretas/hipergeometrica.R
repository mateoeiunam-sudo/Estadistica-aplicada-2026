# =============================================================================
# Distribución Hipergeométrica (tema a desarrollar)
# Fuente: cyebram/Estadistica_Aplicada_2026 -> 4_VA_Discretas/hipergeometrica.qmd
# Referencia: L. Rincón, "Introducción a la Probabilidad", pp. 243-247.
#
# Definición. Una urna contiene N objetos: K de tipo 1 (éxitos) y N - K de
# tipo 2. Se extraen n objetos al azar SIN reemplazo. Si X es el número de
# objetos de tipo 1 obtenidos, entonces X ~ hipergeo(N, K, n) con
#
#   f(x) = choose(K, x) * choose(N - K, n - x) / choose(N, n),
#   x = max(0, n - (N - K)), ..., min(n, K).
#
# Características:
#   E(X)   = n K / N
#   Var(X) = n (K/N) (1 - K/N) (N - n)/(N - 1)
#   (N - n)/(N - 1) es el factor de corrección por población finita: la varianza
#   es menor que la de una binomial(n, K/N), que corresponde a extraer CON reemplazo.
#
# En R: dhyper(x, m = K, n = N - K, k = n)  (¡ojo con los nombres de argumentos!)
# =============================================================================

library(tidyverse)
library(gridExtra)

set.seed(2026)

# Funciones auxiliares -------------------------------------------------------
f_hiper <- function(x, N, K, n) choose(K, x) * choose(N - K, n - x) / choose(N, n)
soporte_hiper <- function(N, K, n) max(0, n - (N - K)):min(n, K)
media_hiper <- function(N, K, n) n * K / N
var_hiper <- function(N, K, n) n * (K / N) * (1 - K / N) * (N - n) / (N - 1)

# -----------------------------------------------------------------------------
# 1. Función de probabilidad: comprobación de la fórmula contra dhyper()
# -----------------------------------------------------------------------------
N0 <- 50; K0 <- 10; n0 <- 8
x0 <- soporte_hiper(N0, K0, n0)
tabla_fp <- tibble(
  x = x0,
  formula = f_hiper(x0, N0, K0, n0),
  dhyper = dhyper(x0, m = K0, n = N0 - K0, k = n0),
  acumulada = phyper(x0, m = K0, n = N0 - K0, k = n0)
)
cat("\n--- 1. Función de probabilidad hipergeo(N = 50, K = 10, n = 8) ---\n")
print(tabla_fp)
cat("Suma de f(x):", sum(tabla_fp$formula),
    " | máx. diferencia fórmula vs dhyper:", max(abs(tabla_fp$formula - tabla_fp$dhyper)), "\n")

g_fp0 <- ggplot(tabla_fp, aes(x = x, y = formula)) +
  geom_segment(aes(xend = x, yend = 0), color = "steelblue", linewidth = 1) +
  geom_point(color = "steelblue", size = 3) +
  scale_x_continuous(breaks = x0) +
  labs(title = "f(x) de hipergeo(50, 10, 8)", x = "x", y = "P(X = x)") +
  theme_minimal()
g_fda0 <- ggplot(tabla_fp, aes(x = x, y = acumulada)) +
  geom_step(color = "darkred", linewidth = 1) +
  scale_x_continuous(breaks = x0) +
  labs(title = "Función de distribución F(x)", x = "x", y = "P(X <= x)") +
  theme_minimal()
grid.arrange(g_fp0, g_fda0, ncol = 2)

# -----------------------------------------------------------------------------
# 2. Gráficas al variar los parámetros
# -----------------------------------------------------------------------------
graficar_familia <- function(parametros, variable, titulo) {
  datos <- parametros |>
    mutate(datos = pmap(list(N, K, n), \(N, K, n) {
      x <- soporte_hiper(N, K, n)
      tibble(x = x, prob = dhyper(x, K, N - K, n))
    })) |>
    unnest(datos) |>
    mutate(etiqueta = sprintf("N=%d, K=%d, n=%d", N, K, n))
  ggplot(datos, aes(x = x, y = prob, color = etiqueta)) +
    geom_point(size = 2) + geom_line(alpha = 0.6) +
    labs(title = titulo, x = "x", y = "f(x)", color = NULL) +
    theme_minimal() + theme(legend.position = "bottom", legend.direction = "vertical")
}

# a) Variando K (proporción de éxitos en la población)
g_K <- graficar_familia(tibble(N = 50, K = c(5, 15, 25, 40), n = 10), "K",
                        "Variando K (N = 50, n = 10)")
# b) Variando n (tamaño de la muestra)
g_n <- graficar_familia(tibble(N = 50, K = 20, n = c(5, 10, 20, 35)), "n",
                        "Variando n (N = 50, K = 20)")
# c) Variando N con K/N fijo = 0.3
g_N <- graficar_familia(tibble(N = c(20, 50, 200, 1000), K = c(6, 15, 60, 300), n = 10), "N",
                        "Variando N con K/N = 0.3 (n = 10)")
grid.arrange(g_K, g_n, g_N, ncol = 3)

# Tabla de media y varianza para cada caso
caracteristicas <- bind_rows(
  tibble(N = 50, K = c(5, 15, 25, 40), n = 10),
  tibble(N = 50, K = 20, n = c(5, 10, 20, 35)),
  tibble(N = c(20, 50, 200, 1000), K = c(6, 15, 60, 300), n = 10)
) |>
  mutate(media = media_hiper(N, K, n),
         varianza = var_hiper(N, K, n),
         var_binomial = n * (K / N) * (1 - K / N),
         factor_correccion = (N - n) / (N - 1))
cat("\n--- 2. Media y varianza al variar los parámetros ---\n")
print(caracteristicas, n = Inf)

# -----------------------------------------------------------------------------
# 3. Aproximación binomial: si N -> infinito con K/N = p fijo,
#    hipergeo(N, K, n) -> binomial(n, p)
# -----------------------------------------------------------------------------
n_ap <- 10; p_ap <- 0.3
aprox <- map_dfr(c(20, 50, 200, 1000), \(N) {
  K <- N * p_ap
  tibble(N = N, x = 0:n_ap,
         hiper = dhyper(0:n_ap, K, N - K, n_ap),
         binom = dbinom(0:n_ap, n_ap, p_ap))
})
cat("\n--- 3. Distancia máxima entre hipergeo(N, 0.3N, 10) y binomial(10, 0.3) ---\n")
print(aprox |> group_by(N) |> summarise(max_dif = max(abs(hiper - binom))))

g_ap <- ggplot(aprox, aes(x = x)) +
  geom_col(aes(y = hiper, fill = "Hipergeométrica"), alpha = 0.6) +
  geom_point(aes(y = binom, color = "Binomial(10, 0.3)"), size = 2) +
  facet_wrap(~ N, labeller = label_both) +
  scale_fill_manual(values = c("Hipergeométrica" = "steelblue")) +
  scale_color_manual(values = c("Binomial(10, 0.3)" = "red")) +
  labs(title = "Convergencia de la hipergeométrica a la binomial", x = "x",
       y = "Probabilidad", fill = NULL, color = NULL) +
  theme_minimal()
print(g_ap)

# -----------------------------------------------------------------------------
# 4. Ejemplo con valores simulados: control de calidad
#    Un lote de N = 50 artículos tiene K = 10 defectuosos. Se inspeccionan
#    n = 8 al azar sin reemplazo. X = número de defectuosos en la muestra.
# -----------------------------------------------------------------------------
n_sim <- 10000

# Simulación "física": extraer sin reemplazo de la urna
lote <- c(rep(1, K0), rep(0, N0 - K0))
sim_urna <- replicate(n_sim, sum(sample(lote, n0, replace = FALSE)))
# Simulación con el generador de R
sim_rhyper <- rhyper(n_sim, m = K0, n = N0 - K0, k = n0)

cat("\n--- 4. Ejemplo: lote de 50 con 10 defectuosos, muestra de 8 ---\n")
resumen_sim <- tibble(
  Medida = c("E(X)", "Var(X)", "P(X = 0)", "P(X >= 2)"),
  Teorico = c(media_hiper(N0, K0, n0), var_hiper(N0, K0, n0),
              dhyper(0, K0, N0 - K0, n0), 1 - phyper(1, K0, N0 - K0, n0)),
  Urna_sin_reemplazo = c(mean(sim_urna), var(sim_urna), mean(sim_urna == 0), mean(sim_urna >= 2)),
  rhyper = c(mean(sim_rhyper), var(sim_rhyper), mean(sim_rhyper == 0), mean(sim_rhyper >= 2))
)
print(resumen_sim)
cat("Interpretación: la probabilidad de que el inspector no encuentre ningún",
    "defectuoso es", round(dhyper(0, K0, N0 - K0, n0), 4), "\n")

g_sim <- tibble(x = x0,
                Simulada = map_dbl(x0, \(v) mean(sim_urna == v)),
                Teorica = dhyper(x0, K0, N0 - K0, n0)) |>
  ggplot(aes(x = x)) +
  geom_col(aes(y = Simulada, fill = "Simulada (10,000 muestras)"), alpha = 0.6) +
  geom_point(aes(y = Teorica, color = "Teórica"), size = 3) +
  scale_fill_manual(values = c("Simulada (10,000 muestras)" = "skyblue")) +
  scale_color_manual(values = c("Teórica" = "red")) +
  scale_x_continuous(breaks = x0) +
  labs(title = "Defectuosos en una muestra de 8 de un lote de 50 (10 defectuosos)",
       x = "x", y = "Probabilidad", fill = NULL, color = NULL) +
  theme_minimal()
print(g_sim)

# -----------------------------------------------------------------------------
# 5. Verificación del Teorema Central del Límite
#    k = 1000 muestras de tamaño m de la variable X ~ hipergeo(50, 10, 8);
#    la media muestral debe ser aprox. N(E(X), Var(X)/m).
# -----------------------------------------------------------------------------
k_tcl <- 1000
tamanos <- c(1, 5, 30, 50)
mu_x <- media_hiper(N0, K0, n0)
sigma_x <- sqrt(var_hiper(N0, K0, n0))

medias_tcl <- map_dfr(tamanos, \(m) tibble(
  m = m, media = replicate(k_tcl, mean(rhyper(m, K0, N0 - K0, n0)))
))

cat("\n--- 5. TCL con X ~ hipergeo(50, 10, 8) ---\n")
print(medias_tcl |>
        group_by(m) |>
        summarise(media_de_medias = mean(media), mu = mu_x,
                  sd_de_medias = sd(media), se_teorico = sigma_x / sqrt(first(m)),
                  shapiro_p = shapiro.test(media)$p.value))
# Nota: con m pequeño la media es muy discreta y asimétrica (Shapiro-Wilk rechaza). Al
# crecer m, sd(medias) coincide con sigma/sqrt(m) y el histograma y el Q-Q se ajustan a la
# normal; los p-valores pequeños que quedan se deben a la discreción de la media
# (Shapiro-Wilk es muy sensible con k = 1000 valores).

curvas <- map_dfr(tamanos, \(m) {
  se <- sigma_x / sqrt(m)
  x <- seq(mu_x - 4 * se, mu_x + 4 * se, length.out = 200)
  tibble(m = m, x = x, densidad = dnorm(x, mu_x, se))
})

g_tcl <- ggplot(medias_tcl, aes(x = media)) +
  geom_histogram(aes(y = after_stat(density)), bins = 25,
                 fill = "lightblue", color = "white") +
  geom_line(data = curvas, aes(x = x, y = densidad), color = "red", linewidth = 0.9) +
  facet_wrap(~ m, scales = "free", labeller = label_both) +
  labs(title = "TCL: medias muestrales de hipergeo(50, 10, 8)",
       subtitle = "m = tamaño de la muestra; curva roja: N(1.6, Var(X)/m)",
       x = "Media muestral", y = "Densidad") +
  theme_minimal()
print(g_tcl)

g_qq <- ggplot(medias_tcl |> filter(m == 50), aes(sample = media)) +
  stat_qq(color = "steelblue") + stat_qq_line(color = "red") +
  labs(title = "Q-Q normal de las medias (m = 50)", x = "Teóricos", y = "Muestrales") +
  theme_minimal()
print(g_qq)
