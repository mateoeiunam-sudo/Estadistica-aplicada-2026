# =============================================================================
# Ejercicios propuestos: Distribución Ji-cuadrada
# Fuente: cyebram/Estadistica_Aplicada_2026 -> 5_VA_Continuas/ji_cuadrada.qmd
#   X ~ chi^2(n):  E(X) = n,  Var(X) = 2n
#   Es una gamma(n/2, 1/2). Si Z1, ..., Zn ~ N(0, 1) iid, Z1^2 + ... + Zn^2 ~ chi^2(n).
# =============================================================================

library(tidyverse)
library(gridExtra)

set.seed(2026)

asimetria <- function(x) mean((x - mean(x))^3) / sd(x)^3

# -----------------------------------------------------------------------------
# Ejercicio 1. Muestras de tamaño 100 a 10000 de chi^2(5), chi^2(20), chi^2(50)
# -----------------------------------------------------------------------------
gl_vals <- c(5, 20, 50)
tamanos <- seq(100, 10000, by = 100)

convergencia <- expand_grid(gl = gl_vals, n = tamanos) |>
  mutate(muestra = map2(n, gl, \(n, gl) rchisq(n, df = gl)),
         media = map_dbl(muestra, mean),
         varianza = map_dbl(muestra, var)) |>
  select(-muestra) |>
  mutate(gl_factor = factor(paste("gl =", gl), levels = paste("gl =", gl_vals)))

teoricos <- tibble(gl = gl_vals, media_teo = gl, var_teo = 2 * gl) |>
  mutate(gl_factor = factor(paste("gl =", gl), levels = paste("gl =", gl_vals)))

# 1) Convergencia de la media muestral a n
g_media <- ggplot(convergencia, aes(x = n, y = media)) +
  geom_line(color = "steelblue") +
  geom_hline(data = teoricos, aes(yintercept = media_teo), color = "red", linetype = "dashed") +
  facet_wrap(~ gl_factor, scales = "free_y") +
  labs(title = "Convergencia de la media muestral (roja: E(X) = gl)",
       x = "Tamaño de muestra", y = "Media muestral") +
  theme_minimal()
print(g_media)

# 2) Convergencia de la varianza muestral a 2n
g_var <- ggplot(convergencia, aes(x = n, y = varianza)) +
  geom_line(color = "darkgreen") +
  geom_hline(data = teoricos, aes(yintercept = var_teo), color = "red", linetype = "dashed") +
  facet_wrap(~ gl_factor, scales = "free_y") +
  labs(title = "Convergencia de la varianza muestral (roja: Var(X) = 2 gl)",
       x = "Tamaño de muestra", y = "Varianza muestral") +
  theme_minimal()
print(g_var)

cat("\n--- Ejercicio 1: valores con n = 10,000 ---\n")
print(convergencia |> filter(n == 10000) |> select(gl, media, varianza) |>
        mutate(media_teo = gl, var_teo = 2 * gl))

# 3) Histograma de la muestra más grande con la densidad teórica
grandes <- map_dfr(gl_vals, \(gl) tibble(gl = gl, x = rchisq(10000, gl))) |>
  mutate(gl_factor = factor(paste("gl =", gl), levels = paste("gl =", gl_vals)))
dens <- map_dfr(gl_vals, \(gl) {
  x <- seq(0, qchisq(0.9995, gl), length.out = 300)
  tibble(gl_factor = factor(paste("gl =", gl), levels = paste("gl =", gl_vals)),
         x = x, y = dchisq(x, gl))
})
g_hist <- ggplot(grandes, aes(x = x)) +
  geom_histogram(aes(y = after_stat(density)), bins = 50, boundary = 0,
                 fill = "lightblue", color = "black", alpha = 0.7) +
  geom_line(data = dens, aes(x = x, y = y), color = "red", linewidth = 1) +
  facet_wrap(~ gl_factor, scales = "free") +
  labs(title = "Muestras de tamaño 10,000 y densidad ji-cuadrada teórica", x = "x", y = "Densidad") +
  theme_minimal()
print(g_hist)

# -----------------------------------------------------------------------------
# Ejercicio 2. TCL con chi^2(3) (muy asimétrica: asimetría sqrt(8/3) = 1.63)
# -----------------------------------------------------------------------------
gl_tcl <- 3
tamanos_tcl <- c(2, 5, 10, 30, 50, 100)
k <- 1000
medias <- map_dfr(tamanos_tcl, \(n) tibble(n = n, media = replicate(k, mean(rchisq(n, gl_tcl))))) |>
  mutate(n_factor = factor(paste("n =", n), levels = paste("n =", tamanos_tcl)))

cat("\n--- Ejercicio 2: TCL con chi^2(3) ---\n")
print(medias |> group_by(n) |>
        summarise(media_de_medias = mean(media), mu = gl_tcl,
                  sd_de_medias = sd(media), se_teorico = sqrt(2 * gl_tcl / first(n)),
                  asimetria = asimetria(media), asim_teorica = sqrt(8 / gl_tcl) / sqrt(first(n))),
      width = Inf)

curvas <- map_dfr(tamanos_tcl, \(n) {
  se <- sqrt(2 * gl_tcl / n)
  tibble(n_factor = factor(paste("n =", n), levels = paste("n =", tamanos_tcl)),
         x = seq(gl_tcl - 4 * se, gl_tcl + 4 * se, length.out = 200),
         y = dnorm(x, gl_tcl, se))
})
g_tcl <- ggplot(medias, aes(x = media)) +
  geom_histogram(aes(y = after_stat(density)), bins = 30,
                 fill = "lightblue", color = "black", alpha = 0.7) +
  geom_line(data = curvas, aes(x = x, y = y), color = "red", linewidth = 1) +
  facet_wrap(~ n_factor, scales = "free", ncol = 3) +
  labs(title = "TCL: medias muestrales de chi^2(3)", subtitle = "Curva roja: N(3, 6/n)",
       x = "Media muestral", y = "Densidad") +
  theme_minimal()
print(g_tcl)

# -----------------------------------------------------------------------------
# Ejercicio 3. Suma de normales estándar al cuadrado: Z1^2 + ... + Zk^2 ~ chi^2(k)
# -----------------------------------------------------------------------------
N <- 10000
k_vals <- c(1, 4, 8, 12, 15)

suma_normales <- function(k, N) rowSums(matrix(rnorm(N * k)^2, nrow = N, ncol = k))

datos_sn <- map_dfr(k_vals, \(k) tibble(k = k, valor = suma_normales(k, N))) |>
  mutate(k_factor = factor(paste("k =", k), levels = paste("k =", k_vals)))

cat("\n--- Ejercicio 3: suma de k normales estándar al cuadrado ---\n")
print(datos_sn |> group_by(k) |>
        summarise(media = mean(valor), media_teo = first(k),
                  varianza = var(valor), var_teo = 2 * first(k),
                  ks_p_valor = ks.test(valor, "pchisq", df = first(k))$p.value))

dens_sn <- map_dfr(k_vals, \(k) {
  x <- seq(0.01, qchisq(0.999, k), length.out = 300)
  tibble(k_factor = factor(paste("k =", k), levels = paste("k =", k_vals)),
         x = x, y = dchisq(x, k))
})
g_sn <- ggplot(datos_sn, aes(x = valor)) +
  geom_histogram(aes(y = after_stat(density)), bins = 50, boundary = 0,
                 fill = "lightblue", color = "black", alpha = 0.7) +
  geom_line(data = dens_sn, aes(x = x, y = y), color = "red", linewidth = 1) +
  facet_wrap(~ k_factor, scales = "free", ncol = 3) +
  labs(title = "Suma de k normales estándar al cuadrado vs chi^2(k)", x = "x", y = "Densidad",
       caption = "Curva roja: densidad ji-cuadrada teórica") +
  theme_minimal()
print(g_sn)

# -----------------------------------------------------------------------------
# Ejercicio 4. Aproximación normal: chi^2(n) ~ N(n, 2n) para n grande
# -----------------------------------------------------------------------------
n_grandes <- c(10, 30, 50, 100)
plots_normal <- map(n_grandes, \(n_val) {
  datos <- tibble(valor = rchisq(N, n_val))
  ggplot(datos, aes(x = valor)) +
    geom_histogram(aes(y = after_stat(density)), bins = 50,
                   fill = "#3AAA23", color = "black", alpha = 0.6) +
    geom_function(fun = dchisq, args = list(df = n_val), aes(color = "Ji-cuadrada"), linewidth = 1.1) +
    geom_function(fun = dnorm, args = list(mean = n_val, sd = sqrt(2 * n_val)),
                  aes(color = "Normal"), linewidth = 1.1, linetype = "dashed") +
    scale_color_manual(values = c("Ji-cuadrada" = "#d62728", "Normal" = "steelblue"), name = NULL) +
    labs(title = paste("n =", n_val), x = "x", y = "f(x)") +
    theme_minimal() + theme(legend.position = "bottom")
})
grid.arrange(grobs = plots_normal, ncol = 2, top = "Aproximación normal: chi^2(n) ~ N(n, 2n)")

cat("\n--- Ejercicio 4: calidad de la aproximación normal ---\n")
aprox <- map_dfr(n_grandes, \(n_val) {
  x <- seq(qchisq(0.001, n_val), qchisq(0.999, n_val), length.out = 1000)
  sim <- rchisq(N, n_val)
  tibble(n = n_val,
         max_dif_fda = max(abs(pchisq(x, n_val) - pnorm(x, n_val, sqrt(2 * n_val)))),
         P95_chi = qchisq(0.95, n_val),
         P95_normal = qnorm(0.95, n_val, sqrt(2 * n_val)),
         P95_simulado = unname(quantile(sim, 0.95)),
         asimetria_teo = sqrt(8 / n_val))
})
print(aprox)
cat("La diferencia máxima entre las funciones de distribución y la asimetría sqrt(8/n)\n",
    "disminuyen con n: la aproximación mejora al aumentar los grados de libertad.\n")

# -----------------------------------------------------------------------------
# Ejercicio 5. Aditividad: X ~ chi^2(a), Y ~ chi^2(b) independientes => X + Y ~ chi^2(a + b)
# -----------------------------------------------------------------------------
pares <- tibble(a = c(2, 5, 10), b = c(3, 7, 15))

datos_ad <- pares |>
  mutate(suma = map2(a, b, \(a, b) rchisq(N, a) + rchisq(N, b)),
         etiqueta = sprintf("chi2(%d) + chi2(%d) -> chi2(%d)", a, b, a + b)) |>
  unnest(suma) |>
  mutate(etiqueta = factor(etiqueta, levels = unique(etiqueta)))

cat("\n--- Ejercicio 5: aditividad de la ji-cuadrada ---\n")
print(datos_ad |> group_by(a, b) |>
        summarise(media = mean(suma), media_teo = first(a) + first(b),
                  varianza = var(suma), var_teo = 2 * (first(a) + first(b)),
                  ks_p_valor = ks.test(suma, "pchisq", df = first(a) + first(b))$p.value,
                  .groups = "drop"))

dens_ad <- pares |>
  mutate(etiqueta = factor(sprintf("chi2(%d) + chi2(%d) -> chi2(%d)", a, b, a + b),
                           levels = levels(datos_ad$etiqueta)),
         curva = map2(a, b, \(a, b) {
           x <- seq(0.01, qchisq(0.999, a + b), length.out = 300)
           tibble(x = x, y = dchisq(x, a + b))
         })) |>
  unnest(curva)

g_ad <- ggplot(datos_ad, aes(x = suma)) +
  geom_histogram(aes(y = after_stat(density)), bins = 50, boundary = 0,
                 fill = "khaki", color = "black", alpha = 0.7) +
  geom_line(data = dens_ad, aes(x = x, y = y), color = "red", linewidth = 1) +
  facet_wrap(~ etiqueta, scales = "free") +
  labs(title = "Aditividad: suma de dos ji-cuadradas independientes", x = "x", y = "Densidad") +
  theme_minimal()
print(g_ad)
