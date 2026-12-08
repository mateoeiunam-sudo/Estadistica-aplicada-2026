# =============================================================================
# Ejercicios propuestos: Distribución Gamma
# Fuente: cyebram/Estadistica_Aplicada_2026 -> 5_VA_Continuas/gamma.qmd
#   X ~ gamma(alpha, lambda) (lambda = tasa):
#   f(x) = (lambda x)^(alpha - 1) lambda e^(-lambda x) / Gamma(alpha),  x > 0
#   E(X) = alpha/lambda,  Var(X) = alpha/lambda^2
#   En R: dgamma(x, shape = alpha, rate = lambda)
# =============================================================================

library(tidyverse)

set.seed(2026)

asimetria <- function(x) mean((x - mean(x))^3) / sd(x)^3

# -----------------------------------------------------------------------------
# Ejercicio 1. TCL con gamma(alpha = 2.5, lambda = 1.8)
# -----------------------------------------------------------------------------
alpha <- 2.5; lambda <- 1.8
tamanos <- c(5, 10, 20, 30, 50, 100)
k <- 1000

mu <- alpha / lambda
sigma2 <- alpha / lambda^2

medias <- map_dfr(tamanos, \(n) tibble(
  n = n, media = replicate(k, mean(rgamma(n, shape = alpha, rate = lambda)))
)) |>
  mutate(n_factor = factor(paste("n =", n), levels = paste("n =", tamanos)))

resumen <- medias |>
  group_by(n) |>
  summarise(media_de_medias = mean(media), media_teorica = mu,
            var_de_medias = var(media), var_teorica_n = sigma2 / first(n),
            razon_var = var_de_medias / var_teorica_n,
            asimetria = asimetria(media), asim_teorica = 2 / sqrt(alpha * first(n)),
            .groups = "drop")

cat("\n--- Ejercicio 1: TCL con gamma(2.5, 1.8) ---\n")
cat("Media teórica alpha/lambda =", round(mu, 4), "| varianza teórica alpha/lambda^2 =",
    round(sigma2, 4), "\n")
print(resumen |> mutate(across(-n, \(v) round(v, 5))), width = Inf)
cat("La media de las medias coincide con alpha/lambda, la varianza de las medias con\n",
    "Var(X)/n (razón ~ 1) y la asimetría 2/sqrt(alpha n) se reduce al crecer n.\n")

curvas <- map_dfr(tamanos, \(n) {
  se <- sqrt(sigma2 / n)
  tibble(n_factor = factor(paste("n =", n), levels = paste("n =", tamanos)),
         x = seq(mu - 4 * se, mu + 4 * se, length.out = 200),
         y = dnorm(x, mu, se))
})

g_tcl <- ggplot(medias, aes(x = media)) +
  geom_histogram(aes(y = after_stat(density)), bins = 30,
                 fill = "lightblue", color = "black", alpha = 0.7) +
  geom_line(data = curvas, aes(x = x, y = y), color = "red", linewidth = 1) +
  geom_vline(xintercept = mu, linetype = "dashed") +
  facet_wrap(~ n_factor, scales = "free", ncol = 3) +
  labs(title = "TCL: medias muestrales de gamma(2.5, 1.8)",
       subtitle = "Curva roja: N(alpha/lambda, alpha/(lambda^2 n))",
       x = "Media muestral", y = "Densidad") +
  theme_minimal()
print(g_tcl)

# -----------------------------------------------------------------------------
# Ejercicio 2. Suma de n exponenciales exp(lambda) iid ~ gamma(n, lambda)
# -----------------------------------------------------------------------------
lambda_e <- 1.5
n_vals <- c(5, 10, 20)
n_sumas <- 1000

sumas <- map_dfr(n_vals, \(n) tibble(
  n = n, suma = replicate(n_sumas, sum(rexp(n, rate = lambda_e)))
)) |>
  mutate(n_factor = factor(paste0("n = ", n, "  ->  gamma(", n, ", 1.5)"),
                           levels = paste0("n = ", n_vals, "  ->  gamma(", n_vals, ", 1.5)")))

cat("\n--- Ejercicio 2: suma de exponenciales exp(1.5) ---\n")
print(sumas |>
        group_by(n) |>
        summarise(media_sim = mean(suma), media_teo = first(n) / lambda_e,
                  var_sim = var(suma), var_teo = first(n) / lambda_e^2,
                  ks_p_valor = ks.test(suma, "pgamma", shape = first(n), rate = lambda_e)$p.value),
      width = Inf)
cat("p-valores grandes en Kolmogorov-Smirnov: las sumas son compatibles con gamma(n, 1.5).\n")

densidades <- map_dfr(n_vals, \(n) {
  x <- seq(0, qgamma(0.9995, n, lambda_e), length.out = 300)
  tibble(n_factor = factor(paste0("n = ", n, "  ->  gamma(", n, ", 1.5)"),
                           levels = levels(sumas$n_factor)),
         x = x, y = dgamma(x, shape = n, rate = lambda_e))
})

g_sumas <- ggplot(sumas, aes(x = suma)) +
  geom_histogram(aes(y = after_stat(density)), bins = 35, boundary = 0,
                 fill = "lightgreen", color = "black", alpha = 0.7) +
  geom_line(data = densidades, aes(x = x, y = y), color = "red", linewidth = 1) +
  facet_wrap(~ n_factor, scales = "free", ncol = 3) +
  labs(title = "Suma de n variables exp(1.5) y densidad teórica gamma(n, 1.5)",
       x = "Suma", y = "Densidad") +
  theme_minimal()
print(g_sumas)

# Cambio de forma: al crecer n la gamma(n, lambda) se vuelve más simétrica
g_formas <- ggplot(densidades, aes(x = x, y = y, color = n_factor)) +
  geom_line(linewidth = 1) +
  labs(title = "Densidades gamma(n, 1.5): al crecer n se desplazan, se ensanchan y se vuelven simétricas",
       x = "x", y = "f(x)", color = NULL) +
  theme_minimal() + theme(legend.position = "bottom")
print(g_formas)
cat("Asimetría teórica 2/sqrt(n):", paste(round(2 / sqrt(n_vals), 3), collapse = ", "),
    "| simulada:", paste(round(tapply(sumas$suma, sumas$n, asimetria), 3), collapse = ", "), "\n")
