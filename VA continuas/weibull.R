# =============================================================================
# Distribución Weibull (tema a desarrollar)
# Fuente: cyebram/Estadistica_Aplicada_2026 -> 5_VA_Continuas/weibull.qmd
# Referencia: L. Rincón, "Introducción a la Probabilidad", pp. 278-281.
#
# Definición. X ~ Weibull(alpha, lambda), con alpha > 0 (forma) y lambda > 0, si
#   f(x) = lambda alpha (lambda x)^(alpha - 1) e^(-(lambda x)^alpha),  x > 0
#   F(x) = 1 - e^(-(lambda x)^alpha),                                   x > 0
#
# Características:
#   E(X)   = Gamma(1 + 1/alpha) / lambda
#   Var(X) = [Gamma(1 + 2/alpha) - Gamma(1 + 1/alpha)^2] / lambda^2
#   Moda   = (1/lambda) ((alpha - 1)/alpha)^(1/alpha) si alpha > 1;  0 si alpha <= 1
#   CV     = sqrt(Var(X)) / E(X)   (no depende de lambda)
#   Mediana = (ln 2)^(1/alpha) / lambda
# Casos particulares: alpha = 1 es la exp(lambda); alpha = 2 es la Rayleigh.
#
# En R: dweibull(x, shape = alpha, scale = 1/lambda)
# =============================================================================

library(tidyverse)
library(gridExtra)

set.seed(2026)

# Funciones de la distribución (parametrización de Rincón) -------------------
f_weibull <- function(x, alpha, lambda)
  ifelse(x > 0, lambda * alpha * (lambda * x)^(alpha - 1) * exp(-(lambda * x)^alpha), 0)
F_weibull <- function(x, alpha, lambda) ifelse(x > 0, 1 - exp(-(lambda * x)^alpha), 0)
media_weibull <- function(alpha, lambda) gamma(1 + 1 / alpha) / lambda
var_weibull <- function(alpha, lambda) (gamma(1 + 2 / alpha) - gamma(1 + 1 / alpha)^2) / lambda^2
moda_weibull <- function(alpha, lambda) ifelse(alpha > 1, ((alpha - 1) / alpha)^(1 / alpha) / lambda, 0)
cv_weibull <- function(alpha, lambda) sqrt(var_weibull(alpha, lambda)) / media_weibull(alpha, lambda)
mediana_weibull <- function(alpha, lambda) log(2)^(1 / alpha) / lambda

asimetria <- function(x) mean((x - mean(x))^3) / sd(x)^3

# -----------------------------------------------------------------------------
# 1. Comprobación de las fórmulas contra las funciones de R
# -----------------------------------------------------------------------------
x_prueba <- c(0.1, 0.5, 1, 2, 3)
cat("\n--- 1. Fórmulas vs dweibull/pweibull (alpha = 2, lambda = 0.5) ---\n")
print(tibble(x = x_prueba,
             f_formula = f_weibull(x, 2, 0.5),
             dweibull = dweibull(x, shape = 2, scale = 1 / 0.5),
             F_formula = F_weibull(x, 2, 0.5),
             pweibull = pweibull(x, shape = 2, scale = 1 / 0.5)))
cat("Integral de f en (0, Inf):", integrate(f_weibull, 0, Inf, alpha = 2, lambda = 0.5)$value, "\n")
cat("E(X) por integración:", round(integrate(\(x) x * f_weibull(x, 2, 0.5), 0, Inf)$value, 6),
    "| fórmula:", round(media_weibull(2, 0.5), 6), "\n")

# -----------------------------------------------------------------------------
# 2. Gráficas de f(x) y F(x) al variar los parámetros
# -----------------------------------------------------------------------------
x <- seq(0.001, 4, length.out = 400)

# a) Variando la forma alpha con lambda = 1
fam_alpha <- expand_grid(alpha = c(0.5, 1, 1.5, 2, 3.5, 5), x = x) |>
  mutate(f = f_weibull(x, alpha, 1), F = F_weibull(x, alpha, 1),
         alpha = factor(alpha))
g_fa <- ggplot(fam_alpha, aes(x, f, color = alpha)) + geom_line(linewidth = 1) +
  coord_cartesian(ylim = c(0, 2)) +
  labs(title = "f(x) variando alpha (lambda = 1)", x = "x", y = "f(x)") + theme_minimal()
g_Fa <- ggplot(fam_alpha, aes(x, F, color = alpha)) + geom_line(linewidth = 1) +
  labs(title = "F(x) variando alpha (lambda = 1)", x = "x", y = "F(x)") + theme_minimal()

# b) Variando lambda con alpha = 2
fam_lambda <- expand_grid(lambda = c(0.5, 1, 2, 3), x = x) |>
  mutate(f = f_weibull(x, 2, lambda), F = F_weibull(x, 2, lambda),
         lambda = factor(lambda))
g_fl <- ggplot(fam_lambda, aes(x, f, color = lambda)) + geom_line(linewidth = 1) +
  labs(title = "f(x) variando lambda (alpha = 2)", x = "x", y = "f(x)") + theme_minimal()
g_Fl <- ggplot(fam_lambda, aes(x, F, color = lambda)) + geom_line(linewidth = 1) +
  labs(title = "F(x) variando lambda (alpha = 2)", x = "x", y = "F(x)") + theme_minimal()

grid.arrange(g_fa, g_Fa, g_fl, g_Fl, ncol = 2)
cat("\nalpha < 1: densidad decreciente y no acotada en 0; alpha = 1: exponencial;\n",
    "alpha > 1: densidad unimodal; alpha ~ 3.6 casi simétrica. lambda solo cambia la escala:\n",
    "lambda mayor concentra la distribución cerca de 0.\n")

# -----------------------------------------------------------------------------
# 3. Características: media, varianza, moda, mediana y coeficiente de variación
# -----------------------------------------------------------------------------
caract <- expand_grid(alpha = c(0.5, 1, 1.5, 2, 3.5, 5), lambda = c(0.5, 1, 2)) |>
  mutate(media = media_weibull(alpha, lambda),
         varianza = var_weibull(alpha, lambda),
         moda = moda_weibull(alpha, lambda),
         mediana = mediana_weibull(alpha, lambda),
         cv = cv_weibull(alpha, lambda))
cat("\n--- 3. Características de la Weibull ---\n")
print(caract |> mutate(across(-c(alpha, lambda), \(v) round(v, 4))), n = Inf)

g_cv <- ggplot(tibble(alpha = seq(0.3, 8, by = 0.05)) |> mutate(cv = cv_weibull(alpha, 1)),
               aes(alpha, cv)) +
  geom_line(color = "steelblue", linewidth = 1) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  annotate("text", x = 1.4, y = 1.12, label = "alpha = 1 (exponencial): CV = 1") +
  labs(title = "Coeficiente de variación de la Weibull en función de alpha",
       subtitle = "El CV no depende de lambda; disminuye al aumentar alpha",
       x = "alpha", y = "CV") +
  theme_minimal()
print(g_cv)

# -----------------------------------------------------------------------------
# 4. Ejemplo con valores simulados
#   La vida útil (en miles de horas) de un componente sigue Weibull(alpha = 1.8,
#   lambda = 0.25): con alpha > 1 la tasa de falla aumenta con el tiempo (desgaste).
# -----------------------------------------------------------------------------
alpha_ej <- 1.8; lambda_ej <- 0.25; n_sim <- 10000
vida <- rweibull(n_sim, shape = alpha_ej, scale = 1 / lambda_ej)

cat("\n--- 4. Ejemplo: vida útil ~ Weibull(1.8, 0.25) (miles de horas) ---\n")
print(tibble(
  Medida = c("Media", "Varianza", "Mediana", "Coef. de variación", "P(X > 5)", "P(X <= 2)"),
  Teorico = c(media_weibull(alpha_ej, lambda_ej), var_weibull(alpha_ej, lambda_ej),
              mediana_weibull(alpha_ej, lambda_ej), cv_weibull(alpha_ej, lambda_ej),
              1 - F_weibull(5, alpha_ej, lambda_ej), F_weibull(2, alpha_ej, lambda_ej)),
  Simulado = c(mean(vida), var(vida), median(vida), sd(vida) / mean(vida),
               mean(vida > 5), mean(vida <= 2))
))
cat("Moda teórica:", round(moda_weibull(alpha_ej, lambda_ej), 4), "miles de horas\n")
cat("Interpretación: la probabilidad de que un componente dure más de 5,000 horas es",
    round(1 - F_weibull(5, alpha_ej, lambda_ej), 4), "\n")

g_ej <- ggplot(tibble(x = vida), aes(x)) +
  geom_histogram(aes(y = after_stat(density)), bins = 60, boundary = 0,
                 fill = "lightblue", color = "black", alpha = 0.7) +
  stat_function(fun = f_weibull, args = list(alpha = alpha_ej, lambda = lambda_ej),
                color = "red", linewidth = 1.1, n = 400) +
  geom_vline(xintercept = c(moda_weibull(alpha_ej, lambda_ej), mediana_weibull(alpha_ej, lambda_ej),
                            media_weibull(alpha_ej, lambda_ej)),
             linetype = c("dotted", "dashed", "solid"), color = "darkgreen") +
  labs(title = "Vida útil simulada (10,000 componentes) ~ Weibull(1.8, 0.25)",
       subtitle = "Verde: moda (punteada) < mediana (discontinua) < media (sólida)",
       x = "Miles de horas", y = "Densidad") +
  theme_minimal()

# Tasa de falla h(x) = f(x)/(1 - F(x)) = lambda alpha (lambda x)^(alpha - 1)
g_haz <- ggplot(tibble(x = seq(0.01, 12, length.out = 300)) |>
                  mutate(h = lambda_ej * alpha_ej * (lambda_ej * x)^(alpha_ej - 1)),
                aes(x, h)) +
  geom_line(color = "firebrick", linewidth = 1) +
  labs(title = "Tasa de falla h(x) creciente (alpha > 1)", x = "Miles de horas", y = "h(x)") +
  theme_minimal()

grid.arrange(g_ej, g_haz, ncol = 2)

# -----------------------------------------------------------------------------
# 5. Verificación del Teorema Central del Límite con Weibull(0.8, 1)
#    (alpha < 1: distribución muy asimétrica)
# -----------------------------------------------------------------------------
alpha_tcl <- 0.8; lambda_tcl <- 1
mu_tcl <- media_weibull(alpha_tcl, lambda_tcl)
sigma_tcl <- sqrt(var_weibull(alpha_tcl, lambda_tcl))
tamanos <- c(1, 5, 10, 30, 50, 100)
k <- 1000

medias <- map_dfr(tamanos, \(n) tibble(
  n = n, media = replicate(k, mean(rweibull(n, alpha_tcl, 1 / lambda_tcl)))
)) |>
  mutate(n_factor = factor(paste("n =", n), levels = paste("n =", tamanos)))

cat("\n--- 5. TCL con Weibull(0.8, 1) ---\n")
cat("mu =", round(mu_tcl, 4), "| sigma =", round(sigma_tcl, 4), "\n")
print(medias |> group_by(n) |>
        summarise(media_de_medias = mean(media), mu = mu_tcl,
                  sd_de_medias = sd(media), se_teorico = sigma_tcl / sqrt(first(n)),
                  asimetria = asimetria(media)),
      width = Inf)
cat("La media de las medias es mu, su desviación estándar es sigma/sqrt(n) y la\n",
    "asimetría disminuye con n: la distribución de la media se aproxima a la normal.\n")

curvas <- map_dfr(tamanos, \(n) {
  se <- sigma_tcl / sqrt(n)
  tibble(n_factor = factor(paste("n =", n), levels = paste("n =", tamanos)),
         x = seq(max(0, mu_tcl - 4 * se), mu_tcl + 4 * se, length.out = 200),
         y = dnorm(x, mu_tcl, se))
})

g_tcl <- ggplot(medias, aes(x = media)) +
  geom_histogram(aes(y = after_stat(density)), bins = 30,
                 fill = "lightblue", color = "black", alpha = 0.7) +
  geom_line(data = curvas, aes(x = x, y = y), color = "red", linewidth = 1) +
  facet_wrap(~ n_factor, scales = "free", ncol = 3) +
  labs(title = "TCL: medias muestrales de Weibull(0.8, 1)",
       subtitle = "Curva roja: N(mu, sigma^2/n)", x = "Media muestral", y = "Densidad") +
  theme_minimal()
print(g_tcl)

g_qq <- ggplot(medias, aes(sample = media)) +
  stat_qq(size = 0.6, color = "steelblue") + stat_qq_line(color = "red") +
  facet_wrap(~ n_factor, scales = "free", ncol = 3) +
  labs(title = "Q-Q normal de las medias de Weibull(0.8, 1)", x = "Teóricos", y = "Muestrales") +
  theme_minimal()
print(g_qq)
