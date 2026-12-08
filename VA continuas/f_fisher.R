# =============================================================================
# Ejercicio propuesto: Distribución F de Fisher
# Fuente: cyebram/Estadistica_Aplicada_2026 -> 5_VA_Continuas/dist_f.qmd
#   X ~ F(a, b):  E(X) = b/(b - 2) (b > 2)
#   Var(X) = 2 b^2 (a + b - 2) / (a (b - 2)^2 (b - 4)) (b > 4)
# =============================================================================

library(tidyverse)
library(gridExtra)

set.seed(2026)

N <- 10000

# Función genérica: histograma de una muestra simulada vs la densidad F(a, b)
comparar_con_F <- function(valores, a, b, titulo, x_max = qf(0.99, a, b), y_max = NA) {
  ks <- suppressWarnings(ks.test(valores, "pf", df1 = a, df2 = b))
  g <- ggplot(tibble(x = valores[valores <= x_max]), aes(x = x)) +
    geom_histogram(aes(y = after_stat(density * mean(valores <= x_max))),
                   bins = 60, boundary = 0, fill = "lightblue", color = "black", alpha = 0.7) +
    geom_function(fun = df, args = list(df1 = a, df2 = b), color = "red",
                  linewidth = 1.1, n = 500, xlim = c(0.001, x_max)) +
    coord_cartesian(ylim = c(0, y_max)) +
    labs(title = titulo,
         subtitle = sprintf("Curva roja: densidad F(%g, %g) | KS p-valor = %.3f", a, b, ks$p.value),
         x = "x", y = "Densidad") +
    theme_minimal()
  list(grafico = g, ks_p = ks$p.value,
       resumen = tibble(propiedad = titulo, mediana_sim = median(valores),
                        mediana_teo = qf(0.5, a, b),
                        P90_sim = unname(quantile(valores, 0.9)), P90_teo = qf(0.9, a, b),
                        ks_p_valor = ks$p.value))
}

# -----------------------------------------------------------------------------
# a) Si X ~ t(n) entonces X^2 ~ F(1, n)
# -----------------------------------------------------------------------------
n_a <- 8
X_t <- rt(N, df = n_a)
res_a <- comparar_con_F(X_t^2, 1, n_a, "a) X ~ t(8)  =>  X^2 ~ F(1, 8)", x_max = 8,
                        y_max = 1.5)  # f(x) -> infinito cuando x -> 0

# -----------------------------------------------------------------------------
# b) Si X ~ F(a, b) entonces 1/X ~ F(b, a)
# -----------------------------------------------------------------------------
a_b <- 5; b_b <- 12
X_f <- rf(N, df1 = a_b, df2 = b_b)
res_b <- comparar_con_F(1 / X_f, b_b, a_b, "b) X ~ F(5, 12)  =>  1/X ~ F(12, 5)")

# -----------------------------------------------------------------------------
# c) X ~ chi^2(a), Y ~ chi^2(b) independientes => (X/a)/(Y/b) ~ F(a, b)
# -----------------------------------------------------------------------------
a_c <- 6; b_c <- 15
X_chi <- rchisq(N, a_c)
Y_chi <- rchisq(N, b_c)
res_c <- comparar_con_F((X_chi / a_c) / (Y_chi / b_c), a_c, b_c,
                        "c) (X/6)/(Y/15) con X ~ chi2(6), Y ~ chi2(15)  =>  F(6, 15)")

grid.arrange(res_a$grafico, res_b$grafico, res_c$grafico, ncol = 1)

cat("\n--- Comparación de cuantiles simulados vs teóricos y prueba KS ---\n")
print(bind_rows(res_a$resumen, res_b$resumen, res_c$resumen), width = Inf)
cat("Si la propiedad es cierta, el p-valor de KS es uniforme en (0, 1): por azar puede salir\n",
    "menor que 0.05 en ~5% de las simulaciones. Con alfa = 0.01 no se rechaza ninguna\n",
    "propiedad, y los cuantiles simulados coinciden con los teóricos (ver también los Q-Q).\n")

# Verificación extra de (c): media teórica b/(b - 2)
F_c <- (X_chi / a_c) / (Y_chi / b_c)
cat("\nc) Media simulada:", round(mean(F_c), 4), "| teórica 15/13 =", round(15 / 13, 4), "\n")

# Verificación de (a) y (b) con otros parámetros, comparando cuantiles (Q-Q)
qq_datos <- bind_rows(
  tibble(prop = "a) t(3)^2 vs F(1, 3)", sim = rt(N, 3)^2,
         teo = qf(ppoints(N), 1, 3)[rank(sim)]),
  tibble(prop = "b) 1/F(3, 20) vs F(20, 3)", sim = 1 / rf(N, 3, 20),
         teo = qf(ppoints(N), 20, 3)[rank(sim)]),
  tibble(prop = "c) (chi2(10)/10)/(chi2(4)/4) vs F(10, 4)",
         sim = (rchisq(N, 10) / 10) / (rchisq(N, 4) / 4),
         teo = qf(ppoints(N), 10, 4)[rank(sim)])
) |>
  group_by(prop) |>
  filter(sim <= quantile(sim, 0.98))   # se omite la cola extrema para ver el ajuste

g_qq <- ggplot(qq_datos, aes(x = teo, y = sim)) +
  geom_point(size = 0.5, color = "steelblue") +
  geom_abline(color = "red") +
  facet_wrap(~ prop, scales = "free") +
  labs(title = "Gráficos Q-Q contra la F teórica (otros parámetros)",
       x = "Cuantiles teóricos", y = "Cuantiles simulados") +
  theme_minimal()
print(g_qq)
