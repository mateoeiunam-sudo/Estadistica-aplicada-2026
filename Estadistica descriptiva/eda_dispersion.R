library(tidyverse)
library(sf)
library(viridis)
library(janitor)
library(scales)

municipios_gto <- st_read("data/11mun.shp", options = "ENCODING=LATIN1", quiet = TRUE)

datos_total <- read_csv("data/cpv_valor_11.csv", na = c("ND"))

datos_total <- datos_total |> filter(año == 2020)

datos_seleccion <- datos_total |>
  filter(indicador %in% c("Edad mediana",
                          "Población total",
                          "Porcentaje de la población derechohabiente en el IMSS",
                          "Porcentaje de viviendas con electricidad",
                          "Porcentaje de viviendas particulares habitadas que disponen de Internet",
                          "Porcentaje de población de 12 años y más económicamente activa",
                          "Porcentaje de la población de 15 años y más con instrucción media superior"),
         desc_municipio != "Estatal") |>
  select(desc_municipio, indicador, valor)

datos <- datos_seleccion |>
  pivot_wider(names_from = indicador, values_from = valor) |>
  clean_names() |>
  mutate(NOMGEO = desc_municipio)

datos <- datos |>
  rename(
    electricidad = porcentaje_de_viviendas_con_electricidad,
    media_superior = porcentaje_de_la_poblacion_de_15_anos_y_mas_con_instruccion_media_superior,
    imss = porcentaje_de_la_poblacion_derechohabiente_en_el_imss,
    pea = porcentaje_de_poblacion_de_12_anos_y_mas_economicamente_activa,
    internet = porcentaje_de_viviendas_particulares_habitadas_que_disponen_de_internet
  )

summary(datos)

medidas_dispersion <- datos |>
  select(where(is.numeric)) |>
  summarise(across(everything(), list(
    media = ~ mean(.x, na.rm = TRUE),
    mediana = ~ median(.x, na.rm = TRUE),
    varianza = ~ var(.x, na.rm = TRUE),
    desv_estandar = ~ sd(.x, na.rm = TRUE),
    rango = ~ diff(range(.x, na.rm = TRUE)),
    rango_intercuartil = ~ IQR(.x, na.rm = TRUE),
    desv_media = ~ mean(abs(.x - mean(.x, na.rm = TRUE)), na.rm = TRUE),
    coef_variacion = ~ sd(.x, na.rm = TRUE) / mean(.x, na.rm = TRUE)
  ), .names = "{.col}__{.fn}")) |>
  pivot_longer(everything(), names_to = c("variable", "medida"), names_sep = "__") |>
  pivot_wider(names_from = medida, values_from = value)

print(medidas_dispersion, width = Inf)

datos <- left_join(municipios_gto, datos)
