# Cargar librerías
library(tidyverse)
library(sf)
library(viridis)
library(knitr)

theme_set(theme_minimal())

# Límites estatales
gto_estado <- st_read("data/11ent.shp", options = "ENCODING=LATIN1", quiet = TRUE)

mapa_gto <- ggplot(gto_estado) +
  geom_sf(fill = "lightblue", color = "darkblue", linewidth = 0.8) +
  labs(
    title = "Estado de Guanajuato",
    subtitle = "Límites estatales",
    caption = "Fuente: INEGI - Marco Geoestadístico"
  ) +
  theme_void() +
  theme(
    plot.title = element_text(size = 16, face = "bold"),
    plot.subtitle = element_text(size = 12),
    plot.caption = element_text(size = 10)
  )

print(mapa_gto)

# Límites municipales
municipios_gto <- st_read("data/11mun.shp", options = "ENCODING=LATIN1", quiet = TRUE)

cat("Número de municipios en Guanajuato:", nrow(municipios_gto), "\n")
cat("Primeros 10 municipios en el dataset:\n")
print(municipios_gto$NOMGEO[1:10])

mapa_municipios <- ggplot(municipios_gto) +
  geom_sf(fill = "olivedrab", color = "white", linewidth = 0.3) +
  labs(
    title = "Municipios de Guanajuato",
    subtitle = paste("Total de municipios:", nrow(municipios_gto)),
    caption = "Fuente: INEGI - Marco Geoestadístico"
  ) +
  theme_void() +
  theme(
    plot.title = element_text(size = 16, face = "bold"),
    plot.subtitle = element_text(size = 12),
    plot.caption = element_text(size = 10)
  )

print(mapa_municipios)

# Municipios de la región Bajío
municipios_bajio <- c(
  "Abasolo",
  "Apaseo el Alto",
  "Apaseo el Grande",
  "Celaya",
  "Comonfort",
  "Cortazar",
  "Cuerámaro",
  "Huanímaro",
  "Irapuato",
  "Jaral del Progreso",
  "León",
  "Manuel Doblado",
  "Pénjamo",
  "Pueblo Nuevo",
  "Purísima del Rincón",
  "Romita",
  "Salamanca",
  "San Francisco del Rincón",
  "Santa Cruz de Juventino Rosas",
  "Silao de la Victoria",
  "Valle de Santiago",
  "Villagrán"
)

municipios_gto <- municipios_gto %>%
  mutate(
    bajio = case_when(
      NOMGEO %in% municipios_bajio ~ "Bajío",
      TRUE ~ "Otros"
    )
  )

mapa_bajio <- ggplot(municipios_gto) +
  geom_sf(aes(fill = bajio), color = "white", linewidth = 0.2) +
  scale_fill_manual(
    values = c("Bajío" = "darkblue", "Otros" = "firebrick"),
    name = "Clasificación"
  ) +
  labs(
    title = "Municipios de la región Bajío en Guanajuato",
    caption = "Fuente: INEGI - Marco Geoestadístico"
  ) +
  theme_void() +
  theme(
    plot.title = element_text(size = 16, face = "bold"),
    plot.subtitle = element_text(size = 12),
    plot.caption = element_text(size = 10),
    legend.position = "bottom"
  )

print(mapa_bajio)

# Sistema de referencia de coordenadas
st_crs(municipios_gto)
st_is_longlat(municipios_gto)

municipios_gto_proy <- st_transform(municipios_gto, crs = 6372)
st_crs(municipios_gto_proy)

# Calcular área de cada municipio (km²)
municipios_gto_proy <- municipios_gto_proy %>%
  mutate(area_km2 = as.numeric(st_area(.)) / 1e6)

municipios_grandes <- municipios_gto_proy |>
  st_drop_geometry() |>
  arrange(desc(area_km2)) |>
  select(NOMGEO, area_km2) |>
  head(10)

print("Los 10 municipios de mayor área de Guanajuato:")
kable(
  municipios_grandes,
  col.names = c("Municipio", "Área (km²)"),
  digits = 2
)

mapa_areas <- ggplot(municipios_gto_proy) +
  geom_sf(aes(fill = area_km2), color = "white", linewidth = 0.1) +
  scale_fill_viridis_c(
    name = "Área\n(km²)",
    trans = "log10",
    labels = scales::comma_format()
  ) +
  labs(
    title = "Área de los Municipios de Guanajuato",
    subtitle = "Coloreado por área en escala logarítmica",
    caption = "Fuente: INEGI - Marco Geoestadístico"
  ) +
  theme_void() +
  theme(
    plot.title = element_text(size = 16, face = "bold"),
    plot.subtitle = element_text(size = 12),
    plot.caption = element_text(size = 10),
    legend.position = "right"
  )

print(mapa_areas)
