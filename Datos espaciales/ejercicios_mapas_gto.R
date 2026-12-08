# Ejercicio: consultar el CRS de los municipios
st_crs(municipios_gto)

# Ejercicio: verificar si las coordenadas son longitud y latitud
st_is_longlat(municipios_gto)

# Ejercicio: transformar a la proyección cónica conforme de México (EPSG:6372)
municipios_gto_proy <- st_transform(municipios_gto, crs = 6372)

# Ejercicio: verificar el CRS transformado
st_crs(municipios_gto_proy)

# Ejercicio: calcular el área de cada municipio en la proyección
municipios_gto_proy <- municipios_gto_proy %>%
  mutate(area_km2 = as.numeric(st_area(.)) / 1e6)

# Ejercicio: los 10 municipios de mayor área
municipios_gto_proy %>%
  st_drop_geometry() %>%
  arrange(desc(area_km2)) %>%
  select(NOMGEO, area_km2) %>%
  head(10)
