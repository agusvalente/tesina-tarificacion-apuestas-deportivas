# Tesina - Agustín Valente (904158)
# Tarificación bajo incertidumbre en apuestas deportivas
#
# Script 01: carga y validación de los datos
# Paquetes: tidyverse, janitor
#
# Se cargan dos series de cuotas de Bet365: b365h/d/a (relevadas unos días antes
# del partido) y b365ch/cd/ca (cierre).
#
# Ventana temporal de cada análisis:
#   - mercado (overround y FLB): las cuatro temporadas
#   - modelo vs mercado: solo 2024/25, que queda fuera de la estimación

library(tidyverse)
library(janitor)

# 1. Carga de los archivos ----

# Columnas obligatorias
columnas_base <- c(
  "date", "home_team", "away_team",
  "fthg", "ftag", "ftr",
  "b365h", "b365d", "b365a"
)

# Cuotas de cierre: si una temporada no las trae se completan con NA
columnas_cierre <- c("b365ch", "b365cd", "b365ca")

cargar_temporada <- function(ruta, temporada) {

  crudo <- read_csv(ruta, show_col_types = FALSE) |>
    clean_names()

  # Si falta una columna base, corta
  faltan_base <- setdiff(columnas_base, names(crudo))
  if (length(faltan_base) > 0) {
    stop("Temporada ", temporada, ": faltan columnas base -> ",
         paste(faltan_base, collapse = ", "))
  }

  faltan_cierre <- setdiff(columnas_cierre, names(crudo))
  if (length(faltan_cierre) > 0) {
    warning("Temporada ", temporada, ": no trae las columnas de cierre -> ",
            paste(faltan_cierre, collapse = ", "),
            ". Se completan con NA.")
    crudo[faltan_cierre] <- NA_real_
  }

  crudo |>
    select(all_of(columnas_base), all_of(columnas_cierre)) |>
    mutate(date = lubridate::dmy(date)) |>  
    filter(
      !is.na(date),
      !is.na(fthg), !is.na(ftag), !is.na(ftr),
      !is.na(b365h), !is.na(b365d), !is.na(b365a)
    ) |>
    mutate(temporada = temporada)
}

datos_2122 <- cargar_temporada("E0_2122.csv", "2021/22")
datos_2223 <- cargar_temporada("E0_2223.csv", "2022/23")
datos_2324 <- cargar_temporada("E0_2324.csv", "2023/24")
datos_2425 <- cargar_temporada("E0_2425.csv", "2024/25")

# 2. Entrenamiento y validación ----
# Entrenamiento: tres temporadas
datos_train <- bind_rows(datos_2122, datos_2223, datos_2324)

# Validación
datos_test  <- datos_2425

cat("Partidos de entrenamiento (21/22 + 22/23 + 23/24):", nrow(datos_train), "\n")
cat("Partidos de validación   (24/25):                 ", nrow(datos_test),  "\n")

# Chequeo: 380 partidos por temporada
n_train_esperado <- 1140   # 3 x 380
n_test_esperado  <- 380

cat("\n--- Chequeo de verificación 1: cantidad de filas ---\n")
cat(sprintf("  datos_train: %d (esperado %d) %s\n",
            nrow(datos_train), n_train_esperado,
            if (nrow(datos_train) == n_train_esperado) "OK" else "REVISAR"))
cat(sprintf("  datos_test:  %d (esperado %d) %s\n",
            nrow(datos_test), n_test_esperado,
            if (nrow(datos_test) == n_test_esperado) "OK" else "REVISAR"))

if (nrow(datos_train) != n_train_esperado || nrow(datos_test) != n_test_esperado) {
  warning("La cantidad de filas cambió respecto de lo esperado. ",
          "Revisar el filter() antes de continuar: los scripts 02 a 06 ",
          "dejarían de reproducir sus resultados.")
}

# Chequeos de integridad
datos_todas <- bind_rows(datos_2122, datos_2223, datos_2324, datos_2425)

# cada cruce se juega una sola vez por temporada
dup <- datos_todas |> count(temporada, home_team, away_team) |> filter(n > 1)
stopifnot(nrow(dup) == 0)

# el resultado tiene que coincidir con los goles
incoherentes <- datos_todas |>
  filter(ftr != case_when(fthg > ftag ~ "H", fthg < ftag ~ "A", TRUE ~ "D"))
stopifnot(nrow(incoherentes) == 0)

# una cuota <= 1 no tiene sentido
stopifnot(min(c(datos_todas$b365h, datos_todas$b365d, datos_todas$b365a)) > 1)

cat("\n--- Chequeo de verificación 2: integridad --- OK\n")

# 3. Disponibilidad de las cuotas de cierre ----

cobertura_cierre <- datos_todas |>
  summarise(
    partidos           = n(),
    con_cierre         = sum(!is.na(b365ch) & !is.na(b365cd) & !is.na(b365ca)),
    sin_cierre         = sum( is.na(b365ch) |  is.na(b365cd) |  is.na(b365ca)),
    .by = temporada
  ) |>
  mutate(cobertura_pct = round(con_cierre / partidos * 100, 2)) |>
  arrange(temporada)

cat("\n--- Cobertura de las cuotas de cierre (B365CH/CD/CA) ---\n")
print(cobertura_cierre)

cat(sprintf(
  "\nTotal: %d partidos, %d con cuota de cierre (%.2f%%), %d sin cuota de cierre.\n",
  nrow(datos_todas),
  sum(cobertura_cierre$con_cierre),
  sum(cobertura_cierre$con_cierre) / nrow(datos_todas) * 100,
  sum(cobertura_cierre$sin_cierre)
))

# 4. Verificar que los equipos de 24/25 estén en el entrenamiento ----
# El modelo solo tiene parámetros para los equipos que jugaron en el entrenamiento
equipos_train <- unique(c(datos_train$home_team, datos_train$away_team))
equipos_test  <- unique(c(datos_test$home_team,  datos_test$away_team))

equipos_nuevos <- setdiff(equipos_test, equipos_train)

if (length(equipos_nuevos) == 0) {
  cat("\nTodos los equipos de 24/25 están en el entrenamiento\n")
} else {
  cat("\nEquipos de 24/25 que no estaban en el entrenamiento:\n")
  print(equipos_nuevos)
  cat("Sus parámetros se imputan en el script 04.\n")
}

# 5. Análisis exploratorio comparativo entre temporadas ----

cat("\n--- Distribución de resultados por temporada ---\n")
datos_todas |>
  count(temporada, ftr) |>
  mutate(
    resultado  = case_when(ftr == "H" ~ "Local",
                           ftr == "D" ~ "Empate",
                           ftr == "A" ~ "Visitante"),
    proporcion = round(n / sum(n), 3),
    .by = temporada
  ) |>
  select(temporada, resultado, n, proporcion) |>
  arrange(temporada, resultado) |>
  print()

cat("\n--- Media de goles por temporada ---\n")
datos_todas |>
  summarise(
    media_local       = round(mean(fthg), 3),
    media_visitante   = round(mean(ftag), 3),
    total_por_partido = round(mean(fthg + ftag), 3),
    .by = temporada
  ) |>
  print()

# 6. Gráfico: distribución de goles por temporada ----

datos_todas |>
  pivot_longer(cols = c(fthg, ftag),
               names_to  = "equipo",
               values_to = "goles") |>
  mutate(equipo = if_else(equipo == "fthg", "Local", "Visitante")) |>
  ggplot(aes(x = goles, fill = equipo)) +
  geom_histogram(binwidth = 1, position = "dodge", alpha = 0.7, color = "white") +
  facet_wrap(~temporada, nrow = 2) +
  scale_fill_manual(values = c("Local" = "#1f77b4", "Visitante" = "#ff7f0e")) +
  labs(
    title    = "Distribución de goles por temporada - Premier League",
    subtitle = "Entrenamiento: 21/22 a 23/24  |  Validación: 24/25",
    x        = "Goles por partido",
    y        = "Frecuencia",
    fill     = "Equipo"
  ) +
  theme_minimal()

# 7. Objeto para el análisis de mercado ----
# Las cuatro temporadas juntas, para el script 07
datos_mercado <- datos_todas

cat("\n--- datos_mercado ---\n")
cat("Partidos:", nrow(datos_mercado), "sobre", n_distinct(datos_mercado$temporada), "temporadas\n")

# 8. Guardar ----

saveRDS(datos_train,      "datos_train.rds")
saveRDS(datos_test,       "datos_test.rds")
saveRDS(datos_mercado,    "datos_mercado.rds")
saveRDS(cobertura_cierre, "cobertura_cuotas_cierre.rds")
saveRDS(equipos_nuevos, "equipos_nuevos.rds")

cat("\nArchivos guardados (.rds): datos_train, datos_test, datos_mercado,\n")
cat("cobertura_cuotas_cierre y equipos_nuevos\n")
