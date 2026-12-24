# Tesina - Agustín Valente (904158)
# Tarificación bajo incertidumbre en apuestas deportivas
#
# Script 04: modelo de Maher (modelo definitivo)
# Usa: datos_train.rds, datos_test.rds y equipos_nuevos.rds (script 01)
#      resultados_lrt.rds (script 03)
#
# Como rho no dio significativo en el script 03 (p = 0,817) se usa el modelo de
# Maher (1982) sin la corrección. Acá se imputan los parámetros de los ascendidos y
# se calculan las probabilidades 1X2 de la temporada 24/25.

library(tidyverse)

# 1. Cargar datos y resultados previos ----

datos_train    <- readRDS("datos_train.rds")
datos_test     <- readRDS("datos_test.rds")
lrt            <- readRDS("resultados_lrt.rds")
equipos_nuevos <- readRDS("equipos_nuevos.rds")

equipos   <- sort(unique(c(datos_train$home_team, datos_train$away_team)))
n_equipos <- length(equipos)

equipos_test <- unique(c(datos_test$home_team, datos_test$away_team))

# Los ascendidos guardados en el script 01 tienen que coincidir con estos datos
stopifnot(identical(sort(equipos_nuevos), sort(setdiff(equipos_test, equipos))))

cat("Modelo de Maher cargado desde el script 03.\n")
cat("Log-verosimilitud:", round(lrt$loglik_maher, 4), "\n")
cat("¿Convergió?", if (lrt$resultado_maher$convergence == 0) "sí" else "no, revisar", "\n")
cat("Equipos ascendidos a la 24/25 sin historial de entrenamiento:",
    paste(equipos_nuevos, collapse = ", "), "\n")

# 2. Parámetros ----
# Vienen normalizados del script 03: 0 es el promedio de la liga
media_global  <- lrt$media_global_norm
ventaja_local <- lrt$ventaja_local
ataques       <- lrt$ataques_norm
defensas      <- lrt$defensas_norm

stopifnot(abs(mean(ataques))  < 1e-8,
          abs(mean(defensas)) < 1e-8,
          identical(names(ataques),  equipos),
          identical(names(defensas), equipos))

cat("\n--- Parámetros globales (normalizados) ---\n")
cat("Media global (log):", round(media_global, 4), "\n")
cat("  -> equipo promedio de local:    ",
    round(exp(media_global + ventaja_local), 3), "goles\n")
cat("  -> equipo promedio de visitante:",
    round(exp(media_global), 3), "goles\n")
cat("Ventaja local (log):", round(ventaja_local, 4),
    "-> factor multiplicativo:", round(exp(ventaja_local), 3), "\n")
cat("(0 es el promedio de la liga)\n")

# 3. Imputar los equipos ascendidos ----
# Los ascendidos sin historial no tienen parámetros estimados. Se les asigna el
# promedio de la liga dándole más peso a los equipos que ya no están en la 24/25,
# que por haber descendido son los más parecidos a un recién ascendido.
# Es un criterio discutible, por eso en 3.1 se prueba con otros pesos.
peso_descendidos <- 3   # 1 = promedio simple

equipos_ausentes <- setdiff(equipos, equipos_test)

cat("\n--- Equipos ausentes en 24/25 (peso:", peso_descendidos, ") ---\n")
print(equipos_ausentes)

pesos <- ifelse(equipos %in% equipos_ausentes, peso_descendidos, 1)
names(pesos) <- equipos

ataque_ponderado  <- weighted.mean(ataques,  pesos)
defensa_ponderado <- weighted.mean(defensas, pesos)

ataques[equipos_nuevos]  <- ataque_ponderado
defensas[equipos_nuevos] <- defensa_ponderado

cat("\n--- Parámetros imputados a los ascendidos ---\n")
cat("Ataque ponderado: ", round(ataque_ponderado,  4), "\n")
cat("Defensa ponderada:", round(defensa_ponderado, 4), "\n")
cat("Referencia, promedio simple de la liga -> ataque:",
    round(mean(ataques[equipos]), 4),
    "| defensa:", round(mean(defensas[equipos]), 4),
    "(ambos 0 por normalización)\n")

n_partidos_nuevos <- sum(datos_test$home_team %in% equipos_nuevos |
                         datos_test$away_team %in% equipos_nuevos)
cat("Partidos de validación que involucran a un ascendido:",
    n_partidos_nuevos, "de", nrow(datos_test),
    sprintf("(%.1f%%)\n", n_partidos_nuevos / nrow(datos_test) * 100))

# 3.1 Sensibilidad al peso de los equipos ausentes ----
# Cuánto cambian los parámetros imputados según el peso elegido. Los goles se calculan
# contra un rival promedio (ataque y defensa 0).
sensibilidad_peso <- map_dfr(c(1, 2, 3, 5, 10), function(w) {
  p <- ifelse(equipos %in% equipos_ausentes, w, 1)
  a <- weighted.mean(ataques[equipos],  p)
  d <- weighted.mean(defensas[equipos], p)
  tibble(
    peso           = w,
    ataque_imput   = a,
    defensa_imput  = d,
    goles_de_local = exp(media_global + a + 0 + ventaja_local),
    goles_de_visit = exp(media_global + a + 0)
  )
})

cat("\n--- Sensibilidad de los parámetros imputados al peso ---\n")
print(sensibilidad_peso |> mutate(across(where(is.numeric), \(x) round(x, 4))))

cat(sprintf(
  "\nRango del ataque imputado entre peso 1 y peso 10: %.4f (%.1f%% en tasa de goles).\n",
  diff(range(sensibilidad_peso$ataque_imput)),
  (exp(diff(range(sensibilidad_peso$ataque_imput))) - 1) * 100
))

# 4. Tabla de parámetros ----

equipos_todos <- c(equipos, equipos_nuevos)

tabla_params <- tibble(
  equipo   = equipos_todos,
  ataque   = round(ataques[equipos_todos],  4),
  defensa  = round(defensas[equipos_todos], 4),
  imputado = equipos_todos %in% equipos_nuevos
) |>
  arrange(desc(ataque))

cat("\n--- Parámetros por equipo (0 = promedio de la liga) ---\n")
print(tabla_params, n = Inf)

# 5. Probabilidades para los partidos de validación (24/25) ----
# Se suman las probabilidades de todos los marcadores de 0 a max_goles por equipo.
# Con una grilla de 9 goles las probabilidades no llegaban a sumar 1 y lo que faltaba
# salía casi todo del favorito, por eso se usa 25.
calcular_probs <- function(lambda, mu, max_goles = 25) {
  prob_matriz <- outer(
    0:max_goles, 0:max_goles,
    FUN = function(i, j) dpois(i, lambda) * dpois(j, mu)
  )
  c(
    prob_H = sum(prob_matriz[lower.tri(prob_matriz)]),  # filas: goles del local
    prob_D = sum(diag(prob_matriz)),
    prob_A = sum(prob_matriz[upper.tri(prob_matriz)])   # columnas: goles del visitante
  )
}

cat("\nCalculando probabilidades para los", nrow(datos_test), "partidos de 24/25...\n")

resultados <- datos_test |>
  rowwise() |>
  mutate(
    lambda = exp(media_global + ataques[home_team] + defensas[away_team] + ventaja_local),
    mu     = exp(media_global + ataques[away_team] + defensas[home_team]),
    probs  = list(calcular_probs(lambda, mu)),
    prob_H = probs[["prob_H"]],
    prob_D = probs[["prob_D"]],
    prob_A = probs[["prob_A"]]
  ) |>
  select(-probs) |>
  ungroup()

cat("\nPrimeros 6 partidos con probabilidades del modelo:\n")
resultados |>
  select(home_team, away_team, ftr, lambda, mu, prob_H, prob_D, prob_A) |>
  mutate(across(where(is.numeric), \(x) round(x, 3))) |>
  head(6) |>
  print()

# Las probabilidades tienen que sumar 1
suma_probs   <- resultados$prob_H + resultados$prob_D + resultados$prob_A
desvio_max   <- max(abs(suma_probs - 1))

cat("\n--- Chequeo de verificación: suma de probabilidades ---\n")
cat("Desvío máximo respecto de 1:", format(desvio_max, digits = 3), "\n")

if (desvio_max > 1e-10) {
  warning("Las probabilidades del modelo no suman 1 (desvío ", desvio_max, "). ",
          "Aumentar max_goles antes de usarlas en los scripts 08 y 09.")
} else {
  cat("La grilla de goles es suficiente.\n")
}

# Goles esperados vs observados. Es fuera de muestra, no tienen por qué coincidir
cat(sprintf(
  "\nGoles esperados vs observados en validación -> local: %.3f / %.3f | visitante: %.3f / %.3f\n",
  mean(resultados$lambda), mean(datos_test$fthg),
  mean(resultados$mu),     mean(datos_test$ftag)))

# 5.1 Ventaja local: entrenamiento vs validación ----
# El modelo sobreestima los goles del local y subestima los del visitante en una
# proporción parecida, o sea que la diferencia viene de la ventaja local. Se estima
# como una constante con las tres temporadas de entrenamiento y en la 24/25 fue
# bastante menor. No se reestima con datos de 24/25 porque sería usar información
# futura, pero hay que tenerlo en cuenta al leer la calibración del script 08.
ventaja_por_temporada <- bind_rows(
  datos_train |> mutate(muestra = "Entrenamiento"),
  datos_test  |> mutate(muestra = "Validación")
) |>
  summarise(
    partidos        = n(),
    goles_local     = mean(fthg),
    goles_visitante = mean(ftag),
    cociente        = mean(fthg) / mean(ftag),
    pct_victoria_h  = mean(ftr == "H"),
    .by = c(muestra, temporada)
  ) |>
  arrange(temporada)

cat("\n--- Ventaja local por temporada ---\n")
print(ventaja_por_temporada |> mutate(across(where(is.double), \(x) round(x, 3))))

vent_modelo <- exp(ventaja_local)
vent_train  <- mean(datos_train$fthg) / mean(datos_train$ftag)
vent_test   <- mean(datos_test$fthg)  / mean(datos_test$ftag)
brecha_pct  <- (vent_test / vent_modelo - 1) * 100

ventaja_local_regimen <- tibble(
  fuente    = c("Estimada por el modelo (21/22-23/24)",
                "Observada en entrenamiento",
                "Observada en validación (24/25)"),
  cociente  = c(vent_modelo, vent_train, vent_test)
) |>
  mutate(brecha_vs_modelo_pct = (cociente / vent_modelo - 1) * 100)

cat("\n--- Ventaja local: entrenamiento vs validación ---\n")
print(ventaja_local_regimen |> mutate(across(where(is.double), \(x) round(x, 4))))

cat(sprintf("\nBrecha del modelo respecto de la validación: %+.1f%%\n", brecha_pct))

if (abs(brecha_pct) > 5) {
  cat("\nLa ventaja local cambió entre el entrenamiento y la validación.\n")
} else {
  cat("La ventaja local es parecida en las dos muestras.\n")
}

# 6. Gráficos ----

etiqueta_imput <- paste0("Naranja = imputado (",
                         paste(equipos_nuevos, collapse = ", "), ")")
subtitulo <- paste0("Modelo Maher | Entrenado con 21/22 - 23/24 | 0 = promedio de la liga | ",
                    etiqueta_imput)

# Ranking de ataque
tabla_params |>
  ggplot(aes(x = reorder(equipo, ataque), y = ataque, fill = imputado)) +
  geom_col(alpha = 0.85) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  scale_fill_manual(values = c("FALSE" = "#e74c3c", "TRUE" = "#f39c12"),
                    guide  = "none") +
  coord_flip() +
  labs(
    title    = "Parámetro de ataque por equipo",
    subtitle = subtitulo,
    x        = NULL,
    y        = "Parámetro de ataque (0 = promedio de la liga; mayor = más goleador)"
  ) +
  theme_minimal()

# Ranking de defensa
tabla_params |>
  ggplot(aes(x = reorder(equipo, -defensa), y = defensa, fill = imputado)) +
  geom_col(alpha = 0.85) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  scale_fill_manual(values = c("FALSE" = "#2980b9", "TRUE" = "#f39c12"),
                    guide  = "none") +
  coord_flip() +
  labs(
    title    = "Parámetro de defensa por equipo",
    subtitle = subtitulo,
    x        = NULL,
    y        = "Parámetro de defensa (0 = promedio de la liga; más negativo = mejor)"
  ) +
  theme_minimal()

# Ataque vs defensa
tabla_params |>
  ggplot(aes(x = defensa, y = ataque, label = equipo, color = imputado)) +
  geom_point(size = 3) +
  geom_text(vjust = -0.7, size = 3) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray60") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray60") +
  scale_color_manual(values = c("FALSE" = "#2c3e50", "TRUE" = "#f39c12"),
                     guide  = "none") +
  labs(
    title    = "Ataque vs defensa por equipo",
    subtitle = subtitulo,
    x        = "Parámetro de defensa (0 = promedio; más negativo = mejor)",
    y        = "Parámetro de ataque (0 = promedio; más positivo = mejor)"
  ) +
  theme_minimal()

# 7. Guardar para los scripts siguientes ----

saveRDS(
  list(
    ataques           = ataques,
    defensas          = defensas,
    media_global      = media_global,
    ventaja_local     = ventaja_local,
    equipos           = equipos,
    tabla_params      = tabla_params,
    resultados        = resultados,
    equipos_nuevos        = equipos_nuevos,
    equipos_ausentes      = equipos_ausentes,
    peso_descendidos      = peso_descendidos,
    sensibilidad_peso     = sensibilidad_peso,
    max_goles             = 25,
    # ventaja local
    ventaja_local_regimen = ventaja_local_regimen,
    ventaja_por_temporada = ventaja_por_temporada,
    vent_modelo           = vent_modelo,
    vent_test             = vent_test,
    brecha_ventaja_pct    = brecha_pct
  ),
  "resultados_maher.rds"
)

saveRDS(ventaja_por_temporada, "ventaja_local_por_temporada.rds")

cat("\nArchivos guardados: resultados_maher.rds y ventaja_local_por_temporada.rds\n")
