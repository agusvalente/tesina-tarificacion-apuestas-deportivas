# Tesina - Agustín Valente (904158)
# Tarificación bajo incertidumbre en apuestas deportivas
#
# Script 05: ratings Elo
# Usa: datos_train.rds y datos_test.rds (script 01)
#      resultados_maher.rds (script 04), solo para el diagnóstico 8.4
#
# Resultado esperado del local, según Hvattum y Arntzen (2010) más una ventaja de
# localía h que no está en la fórmula del paper:
#
#     E = 1 / (1 + 10^(-(elo_local + h - elo_visitante) / 400))
#
# - K depende de la diferencia de gol: K = K0 * (1 + diferencia)
# - Entre temporadas hay regresión a la media: elo = 1500 + (1 - k) * (elo - 1500)
# - Los ascendidos arrancan con el Elo medio de los que descendieron
# - h = 80 y K0 = 10 salen del paper, k se calibra con el entrenamiento
#
# Para cada partido se guarda el Elo previo, así que no se usa información futura
# aunque el rating se construya con todas las temporadas juntas.

library(tidyverse)

set.seed(904158)

# 1. Cargar datos y ordenar cronológicamente ----

datos_train <- readRDS("datos_train.rds")
datos_test  <- readRDS("datos_test.rds")

datos_todos <- bind_rows(datos_train, datos_test) |>
  mutate(date = as.Date(date, format = "%d/%m/%Y")) |>
  arrange(date)

cat("Total de partidos (todas las temporadas):", nrow(datos_todos), "\n")
cat("Período:", format(min(datos_todos$date)), "->",
    format(max(datos_todos$date)), "\n")

# Chequeos de integridad
stopifnot(!any(is.na(datos_todos$date)))
stopifnot(!any(is.na(datos_todos$home_team)), !any(is.na(datos_todos$away_team)))
stopifnot(!any(is.na(datos_todos$fthg)),      !any(is.na(datos_todos$ftag)))
stopifnot(all(datos_todos$ftr %in% c("H", "D", "A")))

# 2. Índices auxiliares ----

equipos_todos <- sort(unique(c(datos_todos$home_team, datos_todos$away_team)))
n_equipos     <- length(equipos_todos)

temporadas    <- unique(datos_todos$temporada)
n_temporadas  <- length(temporadas)

idx_local     <- match(datos_todos$home_team, equipos_todos)
idx_visitante <- match(datos_todos$away_team, equipos_todos)
idx_temporada <- match(datos_todos$temporada, temporadas)

stopifnot(!is.unsorted(idx_temporada))   # las temporadas no se solapan

s_observado <- dplyr::case_when(
  datos_todos$ftr == "H" ~ 1,
  datos_todos$ftr == "D" ~ 0.5,
  datos_todos$ftr == "A" ~ 0
)

delta_goles <- abs(datos_todos$fthg - datos_todos$ftag)

# juega[i, j]: el equipo j participa en la temporada i
juega <- matrix(FALSE, nrow = n_temporadas, ncol = n_equipos)
for (t in seq_len(n_temporadas)) {
  eq_t <- unique(c(idx_local[idx_temporada == t], idx_visitante[idx_temporada == t]))
  juega[t, eq_t] <- TRUE
}

cat("\nEquipos distintos en la muestra:", n_equipos, "\n")
cat("Temporadas:", paste(temporadas, collapse = ", "), "\n")

cat("\n--- Movimientos entre temporadas ---\n")
for (t in 2:n_temporadas) {
  asc  <- equipos_todos[!juega[t - 1, ] &  juega[t, ]]
  desc <- equipos_todos[ juega[t - 1, ] & !juega[t, ]]
  cat(temporadas[t], "| Ascienden:", paste(asc, collapse = ", "),
      "| Descienden:", paste(desc, collapse = ", "), "\n")
}

# 3. Función principal de construcción del Elo ----
# pre_l, pre_v:   Elo antes del partido
# post_l, post_v: Elo después del partido
# elo:            Elo al final de la muestra
# snap:           Elo de cada equipo al inicio de cada temporada
ELO_INICIAL <- 1500

construir_elo <- function(idx_l, idx_v, s_obs, dgoles, idx_temp, juega,
                          ventaja, k0, regresion, elo_inicial = ELO_INICIAL) {

  n     <- length(idx_l)
  n_eq  <- ncol(juega)
  n_tp  <- nrow(juega)

  elo    <- rep(elo_inicial, n_eq)
  pre_l  <- numeric(n); pre_v  <- numeric(n)
  post_l <- numeric(n); post_v <- numeric(n)
  snap   <- matrix(NA_real_, nrow = n_tp, ncol = n_eq)

  t_act <- idx_temp[1]
  snap[t_act, ] <- elo

  for (i in seq_len(n)) {
    # Cambio de temporada
    if (idx_temp[i] != t_act) {
      t_prev <- t_act
      t_act  <- idx_temp[i]

      # regresión a la media
      elo <- elo_inicial + (1 - regresion) * (elo - elo_inicial)

      # los ascendidos toman el Elo medio de los descendidos, hayan estado antes
      # en la muestra (Leicester, Southampton) o no (Ipswich)
      desc <- which( juega[t_prev, ] & !juega[t_act, ])
      asc  <- which(!juega[t_prev, ] &  juega[t_act, ])
      if (length(asc) > 0 && length(desc) > 0) {
        elo[asc] <- mean(elo[desc])
      }

      snap[t_act, ] <- elo
    }

    a <- idx_l[i]; b <- idx_v[i]
    ea <- elo[a];  eb <- elo[b]

    pre_l[i] <- ea
    pre_v[i] <- eb

    E <- 1 / (1 + 10^(-(ea + ventaja - eb) / 400))

    K      <- k0 * (1 + dgoles[i])
    ajuste <- K * (s_obs[i] - E)            # lo que gana uno lo pierde el otro

    elo[a] <- ea + ajuste
    elo[b] <- eb - ajuste

    post_l[i] <- elo[a]
    post_v[i] <- elo[b]
  }

  list(pre_l = pre_l, pre_v = pre_v,
       post_l = post_l, post_v = post_v,
       elo = elo, snap = snap)
}

esperado_elo <- function(el, ev, ventaja) {
  1 / (1 + 10^(-(el + ventaja - ev) / 400))
}

# 4. Calibración con el entrenamiento ----
# Se minimiza el error cuadrático medio (S - E)^2. La primera temporada se procesa
# pero no se evalúa, porque todos arrancan en 1500.
es_train  <- datos_todos$temporada != "2024/25"

idx_l_tr  <- idx_local[es_train]
idx_v_tr  <- idx_visitante[es_train]
s_tr      <- s_observado[es_train]
dg_tr     <- delta_goles[es_train]
idx_tp_tr <- idx_temporada[es_train]
juega_tr  <- juega[sort(unique(idx_tp_tr)), , drop = FALSE]

eval_tr <- idx_tp_tr != min(idx_tp_tr)

cat("\nPartidos de train:", sum(es_train),
    "| usados para calibrar:", sum(eval_tr),
    "| burn-in excluido:", sum(!eval_tr), "\n")

error_elo <- function(ventaja, k0, regresion) {
  res_tr <- construir_elo(idx_l_tr, idx_v_tr, s_tr, dg_tr, idx_tp_tr, juega_tr,
                     ventaja = ventaja, k0 = k0, regresion = regresion)
  E <- esperado_elo(res_tr$pre_l, res_tr$pre_v, ventaja)
  mean((s_tr[eval_tr] - E[eval_tr])^2)
}

# 4.1 Grilla completa
grilla <- expand_grid(
  ventaja   = seq(0, 140, by = 10),
  k0        = seq(4, 40, by = 2),
  regresion = c(0, 0.10, 0.20, 0.30, 0.40)
)

cat("\nCalibrando", nrow(grilla), "combinaciones sobre train...\n")
t0 <- Sys.time()
grilla$error <- pmap_dbl(grilla, error_elo)
cat("Completado en",
    round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), "segundos\n")

mejor_grid <- grilla |> slice_min(error, n = 1)

cat("\n--- Las 10 mejores combinaciones de la grilla ---\n")
print(grilla |> slice_min(error, n = 10))

# 4.2 Valores de la literatura para h y K0, solo se calibra la regresión a la media
VENTAJA_LOCAL <- 80   # Hvattum & Arntzen (2010)
K0            <- 10   # Hvattum & Arntzen (2010)

grid_r <- tibble(regresion = seq(0, 0.50, by = 0.05)) |>
  mutate(error = map_dbl(regresion, \(k) error_elo(VENTAJA_LOCAL, K0, k)))

cat("\n--- Calibración de la regresión a la media (con h=80, K0=10) ---\n")
print(grid_r |> mutate(error = round(error, 5)))

REGRESION <- grid_r |> slice_min(error, n = 1) |> pull(regresion)

# 4.3 Cuánto aporta cada cambio
err_base    <- error_elo(80, 10, 0)                        # Hvattum y Arntzen
err_adoptado<- error_elo(VENTAJA_LOCAL, K0, REGRESION)     # con regresión a la media
err_optimo  <- mejor_grid$error                            # óptimo de la grilla

cat("\n--- Descomposición de la ganancia (ECM sobre train) ---\n")
cat("(a) H&A puro (h=80, K0=10, k=0)          :", round(err_base, 5), "\n")
cat("(b) H&A + regresión (k =", REGRESION, ")           :", round(err_adoptado, 5), "\n")
cat("(c) Óptimo de la grilla (h =", mejor_grid$ventaja,
    ", K0 =", mejor_grid$k0, ", k =", mejor_grid$regresion, "):",
    round(err_optimo, 5), "\n")
cat("\nGanancia por regresión a la media  (a->b):",
    round(err_base - err_adoptado, 6),
    "(", round(100 * (err_base - err_adoptado) / err_base, 2), "% )\n")
cat("Ganancia adicional por reoptimizar h y K0 (b->c):",
    round(err_adoptado - err_optimo, 6),
    "(", round(100 * (err_adoptado - err_optimo) / err_base, 2), "% )\n")

cat("\nSe usan h =", VENTAJA_LOCAL, "y K0 =", K0,
    "(literatura) y k =", REGRESION, "(calibrado)\n")

# 5. Elo final con todas las temporadas ----

cat("\nProcesando", nrow(datos_todos), "partidos con los parámetros adoptados...\n")

res <- construir_elo(idx_local, idx_visitante, s_observado, delta_goles,
                     idx_temporada, juega,
                     ventaja   = VENTAJA_LOCAL,
                     k0        = K0,
                     regresion = REGRESION)

stopifnot(!any(is.na(res$pre_l)), !any(is.na(res$pre_v)))

elo <- setNames(res$elo, equipos_todos)

# 6. Agregar Elo al dataset ----
# Se separa el diferencial de Elo en dos partes:
#   delta_elo_ini: diferencia al inicio de la temporada, algo que los parámetros
#                  fijos de Maher ya captan
#   delta_elo_din: lo que se movió desde el inicio, que Maher no puede captar
elo_local_ini     <- res$snap[cbind(idx_temporada, idx_local)]
elo_visitante_ini <- res$snap[cbind(idx_temporada, idx_visitante)]

datos_todos <- datos_todos |>
  mutate(
    elo_local         = res$pre_l,
    elo_visitante     = res$pre_v,
    delta_elo         = elo_local - elo_visitante,

    elo_local_post    = res$post_l,
    elo_visitante_post= res$post_v,

    elo_local_ini     = elo_local_ini,
    elo_visitante_ini = elo_visitante_ini,
    delta_elo_ini     = elo_local_ini - elo_visitante_ini,
    delta_elo_din     = delta_elo - delta_elo_ini,

    elo_esperado      = esperado_elo(elo_local, elo_visitante, VENTAJA_LOCAL),
    s_observado       = s_observado
  )

# 7. Separar en train y test ----

datos_train_elo <- datos_todos |> filter(temporada != "2024/25")
datos_test_elo  <- datos_todos |> filter(temporada == "2024/25")

cat("\nPartidos train con Elo:", nrow(datos_train_elo), "\n")
cat("Partidos test  con Elo:", nrow(datos_test_elo),  "\n")

# 8. Diagnósticos ----

primera_temp <- temporadas[1]

# 8.1 Dispersión por temporada
cat("\n--- 8.1 Dispersión de la diferencia de Elo por temporada ---\n")
datos_todos |>
  group_by(temporada) |>
  summarise(
    n            = n(),
    sd_delta     = round(sd(delta_elo), 1),
    sd_delta_din = round(sd(delta_elo_din), 1),
    rango        = paste0(round(min(delta_elo)), " a ", round(max(delta_elo)))
  ) |>
  print()

cat("\nEn", primera_temp, "todos arrancan en 1500, por eso la dispersión es menor.\n")

# 8.2 Parte estática y dinámica. Se saca la primera temporada porque ahí el
# diferencial inicial es 0 para todos.
cat("\n--- 8.2 Diferencia de Elo: parte estática y dinámica ---\n")

diag_desc <- datos_todos |>
  filter(temporada != primera_temp) |>
  group_by(temporada) |>
  summarise(
    sd_total    = sd(delta_elo),
    sd_estatico = sd(delta_elo_ini),
    sd_dinamico = sd(delta_elo_din),
    cor_tot_est = cor(delta_elo, delta_elo_ini),
    r2_estatico = cor(delta_elo, delta_elo_ini)^2,
    .groups = "drop"
  ) |>
  mutate(across(where(is.numeric), \(x) round(x, 3)))

print(diag_desc)

cor_test <- cor(datos_test_elo$delta_elo, datos_test_elo$delta_elo_ini)
cat("\nEn test (24/25): correlación con la diferencia inicial =", round(cor_test, 3),
    "-> R² =", round(cor_test^2, 3), "\n")
cat("Varianza no explicada por el nivel inicial:",
    round(100 * (1 - cor_test^2), 1), "%\n")
cat("Desvío del componente dinámico:",
    round(sd(datos_test_elo$delta_elo_din), 1), "puntos Elo",
    "(unos", round(100 * (esperado_elo(sd(datos_test_elo$delta_elo_din), 0, 0) - 0.5), 1),
    "puntos porcentuales de probabilidad)\n")

# 8.3 Calibración del pronóstico
cat("\n--- 8.3 Calibración del pronóstico Elo en test (24/25) ---\n")
datos_test_elo |>
  mutate(bin = cut(elo_esperado, breaks = seq(0, 1, by = 0.1),
                   include.lowest = TRUE)) |>
  group_by(bin) |>
  summarise(n = n(),
            esperado  = round(mean(elo_esperado), 3),
            observado = round(mean(s_observado),  3),
            .groups = "drop") |>
  print()

cat("\nECM del pronóstico Elo - train (sin burn-in):",
    round(mean((datos_train_elo$s_observado[datos_train_elo$temporada != primera_temp] -
                datos_train_elo$elo_esperado[datos_train_elo$temporada != primera_temp])^2), 5), "\n")
cat("ECM del pronóstico Elo - test (24/25)       :",
    round(mean((datos_test_elo$s_observado - datos_test_elo$elo_esperado)^2), 5), "\n")

# 8.4 Colinealidad con los parámetros de Maher
ARCHIVO_MAHER <- "resultados_maher.rds"

cat("\n--- 8.4 Colinealidad con parámetros de Maher ---\n")

if (file.exists(ARCHIVO_MAHER)) {
  maher <- readRDS(ARCHIVO_MAHER)
  at <- maher$ataques
  df <- maher$defensas

  faltantes <- setdiff(equipos_todos, names(at))
  if (length(faltantes) > 0) {
    cat("AVISO: equipos sin parámetro de Maher:", paste(faltantes, collapse = ", "), "\n")
  }

  # ataque propio - ataque rival + defensa rival - defensa propia
  datos_todos <- datos_todos |>
    mutate(
      fuerza_maher = as.numeric(
        (at[home_team] - at[away_team]) + (df[away_team] - df[home_team])
      )
    )

  datos_todos |>
    filter(temporada != primera_temp, !is.na(fuerza_maher)) |>
    group_by(temporada) |>
    summarise(
      cor_total    = round(cor(delta_elo,     fuerza_maher), 3),
      cor_estatico = round(cor(delta_elo_ini, fuerza_maher), 3),
      cor_dinamico = round(cor(delta_elo_din, fuerza_maher), 3),
      .groups = "drop"
    ) |>
    print()

  cat("\nMaher se estimó con el entrenamiento, así que la correlación que importa\n")
  cat("es la de 2024/25.\n")

  # se vuelve a separar con la columna nueva
  datos_train_elo <- datos_todos |> filter(temporada != "2024/25")
  datos_test_elo  <- datos_todos |> filter(temporada == "2024/25")
} else {
  cat("No se encontró '", ARCHIVO_MAHER, "'. Diagnóstico omitido.\n", sep = "")
}

# 8.5 Ventaja de localía en la 24/25
# El Elo sobreestima al local en la 24/25. Como h = 80 ya genera sesgo en el
# entrenamiento, hay que comparar el sesgo de las dos muestras y no contra cero.
# El script 04 muestra algo parecido, pero sobre los mismos 380 partidos, así que no
# es evidencia independiente.
cat("\n--- 8.5 Deriva de la ventaja de localía ---\n")

# Valor de h que iguala la media esperada con la observada
ventaja_implicita <- function(el, ev, s) {
  f <- function(v) mean(esperado_elo(el, ev, v)) - mean(s)
  uniroot(f, interval = c(-400, 400))$root
}

deriva <- datos_todos |>
  group_by(temporada) |>
  summarise(
    n            = n(),
    n_local      = sum(ftr == "H"),
    pct_local    = round(100 * mean(ftr == "H"), 1),
    pct_empate   = round(100 * mean(ftr == "D"), 1),
    pct_visita   = round(100 * mean(ftr == "A"), 1),
    s_observado  = round(mean(s_observado), 3),
    e_esperado   = round(mean(elo_esperado), 3),
    brecha       = round(mean(elo_esperado) - mean(s_observado), 3),
    h_implicita  = round(ventaja_implicita(elo_local, elo_visitante, s_observado), 1),
    .groups = "drop"
  ) |>
  # IC binomial del % de victorias locales
  mutate(ic95_pct_local = map2_chr(n_local, n, \(x, nn) {
    ci <- binom.test(x, nn)$conf.int
    paste0("[", round(100 * ci[1], 1), ", ", round(100 * ci[2], 1), "]")
  }))

print(deriva, width = Inf)

cat("\nVentaja de localía asumida: h =", VENTAJA_LOCAL, "puntos Elo\n")
cat("Ventaja implícita por temporada:",
    paste(temporadas, "=", deriva$h_implicita, collapse = " | "), "\n")

# Sesgo medio en entrenamiento y en validación
sesgo_train <- datos_train_elo |>
  filter(temporada != primera_temp) |>
  mutate(sesgo = s_observado - elo_esperado) |>
  pull(sesgo)

sesgo_test <- datos_test_elo |>
  mutate(sesgo = s_observado - elo_esperado) |>
  pull(sesgo)

cat("\n--- Sesgo medio (S - E) ---\n")
cat("Train sin burn-in (", length(sesgo_train), "partidos):",
    round(mean(sesgo_train), 4), "\n")
cat("Test 24/25        (", length(sesgo_test),  "partidos):",
    round(mean(sesgo_test),  4), "\n")

tt_ref <- t.test(sesgo_test)                    # contra cero
tt_dif <- t.test(sesgo_test, sesgo_train)       # contra el entrenamiento

cat("\n(a) Sesgo del test contra cero:\n")
cat("    estimación:", round(unname(tt_ref$estimate), 4),
    "| p =", format.pval(tt_ref$p.value, digits = 3), "\n")

dif <- unname(tt_dif$estimate[1] - tt_dif$estimate[2])
cat("\n(b) Sesgo del test contra el del entrenamiento:\n")
cat("    diferencia:", round(dif, 4),
    "| IC 95%: [", round(tt_dif$conf.int[1], 4), ",",
    round(tt_dif$conf.int[2], 4), "]",
    "| p =", format.pval(tt_dif$p.value, digits = 3), "\n")

if (tt_dif$p.value < 0.05) {
  cat("\nEl sesgo del test es distinto al del entrenamiento (al 5%).\n")
} else {
  cat("\nNo se rechaza que el sesgo sea igual en las dos muestras.\n")
}

# Mismo test incluyendo la 2021/22, que tuvo una ventaja de local baja
sesgo_train_full <- datos_train_elo |>
  mutate(sesgo = s_observado - elo_esperado) |>
  pull(sesgo)

tt_dif_full <- t.test(sesgo_test, sesgo_train_full)
dif_full <- unname(tt_dif_full$estimate[1] - tt_dif_full$estimate[2])

cat("\n--- Robustez del test (b) ---\n")
cat("Sin 2021/22 (", length(sesgo_train), "part.): dif =",
    round(dif, 4), "| p =", format.pval(tt_dif$p.value, digits = 3), "\n")
cat("Con 2021/22 (", length(sesgo_train_full), "part.): dif =",
    round(dif_full, 4), "| p =", format.pval(tt_dif_full$p.value, digits = 3), "\n")

if (xor(tt_dif$p.value < 0.05, tt_dif_full$p.value < 0.05)) {
  cat("\nLa conclusión cambia según se incluya o no la 2021/22.\n")
} else {
  cat("\nLa conclusión no cambia al incluir la 2021/22.\n")
}

# Comparación con el script 04
if (exists("maher")) {
  cat("\n--- Comparación con el script 04 (Maher) ---\n")
  cat("vent_modelo:", maher$vent_modelo,
      "| vent_test:", maher$vent_test,
      "| brecha:", maher$brecha_ventaja_pct, "%\n")
  if (!is.null(maher$ventaja_por_temporada)) {
    print(maher$ventaja_por_temporada, width = Inf)
  }
}

# 9. Ranking Elo ----
# Los equipos que ya no están en la Premier siguen recibiendo la regresión a la media,
# por eso para el ranking se toma el Elo después de su último partido.
elo_ultimo <- datos_todos |>
  select(date, temporada, home_team, away_team, elo_local_post, elo_visitante_post) |>
  pivot_longer(
    cols = c(home_team, away_team),
    names_to = "condicion", values_to = "equipo"
  ) |>
  mutate(elo_post = if_else(condicion == "home_team",
                            elo_local_post, elo_visitante_post)) |>
  arrange(equipo, date) |>
  group_by(equipo) |>
  slice_tail(n = 1) |>
  ungroup() |>
  select(equipo,
         elo_ultimo_partido = elo_post,
         ultima_fecha       = date,
         ultima_temporada   = temporada)

elo_final <- tibble(
  equipo    = equipos_todos,
  elo_cierre = round(as.numeric(elo), 1)   # incluye regresiones posteriores
) |>
  left_join(elo_ultimo, by = "equipo") |>
  mutate(elo_ultimo_partido = round(elo_ultimo_partido, 1)) |>
  arrange(desc(elo_ultimo_partido))

equipos_test <- sort(unique(c(datos_test$home_team, datos_test$away_team)))

cat("\n--- Elo tras el último partido disputado por cada equipo ---\n")
cat("(elo_cierre incluye las regresiones a la media posteriores a ese partido)\n")
print(elo_final, n = n_equipos)

cat("\n--- Elo al cierre de la 24/25 (solo equipos que la disputaron) ---\n")
elo_final_2425 <- elo_final |>
  filter(equipo %in% equipos_test) |>
  select(equipo, elo = elo_ultimo_partido)
print(elo_final_2425, n = nrow(elo_final_2425))

cat("\n--- Distribución de la diferencia de Elo en test (24/25) ---\n")
datos_test_elo |>
  summarise(
    media  = round(mean(delta_elo), 1),
    desvio = round(sd(delta_elo),   1),
    min    = round(min(delta_elo),  1),
    max    = round(max(delta_elo),  1)
  ) |>
  print()

# 10. Gráficos ----

subtitulo_params <- paste0("h = ", VENTAJA_LOCAL, " | K0 = ", K0,
                           " | regresión = ", REGRESION)

# 10.1 Evolución del Elo. Se agrupa por temporada para que la línea se corte.
equipos_seleccion <- c("Man City", "Man United", "Liverpool",
                       "Chelsea", "Arsenal", "Tottenham", "Ipswich", "Burnley")

g_evolucion <- datos_todos |>
  pivot_longer(cols = c(elo_local, elo_visitante),
               names_to = "condicion", values_to = "elo_valor") |>
  mutate(equipo = if_else(condicion == "elo_local", home_team, away_team)) |>
  filter(equipo %in% equipos_seleccion) |>
  ggplot(aes(x = date, y = elo_valor, color = equipo,
             group = interaction(equipo, temporada))) +
  geom_line(linewidth = 0.7, alpha = 0.85) +
  geom_hline(yintercept = 1500, linetype = "dashed", color = "gray50") +
  labs(
    title    = "Evolución del Elo - Big 6 + Ipswich + Burnley",
    subtitle = paste0("Premier League 2021/22 - 2024/25 | ", subtitulo_params,
                      "\nLíneas cortadas entre temporadas: regresión a la media y ausencias"),
    x = NULL, y = "Elo pre-partido", color = "Equipo"
  ) +
  theme_minimal()

print(g_evolucion)

# 10.2 Ranking al cierre de la 24/25
g_ranking <- elo_final_2425 |>
  ggplot(aes(x = reorder(equipo, elo), y = elo, fill = elo > 1500)) +
  geom_col(alpha = 0.85) +
  geom_hline(yintercept = 1500, linetype = "dashed", color = "gray40") +
  scale_fill_manual(values = c("TRUE" = "#e74c3c", "FALSE" = "#2980b9"),
                    guide = "none") +
  coord_flip() +
  labs(title    = "Ranking Elo al cierre de la temporada 24/25",
       subtitle = paste0("Solo equipos de la 24/25 | ", subtitulo_params),
       x = NULL, y = "Elo") +
  theme_minimal()

print(g_ranking)

# 10.3 Variación durante la 24/25
t_2425 <- match("2024/25", temporadas)

elo_variacion <- tibble(
  equipo     = equipos_todos,
  elo_inicio = res$snap[t_2425, ]
) |>
  inner_join(elo_final_2425 |> rename(elo_fin = elo), by = "equipo") |>
  mutate(variacion = elo_fin - elo_inicio) |>
  arrange(desc(variacion))

cat("\n--- Variación del Elo en la 24/25 ---\n")
print(elo_variacion |> mutate(across(where(is.numeric), \(x) round(x, 1))), n = 20)

g_variacion <- elo_variacion |>
  ggplot(aes(x = reorder(equipo, variacion), y = variacion, fill = variacion > 0)) +
  geom_col(alpha = 0.85) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  scale_fill_manual(values = c("TRUE" = "#e74c3c", "FALSE" = "#2980b9"),
                    guide = "none") +
  coord_flip() +
  labs(title    = "Variación del Elo durante la temporada 24/25",
       subtitle = "Desde el rating de arranque de temporada | Rojo = ganó Elo | Azul = perdió Elo",
       x = NULL, y = "Variación Elo (fin − inicio)") +
  theme_minimal()

print(g_variacion)

# 10.4 Diferencial de Elo según el resultado
g_boxplot <- datos_test_elo |>
  mutate(resultado = case_when(
    ftr == "H" ~ "Victoria local",
    ftr == "D" ~ "Empate",
    ftr == "A" ~ "Victoria visitante"
  )) |>
  ggplot(aes(x = resultado, y = delta_elo, fill = resultado)) +
  geom_boxplot(alpha = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  scale_fill_manual(values = c("Victoria local"     = "#e74c3c",
                               "Empate"             = "#95a5a6",
                               "Victoria visitante" = "#2980b9"), guide = "none") +
  labs(title    = "Diferencial de Elo según resultado - Temporada 24/25",
       subtitle = "ΔElo = Elo local − Elo visitante | Positivo = local favorito",
       x = NULL, y = "ΔElo pre-partido") +
  theme_minimal()

print(g_boxplot)

# 10.5 Error de la grilla según h y K0
g_grid <- grilla |>
  filter(regresion == REGRESION) |>
  ggplot(aes(x = ventaja, y = k0, fill = error)) +
  geom_tile() +
  geom_point(aes(x = VENTAJA_LOCAL, y = K0), color = "white",
             shape = 4, size = 4, stroke = 1.5, inherit.aes = FALSE) +
  geom_point(data = mejor_grid, aes(x = ventaja, y = k0), color = "cyan",
             shape = 1, size = 5, stroke = 1.2, inherit.aes = FALSE) +
  scale_fill_viridis_c(option = "magma", direction = -1) +
  labs(title    = "Error cuadrático medio del pronóstico Elo (train)",
       subtitle = paste0("Corte en regresión = ", REGRESION,
                         " | X blanca = adoptado (H&A) | círculo = óptimo del grid"),
       x = "Ventaja de localía (puntos Elo)", y = "K0", fill = "ECM") +
  theme_minimal()

print(g_grid)

# 10.6 Parte dinámica vs estática
g_dinamico <- datos_todos |>
  filter(temporada != primera_temp) |>
  ggplot(aes(x = delta_elo_ini, y = delta_elo_din)) +
  geom_point(alpha = 0.25, size = 1) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  facet_wrap(~ temporada) +
  labs(title    = "Componente dinámico vs estático del ΔElo",
       subtitle = "Eje Y = movimiento acumulado dentro de la temporada (lo que Maher no captura)",
       x = "ΔElo al inicio de la temporada", y = "ΔElo dinámico") +
  theme_minimal()

print(g_dinamico)

# 10.7 Calibración: esperado vs observado
g_calib <- datos_todos |>
  mutate(muestra = if_else(temporada == "2024/25", "Test (24/25)", "Train"),
         bin = cut(elo_esperado, breaks = seq(0, 1, by = 0.1), include.lowest = TRUE)) |>
  group_by(muestra, bin) |>
  summarise(n = n(),
            esperado  = mean(elo_esperado),
            observado = mean(s_observado), .groups = "drop") |>
  ggplot(aes(x = esperado, y = observado, color = muestra, size = n)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray40") +
  geom_point(alpha = 0.8) +
  scale_color_manual(values = c("Train" = "#2980b9", "Test (24/25)" = "#e74c3c")) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(title    = "Calibración del pronóstico Elo",
       subtitle = "Puntos bajo la diagonal = el modelo sobreestima al local",
       x = "Probabilidad esperada (Elo)", y = "Frecuencia observada",
       color = NULL, size = "n partidos") +
  theme_minimal()

print(g_calib)

# 11. Guardar ----

parametros_elo <- list(
  elo_inicial      = ELO_INICIAL,
  ventaja_local    = VENTAJA_LOCAL,
  k0               = K0,
  regresion_media  = REGRESION,
  fuente_h_k0      = "Hvattum & Arntzen (2010)",
  fuente_regresion = "Calibrado sobre train (ECM), sin burn-in",
  ecm_base_HA      = err_base,
  ecm_adoptado     = err_adoptado,
  ecm_optimo_grid  = err_optimo,
  optimo_grid      = mejor_grid,
  criterio         = "ECM del pronóstico Elo sobre train, excluyendo 2021/22 (burn-in)",
  nota_parsimonia  = paste("Se adoptan los valores de la literatura para h y K0:",
                           "la superficie de error es plana y la ganancia por",
                           "reoptimizarlos es marginal frente al riesgo de sobreajuste.")
)

diagnostico_localia <- list(
  tabla_deriva     = deriva,
  sesgo_train      = mean(sesgo_train),
  sesgo_test       = mean(sesgo_test),
  test_vs_cero     = list(estimate = unname(tt_ref$estimate),
                          p_value  = tt_ref$p.value,
                          nota     = "Contra cero"),
  test_vs_train    = list(diferencia = dif,
                          ic95       = as.numeric(tt_dif$conf.int),
                          p_value    = tt_dif$p.value,
                          nota       = "Contra el entrenamiento"),
  robustez_burnin  = list(diferencia = dif_full,
                          p_value    = tt_dif_full$p.value,
                          nota       = "Mismo test con 2021/22 en la línea de base"),
  interpretacion = paste("h = 80 (Hvattum y Arntzen, datos 1993-2008) resulta alto",
                         "para el período analizado. El h implícito varía bastante",
                         "entre temporadas y el resultado del test cambia si se",
                         "incluye la 2021/22, así que la caída de la ventaja local",
                         "en la 24/25 es solo un indicio.")
)

saveRDS(
  list(
    datos_train_elo     = datos_train_elo,
    datos_test_elo      = datos_test_elo,
    datos_todos         = datos_todos,
    elo_final           = elo_final,
    elo_final_2425      = elo_final_2425,
    elo_variacion       = elo_variacion,
    parametros_elo      = parametros_elo,
    diagnostico_localia = diagnostico_localia,
    diag_descomposicion = diag_desc,
    grilla_calib        = grilla,
    grid_regresion      = grid_r,
    snapshots           = res$snap,
    equipos             = equipos_todos,
    temporadas          = temporadas
  ),
  "resultados_elo.rds"
)

cat("\nGuardado: resultados_elo.rds\n")
