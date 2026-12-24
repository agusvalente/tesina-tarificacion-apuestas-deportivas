# Tesina - Agustín Valente (904158)
# Tarificación bajo incertidumbre en apuestas deportivas
#
# Script 08: calibración del modelo y del mercado en la 24/25
# Usa: resultados_mercado.rds (script 07)
#      equipos_nuevos.rds (script 01) y resultados_maher.rds (script 04), si están
#
# Se comparan tres pronósticos sobre los mismos 380 partidos: el modelo de Maher, las
# cuotas pre-cierre y las de cierre. Métricas: Brier Score (Brier, 1950), Brier Skill
# Score y log-loss, con contrastes pareados y la descomposición de Murphy (1973).

library(tidyverse)

# 1. Cargar datos ----
# datos:       una fila por partido, con pi_* (pre-cierre), piC_* (cierre) y prob_* (modelo)
# datos_largo: tres filas por partido, una por resultado posible (H, D, A)
mercado <- readRDS("resultados_mercado.rds")

datos_largo <- mercado$datos_largo
datos       <- mercado$datos

cat("Partidos:", nrow(datos), "| Filas en datos_largo:", nrow(datos_largo), "\n")

# Datos de los scripts 01 y 04. Si falta alguno se saltean las secciones que lo usan.
equipos_nuevos <- if (file.exists("equipos_nuevos.rds")) {
  readRDS("equipos_nuevos.rds")
} else {
  cat("No se encontró equipos_nuevos.rds (script 01).\n")
  character(0)
}

maher <- if (file.exists("resultados_maher.rds")) {
  readRDS("resultados_maher.rds")
} else {
  cat("No se encontró resultados_maher.rds (script 04).\n")
  NULL
}

# Partidos con algún equipo ascendido, que tiene parámetros imputados
datos <- datos |>
  mutate(ascendido = home_team %in% equipos_nuevos |
                     away_team %in% equipos_nuevos)

datos_largo <- datos_largo |>
  mutate(ascendido = home_team %in% equipos_nuevos |
                     away_team %in% equipos_nuevos)

if (length(equipos_nuevos) > 0) {
  cat("Equipos ascendidos (parámetros imputados):",
      paste(equipos_nuevos, collapse = ", "), "\n")
  cat(sprintf("Partidos de validación que los involucran: %d de %d (%.1f%%)\n",
              sum(datos$ascendido), nrow(datos),
              mean(datos$ascendido) * 100))
}

# Faltantes en la serie de cierre
n_sin_cierre <- sum(is.na(datos$piC_H) | is.na(datos$piC_D) | is.na(datos$piC_A))

if (n_sin_cierre > 0) {
  cat(sprintf(
    "\n%d partidos de 24/25 sin cuota de cierre (%.2f%%).\n",
    n_sin_cierre, n_sin_cierre / nrow(datos) * 100))
  cat("Las métricas de la serie de cierre se calculan sobre",
      nrow(datos) - n_sin_cierre, "partidos.\n")
} else {
  cat("\nTodos los partidos de 24/25 tienen cuota de cierre.\n")
}

# Partidos con cuota de cierre
datos_c <- datos |>
  filter(!is.na(piC_H), !is.na(piC_D), !is.na(piC_A))

datos_largo_c <- datos_largo |>
  filter(!is.na(pi_mercado_cierre))

# Etiquetas para gráficos y tablas
etiquetas_series <- c(
  "Mercado (pre-cierre)" = "#e74c3c",
  "Mercado (cierre)"     = "#16a085",
  "Modelo Maher"         = "#2980b9"
)

# 1.1 Ventaja local y patrón de la temporada ----
# Dos cosas de los scripts 04 y 07 que hay que tener en cuenta para leer los resultados

# Ventaja local (script 04, sección 5.1)
cat("\n--- Ventaja local ---\n")

if (!is.null(maher) && !is.null(maher$ventaja_local_regimen)) {
  print(maher$ventaja_local_regimen |>
          mutate(across(where(is.double), \(x) round(x, 4))))

  cat(sprintf("\nBrecha del modelo respecto de la validación: %+.1f%%\n",
              maher$brecha_ventaja_pct))
} else {
  cat("No está resultados_maher.rds, correr antes el script 04.\n")
}

# Probabilidad media asignada a cada resultado contra la frecuencia observada
sesgo_medio <- tibble(
  categoria      = c("H", "D", "A"),
  frecuencia_obs = c(mean(datos$ftr == "H"),
                     mean(datos$ftr == "D"),
                     mean(datos$ftr == "A")),
  media_mercado  = c(mean(datos$pi_H),   mean(datos$pi_D),   mean(datos$pi_A)),
  media_modelo   = c(mean(datos$prob_H), mean(datos$prob_D), mean(datos$prob_A))
) |>
  mutate(sesgo_mercado = media_mercado - frecuencia_obs,
         sesgo_modelo  = media_modelo  - frecuencia_obs)

cat("\n--- Probabilidad media asignada y frecuencia observada (24/25) ---\n")
print(sesgo_medio |> mutate(across(where(is.numeric), \(x) round(x, 4))))
cat("(sesgo positivo: se le asignó más probabilidad de la que se observó)\n")

# Si el modelo y el mercado sobreestiman al local en la misma medida, el cambio en la
# ventaja local no explica la diferencia entre los dos
sesgo_h_modelo  <- sesgo_medio$sesgo_modelo[1]
sesgo_h_mercado <- sesgo_medio$sesgo_mercado[1]
dif_sesgo_h     <- sesgo_h_modelo - sesgo_h_mercado

if (sesgo_h_modelo > 0 && sesgo_h_mercado > 0) {
  cat(sprintf(
    "\nLos dos sobreestiman P(H): el modelo en %+.4f y el mercado en %+.4f (diferencia %+.4f).\n",
    sesgo_h_modelo, sesgo_h_mercado, dif_sesgo_h))
} else if (sesgo_h_modelo > sesgo_h_mercado) {
  cat(sprintf(
    "\nSolo el modelo sobreestima P(H): %+.4f contra %+.4f del mercado.\n",
    sesgo_h_modelo, sesgo_h_mercado))
} else {
  cat("\nEl modelo no sobreestima P(H) en la validación.\n")
}

# Patrón por deciles de la 24/25 (script 07, sección 10.1)
cat("\n--- Correlación entre probabilidad y sesgo por decil ---\n")

if (!is.null(mercado$correlaciones) && !is.null(mercado$datos_bins)) {
  cor_4temp <- mercado$correlaciones$correlacion[
    mercado$correlaciones$serie == "Pre-cierre"]
  cor_2425  <- cor(mercado$datos_bins$pi_mercado_med,
                   mercado$datos_bins$sesgo_mercado)

  cat(sprintf("4 temporadas (script 07): %+.4f\n",
              cor_4temp))
  cat(sprintf("Solo 2024/25:             %+.4f\n",
              cor_2425))

  if (sign(cor_4temp) != sign(cor_2425)) {
    cat("\nEl signo cambia: la 24/25 no repite el patrón del período completo.\n")
  } else {
    cat("\nEl signo es el mismo que en el período completo.\n")
  }
} else {
  cat("Faltan datos en resultados_mercado.rds, volver a correr el script 07.\n")
}

# 2. Funciones auxiliares ----

# Cantidad de resultados posibles
r <- 3   # no entra en el cálculo

# Brier Score con la fórmula original (Brier, 1950), va de 0 a 2:
#   BS = (1/n) * suma de (f_H - o_H)^2 + (f_D - o_D)^2 + (f_A - o_A)^2
# ph, pd y pa son los nombres de las columnas de probabilidad
brier_global <- function(datos, ph, pd, pa) {
  datos |>
    mutate(
      bs_i = (.data[[ph]] - as.integer(ftr == "H"))^2 +
             (.data[[pd]] - as.integer(ftr == "D"))^2 +
             (.data[[pa]] - as.integer(ftr == "A"))^2
    ) |>
    summarise(bs = mean(bs_i, na.rm = TRUE)) |>
    pull(bs)
}

# Brier Score binario, va de 0 a 1. Solo se usa por resultado y por decil (6 y 7).
brier_score <- function(prob, ocurrio) {
  mean((prob - ocurrio)^2, na.rm = TRUE)
}

# Log-loss: menos el logaritmo de la probabilidad asignada a lo que ocurrió. El recorte
# evita log(0).
log_loss <- function(prob, ocurrio) {
  prob_ocurrido <- prob[ocurrio == 1]
  prob_ocurrido <- prob_ocurrido[!is.na(prob_ocurrido)]
  prob_clamp    <- pmax(pmin(prob_ocurrido, 1 - 1e-10), 1e-10)
  -mean(log(prob_clamp))
}

# Descomposición de Murphy (1973): BS = REL - RES + UNC
#   REL calibración (menor es mejor)
#   RES resolución (mayor es mejor)
#   UNC incertidumbre, igual para todos
# Se calcula para H, D y A por separado y se suman, así queda en la escala de 0 a 2.
# Los bins se arman dentro de cada categoría porque las frecuencias base son distintas.
descomponer_brier <- function(datos_largo, col_prob, col_cat = "resultado",
                              col_obs = "ocurrio", n_bins = 10) {

  df <- datos_largo |>
    transmute(cat  = .data[[col_cat]],
              prob = .data[[col_prob]],
              obs  = .data[[col_obs]]) |>
    filter(!is.na(prob), !is.na(obs))

  # frecuencia base de cada categoría
  bases <- df |>
    group_by(cat) |>
    summarise(n_cat = n(), base_cat = mean(obs), .groups = "drop")

  # bins dentro de cada categoría
  comp <- df |>
    group_by(cat) |>
    mutate(bin = ntile(prob, n_bins)) |>
    group_by(cat, bin) |>
    summarise(n_bk = n(),
              f_bk = mean(prob),   # probabilidad media del bin
              o_bk = mean(obs),    # frecuencia observada del bin
              .groups = "drop") |>
    left_join(bases, by = "cat") |>
    group_by(cat) |>
    summarise(
      REL_j = sum(n_bk * (f_bk - o_bk)^2)     / first(n_cat),
      RES_j = sum(n_bk * (o_bk - base_cat)^2) / first(n_cat),
      UNC_j = first(base_cat) * (1 - first(base_cat)),
      .groups = "drop"
    )

  list(
    UNC = sum(comp$UNC_j),
    REL = sum(comp$REL_j),
    RES = sum(comp$RES_j),
    BS_reconstruido = sum(comp$REL_j - comp$RES_j + comp$UNC_j),
    por_categoria = comp
  )
}

# Brier Score y log-loss de cada partido. El promedio da la métrica global.
scores_partido <- function(d, ph, pd, pa) {

  o_H <- as.integer(d$ftr == "H")
  o_D <- as.integer(d$ftr == "D")
  o_A <- as.integer(d$ftr == "A")

  p_ocurrida <- case_when(
    d$ftr == "H" ~ d[[ph]],
    d$ftr == "D" ~ d[[pd]],
    d$ftr == "A" ~ d[[pa]]
  )

  tibble(
    bs_i = (d[[ph]] - o_H)^2 + (d[[pd]] - o_D)^2 + (d[[pa]] - o_A)^2,
    ll_i = -log(pmax(pmin(p_ocurrida, 1 - 1e-10), 1e-10))
  )
}

# 3. Brier Score, Brier Skill Score y log-loss ----

# Referencia del BSS: las frecuencias de la 24/25 para todos los partidos. Es la misma
# para los tres, si no los BSS no serían comparables.
base_res <- prop.table(table(datos$ftr))
bs_ref   <- sum(base_res * (1 - base_res))

# d: formato ancho, dl: formato largo
# cH, cD, cA: columnas de probabilidad en ancho, c_larga: columna en largo
metricas_de <- function(etiqueta, d, dl, cH, cD, cA, c_larga) {
  tibble(
    fuente      = etiqueta,
    n           = nrow(d),
    brier_score = brier_global(d, cH, cD, cA),
    log_loss    = log_loss(dl[[c_larga]], dl$ocurrio)
  )
}

metricas_globales <- bind_rows(
  metricas_de("Mercado (pre-cierre)", datos,   datos_largo,
              "pi_H",   "pi_D",   "pi_A",   "pi_mercado"),
  metricas_de("Mercado (cierre)",     datos_c, datos_largo_c,
              "piC_H",  "piC_D",  "piC_A",  "pi_mercado_cierre"),
  metricas_de("Modelo",               datos,   datos_largo,
              "prob_H", "prob_D", "prob_A", "prob_modelo")
) |>
  mutate(brier_skill = 1 - brier_score / bs_ref) |>
  select(fuente, n, brier_score, brier_skill, log_loss)

cat("\n=== Métricas globales (24/25) ===\n")
metricas_globales |>
  mutate(across(where(is.numeric), ~ round(., 6))) |>
  print(width = Inf)
cat(sprintf("\nBrier Score de referencia para el BSS: %.6f\n", bs_ref))

# Quién gana en cada métrica
ganador <- function(valores, fuentes, direccion) {
  fuentes[if (direccion == "menor") which.min(valores) else which.max(valores)]
}

brecha <- function(valores, direccion) {
  ordenados <- sort(valores, decreasing = (direccion == "mayor"))
  abs(ordenados[1] - ordenados[2])   # diferencia entre el primero y el segundo
}

resumen_ganadores <- tibble(
  metrica   = c("Brier Score", "Brier Skill Score", "Log-loss"),
  direccion = c("menor", "mayor", "menor"),
  mejor     = c(
    ganador(metricas_globales$brier_score, metricas_globales$fuente, "menor"),
    ganador(metricas_globales$brier_skill, metricas_globales$fuente, "mayor"),
    ganador(metricas_globales$log_loss,    metricas_globales$fuente, "menor")
  ),
  ventaja_sobre_2do = c(
    brecha(metricas_globales$brier_score, "menor"),
    brecha(metricas_globales$brier_skill, "mayor"),
    brecha(metricas_globales$log_loss,    "menor")
  )
)

cat("\n--- El mejor en cada métrica ---\n")
resumen_ganadores |>
  mutate(ventaja_sobre_2do = round(ventaja_sobre_2do, 6)) |>
  print(width = Inf)

# El BSS es una transformación del Brier Score, los dos tienen que dar el mismo ganador
if (resumen_ganadores$mejor[1] != resumen_ganadores$mejor[2]) {
  warning("BS y BSS señalan ganadores distintos, revisar.")
}

# El log-loss puede dar otro ganador porque penaliza más los errores grandes
if (resumen_ganadores$mejor[3] != resumen_ganadores$mejor[1]) {
  cat("\nEl log-loss da un ganador distinto al del Brier Score.\n")
}

# Comparaciones de a pares
valor_de <- function(columna, fuente) {
  metricas_globales[[columna]][metricas_globales$fuente == fuente]
}

comparaciones_globales <- tibble(
  comparacion = c("Cierre - Pre-cierre",
                  "Modelo - Pre-cierre",
                  "Modelo - Cierre"),
  dif_brier = c(
    valor_de("brier_score", "Mercado (cierre)") - valor_de("brier_score", "Mercado (pre-cierre)"),
    valor_de("brier_score", "Modelo")           - valor_de("brier_score", "Mercado (pre-cierre)"),
    valor_de("brier_score", "Modelo")           - valor_de("brier_score", "Mercado (cierre)")
  ),
  dif_logloss = c(
    valor_de("log_loss", "Mercado (cierre)") - valor_de("log_loss", "Mercado (pre-cierre)"),
    valor_de("log_loss", "Modelo")           - valor_de("log_loss", "Mercado (pre-cierre)"),
    valor_de("log_loss", "Modelo")           - valor_de("log_loss", "Mercado (cierre)")
  )
) |>
  mutate(
    lectura_brier = if_else(dif_brier < 0,
                            "gana el primero", "gana el segundo")
  )

cat("\n--- Comparaciones de a pares (negativo = gana el primero) ---\n")
comparaciones_globales |>
  mutate(across(where(is.numeric), ~ round(., 6))) |>
  print(width = Inf)

# Valores para las secciones 12 y 13
bs_mercado  <- valor_de("brier_score", "Mercado (pre-cierre)")
bs_cierre   <- valor_de("brier_score", "Mercado (cierre)")
bs_modelo   <- valor_de("brier_score", "Modelo")
bss_mercado <- valor_de("brier_skill", "Mercado (pre-cierre)")
bss_cierre  <- valor_de("brier_skill", "Mercado (cierre)")
bss_modelo  <- valor_de("brier_skill", "Modelo")
ll_mercado  <- valor_de("log_loss", "Mercado (pre-cierre)")
ll_cierre   <- valor_de("log_loss", "Mercado (cierre)")
ll_modelo   <- valor_de("log_loss", "Modelo")

# 4. Significatividad de las diferencias ----
# Como los tres pronósticos son sobre los mismos partidos, se testea si la media de las
# diferencias de pérdida es 0. Es el test de Diebold y Mariano (1995), que sin
# autocorrelación coincide con un t pareado.
# Se agrega el de Wilcoxon porque las diferencias son asimétricas, y la corrección de
# Holm por las comparaciones múltiples. El contraste principal es modelo vs pre-cierre.

# 4.1 Pérdida de cada partido
sc_precierre <- scores_partido(datos, "pi_H",   "pi_D",   "pi_A")
sc_cierre    <- scores_partido(datos, "piC_H",  "piC_D",  "piC_A")
sc_modelo    <- scores_partido(datos, "prob_H", "prob_D", "prob_A")

scores_individuales <- tibble(
  partido       = seq_len(nrow(datos)),
  ftr           = datos$ftr,
  bs_precierre  = sc_precierre$bs_i,
  bs_cierre     = sc_cierre$bs_i,
  bs_modelo     = sc_modelo$bs_i,
  ll_precierre  = sc_precierre$ll_i,
  ll_cierre     = sc_cierre$ll_i,
  ll_modelo     = sc_modelo$ll_i
)

# El promedio tiene que reproducir las métricas de la sección 3
cat("\n=== Significatividad de las diferencias ===\n")

control_consistencia <- tibble(
  cantidad = c("BS pre-cierre", "BS cierre", "BS modelo",
               "LL pre-cierre", "LL cierre", "LL modelo"),
  desde_seccion_3 = c(bs_mercado, bs_cierre, bs_modelo,
                      ll_mercado, ll_cierre, ll_modelo),
  desde_scores_individuales = c(
    mean(scores_individuales$bs_precierre, na.rm = TRUE),
    mean(scores_individuales$bs_cierre,    na.rm = TRUE),
    mean(scores_individuales$bs_modelo,    na.rm = TRUE),
    mean(scores_individuales$ll_precierre, na.rm = TRUE),
    mean(scores_individuales$ll_cierre,    na.rm = TRUE),
    mean(scores_individuales$ll_modelo,    na.rm = TRUE)
  )
) |>
  mutate(
    discrepancia = abs(desde_seccion_3 - desde_scores_individuales),
    estado       = if_else(discrepancia < 1e-10, "OK", "REVISAR")
  )

cat("\n--- Control: el promedio por partido reproduce la métrica global ---\n")
control_consistencia |>
  mutate(across(where(is.numeric), ~ signif(., 8))) |>
  print(width = Inf)

if (any(control_consistencia$estado == "REVISAR")) {
  warning("Los scores individuales no promedian a las métricas globales. ",
          "Revisar scores_partido() antes de interpretar los tests.")
}

# 4.2 Contraste pareado
# Devuelve la diferencia media (A - B), su IC, los p-valores del t y de Wilcoxon, el d de
# Cohen y en qué proporción de los partidos A pierde menos que B.
comparar_scores <- function(s_A, s_B, nombre_A, nombre_B, metrica) {

  dif  <- s_A - s_B
  usar <- !is.na(dif)
  dif  <- dif[usar]

  tt <- t.test(dif)
  wt <- suppressWarnings(wilcox.test(dif, exact = FALSE))

  tibble(
    metrica      = metrica,
    competidor_A = nombre_A,
    competidor_B = nombre_B,
    comparacion  = paste(nombre_A, "-", nombre_B),
    n_pares      = length(dif),
    dif_media    = mean(dif),
    ee           = sd(dif) / sqrt(length(dif)),
    ic95_inf     = unname(tt$conf.int[1]),
    ic95_sup     = unname(tt$conf.int[2]),
    t            = unname(tt$statistic),
    gl           = unname(tt$parameter),
    p_t          = tt$p.value,
    p_wilcoxon   = wt$p.value,
    d_cohen      = mean(dif) / sd(dif),
    prop_gana_A  = mean(dif < 0)
  )
}

# 4.3 Los seis contrastes. Si la diferencia es negativa, el primero es el mejor.
tests_brier <- bind_rows(
  comparar_scores(scores_individuales$bs_modelo,
                  scores_individuales$bs_precierre,
                  "Modelo", "Pre-cierre", "Brier Score"),
  comparar_scores(scores_individuales$bs_modelo,
                  scores_individuales$bs_cierre,
                  "Modelo", "Cierre",     "Brier Score"),
  comparar_scores(scores_individuales$bs_cierre,
                  scores_individuales$bs_precierre,
                  "Cierre", "Pre-cierre", "Brier Score")
)

tests_logloss <- bind_rows(
  comparar_scores(scores_individuales$ll_modelo,
                  scores_individuales$ll_precierre,
                  "Modelo", "Pre-cierre", "Log-loss"),
  comparar_scores(scores_individuales$ll_modelo,
                  scores_individuales$ll_cierre,
                  "Modelo", "Cierre",     "Log-loss"),
  comparar_scores(scores_individuales$ll_cierre,
                  scores_individuales$ll_precierre,
                  "Cierre", "Pre-cierre", "Log-loss")
)

# Holm dentro de cada métrica
tests_significacion <- bind_rows(tests_brier, tests_logloss) |>
  mutate(p_holm = p.adjust(p_t, method = "holm"), .by = metrica) |>
  mutate(
    significativo_05 = p_t < 0.05,
    mejor = case_when(
      p_t >= 0.05    ~ "indistinguibles",
      dif_media < 0  ~ competidor_A,
      TRUE           ~ competidor_B
    )
  ) |>
  select(metrica, competidor_A, competidor_B, comparacion,
         n_pares, dif_media, ee,
         ic95_inf, ic95_sup, t, gl, p_t, p_holm, p_wilcoxon,
         d_cohen, prop_gana_A, significativo_05, mejor)

cat("\n--- Contrastes pareados ---\n")
cat("H0: la diferencia media de pérdida es cero\n")
cat("Diferencia negativa: el primero es mejor\n\n")

tests_significacion |>
  select(metrica, comparacion, n_pares, dif_media, ee, ic95_inf, ic95_sup,
         p_t, p_holm, p_wilcoxon) |>
  mutate(across(where(is.numeric), ~ signif(., 4))) |>
  print(n = Inf, width = Inf)

cat("\n--- Tamaño del efecto ---\n")
tests_significacion |>
  select(metrica, comparacion, dif_media, d_cohen, prop_gana_A, mejor) |>
  mutate(across(where(is.numeric), ~ round(., 4))) |>
  print(n = Inf, width = Inf)

cat("\nprop_gana_A: proporción de partidos en que el primero tiene menor pérdida\n")

# 4.4 Coherencia entre el t y el de Wilcoxon
cat("\n--- Test t y Wilcoxon ---\n")

coherencia <- tests_significacion |>
  transmute(
    metrica, comparacion,
    p_t        = round(p_t, 4),
    p_wilcoxon = round(p_wilcoxon, 4),
    acuerdo = case_when(
      (p_t < 0.05) == (p_wilcoxon < 0.05)          ~ "coinciden",
      abs(p_t - p_wilcoxon) < 0.05                 ~ "discrepan al margen",
      TRUE                                          ~ "discrepan"
    )
  )

print(coherencia, n = Inf, width = Inf)

if (any(coherencia$acuerdo == "discrepan")) {
  cat("\nHay contrastes en los que el t y el de Wilcoxon no coinciden.\n")
} else {
  cat("\nNo hay discrepancias importantes entre los dos tests.\n")
}

# 4.5 Contraste principal: modelo vs pre-cierre en Brier Score
primario <- tests_significacion |>
  filter(metrica == "Brier Score",
         competidor_A == "Modelo", competidor_B == "Pre-cierre")

stopifnot("No se encontró el contraste primario" = nrow(primario) == 1)

cat("\n=== Modelo contra mercado (pre-cierre) en Brier Score ===\n")

cat(sprintf("\nDiferencia media (modelo - mercado): %+.6f\n", primario$dif_media))
cat(sprintf("IC 95%%: [%+.6f ; %+.6f]\n", primario$ic95_inf, primario$ic95_sup))
cat(sprintf("t(%d) = %.4f | p = %.4f | Wilcoxon p = %.4f | d = %.3f\n",
            primario$gl, primario$t, primario$p_t,
            primario$p_wilcoxon, primario$d_cohen))

if (primario$p_t < 0.05 && primario$dif_media > 0) {
  cat("\nEl mercado predice mejor que el modelo y la diferencia es significativa.\n")
} else if (primario$p_t < 0.05 && primario$dif_media < 0) {
  cat("\nEl modelo predice mejor que el mercado y la diferencia es significativa.\n")
} else {
  cat("\nLa diferencia no es significativa al 5%.\n")
}

# Amplitud del intervalo como porcentaje del Brier Score del mercado
amplitud_rel <- (primario$ic95_sup - primario$ic95_inf) / bs_mercado * 100

cat(sprintf("\nAmplitud del IC 95%%: %.6f, equivalente al %.2f%% del Brier Score\n",
            primario$ic95_sup - primario$ic95_inf, amplitud_rel))
cat(sprintf("del mercado (%.6f).\n", bs_mercado))

# Con la serie de cierre
robustez_cierre <- tests_significacion |>
  filter(metrica == "Brier Score",
         competidor_A == "Modelo", competidor_B == "Cierre")

cat("\n--- Con la serie de cierre ---\n")
cat(sprintf("Diferencia media: %+.6f | p = %.4f | n = %d pares\n",
            robustez_cierre$dif_media, robustez_cierre$p_t,
            robustez_cierre$n_pares))

if ((primario$p_t < 0.05) == (robustez_cierre$p_t < 0.05) &&
    sign(primario$dif_media) == sign(robustez_cierre$dif_media)) {
  cat("La conclusión no cambia con la serie de cierre.\n")
} else {
  cat("La conclusión cambia con la serie de cierre.\n")
}

# Con el log-loss
primario_ll <- tests_significacion |>
  filter(metrica == "Log-loss",
         competidor_A == "Modelo", competidor_B == "Pre-cierre")

cat("\n--- Con el log-loss ---\n")
cat(sprintf("Brier:    diferencia %+.6f | p = %.4f\n",
            primario$dif_media, primario$p_t))
cat(sprintf("Log-loss: diferencia %+.6f | p = %.4f\n",
            primario_ll$dif_media, primario_ll$p_t))

if (sign(primario$dif_media) == sign(primario_ll$dif_media)) {
  cat("Las dos métricas van en la misma dirección.\n")
} else {
  cat("Las dos métricas van en direcciones opuestas.\n")
}

# 4.6 Resultados sin los partidos de los ascendidos ----
# Los ascendidos tienen parámetros imputados con un peso elegido a mano (script 04), así
# que se repite el cálculo sin ellos. Es un análisis de sensibilidad, el resultado
# principal es el de la muestra completa.
cat("\n=== Sin los partidos de los ascendidos ===\n")

if (length(equipos_nuevos) == 0 || sum(datos$ascendido) == 0) {
  cat("\nNo hay partidos con equipos ascendidos.\n")
  metricas_sin_asc   <- NULL
  primario_sin_asc   <- NULL
  comparacion_asc    <- NULL
} else {
  idx_sin_asc         <- !datos$ascendido
  datos_sin_asc       <- datos       |> filter(!ascendido)
  datos_largo_sin_asc <- datos_largo |> filter(!ascendido)

  cat(sprintf("\nPartidos excluidos: %d | partidos restantes: %d\n",
              sum(datos$ascendido), nrow(datos_sin_asc)))

  # Métricas sin esos partidos
  metricas_sin_asc <- bind_rows(
    metricas_de("Mercado (pre-cierre)", datos_sin_asc, datos_largo_sin_asc,
                "pi_H", "pi_D", "pi_A", "pi_mercado"),
    metricas_de("Mercado (cierre)",
                datos_sin_asc       |> filter(!is.na(piC_H)),
                datos_largo_sin_asc |> filter(!is.na(pi_mercado_cierre)),
                "piC_H", "piC_D", "piC_A", "pi_mercado_cierre"),
    metricas_de("Modelo", datos_sin_asc, datos_largo_sin_asc,
                "prob_H", "prob_D", "prob_A", "prob_modelo")
  )

  comparacion_metricas <- metricas_globales |>
    select(fuente, bs_completo = brier_score, ll_completo = log_loss) |>
    left_join(
      metricas_sin_asc |> select(fuente, bs_sin_asc = brier_score,
                                 ll_sin_asc = log_loss),
      by = "fuente"
    ) |>
    mutate(dif_bs = bs_sin_asc - bs_completo,
           dif_ll = ll_sin_asc - ll_completo)

  cat("\n--- Métricas globales con y sin los partidos de ascendidos ---\n")
  comparacion_metricas |>
    mutate(across(where(is.numeric), ~ round(., 6))) |>
    print(width = Inf)

  # Diferencia entre modelo y mercado en los partidos con ascendidos y en el resto
  comparacion_asc <- tibble(
    grupo      = c("Con ascendido", "Sin ascendido"),
    partidos   = c(sum(datos$ascendido), sum(!datos$ascendido)),
    bs_mercado = c(mean(scores_individuales$bs_precierre[ datos$ascendido]),
                   mean(scores_individuales$bs_precierre[!datos$ascendido])),
    bs_modelo  = c(mean(scores_individuales$bs_modelo[ datos$ascendido]),
                   mean(scores_individuales$bs_modelo[!datos$ascendido]))
  ) |>
    mutate(brecha_modelo_mercado = bs_modelo - bs_mercado)

  cat("\n--- Diferencia modelo - mercado en esos partidos y en el resto ---\n")
  comparacion_asc |>
    mutate(across(where(is.numeric), ~ round(., 6))) |>
    print(width = Inf)

  # Contraste principal sin esos partidos
  primario_sin_asc <- comparar_scores(
    scores_individuales$bs_modelo[idx_sin_asc],
    scores_individuales$bs_precierre[idx_sin_asc],
    "Modelo", "Pre-cierre", "Brier Score")

  primario_ll_sin_asc <- comparar_scores(
    scores_individuales$ll_modelo[idx_sin_asc],
    scores_individuales$ll_precierre[idx_sin_asc],
    "Modelo", "Pre-cierre", "Log-loss")

  cat("\n--- Contraste principal: muestra completa y sin ascendidos ---\n")
  bind_rows(
    primario          |> mutate(muestra = "Completa"),
    primario_sin_asc  |> mutate(muestra = "Sin ascendidos"),
    primario_ll       |> mutate(muestra = "Completa"),
    primario_ll_sin_asc |> mutate(muestra = "Sin ascendidos")
  ) |>
    select(metrica, muestra, n_pares, dif_media, ic95_inf, ic95_sup, p_t) |>
    mutate(across(where(is.numeric), ~ signif(., 4))) |>
    print(n = Inf, width = Inf)

  # Se compara con el resultado de la muestra completa
  cambia_decision <- (primario$p_t < 0.05) != (primario_sin_asc$p_t < 0.05)
  cambia_signo    <- sign(primario$dif_media) != sign(primario_sin_asc$dif_media)

  cat("\n")
  if (!cambia_decision && !cambia_signo) {
    cat(sprintf("La conclusión no cambia: la diferencia pasa de %+.6f a %+.6f.\n",
                primario$dif_media, primario_sin_asc$dif_media))
  } else {
    cat("La conclusión cambia al sacar los partidos de los ascendidos.\n")
  }

  if (!is.null(comparacion_asc)) {
    brecha_con <- comparacion_asc$brecha_modelo_mercado[1]
    brecha_sin <- comparacion_asc$brecha_modelo_mercado[2]

    # Son pocos partidos, hace falta el error estándar
    dif_asc <- scores_individuales$bs_modelo[datos$ascendido] -
               scores_individuales$bs_precierre[datos$ascendido]
    ee_asc  <- sd(dif_asc) / sqrt(length(dif_asc))

    cat(sprintf("\nDiferencia modelo - mercado: %+.6f en los %d partidos con ascendido\n",
                brecha_con, sum(datos$ascendido)))
    cat(sprintf("   (EE = %.6f, a %.2f errores estándar de cero)\n",
                ee_asc, abs(brecha_con) / ee_asc))
    cat(sprintf("                             %+.6f en los %d restantes\n",
                brecha_sin, sum(!datos$ascendido)))

    if (brecha_sin > 0 && brecha_con > 2 * brecha_sin) {
      cat("\nLa desventaja del modelo está sobre todo en los partidos con ascendidos.\n")
    } else if (brecha_sin > 0 && brecha_con < brecha_sin / 2) {
      cat("\nLa desventaja del modelo no viene de los partidos con ascendidos.\n")

      if (abs(brecha_con) < 2 * ee_asc) {
        cat("Igual son pocos partidos: ahí la diferencia no se distingue de cero.\n")
      }
    } else {
      cat("\nLa desventaja del modelo no se concentra en ninguno de los dos grupos.\n")
    }
  }
}

# 5. Descomposición del Brier Score ----

descomp_mercado <- descomponer_brier(datos_largo,   "pi_mercado")
descomp_cierre  <- descomponer_brier(datos_largo_c, "pi_mercado_cierre")
descomp_modelo  <- descomponer_brier(datos_largo,   "prob_modelo")

descomposicion <- tibble(
  fuente        = c("Mercado (pre-cierre)", "Mercado (cierre)", "Modelo"),
  calibracion   = c(descomp_mercado$REL, descomp_cierre$REL, descomp_modelo$REL),
  resolucion    = c(descomp_mercado$RES, descomp_cierre$RES, descomp_modelo$RES),
  incertidumbre = c(descomp_mercado$UNC, descomp_cierre$UNC, descomp_modelo$UNC),
  bs_reconstruido = c(descomp_mercado$BS_reconstruido,
                      descomp_cierre$BS_reconstruido,
                      descomp_modelo$BS_reconstruido),
  bs_calculado    = c(bs_mercado, bs_cierre, bs_modelo)
)

cat("\n=== Descomposición del Brier Score (Murphy, 1973) ===\n")
descomposicion |>
  mutate(across(where(is.numeric), ~ round(., 6))) |>
  print(width = Inf)

# Piso de ruido de REL. Con unas 38 observaciones por bin, REL da mayor a 0 aunque el
# pronóstico esté perfectamente calibrado. Para ver cuánto es ruido se simulan resultados
# con las probabilidades de cada competidor y se recalcula REL.
rel_simulada <- function(dl, col_prob, n_sim = 200, semilla = 904158) {
  set.seed(semilla)
  base <- dl |>
    transmute(cat = resultado, prob = .data[[col_prob]]) |>
    filter(!is.na(prob))
  vapply(seq_len(n_sim), function(s) {
    sim <- base |> mutate(ocurrio_sim = rbinom(n(), 1, prob))
    descomponer_brier(sim, "prob", col_cat = "cat",
                      col_obs = "ocurrio_sim")$REL
  }, numeric(1))
}

cat("\n--- Piso de ruido de REL (simulación con calibración perfecta) ---\n")
cat("Puede tardar unos segundos...\n")

sim_rel_pre <- rel_simulada(datos_largo,   "pi_mercado")
sim_rel_cie <- rel_simulada(datos_largo_c, "pi_mercado_cierre")
sim_rel_mod <- rel_simulada(datos_largo,   "prob_modelo")

piso_rel <- tibble(
  fuente        = c("Mercado (pre-cierre)", "Mercado (cierre)", "Modelo"),
  REL_observada = c(descomp_mercado$REL, descomp_cierre$REL, descomp_modelo$REL),
  REL_esperada_si_calibrado = c(mean(sim_rel_pre), mean(sim_rel_cie),
                                mean(sim_rel_mod)),
  p95_ruido = c(unname(quantile(sim_rel_pre, 0.95)),
                unname(quantile(sim_rel_cie, 0.95)),
                unname(quantile(sim_rel_mod, 0.95)))
) |>
  mutate(excede_ruido = REL_observada > p95_ruido)

piso_rel |>
  mutate(across(where(is.numeric), ~ round(., 6))) |>
  print(width = Inf)

if (any(piso_rel$excede_ruido)) {
  cat("\nAl menos uno supera el percentil 95 del ruido.\n")
} else {
  cat("\nNinguno supera el percentil 95 del ruido, así que no se distinguen de un\n")
  cat("pronóstico bien calibrado.\n")
}

# Solo se compara RES, porque las diferencias de REL son del orden del ruido
resumen_descomposicion <- tibble(
  componente = "Resolución (RES)",
  direccion  = "mayor",
  mejor      = ganador(descomposicion$resolucion, descomposicion$fuente, "mayor"),
  ventaja_sobre_2do = brecha(descomposicion$resolucion, "mayor")
)

cat("\n--- Mejor competidor en resolución ---\n")
resumen_descomposicion |>
  mutate(ventaja_sobre_2do = round(ventaja_sobre_2do, 6)) |>
  print(width = Inf)

# Control de BS = REL - RES + UNC. No da exacto porque dentro de cada bin se usa la
# probabilidad promedio.
cat("\n--- Diferencia por los bins ---\n")
descomposicion |>
  transmute(
    fuente,
    discrepancia = round(abs(bs_reconstruido - bs_calculado), 6),
    estado = if_else(abs(bs_reconstruido - bs_calculado) > 0.01, "REVISAR", "OK")
  ) |>
  print(width = Inf)

if (any(abs(descomposicion$bs_reconstruido - descomposicion$bs_calculado) > 0.01)) {
  warning("La descomposición difiere del Brier Score en más de 0,01, revisar.")
}

# UNC tiene que ser igual para los tres, salvo que falten cuotas de cierre
if (n_distinct(round(descomposicion$incertidumbre, 10)) > 1) {
  if (n_sin_cierre > 0) {
    cat(sprintf(
      "\nUNC difiere un poco en la serie de cierre (%.6f y %.6f):\n",
      descomposicion$incertidumbre[2], descomposicion$incertidumbre[1]))
    cat(sprintf("se calcula sobre %d partidos en lugar de %d.\n",
                nrow(datos_c), nrow(datos)))
  } else {
    warning("UNC difiere entre competidores sin que falten cuotas, revisar los bins.")
  }
} else {
  cat(sprintf("\nUNC igual para los tres: %.6f\n",
              descomposicion$incertidumbre[1]))
}

cat("\n--- Descomposición por categoría (serie pre-cierre) ---\n")
descomp_mercado$por_categoria |>
  mutate(across(where(is.numeric), ~ round(., 6))) |>
  print()

# 5.1 Descomposición de la diferencia entre competidores ----
# UNC es común, entonces la diferencia de BS es dif_REL - dif_RES. Por los bins no cierra
# justo, así que se informa también el residuo.
descomponer_brecha <- function(nombre_A, nombre_B, fuente_A, fuente_B) {

  comp <- function(f, columna) {
    descomposicion[[columna]][descomposicion$fuente == f]
  }

  d_rel <- comp(fuente_A, "calibracion") - comp(fuente_B, "calibracion")
  d_res <- comp(fuente_A, "resolucion")  - comp(fuente_B, "resolucion")

  # REL suma y RES resta
  aporte_rel <-  d_rel
  aporte_res <- -d_res
  explicado  <- aporte_rel + aporte_res

  # Diferencia observada en la sección 4
  fila_test <- tests_significacion |>
    filter(metrica == "Brier Score",
           competidor_A == nombre_A, competidor_B == nombre_B)

  observado <- fila_test$dif_media

  # Los porcentajes solo se pueden leer si los dos aportes tienen el mismo signo
  mismo_signo <- sign(aporte_rel) == sign(aporte_res)

  tibble(
    comparacion      = paste(nombre_A, "-", nombre_B),
    dif_observada    = observado,
    dif_explicada    = explicado,
    pct_explicado    = explicado / observado * 100,
    residuo_binning  = observado - explicado,
    aporte_rel       = aporte_rel,
    aporte_res       = aporte_res,
    pct_rel          = if (mismo_signo) aporte_rel / explicado * 100 else NA_real_,
    pct_res          = if (mismo_signo) aporte_res / explicado * 100 else NA_real_,
    reparto_legible  = mismo_signo,
    significativo    = fila_test$significativo_05,
    p_valor          = fila_test$p_t
  )
}

brecha_descompuesta <- bind_rows(
  descomponer_brecha("Modelo", "Pre-cierre", "Modelo",           "Mercado (pre-cierre)"),
  descomponer_brecha("Modelo", "Cierre",     "Modelo",           "Mercado (cierre)"),
  descomponer_brecha("Cierre", "Pre-cierre", "Mercado (cierre)", "Mercado (pre-cierre)")
)

cat("\n=== Origen de la diferencia entre competidores ===\n")

cat("\n--- Cuánto explica la descomposición ---\n")
brecha_descompuesta |>
  select(comparacion, dif_observada, dif_explicada, pct_explicado,
         residuo_binning) |>
  mutate(across(where(is.numeric), ~ round(., 6))) |>
  print(width = Inf)

cat("\n--- Reparto entre calibración y resolución ---\n")
brecha_descompuesta |>
  select(comparacion, aporte_rel, aporte_res, pct_rel, pct_res,
         significativo) |>
  mutate(across(where(is.numeric), ~ round(., 4))) |>
  print(width = Inf)

# Se interpreta solo si la diferencia fue significativa en la sección 4
cat("\n--- Lectura ---\n")

for (i in seq_len(nrow(brecha_descompuesta))) {
  f <- brecha_descompuesta[i, ]

  cat(sprintf("\n%s (p = %.4f)\n", f$comparacion, f$p_valor))

  if (!f$significativo) {
    cat("  La diferencia no es significativa, no se interpreta el reparto.\n")
    next
  }

  cat(sprintf("  Diferencia observada: %+.6f | explicada por la descomposición: %+.6f (%.1f%%)\n",
              f$dif_observada, f$dif_explicada, f$pct_explicado))
  cat(sprintf("  Residuo por los bins: %+.6f\n",
              f$residuo_binning))

  if (f$reparto_legible) {
    cat(sprintf("  Calibración (REL): %+.6f  ->  %.1f%% de lo explicado\n",
                f$aporte_rel, f$pct_rel))
    cat(sprintf("  Resolución  (RES): %+.6f  ->  %.1f%% de lo explicado\n",
                f$aporte_res, f$pct_res))

    dominante <- if (abs(f$pct_res) > abs(f$pct_rel)) "resolución" else "calibración"
    cat(sprintf("  Componente dominante: %s\n", dominante))
  } else {
    cat(sprintf("  Calibración (REL): %+.6f\n", f$aporte_rel))
    cat(sprintf("  Resolución  (RES): %+.6f\n", f$aporte_res))
    cat("  Los dos aportes tienen signo opuesto, no se reparte en porcentajes.\n")
  }
}

# 6. Métricas por tipo de resultado ----
# Acá el Brier Score es binario (de 0 a 1), no se compara con el global. El log-loss se
# calcula solo con los partidos en que ocurrió ese resultado.
metricas_por_resultado <- datos_largo |>
  summarise(
    n          = n(),
    ocurrieron = sum(ocurrio),
    bs_mercado = brier_score(pi_mercado,        ocurrio),
    bs_cierre  = brier_score(pi_mercado_cierre, ocurrio),
    bs_modelo  = brier_score(prob_modelo,       ocurrio),
    ll_mercado = log_loss(pi_mercado,        ocurrio),
    ll_cierre  = log_loss(pi_mercado_cierre, ocurrio),
    ll_modelo  = log_loss(prob_modelo,       ocurrio),
    .by = resultado
  ) |>
  mutate(
    resultado = factor(resultado, levels = c("H", "D", "A"))
  ) |>
  arrange(resultado) |>
  mutate(
    # max.col() sobre los valores negados da la columna del mínimo
    mejor_bs = c("Pre-cierre", "Cierre", "Modelo")[
      max.col(-cbind(bs_mercado, bs_cierre, bs_modelo), ties.method = "first")],
    # cierre contra pre-cierre
    dif_cierre_vs_precierre = bs_cierre - bs_mercado,
    # modelo contra pre-cierre
    dif_modelo_vs_precierre = bs_modelo - bs_mercado
  )

cat("\n=== Métricas por tipo de resultado ===\n")

cat("\n--- Brier Score binario por categoría (menor es mejor) ---\n")
metricas_por_resultado |>
  select(resultado, n, ocurrieron, bs_mercado, bs_cierre, bs_modelo, mejor_bs) |>
  mutate(across(where(is.numeric), ~ round(., 6))) |>
  print(width = Inf)

cat("\n--- Log-loss por categoría (solo descriptivo) ---\n")
metricas_por_resultado |>
  select(resultado, ocurrieron, ll_mercado, ll_cierre, ll_modelo) |>
  mutate(across(where(is.numeric), ~ round(., 6))) |>
  print(width = Inf)

cat("\n--- Diferencias (negativo = gana el primero) ---\n")
metricas_por_resultado |>
  select(resultado, dif_cierre_vs_precierre, dif_modelo_vs_precierre) |>
  mutate(across(where(is.numeric), ~ round(., 6))) |>
  print(width = Inf)

# Resumen, solo con el Brier Score
cat("\n--- Mejor Brier Score en cada resultado ---\n")
for (i in seq_len(nrow(metricas_por_resultado))) {
  fila <- metricas_por_resultado[i, ]
  cat(sprintf("  %s: %s\n",
              as.character(fila$resultado), fila$mejor_bs))
}

# 7. Métricas por decil de probabilidad ----
# Los deciles se definen con la probabilidad pre-cierre y son los mismos para los tres.
# El log-loss por decil usa solo las filas donde el resultado ocurrió, entonces favorece
# al que asigna probabilidades más altas aunque esté mal calibrado. Se muestra como
# referencia, pero el ganador se define con el Brier Score.
metricas_por_bin <- datos_largo |>
  mutate(bin = ntile(pi_mercado, 10)) |>
  summarise(
    n              = n(),
    n_ocurrieron   = sum(ocurrio),
    pi_mercado_med = mean(pi_mercado),
    pi_cierre_med  = mean(pi_mercado_cierre, na.rm = TRUE),
    frec_real      = mean(ocurrio),
    bs_mercado     = brier_score(pi_mercado,        ocurrio),
    bs_cierre      = brier_score(pi_mercado_cierre, ocurrio),
    bs_modelo      = brier_score(prob_modelo,       ocurrio),
    ll_mercado     = log_loss(pi_mercado,        ocurrio),
    ll_cierre      = log_loss(pi_mercado_cierre, ocurrio),
    ll_modelo      = log_loss(prob_modelo,       ocurrio),
    .by = bin
  ) |>
  arrange(bin) |>
  mutate(
    mejor_bs = c("Pre-cierre", "Cierre", "Modelo")[
      max.col(-cbind(bs_mercado, bs_cierre, bs_modelo), ties.method = "first")]
  )

cat("\n=== Métricas por decil ===\n")

cat("\n--- Brier Score por decil (menor es mejor) ---\n")
metricas_por_bin |>
  select(bin, n, pi_mercado_med, frec_real,
         bs_mercado, bs_cierre, bs_modelo, mejor_bs) |>
  mutate(across(where(is.numeric), ~ round(., 6))) |>
  print(n = 10, width = Inf)

cat("\n--- Log-loss por decil (solo descriptivo) ---\n")
metricas_por_bin |>
  select(bin, n, n_ocurrieron, ll_mercado, ll_cierre, ll_modelo) |>
  mutate(across(where(is.numeric), ~ round(., 6))) |>
  print(n = 10, width = Inf)

# Probabilidad media asignada contra frecuencia observada en cada decil
cat("\n--- Probabilidad media asignada y frecuencia observada, por decil ---\n")
datos_largo |>
  mutate(bin = ntile(pi_mercado, 10)) |>
  summarise(
    frec_real     = mean(ocurrio),
    media_mercado = mean(pi_mercado),
    media_modelo  = mean(prob_modelo),
    .by = bin
  ) |>
  arrange(bin) |>
  mutate(sesgo_mercado = media_mercado - frec_real,
         sesgo_modelo  = media_modelo  - frec_real,
         across(where(is.numeric), ~ round(., 4))) |>
  print(n = 10, width = Inf)

# Deciles ganados según el Brier Score
cat("\n--- Deciles ganados según el Brier Score ---\n")
metricas_por_bin |>
  count(competidor = mejor_bs, name = "deciles") |>
  arrange(desc(deciles)) |>
  print(width = Inf)

# Diferencia entre pre-cierre y cierre por decil
cat("\n--- Diferencia entre las dos series por decil ---\n")
metricas_por_bin |>
  transmute(
    bin,
    pi_mercado_med  = round(pi_mercado_med, 4),
    pi_cierre_med   = round(pi_cierre_med, 4),
    dif_pi          = round(pi_cierre_med - pi_mercado_med, 4),
    dif_bs          = round(bs_cierre - bs_mercado, 6)
  ) |>
  print(n = 10, width = Inf)

cat("\n(dif_bs negativo: la serie de cierre es mejor en ese decil)\n")

# 8. Gráfico: Brier Score por decil ----

metricas_por_bin |>
  select(bin, bs_mercado, bs_cierre, bs_modelo) |>
  pivot_longer(cols = c(bs_mercado, bs_cierre, bs_modelo),
               names_to = "fuente", values_to = "brier") |>
  mutate(fuente = case_when(
    fuente == "bs_mercado" ~ "Mercado (pre-cierre)",
    fuente == "bs_cierre"  ~ "Mercado (cierre)",
    TRUE                   ~ "Modelo Maher"
  )) |>
  ggplot(aes(x = factor(bin), y = brier, color = fuente, group = fuente)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 3) +
  scale_color_manual(values = etiquetas_series) +
  labs(
    title    = "Brier Score por decil de probabilidad",
    subtitle = "Menor es mejor | Deciles definidos sobre la serie pre-cierre | Premier League 2024/25",
    x        = "Decil de probabilidad implícita (1 = longshots, 10 = favoritos)",
    y        = "Brier Score",
    color    = NULL
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

# 9. Gráfico: log-loss por decil ----

metricas_por_bin |>
  select(bin, ll_mercado, ll_cierre, ll_modelo) |>
  pivot_longer(cols = c(ll_mercado, ll_cierre, ll_modelo),
               names_to = "fuente", values_to = "logloss") |>
  mutate(fuente = case_when(
    fuente == "ll_mercado" ~ "Mercado (pre-cierre)",
    fuente == "ll_cierre"  ~ "Mercado (cierre)",
    TRUE                   ~ "Modelo Maher"
  )) |>
  ggplot(aes(x = factor(bin), y = logloss, color = fuente, group = fuente)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 3) +
  scale_color_manual(values = etiquetas_series) +
  labs(
    title    = "Log-loss condicional por decil de probabilidad",
    subtitle = paste0(
      "Premier League 2024/25 | Calculado solo sobre los resultados que ocurrieron\n",
      "Es descriptivo, no sirve para comparar competidores"),
    x        = "Decil de probabilidad implícita (1 = longshots, 10 = favoritos)",
    y        = "Log-loss condicional",
    color    = NULL
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

# 10. Gráfico: descomposición del Brier Score ----
# UNC no se grafica porque es igual para los tres
tibble(
  componente = factor(
    rep(c("Calibración (REL)", "Resolución (RES)"), 3),
    levels = c("Calibración (REL)", "Resolución (RES)")
  ),
  fuente = c(rep("Mercado (pre-cierre)", 2),
             rep("Mercado (cierre)",     2),
             rep("Modelo Maher",         2)),
  valor  = c(
    descomp_mercado$REL, descomp_mercado$RES,
    descomp_cierre$REL,  descomp_cierre$RES,
    descomp_modelo$REL,  descomp_modelo$RES
  )
) |>
  ggplot(aes(x = componente, y = valor, fill = fuente)) +
  geom_col(position = "dodge", alpha = 0.85) +
  geom_text(aes(label = round(valor, 5)),
            position = position_dodge(width = 0.9),
            vjust = -0.4, size = 2.9) +
  scale_fill_manual(values = etiquetas_series) +
  labs(
    title    = "Descomposición del Brier Score (Murphy, 1973)",
    subtitle = sprintf(
      "REL: menor es mejor (calibración) | RES: mayor es mejor (discriminación)\nIncertidumbre (UNC = %.4f) excluida por ser idéntica para los tres predictores",
      descomp_mercado$UNC
    ),
    x        = NULL,
    y        = "Valor",
    fill     = NULL
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

# 11. Gráfico: Brier Score por tipo de resultado ----

metricas_por_resultado |>
  select(resultado, bs_mercado, bs_cierre, bs_modelo) |>
  pivot_longer(cols = c(bs_mercado, bs_cierre, bs_modelo),
               names_to = "fuente", values_to = "brier") |>
  mutate(
    fuente = case_when(
      fuente == "bs_mercado" ~ "Mercado (pre-cierre)",
      fuente == "bs_cierre"  ~ "Mercado (cierre)",
      TRUE                   ~ "Modelo Maher"
    ),
    resultado = factor(resultado, levels = c("H", "D", "A"),
                       labels = c("Local (H)", "Empate (D)", "Visitante (A)"))
  ) |>
  ggplot(aes(x = resultado, y = brier, fill = fuente)) +
  geom_col(position = "dodge", alpha = 0.85) +
  scale_fill_manual(values = etiquetas_series) +
  labs(
    title    = "Brier Score por tipo de resultado",
    subtitle = "Menor es mejor | Premier League 2024/25",
    x        = NULL,
    y        = "Brier Score",
    fill     = NULL
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

# 11.b Gráfico: diferencias con su intervalo de confianza ----
# Solo Brier Score, el log-loss está en otra escala
tests_significacion |>
  filter(metrica == "Brier Score") |>
  mutate(
    # orden de las comparaciones en el eje
    orden = case_when(
      competidor_A == "Modelo" & competidor_B == "Pre-cierre" ~ 1,
      competidor_A == "Modelo" & competidor_B == "Cierre"     ~ 2,
      TRUE                                                     ~ 3
    ),
    comparacion = fct_reorder(comparacion, -orden)
  ) |>
  ggplot(aes(x = dif_media, y = comparacion)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  # geom_errorbarh() quedó obsoleta en ggplot2 4.0
  geom_errorbar(aes(xmin = ic95_inf, xmax = ic95_sup),
                orientation = "y",
                width = 0.15, linewidth = 0.7, color = "#2c3e50") +
  geom_point(aes(color = significativo_05), size = 3.5) +
  scale_color_manual(values = c("TRUE" = "#c0392b", "FALSE" = "#7f8c8d"),
                     labels = c("TRUE" = "p < 0,05", "FALSE" = "p ≥ 0,05")) +
  labs(
    title    = "Diferencias en Brier Score con intervalo de confianza del 95%",
    subtitle = paste0("Contrastes pareados sobre los ", nrow(datos),
                      " partidos de validación 2024/25\n",
                      "Diferencia negativa = el primer competidor predice mejor"),
    x        = "Diferencia media en Brier Score",
    y        = NULL,
    color    = NULL
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

# 12. Tabla resumen final ----

cat("\n=== Tabla resumen ===\n")
cat(sprintf("%-28s %14s %14s %14s\n",
            "", "Merc. pre-cierre", "Merc. cierre", "Modelo"))
cat(sprintf("%-28s %14.6f %14.6f %14.6f\n", "Brier Score global",
            bs_mercado, bs_cierre, bs_modelo))
cat("  Brier Score:  menor es mejor (fórmula clásica, rango [0,2])\n")
cat(sprintf("%-28s %14.4f %14.4f %14.4f\n", "Brier Skill Score",
            bss_mercado, bss_cierre, bss_modelo))
cat("  Skill Score:  mayor es mejor (mejora relativa sobre la climatología)\n")
cat(sprintf("%-28s %14.6f %14.6f %14.6f\n", "Log-loss global",
            ll_mercado, ll_cierre, ll_modelo))
cat("  Log-loss:     menor es mejor (entropía cruzada categórica)\n")
cat(sprintf("%-28s %14.6f %14.6f %14.6f\n", "Calibración BS (REL)",
            descomp_mercado$REL, descomp_cierre$REL, descomp_modelo$REL))
cat("  REL:          menor es mejor (menos sesgo de calibración)\n")
cat(sprintf("%-28s %14.6f %14.6f %14.6f\n", "Resolución BS (RES)",
            descomp_mercado$RES, descomp_cierre$RES, descomp_modelo$RES))
cat("  RES:          mayor es mejor (más capacidad de discriminación)\n")
cat(sprintf("%-28s %14.6f %14.6f %14.6f\n", "Incertidumbre (UNC)",
            descomp_mercado$UNC, descomp_cierre$UNC, descomp_modelo$UNC))
cat("  UNC:          fija para los tres (dificultad intrínseca del problema)\n")
cat(sprintf("\nN: pre-cierre y modelo = %d partidos | cierre = %d partidos\n",
            nrow(datos), nrow(datos_c)))

cat("\n--- Contraste principal (sección 4) ---\n")
cat(sprintf("Modelo - Mercado pre-cierre en Brier Score: %+.6f\n",
            primario$dif_media))
cat(sprintf("IC 95%% [%+.6f ; %+.6f] | p = %.4f | Wilcoxon p = %.4f\n",
            primario$ic95_inf, primario$ic95_sup,
            primario$p_t, primario$p_wilcoxon))
cat(sprintf("d = %.3f | el modelo predice mejor\n",
            primario$d_cohen))
cat(sprintf("en el %.1f%% de los partidos\n", primario$prop_gana_A * 100))
cat(sprintf("Mejor: %s\n", primario$mejor))

cat("\n--- Sin los ascendidos (sección 4.6) ---\n")
if (!is.null(primario_sin_asc)) {
  cat(sprintf("Excluyendo %d partidos de ascendidos (n = %d): diferencia %+.6f, p = %.4f\n",
              sum(datos$ascendido), primario_sin_asc$n_pares,
              primario_sin_asc$dif_media, primario_sin_asc$p_t))
  cat(sprintf("Muestra completa (n = %d):                     diferencia %+.6f, p = %.4f\n",
              primario$n_pares, primario$dif_media, primario$p_t))
} else {
  cat("No hay partidos de ascendidos.\n")
}

cat("\n--- Calibración y piso de ruido (sección 5) ---\n")
piso_rel |>
  mutate(across(where(is.numeric), ~ round(., 6))) |>
  print(width = Inf)
if (!any(piso_rel$excede_ruido)) {
  cat("Ninguno supera el piso de ruido.\n")
}

cat("\n--- Origen de la diferencia (sección 5.1) ---\n")
brecha_primaria <- brecha_descompuesta |>
  filter(comparacion == paste("Modelo", "-", "Pre-cierre"))

cat(sprintf("La descomposición explica el %.1f%% de la diferencia observada.\n",
            brecha_primaria$pct_explicado))
if (isTRUE(brecha_primaria$reparto_legible)) {
  cat(sprintf("De esa parte: %.1f%% resolución | %.1f%% calibración\n",
              brecha_primaria$pct_res, brecha_primaria$pct_rel))
}

# 13. Guardar ----

saveRDS(
  list(
    metricas_globales = tibble(
      fuente      = c("Mercado (pre-cierre)", "Mercado (cierre)", "Modelo"),
      n           = c(nrow(datos), nrow(datos_c), nrow(datos)),
      brier_score = c(bs_mercado,  bs_cierre,  bs_modelo),
      brier_skill = c(bss_mercado, bss_cierre, bss_modelo),
      log_loss    = c(ll_mercado,  ll_cierre,  ll_modelo)
    ),
    descomposicion = tibble(
      fuente        = c("Mercado (pre-cierre)", "Mercado (cierre)", "Modelo"),
      calibracion   = c(descomp_mercado$REL, descomp_cierre$REL, descomp_modelo$REL),
      resolucion    = c(descomp_mercado$RES, descomp_cierre$RES, descomp_modelo$RES),
      incertidumbre = c(descomp_mercado$UNC, descomp_cierre$UNC, descomp_modelo$UNC)
    ),
    metricas_por_resultado = metricas_por_resultado,
    metricas_por_bin       = metricas_por_bin,
    bs_referencia          = bs_ref,
    n_sin_cierre           = n_sin_cierre,

    # contrastes
    tests_significacion    = tests_significacion,
    contraste_primario     = primario,
    scores_individuales    = scores_individuales,
    brecha_descompuesta    = brecha_descompuesta,

    # robustez
    piso_ruido_rel         = piso_rel,
    sesgo_medio_categoria  = sesgo_medio,
    metricas_sin_ascendidos    = metricas_sin_asc,
    contraste_primario_sin_asc = primario_sin_asc,
    brecha_ascendidos          = comparacion_asc,
    equipos_nuevos             = equipos_nuevos
  ),
  "resultados_calibracion.rds"
)

cat("\nGuardado: resultados_calibracion.rds\n")
