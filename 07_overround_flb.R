# Tesina - Agustín Valente (904158)
# Tarificación bajo incertidumbre en apuestas deportivas
#
# Script 07: overround y favourite-longshot bias (FLB)
# Usa: datos_mercado.rds (script 01) y resultados_modelo_final.rds (script 06)
#
# Todo se calcula para las dos series de Bet365: pre-cierre, que es la principal, y
# cierre, como robustez. El análisis del mercado usa las cuatro temporadas porque no
# depende del modelo. Al final se arma el objeto de la 24/25 para los scripts 08 y 09.
#
# Las probabilidades implícitas se normalizan de forma proporcional. No se
# aplica el ajuste de Shin (1993), que haría todavía más difícil detectar el sesgo.
#
# Tarda 1 o 2 minutos por la simulación de potencia (7.4).

library(tidyverse)

# 1. Cargar datos ----
# datos_mercado tiene las cuatro temporadas, modelo los 380 partidos de la 24/25
datos_mercado <- readRDS("datos_mercado.rds")
modelo        <- readRDS("resultados_modelo_final.rds")

datos_validacion <- modelo$resultados_fin

# Si las cuotas de cierre no llegaron hasta acá se recuperan de datos_mercado
if (!all(c("b365ch", "b365cd", "b365ca") %in% names(datos_validacion))) {
  cat("Se recuperan las cuotas de cierre de datos_mercado.\n")
  datos_validacion <- datos_validacion |>
    left_join(
      datos_mercado |>
        select(date, home_team, away_team, b365ch, b365cd, b365ca),
      by = c("date", "home_team", "away_team")
    )
  stopifnot(nrow(datos_validacion) == nrow(modelo$resultados_fin))
}

cat("=== Datos ===\n")
cat("Análisis de mercado (4 temporadas):", nrow(datos_mercado), "partidos\n")
cat("Validación 24/25 (modelo):         ", nrow(datos_validacion), "partidos\n")

# Cobertura de las cuotas de cierre
n_sin_cierre <- sum(is.na(datos_mercado$b365ch) |
                    is.na(datos_mercado$b365cd) |
                    is.na(datos_mercado$b365ca))
cat("Partidos sin cuota de cierre:      ", n_sin_cierre,
    sprintf("(%.2f%%)\n", n_sin_cierre / nrow(datos_mercado) * 100))

# 2. Overround y probabilidades implícitas normalizadas ----
# La suma de 1/cuota de los tres resultados da más de 1 y el excedente es el overround,
# o sea el margen de la casa. Es equivalente al recargo de una prima de seguros.
# Para sacarlo se divide cada probabilidad por esa suma.
#   pi_H,  pi_D,  pi_A    pre-cierre
#   piC_H, piC_D, piC_A   cierre
agregar_probabilidades <- function(df) {
  df |>
    mutate(
      # pre-cierre
      pi_H_cruda = 1 / b365h,
      pi_D_cruda = 1 / b365d,
      pi_A_cruda = 1 / b365a,
      suma_pi    = pi_H_cruda + pi_D_cruda + pi_A_cruda,
      overround  = suma_pi - 1,
      pi_H       = pi_H_cruda / suma_pi,
      pi_D       = pi_D_cruda / suma_pi,
      pi_A       = pi_A_cruda / suma_pi,

      # cierre
      piC_H_cruda = 1 / b365ch,
      piC_D_cruda = 1 / b365cd,
      piC_A_cruda = 1 / b365ca,
      suma_piC    = piC_H_cruda + piC_D_cruda + piC_A_cruda,
      overround_c = suma_piC - 1,
      piC_H       = piC_H_cruda / suma_piC,
      piC_D       = piC_D_cruda / suma_piC,
      piC_A       = piC_A_cruda / suma_piC
    )
}

datos_mercado    <- agregar_probabilidades(datos_mercado)
datos_validacion <- agregar_probabilidades(datos_validacion)

# Las probabilidades normalizadas tienen que sumar 1
cat("\nSuma de probabilidades normalizadas (debe ser 1):\n")
datos_mercado |>
  summarise(
    pre_cierre_min = min(round(pi_H + pi_D + pi_A, 6)),
    pre_cierre_max = max(round(pi_H + pi_D + pi_A, 6)),
    cierre_min     = min(round(piC_H + piC_D + piC_A, 6), na.rm = TRUE),
    cierre_max     = max(round(piC_H + piC_D + piC_A, 6), na.rm = TRUE)
  ) |>
  print()

# 3. Overround: descriptivos por serie y por temporada ----

resumen_overround <- function(x, etiqueta) {
  x <- x[!is.na(x)]
  tibble(
    serie   = etiqueta,
    n       = length(x),
    media   = mean(x)   * 100,
    mediana = median(x) * 100,
    desvio  = sd(x)     * 100,
    minimo  = min(x)    * 100,
    maximo  = max(x)    * 100
  )
}

overround_global <- bind_rows(
  resumen_overround(datos_mercado$overround,   "Pre-cierre"),
  resumen_overround(datos_mercado$overround_c, "Cierre")
) |>
  mutate(across(where(is.numeric), ~ round(., 3)))

cat("\n=== Overround global (4 temporadas, en %) ===\n")
print(overround_global)

overround_temporada <- datos_mercado |>
  summarise(
    n              = n(),
    pre_cierre     = round(mean(overround,   na.rm = TRUE) * 100, 3),
    cierre         = round(mean(overround_c, na.rm = TRUE) * 100, 3),
    .by = temporada
  ) |>
  mutate(diferencia = round(cierre - pre_cierre, 3)) |>
  arrange(temporada)

cat("\n=== Overround medio por temporada (en %) ===\n")
print(overround_temporada)

# 3.1 Valores extremos del overround ----
# Un overround muy alto suele ser un error de carga de la fuente. No cambia el análisis
# de FLB porque las probabilidades se normalizan, pero sí los descriptivos y el test
# pareado de la sección 4.
cat("\n=== Valores extremos del overround ===\n")

umbral_or <- 0.10   # por encima de 10% no es creíble

extremos <- datos_mercado |>
  mutate(
    or_pre = overround   * 100,
    or_cie = overround_c * 100,
    dif_or = (overround_c - overround) * 100
  ) |>
  filter(or_pre > umbral_or * 100 | or_cie > umbral_or * 100 | abs(dif_or) > 3) |>
  select(temporada, date, home_team, away_team,
         b365h, b365d, b365a, or_pre,
         b365ch, b365cd, b365ca, or_cie, dif_or) |>
  arrange(desc(or_pre))

cat(sprintf("\n--- Partidos con overround > %.0f%% en alguna serie, o diferencia > 3 pp ---\n",
            umbral_or * 100))

if (nrow(extremos) == 0) {
  cat("Ninguno.\n")
} else {
  extremos |>
    mutate(across(where(is.numeric), ~ round(., 3))) |>
    print(n = Inf, width = Inf)
  cat("\nRevisar estas cuotas en football-data.co.uk, puede ser un error de carga.\n")
}

# Descriptivos con y sin los extremos
cat("\n--- Descriptivos del overround con y sin valores extremos ---\n")
bind_rows(
  overround_global |> mutate(version = "Muestra completa"),
  bind_rows(
    resumen_overround(
      datos_mercado$overround[datos_mercado$overround < umbral_or], "Pre-cierre"),
    resumen_overround(
      datos_mercado$overround_c[datos_mercado$overround_c < umbral_or], "Cierre")
  ) |>
    mutate(across(where(is.numeric), ~ round(., 3)), version = "Sin extremos")
) |>
  select(version, serie, n, media, mediana, desvio, minimo, maximo) |>
  arrange(serie, version) |>
  print(width = Inf)

# 4. Comparación entre pre-cierre y cierre ----
# 4.1 Tests pareados con la muestra completa
# Son los mismos partidos en las dos series, por eso el test es pareado. Se hacen el t
# y el de Wilcoxon, que es mucho menos sensible a valores extremos.
pareado <- datos_mercado |>
  filter(!is.na(overround), !is.na(overround_c)) |>
  mutate(dif = overround_c - overround)

cat("\n=== Comparación pareada: cierre - pre-cierre ===\n")
cat("Partidos con ambas series:", nrow(pareado), "\n")
cat(sprintf("Diferencia media:   %+.4f pp\n", mean(pareado$dif) * 100))
cat(sprintf("Diferencia mediana: %+.4f pp\n", median(pareado$dif) * 100))
cat(sprintf("Desvío de la dif.:   %.4f pp\n", sd(pareado$dif) * 100))

t_pareado <- t.test(pareado$overround_c, pareado$overround, paired = TRUE)
w_pareado <- wilcox.test(pareado$overround_c, pareado$overround,
                         paired = TRUE, exact = FALSE)

cat("\n--- Test t pareado ---\n")
cat(sprintf("  t = %.4f | gl = %d | p = %.6f\n",
            t_pareado$statistic, t_pareado$parameter, t_pareado$p.value))
cat(sprintf("  IC 95%% de la diferencia media: [%+.4f ; %+.4f] pp\n",
            t_pareado$conf.int[1] * 100, t_pareado$conf.int[2] * 100))

cat("\n--- Test de Wilcoxon pareado ---\n")
cat(sprintf("  V = %.0f | p = %.6f\n", w_pareado$statistic, w_pareado$p.value))

cat("\nDiferencia negativa: el margen baja hacia el cierre\n")

# Por temporada
pareado_temporada <- pareado |>
  summarise(
    n       = n(),
    dif_pp  = round(mean(dif) * 100, 4),
    p_valor = round(t.test(overround_c, overround, paired = TRUE)$p.value, 6),
    .by = temporada
  ) |>
  arrange(temporada)

# 4.2 Desagregación por temporada ----
cat("\n--- Comparación pareada por temporada ---\n")
print(pareado_temporada)

# 4.3 Test pareado sin los valores extremos ----

pareado_robusto <- pareado |>
  filter(overround < umbral_or, overround_c < umbral_or)

n_excluidos  <- nrow(pareado) - nrow(pareado_robusto)
hay_extremos <- n_excluidos > 0

cat(sprintf("\n--- Test pareado excluyendo %d partido(s) con overround > %.0f%% ---\n",
            n_excluidos, umbral_or * 100))

if (hay_extremos) {
  t_rob <- t.test(pareado_robusto$overround_c, pareado_robusto$overround,
                  paired = TRUE)
  w_rob <- wilcox.test(pareado_robusto$overround_c, pareado_robusto$overround,
                       paired = TRUE, exact = FALSE)

  comparacion_robustez <- tibble(
    version    = c("Muestra completa", "Sin valores extremos"),
    n          = c(nrow(pareado), nrow(pareado_robusto)),
    dif_pp     = c(mean(pareado$dif), mean(pareado_robusto$dif)) * 100,
    sd_pp      = c(sd(pareado$dif),   sd(pareado_robusto$dif))   * 100,
    t          = c(t_pareado$statistic, t_rob$statistic),
    p_t        = c(t_pareado$p.value,   t_rob$p.value),
    p_wilcoxon = c(w_pareado$p.value,   w_rob$p.value)
  )

  comparacion_robustez |>
    mutate(across(where(is.numeric), ~ round(., 5))) |>
    print(width = Inf)

  cambia_conclusion <- (t_pareado$p.value < 0.05) != (t_rob$p.value < 0.05)

  if (cambia_conclusion) {
    cat("\nLa conclusión del test t cambia al sacar los extremos.\n")
  } else {
    cat("\nLa conclusión del test t no cambia al sacar los extremos.\n")
  }
} else {
  cambia_conclusion <- FALSE
  cat("No hay partidos por encima del umbral.\n")
}

# 4.4 Test pareado sin la 2021/22 ----
# Por temporada solo da significativa la 2021/22, así que se repite el test sin ella
# para ver si el resultado general depende de una sola temporada.
cat("\n--- Test pareado sin la 2021/22 ---\n")

pareado_sin_2122 <- pareado_robusto |> filter(temporada != "2021/22")

t_sin <- t.test(pareado_sin_2122$overround_c, pareado_sin_2122$overround,
                paired = TRUE)
w_sin <- wilcox.test(pareado_sin_2122$overround_c, pareado_sin_2122$overround,
                     paired = TRUE, exact = FALSE)

robustez_temporal <- tibble(
  version    = c("Sin extremos (4 temporadas)",
                 "Sin extremos y sin 2021/22"),
  n          = c(nrow(pareado_robusto), nrow(pareado_sin_2122)),
  dif_pp     = c(mean(pareado_robusto$dif), mean(pareado_sin_2122$dif)) * 100,
  t          = c(t_rob$statistic, t_sin$statistic),
  p_t        = c(t_rob$p.value,   t_sin$p.value),
  p_wilcoxon = c(w_rob$p.value,   w_sin$p.value)
)

robustez_temporal |>
  mutate(across(where(is.numeric), ~ round(., 5))) |>
  print(width = Inf)

efecto_sobrevive <- t_sin$p.value < 0.05 && w_sin$p.value < 0.05
efecto_desaparece <- t_sin$p.value >= 0.05 && w_sin$p.value >= 0.05

if (efecto_desaparece) {
  cat("\nSin la 2021/22 el efecto desaparece en los dos tests.\n")
} else if (efecto_sobrevive) {
  cat("\nSin la 2021/22 el efecto se mantiene en los dos tests.\n")
} else {
  cat("\nSin la 2021/22 los dos tests no coinciden.\n")
}

# 4.5 Conclusión de la comparación pareada ----

dif_media_pp   <- mean(pareado$dif) * 100
dif_mediana_pp <- median(pareado$dif) * 100
or_medio_pre   <- mean(pareado$overround) * 100
dif_relativa   <- dif_media_pp / or_medio_pre * 100
sig_t          <- t_pareado$p.value < 0.05
sig_w          <- w_pareado$p.value < 0.05
coinciden      <- sig_t == sig_w

cat("\n=== Resumen de la comparación ===\n")

direccion <- if (dif_media_pp < 0) "baja" else "sube"
cat(sprintf("El margen %s hacia el cierre: %+.4f pp de media (%+.4f pp de\n",
            direccion, dif_media_pp, dif_mediana_pp))
cat(sprintf("mediana) sobre un overround pre-cierre de %.4f%%, es decir un\n",
            or_medio_pre))
cat(sprintf("cambio relativo del %+.2f%%.\n", dif_relativa))

if (coinciden) {
  if (sig_t) {
    cat(sprintf("\nAmbos tests rechazan la igualdad de márgenes (t: p = %.6f; Wilcoxon: p = %.6f).\n",
                t_pareado$p.value, w_pareado$p.value))
  } else {
    cat(sprintf("\nNingún test rechaza la igualdad de márgenes (t: p = %.6f; Wilcoxon: p = %.6f).\n",
                t_pareado$p.value, w_pareado$p.value))
  }
} else {
  cat(sprintf("\nLos tests discrepan (t: p = %.6f; Wilcoxon: p = %.6f).\n",
              t_pareado$p.value, w_pareado$p.value))
  if (hay_extremos && cambia_conclusion) {
    cat("La diferencia se explica por los valores extremos (sección 4.3).\n")
  } else {
    cat("Se toma el de Wilcoxon, porque las diferencias son asimétricas.\n")
  }
}

cat(sprintf("\nIC 95%% de la diferencia media: [%+.4f ; %+.4f] pp.\n",
            t_pareado$conf.int[1] * 100, t_pareado$conf.int[2] * 100))
if (t_pareado$conf.int[1] * 100 > 0 || t_pareado$conf.int[2] * 100 < 0) {
  cat("El intervalo no contiene el cero.\n")
} else {
  cat("El intervalo contiene el cero.\n")
}

# Si los dos tests no coinciden se usa el de Wilcoxon, y la dirección se lee por la
# mediana.
cat("\n--- Lectura ---\n")

algun_test_rechaza <- sig_t || sig_w
ambos_rechazan     <- sig_t && sig_w

if (!algun_test_rechaza) {
  cat("El margen no cambia entre los dos momentos, funciona como un recargo fijo.\n")
} else {
  referencia <- if (ambos_rechazan) dif_media_pp else dif_mediana_pp
  etiqueta   <- if (ambos_rechazan) "media" else "mediana"

  if (!ambos_rechazan) {
    cat(sprintf("Solo rechaza el de Wilcoxon, se usa la %s (%+.4f pp).\n",
                etiqueta, referencia))
  }

  # Primero se ve si el efecto se mantiene sin la 2021/22 y después la dirección
  dif_2122 <- pareado_temporada$dif_pp[pareado_temporada$temporada == "2021/22"]
  if (efecto_desaparece) {
    alcance <- "en la temporada 2021/22"
  } else {
    alcance <- "en el período 2021-2025"
  }

  if (efecto_desaparece) {
    cat(sprintf("El efecto viene de la 2021/22 (%+.4f pp), sin esa temporada desaparece.\n",
                dif_2122))
  }

  if (referencia < 0) {
    cat(sprintf("El margen baja hacia el cierre %s, consistente con un recargo por\n", alcance))
    cat("incertidumbre que se achica cuando se acerca el partido.\n")
  } else {
    cat(sprintf("El margen sube hacia el cierre %s. No se comporta como un recargo\n", alcance))
    cat("por incertidumbre, que debería bajar cuando se acerca el partido.\n")
    cat(sprintf("El cambio es chico: %+.4f pp sobre un margen de %.2f%% (%+.2f%% relativo).\n",
                referencia, or_medio_pre, referencia / or_medio_pre * 100))
  }
}

# Estabilidad entre temporadas
signos <- sign(pareado_temporada$dif_pp)
cat("\n--- Estabilidad entre temporadas ---\n")
if (length(unique(signos)) == 1) {
  cat("El signo es el mismo en las cuatro temporadas.\n")
} else {
  cat("El signo no es el mismo en todas las temporadas.\n")
}
print(pareado_temporada)

temporadas_sig <- sum(pareado_temporada$p_valor < 0.05)
cat(sprintf("\nTemporadas con diferencia significativa: %d de %d.\n",
            temporadas_sig, nrow(pareado_temporada)))

# 5. Gráficos del overround ----

# Distribución del overround en las dos series
g_overround_dist <- datos_mercado |>
  select(overround, overround_c) |>
  pivot_longer(everything(), names_to = "serie", values_to = "valor") |>
  filter(!is.na(valor)) |>
  mutate(serie = if_else(serie == "overround",
                         "Pre-cierre (B365H/D/A)",
                         "Cierre (B365CH/CD/CA)")) |>
  ggplot(aes(x = valor * 100, fill = serie)) +
  geom_histogram(binwidth = 0.2, color = "white", alpha = 0.75,
                 position = "identity") +
  facet_wrap(~serie, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = c("Pre-cierre (B365H/D/A)"   = "#2c3e50",
                               "Cierre (B365CH/CD/CA)"    = "#16a085")) +
  labs(
    title    = "Distribución del overround - Bet365",
    subtitle = sprintf("Premier League 2021/22–2024/25 | N = %d partidos",
                       nrow(datos_mercado)),
    x        = "Overround (%)",
    y        = "Frecuencia",
    fill     = NULL
  ) +
  theme_minimal() +
  theme(legend.position = "none")

print(g_overround_dist)

# Overround medio por temporada
g_overround_temp <- overround_temporada |>
  select(temporada, pre_cierre, cierre) |>
  pivot_longer(cols = c(pre_cierre, cierre),
               names_to = "serie", values_to = "overround") |>
  mutate(serie = if_else(serie == "pre_cierre", "Pre-cierre", "Cierre")) |>
  ggplot(aes(x = temporada, y = overround, color = serie, group = serie)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 3.5) +
  scale_color_manual(values = c("Pre-cierre" = "#2c3e50",
                                "Cierre"     = "#16a085")) +
  labs(
    title    = "Evolución del overround medio por temporada",
    subtitle = "Bet365 - Premier League",
    x        = NULL,
    y        = "Overround medio (%)",
    color    = NULL
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

print(g_overround_temp)

# Overround según la probabilidad del favorito, para ver si el margen es parejo
g_overround_fav <- datos_mercado |>
  mutate(
    pi_max      = pmax(pi_H, pi_A),   # sin el empate, que distorsiona el eje
    bin_mercado = ntile(pi_max, 10)
  ) |>
  summarise(
    pi_max_med       = mean(pi_max),
    overround_med    = mean(overround,   na.rm = TRUE) * 100,
    overround_c_med  = mean(overround_c, na.rm = TRUE) * 100,
    .by = bin_mercado
  ) |>
  pivot_longer(cols = c(overround_med, overround_c_med),
               names_to = "serie", values_to = "overround") |>
  mutate(serie = if_else(serie == "overround_med", "Pre-cierre", "Cierre")) |>
  ggplot(aes(x = pi_max_med * 100, y = overround, color = serie)) +
  geom_point(size = 3.5) +
  geom_smooth(method = "loess", se = FALSE, linewidth = 0.8, formula = y ~ x) +
  scale_color_manual(values = c("Pre-cierre" = "#2c3e50",
                                "Cierre"     = "#16a085")) +
  labs(
    title    = "Overround según la probabilidad del favorito",
    subtitle = "Cada punto es un decil de partidos | Premier League 2021/22–2024/25",
    x        = "Probabilidad implícita del favorito (promedio del decil, %)",
    y        = "Overround promedio (%)",
    color    = NULL
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

print(g_overround_fav)

# 6. Formato largo ----
# Una fila por resultado posible (H, D, A), tres por partido. Como las tres filas de un
# partido no son independientes, se usa para gráficos y tablas; los tests van en la 7.
mercado_largo <- datos_mercado |>
  select(temporada, date, home_team, away_team, ftr,
         pi_H, pi_D, pi_A,
         piC_H, piC_D, piC_A,
         cuota_H  = b365h,  cuota_D  = b365d,  cuota_A  = b365a,
         cuotaC_H = b365ch, cuotaC_D = b365cd, cuotaC_A = b365ca) |>
  pivot_longer(
    cols      = c(pi_H, pi_D, pi_A, piC_H, piC_D, piC_A,
                  cuota_H, cuota_D, cuota_A, cuotaC_H, cuotaC_D, cuotaC_A),
    names_to  = c(".value", "resultado"),
    names_sep = "_"
  ) |>
  rename(
    pi_precierre    = pi,
    pi_cierre       = piC,
    cuota_precierre = cuota,
    cuota_cierre    = cuotaC
  ) |>
  mutate(ocurrio = as.integer(ftr == resultado))

cat("\n=== Formato largo ===\n")
cat("Filas:", nrow(mercado_largo), "=", nrow(datos_mercado), "partidos x 3 resultados\n")
cat("\nDistribución de resultados observados:\n")
mercado_largo |>
  summarise(n = n(), ocurrencias = sum(ocurrio),
            frecuencia = round(mean(ocurrio), 4), .by = resultado) |>
  print()

# 7. Test de FLB: regresión logística de calibración ----
# 7.1 Regresiones por categoría y por serie
#
#     logit(P(ocurrio = 1)) = a + b * logit(pi)
#
# Si el mercado está bien calibrado, a = 0 y b = 1. Con FLB b es mayor a 1: los
# favoritos ganan más de lo que dice la cuota y los longshots menos.
# Se testea b = 1 (no b = 0, que es lo que informa summary) y también (a, b) = (0, 1).
# Se corre una regresión por categoría para tener una sola observación por partido.
regresion_calibracion <- function(df, categoria, columna_pi, etiqueta_serie) {

  d <- df |>
    filter(resultado == categoria) |>
    transmute(ocurrio, p = .data[[columna_pi]]) |>
    filter(!is.na(p), p > 0, p < 1) |>
    mutate(logit_pi = log(p / (1 - p)))

  modelo_glm <- glm(ocurrio ~ logit_pi,
                    family = binomial(link = "logit"),
                    data   = d)

  a  <- unname(coef(modelo_glm)[1])
  b  <- unname(coef(modelo_glm)[2])
  V  <- vcov(modelo_glm)
  se_a <- sqrt(V[1, 1])
  se_b <- sqrt(V[2, 2])

  # Wald para b = 1
  z_b <- (b - 1) / se_b
  p_b <- 2 * pnorm(-abs(z_b))

  # Wald conjunto para (a, b) = (0, 1)
  theta <- c(a, b - 1)
  W     <- as.numeric(t(theta) %*% solve(V) %*% theta)
  p_W   <- pchisq(W, df = 2, lower.tail = FALSE)

  tibble(
    serie          = etiqueta_serie,
    categoria      = categoria,
    n              = nrow(d),
    intercepto     = a,
    se_intercepto  = se_a,
    pendiente      = b,
    se_pendiente   = se_b,
    ic95_inf       = b - qnorm(0.975) * se_b,
    ic95_sup       = b + qnorm(0.975) * se_b,
    z_pendiente    = z_b,      # contra b = 1
    p_pendiente    = p_b,
    wald_conjunto  = W,        # contra (a, b) = (0, 1)
    p_conjunto     = p_W
  )
}

categorias <- c("H", "D", "A")

flb_regresiones <- bind_rows(
  map_dfr(categorias, ~ regresion_calibracion(mercado_largo, .x,
                                              "pi_precierre", "Pre-cierre")),
  map_dfr(categorias, ~ regresion_calibracion(mercado_largo, .x,
                                              "pi_cierre",    "Cierre"))
) |>
  mutate(
    etiqueta_cat = case_when(categoria == "H" ~ "Local (H)",
                             categoria == "D" ~ "Empate (D)",
                             categoria == "A" ~ "Visitante (A)"),
    conclusion = case_when(
      p_pendiente >= 0.05                    ~ "No se rechaza b = 1",
      p_pendiente <  0.05 & pendiente > 1    ~ "b > 1: consistente con FLB",
      TRUE                                   ~ "b < 1: sesgo inverso al FLB"
    )
  )

cat("\n=== Regresión logística de calibración ===\n")
cat("logit(P(ocurrio)) = a + b * logit(pi)\n")
cat("Mercado calibrado: a = 0, b = 1 | FLB: b > 1\n\n")

flb_regresiones |>
  select(serie, etiqueta_cat, n, pendiente, se_pendiente,
         ic95_inf, ic95_sup, z_pendiente, p_pendiente) |>
  mutate(across(where(is.numeric), ~ round(., 4))) |>
  print(n = Inf, width = Inf)

cat("\n--- Intercepto y contraste conjunto H0: (a, b) = (0, 1) ---\n")
flb_regresiones |>
  select(serie, etiqueta_cat, intercepto, se_intercepto,
         wald_conjunto, p_conjunto) |>
  mutate(across(where(is.numeric), ~ round(., 4))) |>
  print(n = Inf, width = Inf)

cat("\n--- Conclusión por regresión ---\n")
flb_regresiones |>
  select(serie, etiqueta_cat, pendiente, p_pendiente, conclusion) |>
  mutate(across(where(is.numeric), ~ round(., 4))) |>
  print(n = Inf, width = Inf)

# Pendientes con su intervalo de confianza
g_flb_pendientes <- flb_regresiones |>
  mutate(etiqueta_cat = factor(etiqueta_cat,
                               levels = c("Local (H)", "Empate (D)", "Visitante (A)"))) |>
  ggplot(aes(x = etiqueta_cat, y = pendiente, color = serie)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "gray40", linewidth = 0.8) +
  geom_pointrange(aes(ymin = ic95_inf, ymax = ic95_sup),
                  position = position_dodge(width = 0.4), size = 0.7) +
  scale_color_manual(values = c("Pre-cierre" = "#2c3e50",
                                "Cierre"     = "#16a085")) +
  labs(
    title    = "Pendiente de la regresión de calibración con IC del 95%",
    subtitle = "Línea de referencia b = 1 (eficiencia) | b > 1 indica favourite-longshot bias",
    x        = NULL,
    y        = "Pendiente estimada (b)",
    color    = NULL
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

print(g_flb_pendientes)

# 7.2 Test agregado con errores agrupados por partido ----
# Las seis regresiones están correlacionadas entre sí y no se pueden resumir mirando
# los p-valores por separado. Acá se juntan las tres categorías en una sola regresión,
# con un intercepto para cada una y pendiente común:
#
#   logit(P(ocurrio)) = a_categoria + b * logit(pi)
#
# Los errores estándar se agrupan por partido. Este es el resultado principal.

# Varianza agrupada: V = (X'WX)^-1 [suma_g U_g U_g'] (X'WX)^-1
# U_g es la suma de los scores del partido g
vcov_agrupado <- function(modelo, grupo) {
  X <- model.matrix(modelo)
  e <- residuals(modelo, type = "response")     # y - mu
  U <- rowsum(X * e, factor(grupo))             # score por partido
  pan   <- vcov(modelo)                         # (X'WX)^-1
  carne <- crossprod(U)
  G <- nlevels(factor(grupo)); n <- nrow(X); k <- ncol(X)
  correccion <- (G / (G - 1)) * ((n - 1) / (n - k))
  pan %*% carne %*% pan * correccion
}

test_agregado <- function(df, columna_pi, etiqueta_serie) {

  d <- df |>
    mutate(id_partido = paste(date, home_team, away_team)) |>
    transmute(id_partido, ocurrio,
              categoria = factor(resultado, levels = c("H", "D", "A")),
              p = .data[[columna_pi]]) |>
    filter(!is.na(p), p > 0, p < 1) |>
    mutate(logit_pi = log(p / (1 - p)))

  m <- glm(ocurrio ~ 0 + categoria + logit_pi,
           family = binomial(link = "logit"), data = d)

  V_cr <- vcov_agrupado(m, d$id_partido)

  b      <- unname(coef(m)["logit_pi"])
  se_ing <- sqrt(vcov(m)["logit_pi", "logit_pi"])   # sin agrupar
  se_cr  <- sqrt(V_cr["logit_pi", "logit_pi"])      # agrupado por partido
  z      <- (b - 1) / se_cr

  tibble(
    serie         = etiqueta_serie,
    partidos      = n_distinct(d$id_partido),
    observaciones = nrow(d),
    pendiente     = b,
    se_ingenuo    = se_ing,
    se_agrupado   = se_cr,
    ic95_inf      = b - qnorm(0.975) * se_cr,
    ic95_sup      = b + qnorm(0.975) * se_cr,
    z             = z,
    p_valor       = 2 * pnorm(-abs(z))
  )
}

flb_agregado <- bind_rows(
  test_agregado(mercado_largo, "pi_precierre", "Pre-cierre"),
  test_agregado(mercado_largo, "pi_cierre",    "Cierre")
)

cat("\n=== Test agregado de FLB ===\n")
cat("Pendiente común, errores agrupados por partido | H0: b = 1\n\n")

flb_agregado |>
  select(serie, partidos, observaciones, pendiente,
         se_ingenuo, se_agrupado, ic95_inf, ic95_sup, z, p_valor) |>
  mutate(across(where(is.numeric), ~ round(., 4))) |>
  print(width = Inf)

cat("\n--- Error agrupado / error sin agrupar ---\n")
flb_agregado |>
  transmute(serie, cociente = round(se_agrupado / se_ingenuo, 3)) |>
  print(width = Inf)

for (i in seq_len(nrow(flb_agregado))) {
  f <- flb_agregado[i, ]
  cat(sprintf("\n%s: b = %.4f | IC 95%% [%.4f ; %.4f] | p = %.4f\n",
              f$serie, f$pendiente, f$ic95_inf, f$ic95_sup, f$p_valor))
  if (f$p_valor < 0.05 && f$pendiente > 1) {
    cat("  Se rechaza b = 1 en dirección consistente con FLB.\n")
  } else if (f$p_valor < 0.05) {
    cat("  Se rechaza b = 1 en dirección inversa al FLB.\n")
  } else {
    cat("  No se rechaza b = 1.\n")
  }
}

# 7.3 Conclusión del test de FLB ----

cat("\n=== Conclusión del test de FLB ===\n")

# Test agregado
cat("\nTest agregado:\n")
for (i in seq_len(nrow(flb_agregado))) {
  f <- flb_agregado[i, ]
  cat(sprintf("  %-11s b = %.4f  IC 95%% [%.3f ; %.3f]  p = %.4f  -> %s\n",
              f$serie, f$pendiente, f$ic95_inf, f$ic95_sup, f$p_valor,
              if (f$p_valor < 0.05 && f$pendiente > 1) "rechaza, FLB"
              else if (f$p_valor < 0.05)               "rechaza, inverso"
              else                                     "no rechaza"))
}

# Las seis regresiones
sintesis_flb <- flb_regresiones |>
  summarise(
    regresiones = n(),
    rechazan    = sum(p_pendiente < 0.05),
    con_flb     = sum(p_pendiente < 0.05 & pendiente > 1),
    inverso     = sum(p_pendiente < 0.05 & pendiente < 1),
    .by = serie
  )

cat("\n--- Rechazos de b = 1 por serie (alfa = 0,05) ---\n")
print(sintesis_flb, width = Inf)

total_rechazos <- sum(sintesis_flb$rechazan)
total_flb      <- sum(sintesis_flb$con_flb)
total_inverso  <- sum(sintesis_flb$inverso)

if (total_rechazos == 0) {
  cat("\nNinguna regresión individual rechaza b = 1.\n")
} else {
  cat(sprintf("\nSe rechaza H0: b = 1 en %d de las 6 regresiones", total_rechazos))
  cat(sprintf(" (%d con b > 1, %d con b < 1).\n", total_flb, total_inverso))
}

# Categorías con y sin dispersión suficiente para estimar la pendiente
dispersion_cat <- mercado_largo |>
  filter(pi_precierre > 0, pi_precierre < 1) |>
  summarise(sd_logit = sd(log(pi_precierre / (1 - pi_precierre))),
            .by = resultado)

cat("\n--- Signo de las desviaciones respecto de b = 1 ---\n")
flb_regresiones |>
  left_join(dispersion_cat, by = c("categoria" = "resultado")) |>
  transmute(serie, etiqueta_cat,
            sd_logit  = round(sd_logit, 3),
            pendiente = round(pendiente, 4),
            supera_1  = pendiente > 1) |>
  print(n = Inf, width = Inf)

n_supera_total <- sum(flb_regresiones$pendiente > 1)
reg_HA         <- flb_regresiones |> filter(categoria != "D")
n_supera_HA    <- sum(reg_HA$pendiente > 1)

cat(sprintf("\nPendientes mayores a 1: %d de %d (%d de %d sin los empates)\n",
            n_supera_total, nrow(flb_regresiones), n_supera_HA, nrow(reg_HA)))

# Coincidencia entre series
concordancia <- flb_regresiones |>
  mutate(rechaza = p_pendiente < 0.05) |>
  select(etiqueta_cat, serie, rechaza, pendiente) |>
  pivot_wider(names_from = serie, values_from = c(rechaza, pendiente)) |>
  mutate(
    coinciden     = `rechaza_Pre-cierre` == rechaza_Cierre,
    dif_pendiente = round(pendiente_Cierre - `pendiente_Pre-cierre`, 4)
  )

cat("\n--- Concordancia entre series por categoría ---\n")
print(concordancia, width = Inf)

if (all(concordancia$coinciden)) {
  cat("\nLas dos series coinciden en las tres categorías.\n")
} else {
  cat("\nLas series no coinciden en todas las categorías. Mirar dif_pendiente: puede\n")
  cat("cambiar solo de qué lado de 0,05 queda el p-valor.\n")
}

# Contraste conjunto (a, b) = (0, 1)
cat("\n--- Contraste conjunto H0: (a, b) = (0, 1) ---\n")
n_conjunto <- sum(flb_regresiones$p_conjunto < 0.05)
cat(sprintf("Rechaza en %d de 6 regresiones.\n", n_conjunto))
if (n_conjunto > total_rechazos) {
  cat("Rechaza más veces que el de la pendiente: puede haber un desajuste de nivel.\n")
} else if (n_conjunto == 0) {
  cat("No hay evidencia de un desajuste de nivel.\n")
}

# 7.4 Potencia del test ----
# 7.4.1 Simulación
# Se simulan resultados con un FLB de tamaño b_alt usando las probabilidades observadas
# y se cuenta en qué proporción de los casos se rechaza b = 1.
# En los empates las probabilidades varían muy poco, entonces el test casi no tiene
# potencia y un resultado no significativo ahí no dice mucho.
potencia_flb <- function(df, categoria, columna_pi, b_alt,
                         n_sim = 500, alpha = 0.05, semilla = 904158) {

  set.seed(semilla)

  p <- df |>
    filter(resultado == categoria) |>
    pull(.data[[columna_pi]])
  p <- p[!is.na(p) & p > 0 & p < 1]

  logit_pi <- log(p / (1 - p))
  p_alt    <- 1 / (1 + exp(-(b_alt * logit_pi)))

  rechazos <- 0L
  for (s in seq_len(n_sim)) {
    y <- rbinom(length(p_alt), size = 1, prob = p_alt)
    # se descarta si salen todos 0 o todos 1
    if (length(unique(y)) < 2) next
    ajuste <- suppressWarnings(
      glm(y ~ logit_pi, family = binomial(link = "logit"))
    )
    b  <- unname(coef(ajuste)[2])
    se <- sqrt(vcov(ajuste)[2, 2])
    if (is.finite(se) && se > 0) {
      if (2 * pnorm(-abs((b - 1) / se)) < alpha) rechazos <- rechazos + 1L
    }
  }

  tibble(
    categoria  = categoria,
    n          = length(p),
    sd_logit   = sd(logit_pi),
    b_alt      = b_alt,
    potencia   = rechazos / n_sim
  )
}

# 1,15 y 1,25 se incluyen porque en 1,20 la potencia de H y A ya está cerca del 80%
valores_b <- c(1.10, 1.15, 1.20, 1.25, 1.30, 1.50)

cat("\n=== Potencia del test de FLB ===\n")
cat("Puede tardar un minuto...\n")

tabla_potencia <- expand_grid(categoria = categorias, b_alt = valores_b) |>
  pmap_dfr(function(categoria, b_alt) {
    potencia_flb(mercado_largo, categoria, "pi_precierre", b_alt)
  }) |>
  mutate(etiqueta_cat = case_when(categoria == "H" ~ "Local (H)",
                                  categoria == "D" ~ "Empate (D)",
                                  categoria == "A" ~ "Visitante (A)"))

cat("\n--- Dispersión de logit(pi) por categoría ---\n")
tabla_potencia |>
  distinct(etiqueta_cat, n, sd_logit) |>
  mutate(sd_logit = round(sd_logit, 4)) |>
  print()

cat("\n--- Potencia según el tamaño del sesgo ---\n")
tabla_potencia |>
  select(etiqueta_cat, b_alt, potencia) |>
  pivot_wider(names_from = b_alt, values_from = potencia,
              names_prefix = "b=") |>
  print(width = Inf)

# Curva de potencia
g_potencia <- tabla_potencia |>
  mutate(etiqueta_cat = factor(etiqueta_cat,
                               levels = c("Local (H)", "Empate (D)", "Visitante (A)"))) |>
  ggplot(aes(x = b_alt, y = potencia, color = etiqueta_cat, group = etiqueta_cat)) +
  geom_hline(yintercept = 0.80, linetype = "dashed", color = "gray40") +
  geom_hline(yintercept = 0.05, linetype = "dotted", color = "gray60") +
  geom_line(linewidth = 0.9) +
  geom_point(size = 3) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     limits = c(0, 1)) +
  scale_color_manual(values = c("Local (H)"     = "#2980b9",
                                "Empate (D)"    = "#e67e22",
                                "Visitante (A)" = "#27ae60")) +
  labs(
    title    = "Potencia del test de FLB por categoría",
    subtitle = sprintf("Simulación sobre la distribución observada de π | %d partidos | α = 0,05\nLínea discontinua: potencia del 80%%",
                       nrow(datos_mercado)),
    x        = "Tamaño del sesgo bajo la alternativa (pendiente verdadera b)",
    y        = "Potencia",
    color    = NULL
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

print(g_potencia)

# 7.4.2 Lectura conjunta del test y la potencia ----

cat("\n=== Test y potencia ===\n")

umbral <- 0.80

mde <- tabla_potencia |>
  filter(potencia >= umbral) |>
  slice_min(b_alt, n = 1, by = categoria) |>
  select(categoria, etiqueta_cat, b_min_detectable = b_alt, potencia)

sin_mde <- tabla_potencia |>
  filter(!categoria %in% mde$categoria) |>
  slice_max(potencia, n = 1, by = categoria) |>
  select(categoria, etiqueta_cat, b_max_probado = b_alt, potencia_max = potencia)

cat("\n--- Efecto mínimo detectable con potencia del 80% ---\n")
if (nrow(mde) > 0) {
  print(mde, width = Inf)
}
if (nrow(sin_mde) > 0) {
  cat("\n--- Categorías que no llegan al 80% con ningún valor probado ---\n")
  print(sin_mde, width = Inf)
}

cat("\n--- Dispersión de logit(pi) ---\n")
tabla_potencia |>
  distinct(etiqueta_cat, n, sd_logit) |>
  arrange(desc(sd_logit)) |>
  mutate(sd_logit = round(sd_logit, 4)) |>
  print(width = Inf)

cat("\nEn los empates las probabilidades casi no varían, por eso la potencia es baja.\n")

# Valores de b que quedan dentro y fuera de cada intervalo
cat("\n--- Valores de b que descarta cada intervalo ---\n")

precision <- bind_rows(
  flb_regresiones |>
    transmute(fuente = paste(serie, "-", etiqueta_cat),
              b = pendiente, ic95_inf, ic95_sup),
  flb_agregado |>
    transmute(fuente = paste(serie, "- agregado"),
              b = pendiente, ic95_inf, ic95_sup)
) |>
  mutate(
    descarta_eficiencia = ic95_inf > 1 | ic95_sup < 1,
    descarta_b_120      = ic95_sup < 1.20,
    descarta_b_130      = ic95_sup < 1.30,
    ic                  = sprintf("[%.3f ; %.3f]", ic95_inf, ic95_sup)
  ) |>
  select(fuente, b, ic, descarta_eficiencia, descarta_b_120, descarta_b_130)

precision |>
  mutate(b = round(b, 4)) |>
  print(n = Inf, width = Inf)

# Resultado de cada test junto con su potencia
diagnostico <- flb_regresiones |>
  select(serie, categoria, etiqueta_cat, pendiente, p_pendiente) |>
  left_join(
    tabla_potencia |>
      filter(b_alt == 1.30) |>
      select(categoria, potencia_130 = potencia),
    by = "categoria"
  ) |>
  mutate(
    rechaza = p_pendiente < 0.05,
    lectura = case_when(
      rechaza & pendiente > 1           ~ "Sesgo detectado, consistente con FLB",
      rechaza & pendiente < 1           ~ "Sesgo detectado, de signo inverso al FLB",
      !rechaza & potencia_130 >= umbral ~ "No rechazo informativo: descarta FLB grande",
      !rechaza & potencia_130 >= 0.50   ~ "No rechazo de fuerza intermedia",
      TRUE                              ~ "No rechazo no concluyente: potencia insuficiente"
    )
  )

cat("\n--- Resultado del test y potencia frente a b = 1,30 ---\n")
diagnostico |>
  select(serie, etiqueta_cat, pendiente, p_pendiente, potencia_130, lectura) |>
  mutate(across(where(is.numeric), ~ round(., 4))) |>
  print(n = Inf, width = Inf)

cat("\n--- Resumen ---\n")

n_informativo    <- sum(grepl("informativo",    diagnostico$lectura))
n_no_concluyente <- sum(grepl("no concluyente", diagnostico$lectura))
n_detectado      <- sum(diagnostico$rechaza)

b_medio_HA       <- mean(flb_regresiones$pendiente[flb_regresiones$categoria != "D"])
agregado_rechaza <- any(flb_agregado$p_valor < 0.05)

# Si el test agregado queda apenas por encima de 0,05 se trata aparte: 0,045 y 0,051
# son prácticamente lo mismo
p_agr_min      <- min(flb_agregado$p_valor)
agregado_borde <- !agregado_rechaza && p_agr_min < 0.10 &&
                  all(flb_agregado$pendiente > 1)

if (agregado_borde) {
  i_borde <- which.min(flb_agregado$p_valor)
  cat(sprintf("El test agregado queda cerca del umbral: p = %.4f, b = %.4f, IC 95%% [%.3f ; %.3f].\n",
              p_agr_min, flb_agregado$pendiente[i_borde],
              flb_agregado$ic95_inf[i_borde], flb_agregado$ic95_sup[i_borde]))
  cat("La pendiente va en la dirección del FLB, pero no se distingue de 1 al 5%.\n")
} else if (n_detectado == 0 && agregado_rechaza) {
  cat("Ninguna regresión individual rechaza, pero el test agregado sí.\n")
} else if (n_detectado > 0 && !agregado_rechaza) {
  cat("Alguna regresión individual rechaza, pero el test agregado no.\n")
} else if (n_detectado == 0 && !agregado_rechaza) {
  cat(sprintf("Ningún test rechaza b = 1 (%d casos con potencia adecuada, %d sin potencia).\n",
              n_informativo, n_no_concluyente))
  cat(sprintf("Pendiente media en H y A: %.3f\n", b_medio_HA))
} else {
  cat("Rechazan las regresiones individuales y también el test agregado.\n")
}

# 8. Diagrama de fiabilidad por deciles ----
# Para cada decil de probabilidad implícita se compara con la frecuencia observada, con
# intervalo de Wilson. Es descriptivo: un partido puede aportar más de una fila al mismo
# decil, así que los intervalos quedan algo angostos.
wilson_inf <- function(exitos, n, nivel = 0.95) {
  z <- qnorm(1 - (1 - nivel) / 2)
  p <- exitos / n
  centro <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  radio  <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  pmax(0, centro - radio)
}

wilson_sup <- function(exitos, n, nivel = 0.95) {
  z <- qnorm(1 - (1 - nivel) / 2)
  p <- exitos / n
  centro <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  radio  <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  pmin(1, centro + radio)
}

construir_bins <- function(df, columna_pi, etiqueta_serie, n_bins = 10) {
  df |>
    filter(!is.na(.data[[columna_pi]])) |>
    mutate(bin = ntile(.data[[columna_pi]], n_bins)) |>
    summarise(
      n           = n(),
      pi_med      = mean(.data[[columna_pi]]),
      ocurrencias = sum(ocurrio),
      frec_real   = mean(ocurrio),
      .by = bin
    ) |>
    mutate(
      inf   = wilson_inf(ocurrencias, n),
      sup   = wilson_sup(ocurrencias, n),
      serie = etiqueta_serie,
      sesgo = pi_med - frec_real
    ) |>
    arrange(bin)
}

bins_mercado <- bind_rows(
  construir_bins(mercado_largo, "pi_precierre", "Pre-cierre"),
  construir_bins(mercado_largo, "pi_cierre",    "Cierre")
)

cat("\n=== Diagrama de fiabilidad por deciles (4 temporadas) ===\n")
bins_mercado |>
  select(serie, bin, n, pi_med, frec_real, inf, sup, sesgo) |>
  mutate(across(where(is.numeric), ~ round(., 4))) |>
  print(n = Inf)

# Diagrama con los intervalos
g_fiabilidad <- bins_mercado |>
  ggplot(aes(x = pi_med, y = frec_real, color = serie)) +
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", color = "gray50", linewidth = 0.8) +
  geom_errorbar(aes(ymin = inf, ymax = sup), width = 0.012, alpha = 0.7) +
  geom_point(size = 3) +
  geom_line(linewidth = 0.6, alpha = 0.7) +
  scale_color_manual(values = c("Pre-cierre" = "#2c3e50",
                                "Cierre"     = "#16a085")) +
  scale_x_continuous(labels = scales::percent_format(accuracy = 1)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  labs(
    title    = "Diagrama de fiabilidad del mercado",
    subtitle = "Deciles de probabilidad implícita con IC de Wilson al 95% | 2021/22–2024/25\nDiagonal = calibración perfecta",
    x        = "Probabilidad implícita normalizada (promedio del decil)",
    y        = "Frecuencia real de ocurrencia",
    color    = NULL
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

print(g_fiabilidad)

# Correlación entre probabilidad y sesgo, solo descriptiva
correlaciones <- bins_mercado |>
  summarise(correlacion = cor(pi_med, sesgo), .by = serie) |>
  mutate(correlacion = round(correlacion, 4))

cat("\n--- Correlación entre la probabilidad y el sesgo del decil ---\n")
print(correlaciones)
cat("(son solo 10 puntos, es descriptivo)\n")

# 8.1 Conclusión del diagrama ----

# Un decil está mal calibrado si su probabilidad media cae fuera del intervalo
calibracion_bins <- bins_mercado |>
  mutate(fuera_ic = pi_med < inf | pi_med > sup) |>
  summarise(
    deciles       = n(),
    fuera_ic      = sum(fuera_ic),
    sobrestima    = sum(fuera_ic & pi_med > sup),   # implícita mayor a la real
    subestima     = sum(fuera_ic & pi_med < inf),
    .by = serie
  )

cat("\n--- Deciles fuera del intervalo ---\n")
print(calibracion_bins, width = Inf)
cat("(sobrestima = la probabilidad implícita supera la frecuencia observada)\n")

for (i in seq_len(nrow(calibracion_bins))) {
  f <- calibracion_bins[i, ]
  cat(sprintf("\n%s: %d de %d deciles fuera del IC del 95%%.\n",
              f$serie, f$fuera_ic, f$deciles))
  if (f$fuera_ic == 0) {
    cat("  Ningún decil se aparta de la calibración perfecta.\n")
  } else if (f$sobrestima > 0 && f$subestima == 0) {
    cat("  Todas las desviaciones son sobrestimaciones del mercado.\n")
  } else if (f$subestima > 0 && f$sobrestima == 0) {
    cat("  Todas las desviaciones son subestimaciones del mercado.\n")
  } else {
    cat("  Hay desviaciones en los dos sentidos.\n")
  }
}

# Relación entre el sesgo y la probabilidad implícita
cat("\n--- Correlación entre la probabilidad y el sesgo ---\n")
print(correlaciones)
for (i in seq_len(nrow(correlaciones))) {
  r <- correlaciones$correlacion[i]
  cat(sprintf("%s: r = %+.4f -> %s\n",
              correlaciones$serie[i], r,
              if (r < -0.5) "compatible con FLB"
              else if (r < 0) "negativa pero débil"
              else "no sugiere FLB"))
}

# 9. Retornos por banda de precio ----
# 9.1 Tabla de retornos
# Réplica de la tabla 1 de Cain, Law y Peel (2000): retorno medio de apostar una unidad
# según el precio, que en cuota decimal es 1/cuota sin normalizar. Se gana (cuota - 1)
# si el resultado ocurre y se pierde 1 si no. Con FLB los favoritos deberían perder
# menos que los longshots.

# Varianza agrupada para lm. No sirve la de 7.2 porque en un lm vcov() incluye s^2.
vcov_agrupado_lm <- function(modelo, grupo) {
  X <- model.matrix(modelo)
  e <- residuals(modelo)
  U <- rowsum(X * e, factor(grupo))
  pan   <- solve(crossprod(X))
  carne <- crossprod(U)
  G <- nlevels(factor(grupo)); n <- nrow(X); k <- ncol(X)
  correccion <- (G / (G - 1)) * ((n - 1) / (n - k))
  pan %*% carne %*% pan * correccion
}

retornos_por_banda <- function(df, columna_cuota, etiqueta_serie) {

  d <- df |>
    filter(!is.na(.data[[columna_cuota]])) |>
    mutate(
      id_partido = paste(date, home_team, away_team),
      precio     = 1 / .data[[columna_cuota]],        # precio = 1/cuota
      retorno    = if_else(ocurrio == 1, .data[[columna_cuota]] - 1, -1),
      banda      = cut(precio,
                       breaks = c(0, 0.2, 0.4, 0.6, 1),
                       labels = c("0 < i ≤ 0,2", "0,2 < i ≤ 0,4",
                                  "0,4 < i ≤ 0,6", "0,6 < i ≤ 1"),
                       include.lowest = TRUE)
    )

  niveles <- levels(d$banda)

  # La media de cada banda sale de una regresión sin regresores, para poder agrupar por
  # partido. También se guarda el error sin agrupar.
  map_dfr(niveles, function(bb) {
    sub <- d |> filter(banda == bb)
    m   <- lm(retorno ~ 1, data = sub)
    tibble(
      banda         = factor(bb, levels = niveles),
      n             = nrow(sub),
      partidos      = n_distinct(sub$id_partido),
      precio_medio  = mean(sub$precio),
      retorno_medio = mean(sub$retorno),
      ee_ingenuo    = sd(sub$retorno) / sqrt(nrow(sub)),
      ee_retorno    = sqrt(vcov_agrupado_lm(m, sub$id_partido)[1, 1])
    )
  }) |>
    mutate(
      serie    = etiqueta_serie,
      ic95_inf = retorno_medio - qnorm(0.975) * ee_retorno,
      ic95_sup = retorno_medio + qnorm(0.975) * ee_retorno
    ) |>
    arrange(banda)
}

tabla_cain <- bind_rows(
  retornos_por_banda(mercado_largo, "cuota_precierre", "Pre-cierre"),
  retornos_por_banda(mercado_largo, "cuota_cierre",    "Cierre")
)

cat("\n=== Retornos por banda de precio (Cain, Law y Peel, 2000) ===\n")
cat("precio = 1/cuota | ee_retorno: agrupado por partido | ee_ingenuo: sin agrupar\n\n")
tabla_cain |>
  select(serie, banda, n, partidos, precio_medio, retorno_medio,
         ee_ingenuo, ee_retorno, ic95_inf, ic95_sup) |>
  mutate(across(where(is.numeric), ~ round(., 4))) |>
  print(n = Inf, width = Inf)

cat("\nCon FLB el retorno mejora hacia los favoritos\n")

cat("\n--- Error agrupado / error sin agrupar, por banda ---\n")
tabla_cain |>
  transmute(serie, banda, cociente = round(ee_retorno / ee_ingenuo, 3)) |>
  print(n = Inf, width = Inf)

# 9.2 Retorno de referencia ----
# Con overround ninguna apuesta rinde 0 en promedio. Si el mercado estuviera bien
# calibrado y el margen fuera parejo, todas rendirían 1/(1 + OR) - 1, cerca de -5%.
or_medio_serie <- c(
  "Pre-cierre" = mean(datos_mercado$overround,   na.rm = TRUE),
  "Cierre"     = mean(datos_mercado$overround_c, na.rm = TRUE)
)

referencia_justa <- tibble(
  serie         = names(or_medio_serie),
  overround     = as.numeric(or_medio_serie),
  retorno_justo = 1 / (1 + as.numeric(or_medio_serie)) - 1
)

cat("\n--- Retorno esperado con calibración perfecta y margen parejo ---\n")
referencia_justa |>
  mutate(overround     = round(overround * 100, 3),
         retorno_justo = round(retorno_justo, 4)) |>
  print(width = Inf)

tabla_cain_ref <- tabla_cain |>
  left_join(referencia_justa |> select(serie, retorno_justo), by = "serie") |>
  mutate(
    exceso   = retorno_medio - retorno_justo,
    z_exceso = exceso / ee_retorno,
    p_exceso = 2 * pnorm(-abs(z_exceso)),
    lectura  = case_when(
      p_exceso >= 0.05 ~ "Compatible con margen uniforme",
      exceso   <  0    ~ "Margen mayor al promedio",
      TRUE             ~ "Margen menor al promedio"
    )
  )

cat("\n--- Diferencia con el retorno esperado, por banda ---\n")
tabla_cain_ref |>
  select(serie, banda, n, retorno_medio, retorno_justo, exceso,
         z_exceso, p_exceso, lectura) |>
  mutate(across(where(is.numeric), ~ round(., 4))) |>
  print(n = Inf, width = Inf)

# 9.3 Gráfico de retornos por banda ----

g_cain <- tabla_cain_ref |>
  ggplot(aes(x = banda, y = retorno_medio, color = serie, group = serie)) +
  geom_hline(aes(yintercept = retorno_justo, color = serie),
             linetype = "dashed", linewidth = 0.7, alpha = 0.8) +
  geom_pointrange(aes(ymin = ic95_inf, ymax = ic95_sup),
                  position = position_dodge(width = 0.3), size = 0.6) +
  geom_line(position = position_dodge(width = 0.3), linewidth = 0.6, alpha = 0.6) +
  scale_color_manual(values = c("Pre-cierre" = "#2c3e50",
                                "Cierre"     = "#16a085")) +
  labs(
    title    = "Retorno a una apuesta unitaria por banda de precio",
    subtitle = "Réplica de Cain, Law y Peel (2000, Tabla 1) | Premier League 2021/22–2024/25\nIC del 95% | Línea discontinua: retorno esperado bajo calibración perfecta y margen uniforme",
    x        = "Banda de precio i = 1/cuota",
    y        = "Retorno medio por unidad apostada",
    color    = NULL
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

print(g_cain)

# 9.4 Conclusión del test de retornos ----

cat("\n=== Favoritos contra longshots ===\n")

# Diferencia entre la banda más alta y la más baja. Las dos bandas comparten partidos (un
# favorito a 1,40 tiene enfrente un visitante a 7,00) y los retornos están correlacionados
# en forma negativa. Por eso se estima con una regresión y errores agrupados por partido.
contraste_extremos_fn <- function(df, columna_cuota, etiqueta_serie) {

  d <- df |>
    filter(!is.na(.data[[columna_cuota]])) |>
    mutate(
      id_partido = paste(date, home_team, away_team),
      precio     = 1 / .data[[columna_cuota]],
      retorno    = if_else(ocurrio == 1, .data[[columna_cuota]] - 1, -1)
    ) |>
    filter(precio <= 0.2 | precio > 0.6) |>
    mutate(alta = as.integer(precio > 0.6))

  m      <- lm(retorno ~ alta, data = d)
  V_cr   <- vcov_agrupado_lm(m, d$id_partido)
  dif    <- unname(coef(m)["alta"])
  se_cr  <- sqrt(V_cr["alta", "alta"])
  # Error estándar como si las dos medias fueran independientes, para comparar
  se_ing <- sqrt(var(d$retorno[d$alta == 1]) / sum(d$alta == 1) +
                 var(d$retorno[d$alta == 0]) / sum(d$alta == 0))

  # Partidos que aparecen en las dos bandas
  en_ambas <- tapply(d$alta, d$id_partido, function(x) length(unique(x)) == 2)

  z <- dif / se_cr

  tibble(
    serie          = etiqueta_serie,
    banda_baja     = "0 < i <= 0,2",
    banda_alta     = "0,6 < i <= 1",
    n_baja         = sum(d$alta == 0),
    n_alta         = sum(d$alta == 1),
    partidos       = n_distinct(d$id_partido),
    partidos_ambas = sum(en_ambas),
    r_baja         = mean(d$retorno[d$alta == 0]),
    r_alta         = mean(d$retorno[d$alta == 1]),
    diferencia     = dif,
    ee_ingenuo     = se_ing,
    ee_dif         = se_cr,
    z              = z,
    p_valor        = 2 * pnorm(-abs(z))
  )
}

contraste_extremos <- bind_rows(
  contraste_extremos_fn(mercado_largo, "cuota_precierre", "Pre-cierre"),
  contraste_extremos_fn(mercado_largo, "cuota_cierre",    "Cierre")
)

cat("\n--- Banda más alta contra la más baja (errores agrupados por partido) ---\n")
contraste_extremos |>
  select(serie, n_baja, n_alta, partidos, partidos_ambas,
         r_baja, r_alta, diferencia, ee_ingenuo, ee_dif, z, p_valor) |>
  mutate(across(where(is.numeric), ~ round(., 4))) |>
  print(width = Inf)

cat("\npartidos_ambas: partidos que aparecen en las dos bandas\n")

for (i in seq_len(nrow(contraste_extremos))) {
  f <- contraste_extremos[i, ]
  cat(sprintf("\n%s:\n", f$serie))
  cat(sprintf("  Retorno en longshots: %+.4f | en favoritos: %+.4f | dif: %+.4f\n",
              f$r_baja, f$r_alta, f$diferencia))
  cat(sprintf("  EE ingenuo: %.4f | EE agrupado: %.4f (cociente %.3f)\n",
              f$ee_ingenuo, f$ee_dif, f$ee_dif / f$ee_ingenuo))
  if (f$p_valor < 0.05 && f$diferencia > 0) {
    cat("  Los favoritos rinden mejor: evidencia de FLB.\n")
  } else if (f$p_valor < 0.05 && f$diferencia < 0) {
    cat("  Los longshots rinden mejor: lo contrario al FLB.\n")
  } else {
    cat(sprintf("  La diferencia no es significativa (p = %.4f).\n", f$p_valor))
  }
}

# Monotonía entre bandas. Es descriptivo, con cuatro medias el orden puede cambiar por azar
cat("\n--- Monotonía entre bandas ---\n")
monotonia <- tabla_cain |>
  arrange(serie, banda) |>
  summarise(
    creciente   = all(diff(retorno_medio) > 0),
    decreciente = all(diff(retorno_medio) < 0),
    salto_min   = min(abs(diff(retorno_medio))),
    .by = serie
  )
print(monotonia, width = Inf)

# Test de tendencia del retorno según el precio ----
#     retorno = alfa + beta * precio
# Sin sesgo beta es 0 y con FLB es mayor a 0. Usa todas las observaciones y no solo las
# bandas extremas. Los errores se agrupan por partido.
tendencia_retornos <- function(df, columna_cuota, etiqueta_serie) {

  d <- df |>
    mutate(id_partido = paste(date, home_team, away_team)) |>
    filter(!is.na(.data[[columna_cuota]])) |>
    transmute(
      id_partido,
      precio  = 1 / .data[[columna_cuota]],
      retorno = if_else(ocurrio == 1, .data[[columna_cuota]] - 1, -1)
    )

  m    <- lm(retorno ~ precio, data = d)
  V_cr <- vcov_agrupado_lm(m, d$id_partido)

  beta <- unname(coef(m)["precio"])
  se   <- sqrt(V_cr["precio", "precio"])
  z    <- beta / se

  tibble(
    serie         = etiqueta_serie,
    observaciones = nrow(d),
    partidos      = n_distinct(d$id_partido),
    beta          = beta,
    se_agrupado   = se,
    ic95_inf      = beta - qnorm(0.975) * se,
    ic95_sup      = beta + qnorm(0.975) * se,
    z             = z,
    p_valor       = 2 * pnorm(-abs(z))
  )
}

tendencia_cain <- bind_rows(
  tendencia_retornos(mercado_largo, "cuota_precierre", "Pre-cierre"),
  tendencia_retornos(mercado_largo, "cuota_cierre",    "Cierre")
)

cat("\n--- Test de tendencia: retorno = alfa + beta * precio ---\n")
cat("H0: beta = 0 | FLB: beta > 0 | errores agrupados por partido\n\n")

tendencia_cain |>
  mutate(across(where(is.numeric), ~ round(., 4))) |>
  print(width = Inf)

for (i in seq_len(nrow(tendencia_cain))) {
  f <- tendencia_cain[i, ]
  cat(sprintf("\n%s: beta = %+.4f | IC 95%% [%+.4f ; %+.4f] | p = %.4f\n",
              f$serie, f$beta, f$ic95_inf, f$ic95_sup, f$p_valor))
  if (f$p_valor < 0.05 && f$beta > 0) {
    cat("  El retorno crece con el precio: evidencia de FLB.\n")
  } else if (f$p_valor < 0.05) {
    cat("  El retorno baja con el precio: lo contrario al FLB.\n")
  } else {
    cat("  La tendencia no es significativa.\n")
  }
  cat(sprintf("  Pasar de un precio de 0,15 a uno de 0,70 cambia el retorno en %+.4f\n",
              f$beta * 0.55))
}

# Coherencia con la sección 7: se compara la dirección y la magnitud, no solo si cada
# p-valor pasa 0,05
cat("\n--- Comparación con el test de la sección 7 ---\n")

dir_regresion <- mean(flb_regresiones$pendiente[flb_regresiones$categoria != "D"]) - 1
dir_economico <- mean(contraste_extremos$diferencia)
dir_tendencia <- mean(tendencia_cain$beta)

p_min_regresion <- min(flb_regresiones$p_pendiente)
p_min_agregado  <- min(flb_agregado$p_valor)
# Se toma el menor p-valor entre bandas extremas y tendencia
p_min_extremos  <- min(contraste_extremos$p_valor)
p_min_tendencia <- min(tendencia_cain$p_valor)
p_min_economico <- min(p_min_extremos, p_min_tendencia)

cat(sprintf("Regresión (H y A): pendiente media = %.4f, es decir %+.4f respecto de 1\n",
            dir_regresion + 1, dir_regresion))
cat(sprintf("                   p mínimo individual = %.4f | p del test agregado = %.4f\n",
            p_min_regresion, p_min_agregado))
cat(sprintf("Económico:         diferencia media favoritos - longshots = %+.4f\n",
            dir_economico))
cat(sprintf("                   p bandas extremas = %.4f | p tendencia = %.4f\n",
            p_min_extremos, p_min_tendencia))
cat(sprintf("Tendencia:         beta medio = %+.4f (positivo = consistente con FLB)\n",
            mean(tendencia_cain$beta)))

# El signo tiene que coincidir en los tres enfoques
misma_direccion <- (dir_regresion > 0) == (dir_economico > 0) &&
                   (dir_regresion > 0) == (dir_tendencia > 0)

cat("\n")
if (misma_direccion) {
  cat("Los dos enfoques apuntan en la misma dirección.\n")
  if (p_min_agregado < 0.05 && p_min_economico < 0.05) {
    cat("Los dos son significativos.\n")
  } else if (p_min_agregado < 0.05 || p_min_economico < 0.05) {
    cat("Solo uno de los dos es significativo.\n")
  } else {
    cat("Ninguno de los dos es significativo.\n")
  }
} else {
  cat("Los dos enfoques apuntan en direcciones opuestas.\n")
}

# 10. Datos de validación 2024/25 para los scripts 08 y 09 ----
# De acá en adelante solo la 24/25, porque la comparación con el modelo tiene que ser
# fuera de muestra
datos <- datos_validacion

datos_largo <- datos |>
  select(home_team, away_team, date, ftr,
         pi_H,   pi_D,   pi_A,
         piC_H,  piC_D,  piC_A,
         prob_H, prob_D, prob_A) |>
  pivot_longer(
    cols      = c(pi_H, pi_D, pi_A, piC_H, piC_D, piC_A, prob_H, prob_D, prob_A),
    names_to  = c(".value", "resultado"),
    names_sep = "_"
  ) |>
  rename(pi_mercado        = pi,
         pi_mercado_cierre = piC,
         prob_modelo       = prob) |>
  mutate(ocurrio = as.integer(ftr == resultado))

cat("\n=== Datos de validación (24/25) ===\n")
cat("Partidos:", nrow(datos), "| Filas en formato largo:", nrow(datos_largo), "\n")

n_sin_cierre_val <- sum(is.na(datos$piC_H))
cat("Partidos de 24/25 sin cuota de cierre:", n_sin_cierre_val, "\n")
if (n_sin_cierre_val > 0) {
  cat("Las métricas de cierre se calculan con", nrow(datos) - n_sin_cierre_val, "partidos\n")
}

# Deciles con la serie pre-cierre
n_bins <- 10

datos_bins <- datos_largo |>
  mutate(bin = ntile(pi_mercado, n_bins)) |>
  group_by(bin) |>
  summarise(
    n               = n(),
    pi_mercado_med  = mean(pi_mercado),
    prob_modelo_med = mean(prob_modelo),
    frec_real       = mean(ocurrio),
    .groups = "drop"
  ) |>
  mutate(
    sesgo_mercado = pi_mercado_med - frec_real,
    sesgo_modelo  = prob_modelo_med - frec_real
  )

cat("\n--- Deciles sobre la validación 24/25 (serie pre-cierre) ---\n")
datos_bins |>
  mutate(across(where(is.numeric), ~ round(., 4))) |>
  print(n = 10)

# 10.1 Diferencia entre la 24/25 y el período completo ----
# La correlación entre probabilidad y sesgo cambia de signo respecto de las cuatro
# temporadas. Con 380 partidos en 10 puntos puede ser ruido.
cor_val_mercado <- cor(datos_bins$pi_mercado_med, datos_bins$sesgo_mercado)
cor_4temp_pre   <- correlaciones$correlacion[correlaciones$serie == "Pre-cierre"]

cat("\n--- Correlación entre probabilidad y sesgo: período completo y 2024/25 ---\n")
cat(sprintf("4 temporadas (pre-cierre): %+.4f\n",
            cor_4temp_pre))
cat(sprintf("Solo 2024/25:              %+.4f\n",
            cor_val_mercado))

if (sign(cor_4temp_pre) != sign(cor_val_mercado)) {
  cat("\nEl signo cambia: la 24/25 no repite el patrón de las cuatro temporadas.\n")
} else {
  cat("\nEl signo es el mismo.\n")
}

# 11. Chequeos ----

cat("\n=== Chequeos ===\n")

# Overround pre-cierre de la 24/25, cerca de 5,5%
overround_2425 <- mean(datos$overround) * 100
ok_3 <- abs(overround_2425 - 5.5) < 0.5
cat(sprintf("Overround pre-cierre 24/25: %.4f%% (esperado 5,5%%) -> %s\n",
            overround_2425, if (ok_3) "OK" else "REVISAR"))

# Correlación del sesgo en la 24/25, cerca de 0,11
cor_2425 <- cor(datos_bins$pi_mercado_med, datos_bins$sesgo_mercado)
ok_4 <- abs(cor_2425 - 0.11) < 0.05
cat(sprintf("Correlación del sesgo 24/25: %+.4f (esperado +0,11) -> %s\n",
            cor_2425, if (ok_4) "OK" else "REVISAR"))

if (!ok_3 || !ok_4) {
  warning("Falló al menos un chequeo, revisar el script 01.")
} else {
  cat("Los dos chequeos dan bien.\n")
}

# 12. Guardar ----

saveRDS(
  list(
    # validación 24/25
    datos               = datos,
    datos_largo         = datos_largo,
    datos_bins          = datos_bins,

    # mercado, cuatro temporadas
    datos_mercado       = datos_mercado,
    mercado_largo       = mercado_largo,
    bins_mercado        = bins_mercado,

    # resultados del mercado
    overround_global    = overround_global,
    overround_temporada = overround_temporada,
    pareado_temporada   = pareado_temporada,
    test_t_pareado      = t_pareado,
    test_w_pareado      = w_pareado,
    flb_regresiones     = flb_regresiones,
    flb_agregado        = flb_agregado,
    precision_flb       = precision,
    diagnostico_flb     = diagnostico,
    tabla_potencia      = tabla_potencia,
    correlaciones       = correlaciones,
    tabla_cain          = tabla_cain,
    tabla_cain_ref      = tabla_cain_ref,
    referencia_justa    = referencia_justa,
    contraste_extremos  = contraste_extremos,
    tendencia_cain      = tendencia_cain,

    # valores extremos
    overround_extremos  = extremos,
    robustez_pareado    = if (hay_extremos) comparacion_robustez else NULL,
    robustez_temporal   = robustez_temporal
  ),
  "resultados_mercado.rds"
)

cat("\nGuardado: resultados_mercado.rds\n")
