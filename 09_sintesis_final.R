# Tesina - Agustín Valente (904158)
# Tarificación bajo incertidumbre en apuestas deportivas
#
# Script 09: tablas y gráficos finales
# Usa: resultados_mercado.rds (script 07) y resultados_calibracion.rds (script 08)
#      resultados_modelo_final.rds (script 06)
# Paquetes: tidyverse, ggrepel
#
# Exporta las tablas en .csv y los gráficos en .png a 300 dpi.

library(tidyverse)

# 1. Cargar datos ----

mercado      <- readRDS("resultados_mercado.rds")
calibracion  <- readRDS("resultados_calibracion.rds")
modelo_final <- readRDS("resultados_modelo_final.rds")

datos        <- mercado$datos          # un partido por fila
datos_largo  <- mercado$datos_largo    # tres filas por partido
datos_bins   <- mercado$datos_bins     # deciles del script 07

metricas_globales      <- calibracion$metricas_globales
descomposicion         <- calibracion$descomposicion
metricas_por_resultado <- calibracion$metricas_por_resultado
metricas_por_bin       <- calibracion$metricas_por_bin

cat("Partidos:", nrow(datos), "| Observaciones resultado-partido:", nrow(datos_largo), "\n")

# 2. Tabla maestra de resultados ----
# Una fila por métrica y una columna por competidor, solo con la 24/25. El overround de
# las cuatro temporadas va en la sección 3.
leer <- function(tabla, columna, fuente) {
  tabla[[columna]][tabla$fuente == fuente]
}

tabla_maestra <- tibble(
  Metrica = c(
    "Overround promedio 24/25 (%)",
    "Brier Score global",
    "Brier Skill Score",
    "Log-loss global",
    "Calibración BS - REL (Murphy, 1973)",
    "Resolución BS - RES (Murphy, 1973)",
    "Incertidumbre BS - UNC (Murphy, 1973)"
  ),
  `Mercado (pre-cierre)` = c(
    round(mean(datos$overround) * 100, 4),
    round(leer(metricas_globales, "brier_score", "Mercado (pre-cierre)"), 6),
    round(leer(metricas_globales, "brier_skill", "Mercado (pre-cierre)"), 4),
    round(leer(metricas_globales, "log_loss",    "Mercado (pre-cierre)"), 6),
    round(leer(descomposicion, "calibracion",   "Mercado (pre-cierre)"),  6),
    round(leer(descomposicion, "resolucion",    "Mercado (pre-cierre)"),  6),
    round(leer(descomposicion, "incertidumbre", "Mercado (pre-cierre)"),  6)
  ),
  `Mercado (cierre)` = c(
    round(mean(datos$overround_c, na.rm = TRUE) * 100, 4),
    round(leer(metricas_globales, "brier_score", "Mercado (cierre)"), 6),
    round(leer(metricas_globales, "brier_skill", "Mercado (cierre)"), 4),
    round(leer(metricas_globales, "log_loss",    "Mercado (cierre)"), 6),
    round(leer(descomposicion, "calibracion",   "Mercado (cierre)"),  6),
    round(leer(descomposicion, "resolucion",    "Mercado (cierre)"),  6),
    round(leer(descomposicion, "incertidumbre", "Mercado (cierre)"),  6)
  ),
  Modelo = c(
    NA,   # el overround no aplica al modelo
    round(leer(metricas_globales, "brier_score", "Modelo"), 6),
    round(leer(metricas_globales, "brier_skill", "Modelo"), 4),
    round(leer(metricas_globales, "log_loss",    "Modelo"), 6),
    round(leer(descomposicion, "calibracion",   "Modelo"),  6),
    round(leer(descomposicion, "resolucion",    "Modelo"),  6),
    round(leer(descomposicion, "incertidumbre", "Modelo"),  6)
  )
) |>
  mutate(
    `Modelo − Mercado (pre-cierre)` =
      ifelse(is.na(Modelo), NA, round(Modelo - `Mercado (pre-cierre)`, 6))
  )

# Aclaración sobre REL que queda en el csv
tabla_maestra <- tabla_maestra |>
  mutate(
    Nota = case_when(
      grepl("REL", Metrica) ~ paste(
        "No comparable entre competidores: las tres REL están por debajo del",
        "percentil 95 del piso de ruido (script 08)."),
      grepl("UNC", Metrica) ~ "Depende solo de los datos observados, no del predictor.",
      TRUE                  ~ ""
    )
  )

cat("\n=== Tabla maestra: modelo y mercado (24/25) ===\n")
print(tabla_maestra |> select(-Nota), n = Inf, width = Inf)

write.csv(tabla_maestra, "tabla_maestra_resultados.csv", row.names = FALSE)
cat("\nArchivo 'tabla_maestra_resultados.csv' guardado.\n")

# 2.1 Contrastes principales de los scripts 07 y 08 ----
# Cada tabla se exporta solo si el objeto está en el .rds
cat("\n=== Contrastes principales ===\n")

# Contraste principal de calibración
if (!is.null(calibracion$contraste_primario)) {
  primario <- calibracion$contraste_primario

  cat("\n--- (a) Modelo contra mercado pre-cierre en Brier Score ---\n")
  cat(sprintf("Diferencia media (modelo - mercado): %+.6f\n", primario$dif_media))
  cat(sprintf("IC 95%%: [%+.6f ; %+.6f]\n", primario$ic95_inf, primario$ic95_sup))
  cat(sprintf("p = %.6f | Wilcoxon p = %.6f | d de Cohen = %.3f | n = %d\n",
              primario$p_t, primario$p_wilcoxon, primario$d_cohen,
              primario$n_pares))
  cat("Diferencia positiva: el mercado predice mejor\n")

  write.csv(primario, "tabla_contraste_primario.csv", row.names = FALSE)
}

if (!is.null(calibracion$tests_significacion)) {
  write.csv(calibracion$tests_significacion,
            "tabla_contrastes_calibracion.csv", row.names = FALSE)
}

# Sin los partidos de los ascendidos
if (!is.null(calibracion$contraste_primario_sin_asc)) {
  cat("\n--- (b) Sin los ascendidos ---\n")
  print(calibracion$contraste_primario_sin_asc |>
          select(n_pares, dif_media, ic95_inf, ic95_sup, p_t) |>
          mutate(across(where(is.numeric), ~ signif(., 4))))
  write.csv(calibracion$contraste_primario_sin_asc,
            "tabla_contraste_sin_ascendidos.csv", row.names = FALSE)
}

# Piso de ruido de REL
if (!is.null(calibracion$piso_ruido_rel)) {
  cat("\n--- (c) Piso de ruido de REL ---\n")
  print(calibracion$piso_ruido_rel |>
          mutate(across(where(is.numeric), ~ round(., 6))))
  if (!any(calibracion$piso_ruido_rel$excede_ruido)) {
    cat("Ninguno supera el percentil 95 del ruido.\n")
  }
  write.csv(calibracion$piso_ruido_rel, "tabla_piso_ruido_rel.csv",
            row.names = FALSE)
}

# Test agregado de FLB
if (!is.null(mercado$flb_agregado)) {
  cat("\n--- (d) Test agregado de FLB ---\n")
  cat("H0: b = 1 | FLB: b > 1\n\n")

  print(mercado$flb_agregado |>
          select(serie, partidos, pendiente, se_agrupado,
                 ic95_inf, ic95_sup, z, p_valor) |>
          mutate(across(where(is.numeric), ~ round(., 4))),
        width = Inf)

  write.csv(mercado$flb_agregado, "tabla_flb_agregado.csv", row.names = FALSE)
}

# Tendencia de los retornos
if (!is.null(mercado$tendencia_cain)) {
  cat("\n--- (e) Tendencia del retorno según el precio ---\n")
  cat("H0: beta = 0 | FLB: beta > 0\n\n")
  print(mercado$tendencia_cain |>
          mutate(across(where(is.numeric), ~ round(., 4))), width = Inf)
  write.csv(mercado$tendencia_cain, "tabla_flb_tendencia.csv", row.names = FALSE)
}

if (!is.null(mercado$contraste_extremos)) {
  write.csv(mercado$contraste_extremos, "tabla_retornos_extremos.csv",
            row.names = FALSE)
}

# Overround sin la 2021/22
if (!is.null(mercado$robustez_temporal)) {
  cat("\n--- (f) Overround pareado sin la 2021/22 ---\n")
  print(mercado$robustez_temporal |>
          mutate(across(where(is.numeric), ~ round(., 5))), width = Inf)
  write.csv(mercado$robustez_temporal, "tabla_overround_robustez_temporal.csv",
            row.names = FALSE)
}

if (!is.null(mercado$robustez_pareado)) {
  write.csv(mercado$robustez_pareado, "tabla_overround_robustez_extremos.csv",
            row.names = FALSE)
}

# 3. Tablas del mercado (cuatro temporadas) ----

# Overround por temporada y comparación entre series
write.csv(mercado$overround_global,    "tabla_overround_global.csv",    row.names = FALSE)
write.csv(mercado$overround_temporada, "tabla_overround_temporada.csv", row.names = FALSE)
write.csv(mercado$pareado_temporada,   "tabla_overround_pareado.csv",   row.names = FALSE)

cat("\n=== Overround (4 temporadas) ===\n")
print(mercado$overround_global)
cat("\nPor temporada:\n")
print(mercado$overround_temporada)

cat("\n--- Comparación pareada global (cierre - pre-cierre) ---\n")
cat(sprintf("  Diferencia media: %+.4f pp | t = %.4f | p = %.6f\n",
            mercado$test_t_pareado$estimate * 100,
            mercado$test_t_pareado$statistic,
            mercado$test_t_pareado$p.value))
cat(sprintf("  IC 95%%: [%+.4f ; %+.4f] pp | Wilcoxon p = %.6f\n",
            mercado$test_t_pareado$conf.int[1] * 100,
            mercado$test_t_pareado$conf.int[2] * 100,
            mercado$test_w_pareado$p.value))

# Regresiones de calibración
tabla_flb <- mercado$flb_regresiones |>
  select(serie, etiqueta_cat, n,
         intercepto, se_intercepto,
         pendiente, se_pendiente, ic95_inf, ic95_sup,
         z_pendiente, p_pendiente,
         wald_conjunto, p_conjunto, conclusion) |>
  mutate(across(where(is.numeric), ~ round(., 4)))

cat("\n=== Regresiones de calibración ===\n")
print(tabla_flb, n = Inf, width = Inf)

write.csv(tabla_flb, "tabla_flb_regresiones.csv", row.names = FALSE)

# Potencia
tabla_potencia_exp <- mercado$tabla_potencia |>
  select(etiqueta_cat, n, sd_logit, b_alt, potencia) |>
  mutate(across(where(is.numeric), ~ round(., 4)))

cat("\n=== Potencia del test de FLB ===\n")
print(tabla_potencia_exp, n = Inf, width = Inf)

write.csv(tabla_potencia_exp, "tabla_flb_potencia.csv", row.names = FALSE)

# Retornos por banda
write.csv(mercado$tabla_cain, "tabla_retornos_por_banda.csv", row.names = FALSE)

cat("\n=== Retornos por banda de precio (Cain, Law y Peel, 2000) ===\n")
print(mercado$tabla_cain |> mutate(across(where(is.numeric), ~ round(., 4))),
      n = Inf, width = Inf)

# Correlación por deciles
write.csv(mercado$correlaciones, "tabla_correlacion_descriptiva.csv", row.names = FALSE)

# 4. Gráficos del script 07 ----
# Se rehacen con los objetos guardados, sin recalcular nada
datos_mercado_4t <- mercado$datos_mercado
mercado_largo    <- mercado$mercado_largo
bins_mercado     <- mercado$bins_mercado

col_series <- c("Pre-cierre" = "#2c3e50", "Cierre" = "#16a085")

# 07-A: distribución del overround
g07a <- datos_mercado_4t |>
  select(overround, overround_c) |>
  pivot_longer(everything(), names_to = "serie", values_to = "valor") |>
  filter(!is.na(valor)) |>
  mutate(serie = if_else(serie == "overround",
                         "Pre-cierre (B365H/D/A)", "Cierre (B365CH/CD/CA)")) |>
  ggplot(aes(x = valor * 100, fill = serie)) +
  geom_histogram(binwidth = 0.2, color = "white", alpha = 0.75,
                 position = "identity") +
  facet_wrap(~serie, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = c("Pre-cierre (B365H/D/A)" = "#2c3e50",
                               "Cierre (B365CH/CD/CA)"  = "#16a085")) +
  labs(
    title    = "Distribución del overround - Bet365",
    subtitle = sprintf("Premier League 2021/22–2024/25 | N = %d partidos",
                       nrow(datos_mercado_4t)),
    x = "Overround (%)", y = "Frecuencia", fill = NULL
  ) +
  theme_minimal() + theme(legend.position = "none")

ggsave("grafico_07a_overround_distribucion.png", g07a, width = 8, height = 6, dpi = 300)

# 07-B: diagrama de fiabilidad
g07b <- bins_mercado |>
  ggplot(aes(x = pi_med, y = frec_real, color = serie)) +
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", color = "gray50", linewidth = 0.8) +
  geom_errorbar(aes(ymin = inf, ymax = sup), width = 0.012, alpha = 0.7) +
  geom_point(size = 3) +
  geom_line(linewidth = 0.6, alpha = 0.7) +
  scale_color_manual(values = col_series) +
  scale_x_continuous(labels = scales::percent_format(accuracy = 1)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  labs(
    title    = "Diagrama de fiabilidad del mercado",
    subtitle = "Deciles con IC de Wilson al 95% | 2021/22–2024/25 | Diagonal = calibración perfecta",
    x = "Probabilidad implícita normalizada (promedio del decil)",
    y = "Frecuencia real de ocurrencia", color = NULL
  ) +
  theme_minimal() + theme(legend.position = "bottom")

ggsave("grafico_07b_fiabilidad_deciles.png", g07b, width = 8, height = 5, dpi = 300)

# 07-C: pendientes de las regresiones
datos_07c <- mercado$flb_regresiones |>
  mutate(
    # niveles al revés para que "Local (H)" quede arriba
    etiqueta_cat = factor(etiqueta_cat,
                          levels = c("Visitante (A)", "Empate (D)", "Local (H)")),
    serie = factor(serie, levels = c("Pre-cierre", "Cierre"))
  )

g07c <- ggplot(datos_07c,
               aes(x = pendiente, y = etiqueta_cat, color = serie)) +
  
  # b = 1, calibración perfecta
  geom_vline(xintercept = 1, linetype = "dashed",
             color = "gray45", linewidth = 0.6) +
  
  # valor que los intervalos descartan
  geom_vline(xintercept = 1.30, linetype = "dotted",
             color = "gray65", linewidth = 0.6) +
  
  geom_pointrange(aes(xmin = ic95_inf, xmax = ic95_sup),
                  position = position_dodge(width = 0.55),
                  size = 0.55, linewidth = 0.7) +
  
  scale_x_continuous(
    breaks = c(0.6, 0.8, 1.0, 1.2, 1.4),
    labels = c("0,6", "0,8", "1,0", "1,2", "1,4"),
    sec.axis = dup_axis(breaks = c(1, 1.30),
                        labels = c("eficiencia", "1,3"),
                        name = NULL)) +
  
  labs(
    title    = "Pendiente de la regresión de calibración, por categoría y serie",
    subtitle = paste0("Intervalos de confianza del 95 % | la eficiencia implica ",
                      "b = 1 y el sesgo b > 1"),
    x = "Pendiente estimada (b)", y = NULL, color = NULL
  ) +
  
  theme_minimal(base_size = 10, base_family = "serif") +
  theme(
    legend.position   = "bottom",
    legend.margin     = margin(t = -4),
    panel.grid.minor  = element_blank(),
    panel.grid.major.y = element_blank(),
    plot.title        = element_text(size = 12),
    plot.subtitle     = element_text(color = "gray35", size = 8.5,
                                     margin = margin(b = 8)),
    axis.title.x      = element_text(size = 9),
    axis.text.y       = element_text(size = 10),
    axis.text.x.top   = element_text(color = "gray45", size = 8)
  )

ggsave("grafico_07c_flb_pendientes.png", g07c,
       width = 8, height = 3.4, dpi = 300)

# 07-D: overround según la probabilidad del favorito
g07d <- datos_mercado_4t |>
  mutate(pi_max = pmax(pi_H, pi_A), bin_mercado = ntile(pi_max, 10)) |>
  summarise(
    pi_max_med      = mean(pi_max),
    overround_med   = mean(overround,   na.rm = TRUE) * 100,
    overround_c_med = mean(overround_c, na.rm = TRUE) * 100,
    .by = bin_mercado
  ) |>
  pivot_longer(cols = c(overround_med, overround_c_med),
               names_to = "serie", values_to = "overround") |>
  mutate(serie = if_else(serie == "overround_med", "Pre-cierre", "Cierre")) |>
  ggplot(aes(x = pi_max_med * 100, y = overround, color = serie)) +
  geom_point(size = 3.5) +
  geom_smooth(method = "loess", se = FALSE, linewidth = 0.8, formula = y ~ x) +
  scale_color_manual(values = col_series) +
  labs(
    title    = "Overround según la probabilidad del favorito",
    subtitle = "Cada punto es un decil de partidos | Premier League 2021/22–2024/25",
    x = "Probabilidad implícita del favorito (promedio del decil, %)",
    y = "Overround promedio (%)", color = NULL
  ) +
  theme_minimal() + theme(legend.position = "bottom")

ggsave("grafico_07d_overround_vs_favorito.png", g07d, width = 8, height = 5, dpi = 300)

# 07-E: overround por temporada
g07e <- mercado$overround_temporada |>
  select(temporada, pre_cierre, cierre) |>
  pivot_longer(cols = c(pre_cierre, cierre),
               names_to = "serie", values_to = "overround") |>
  mutate(serie = if_else(serie == "pre_cierre", "Pre-cierre", "Cierre")) |>
  ggplot(aes(x = temporada, y = overround, color = serie, group = serie)) +
  geom_line(linewidth = 0.9) + geom_point(size = 3.5) +
  scale_color_manual(values = col_series) +
  labs(
    title    = "Evolución del overround medio por temporada",
    subtitle = "Bet365 - Premier League",
    x = NULL, y = "Overround medio (%)", color = NULL
  ) +
  theme_minimal() + theme(legend.position = "bottom")

ggsave("grafico_07e_overround_temporada.png", g07e, width = 8, height = 5, dpi = 300)

# 07-F: retornos por banda. La línea de referencia es 1/(1 + OR) - 1 y no 0, porque con
# overround toda apuesta pierde en promedio.
datos_g07f <- if (!is.null(mercado$tabla_cain_ref)) {
  mercado$tabla_cain_ref
} else {
  mercado$tabla_cain |>
    left_join(mercado$referencia_justa |> select(serie, retorno_justo),
              by = "serie")
}

g07f <- datos_g07f |>
  ggplot(aes(x = banda, y = retorno_medio, color = serie, group = serie)) +
  geom_hline(aes(yintercept = retorno_justo, color = serie),
             linetype = "dashed", linewidth = 0.7, alpha = 0.8) +
  geom_pointrange(aes(ymin = ic95_inf, ymax = ic95_sup),
                  position = position_dodge(width = 0.3), size = 0.6) +
  geom_line(position = position_dodge(width = 0.3), linewidth = 0.6, alpha = 0.6) +
  scale_color_manual(values = col_series) +
  labs(
    title    = "Retorno a una apuesta unitaria por banda de precio",
    subtitle = paste0(
      "Réplica de Cain, Law y Peel (2000, Tabla 1) | IC del 95% | 2021/22-2024/25\n",
      "Línea discontinua: retorno esperado bajo calibración perfecta y margen ",
      "uniforme, 1/(1+OR) - 1"),
    x = "Banda de precio i = 1/cuota",
    y = "Retorno medio por unidad apostada", color = NULL
  ) +
  theme_minimal() + theme(legend.position = "bottom")

ggsave("grafico_07f_retornos_por_banda.png", g07f, width = 8, height = 5, dpi = 300)

# 07-G: potencia del test de FLB
g07g <- mercado$tabla_potencia |>
  mutate(etiqueta_cat = factor(etiqueta_cat,
                               levels = c("Local (H)", "Empate (D)", "Visitante (A)"))) |>
  ggplot(aes(x = b_alt, y = potencia, color = etiqueta_cat, group = etiqueta_cat)) +
  geom_hline(yintercept = 0.80, linetype = "dashed", color = "gray40") +
  geom_line(linewidth = 0.9) + geom_point(size = 3) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, 1)) +
  scale_color_manual(values = c("Local (H)" = "#2980b9",
                                "Empate (D)" = "#e67e22",
                                "Visitante (A)" = "#27ae60")) +
  labs(
    title    = "Potencia del test de FLB por categoría",
    subtitle = "Simulación sobre la distribución observada de π | α = 0,05 | Línea: potencia del 80%",
    x = "Tamaño del sesgo bajo la alternativa (pendiente verdadera b)",
    y = "Potencia", color = NULL
  ) +
  theme_minimal() + theme(legend.position = "bottom")

ggsave("grafico_07g_potencia_flb.png", g07g, width = 8, height = 5, dpi = 300)

cat("Guardados: gráficos 07a a 07g\n")

# 5. Gráficos del script 08 ----

col_comp <- c("Mercado (pre-cierre)" = "#e74c3c",
              "Mercado (cierre)"     = "#16a085",
              "Modelo Maher"         = "#2980b9")

renombrar_bs <- function(x) case_when(x == "bs_mercado" ~ "Mercado (pre-cierre)",
                                      x == "bs_cierre"  ~ "Mercado (cierre)",
                                      TRUE              ~ "Modelo Maher")
renombrar_ll <- function(x) case_when(x == "ll_mercado" ~ "Mercado (pre-cierre)",
                                      x == "ll_cierre"  ~ "Mercado (cierre)",
                                      TRUE              ~ "Modelo Maher")

# 08-A: Brier Score por decil
g08a <- metricas_por_bin |>
  select(bin, bs_mercado, bs_cierre, bs_modelo) |>
  pivot_longer(cols = c(bs_mercado, bs_cierre, bs_modelo),
               names_to = "fuente", values_to = "brier") |>
  mutate(fuente = renombrar_bs(fuente)) |>
  ggplot(aes(x = factor(bin), y = brier, color = fuente, group = fuente)) +
  geom_line(linewidth = 0.8) + geom_point(size = 3) +
  scale_color_manual(values = col_comp) +
  labs(
    title    = "Brier Score por decil de probabilidad",
    subtitle = "Menor es mejor | Deciles definidos sobre la serie pre-cierre | Premier League 2024/25",
    x = "Decil de probabilidad implícita (1 = longshots, 10 = favoritos)",
    y = "Brier Score", color = NULL
  ) +
  theme_minimal() + theme(legend.position = "bottom")

ggsave("grafico_08a_brier_deciles.png", g08a,
       width = 8, height = 5, dpi = 300)
cat("Guardado: grafico_08a_brier_deciles.png\n")

# 08-B: log-loss por decil
g08b <- metricas_por_bin |>
  select(bin, ll_mercado, ll_cierre, ll_modelo) |>
  pivot_longer(cols = c(ll_mercado, ll_cierre, ll_modelo),
               names_to = "fuente", values_to = "logloss") |>
  mutate(fuente = renombrar_ll(fuente)) |>
  ggplot(aes(x = factor(bin), y = logloss, color = fuente, group = fuente)) +
  geom_line(linewidth = 0.8) + geom_point(size = 3) +
  scale_color_manual(values = col_comp) +
  labs(
    title    = "Log-loss condicional por decil de probabilidad",
    subtitle = paste0(
      "Premier League 2024/25 | Calculado solo sobre los resultados que ocurrieron\n",
      "Es descriptivo, no sirve para comparar competidores"),
    x = "Decil de probabilidad implícita (1 = longshots, 10 = favoritos)",
    y = "Log-loss condicional", color = NULL
  ) +
  theme_minimal() + theme(legend.position = "bottom")

ggsave("grafico_08b_logloss_deciles.png", g08b,
       width = 8, height = 5, dpi = 300)
cat("Guardado: grafico_08b_logloss_deciles.png\n")

# 08-C: descomposición de Murphy
# coma decimal para etiquetas y eje
fmt_coma <- function(x, dig = 4) {
  formatC(x, format = "f", digits = dig, decimal.mark = ",")
}

g08c <- tibble(
  componente = factor(rep(c("Calibración (REL)", "Resolución (RES)"), 3),
                      levels = c("Calibración (REL)", "Resolución (RES)")),
  fuente = factor(c(rep("Mercado (pre-cierre)", 2),
                    rep("Mercado (de cierre)",  2),
                    rep("Modelo Maher",         2)),
                  levels = c("Mercado (pre-cierre)",
                             "Mercado (de cierre)",
                             "Modelo Maher")),
  valor  = c(
    leer(descomposicion, "calibracion", "Mercado (pre-cierre)"),
    leer(descomposicion, "resolucion",  "Mercado (pre-cierre)"),
    leer(descomposicion, "calibracion", "Mercado (cierre)"),
    leer(descomposicion, "resolucion",  "Mercado (cierre)"),
    leer(descomposicion, "calibracion", "Modelo"),
    leer(descomposicion, "resolucion",  "Modelo")
  )
) |>
  ggplot(aes(x = componente, y = valor, fill = fuente)) +
  
  geom_col(position = position_dodge(width = 0.9), alpha = 0.9, width = 0.8) +
  
  geom_text(aes(label = fmt_coma(valor)),
            position = position_dodge(width = 0.9),
            vjust = -0.5, size = 2.6, family = "serif", color = "gray20") +
  
  # margen arriba para que entren las etiquetas
  scale_y_continuous(labels = function(x) fmt_coma(x, 2),
                     expand = expansion(mult = c(0, 0.12))) +
  
  scale_fill_manual(values = unname(col_comp)) +
  
  labs(
    title    = "Descomposición del Brier Score",
    subtitle = sprintf(
      paste0("En resolución, un valor mayor indica más capacidad de ",
             "discriminación entre partidos\n",
             "Las diferencias de calibración no son interpretables: las tres ",
             "se ubican dentro del piso de ruido\n",
             "La incertidumbre, %s, es idéntica para los tres y se omite"),
      fmt_coma(leer(descomposicion, "incertidumbre", "Modelo"))),
    x = NULL, y = "Valor", fill = NULL
  ) +
  
  theme_minimal(base_size = 10, base_family = "serif") +
  theme(
    legend.position   = "bottom",
    legend.margin     = margin(t = -4),
    panel.grid.minor  = element_blank(),
    panel.grid.major.x = element_blank(),
    plot.title        = element_text(size = 12),
    plot.subtitle     = element_text(color = "gray35", size = 8.5,
                                     margin = margin(b = 8)),
    axis.title.y      = element_text(size = 9),
    axis.text.x       = element_text(size = 10)
  )

ggsave("grafico_08c_descomposicion_murphy.png", g08c,
       width = 7, height = 3.6, dpi = 300)
cat("Guardado: grafico_08c_descomposicion_murphy.png\n")

# 08-D: Brier Score por tipo de resultado
g08d <- metricas_por_resultado |>
  select(resultado, bs_mercado, bs_cierre, bs_modelo) |>
  pivot_longer(cols = c(bs_mercado, bs_cierre, bs_modelo),
               names_to = "fuente", values_to = "brier") |>
  mutate(
    fuente    = renombrar_bs(fuente),
    resultado = factor(resultado, levels = c("H", "D", "A"),
                       labels = c("Local (H)", "Empate (D)", "Visitante (A)"))
  ) |>
  ggplot(aes(x = resultado, y = brier, fill = fuente)) +
  geom_col(position = "dodge", alpha = 0.85) +
  scale_fill_manual(values = col_comp) +
  labs(
    title    = "Brier Score por tipo de resultado",
    subtitle = "Menor es mejor | Premier League 2024/25",
    x = NULL, y = "Brier Score", fill = NULL
  ) +
  theme_minimal() + theme(legend.position = "bottom")

ggsave("grafico_08d_brier_por_resultado.png", g08d,
       width = 8, height = 5, dpi = 300)
cat("Guardado: grafico_08d_brier_por_resultado.png\n")

# 6. Modelo vs mercado partido a partido ----
# Probabilidad que cada uno le dio al resultado que ocurrió. Arriba de la diagonal el
# modelo le asignó más que el mercado.
datos_resultado_ocurrido <- datos_largo |>
  filter(ocurrio == 1)   # la fila del resultado que ocurrió

g_sintesis <- datos_resultado_ocurrido |>
  mutate(
    resultado = factor(resultado,
                       levels = c("H", "D", "A"),
                       labels = c("Local (H)", "Empate (D)", "Visitante (A)"))
  ) |>
  ggplot(aes(x = pi_mercado, y = prob_modelo, color = resultado)) +
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", color = "gray50", linewidth = 0.7) +
  geom_point(alpha = 0.5, size = 1.8) +
  scale_color_manual(values = c(
    "Local (H)"    = "#2980b9",
    "Empate (D)"   = "#e67e22",
    "Visitante (A)"= "#27ae60"
  )) +
  scale_x_continuous(labels = scales::percent_format(accuracy = 1),
                     limits = c(0, 1)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     limits = c(0, 1)) +
  labs(
    title    = "Modelo vs. mercado: probabilidad del resultado ocurrido",
    subtitle = "Cada punto es un partido | Diagonal = acuerdo perfecto | Premier League 2024/25",
    x        = "Probabilidad implícita del mercado (Bet365)",
    y        = "Probabilidad del modelo desarrollado",
    color    = "Resultado"
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

ggsave("grafico_09a_sintesis_modelo_vs_mercado.png", g_sintesis,
       width = 8, height = 7, dpi = 300)
cat("Guardado: grafico_09a_sintesis_modelo_vs_mercado.png\n")

# 7. Partidos con mayor y menor discrepancia ----
# Suma de las diferencias absolutas entre las probabilidades del modelo y del mercado
discrepancia <- datos |>
  mutate(
    disc_H     = abs(prob_H - pi_H),
    disc_D     = abs(prob_D - pi_D),
    disc_A     = abs(prob_A - pi_A),
    disc_total = disc_H + disc_D + disc_A
  ) |>
  arrange(desc(disc_total)) |>
  select(
    date, home_team, away_team, ftr,
    prob_H, pi_H,
    prob_D, pi_D,
    prob_A, pi_A,
    disc_total
  ) |>
  mutate(across(where(is.numeric), ~ round(., 4)))

top10_mayor <- slice_head(discrepancia, n = 10)
top10_menor <- slice_tail(discrepancia, n = 10)

cat("\n=== Los 10 partidos con mayor discrepancia ===\n")
print(top10_mayor, n = 10)

cat("\n=== Los 10 partidos con menor discrepancia ===\n")
print(top10_menor, n = 10)

write.csv(top10_mayor, "tabla_discrepancia_top10_mayor.csv", row.names = FALSE)
write.csv(top10_menor, "tabla_discrepancia_top10_menor.csv", row.names = FALSE)

# 8. Parámetros del modelo final ----
# Se estiman con 21/22 a 23/24, por eso aparecen equipos que no jugaron la 24/25. Los de
# los ascendidos sin historial son imputados (script 04).
ataques  <- modelo_final$ataques_fin
defensas <- modelo_final$defensas_fin

# Equipos de la 24/25
equipos_2425 <- sort(unique(c(datos$home_team, datos$away_team)))

# Equipos con parámetros imputados
equipos_imputados <- if (!is.null(calibracion$equipos_nuevos)) {
  calibracion$equipos_nuevos
} else {
  cat("Falta equipos_nuevos en resultados_calibracion.rds, no se marcan los imputados.\n")
  character(0)
}

tabla_parametros <- tibble(
  equipo  = names(ataques),
  ataque  = round(as.numeric(ataques),  4),
  defensa = round(as.numeric(defensas), 4)
) |>
  mutate(
    imputado  = equipo %in% equipos_imputados,
    jugo_2425 = equipo %in% equipos_2425
  ) |>
  arrange(desc(ataque))

cat("\n=== Parámetros del modelo final (ordenados por ataque) ===\n")
cat("Estimados con 21/22 a 23/24 | imputado: sin historial | jugo_2425: jugó la validación\n\n")
print(tabla_parametros, n = Inf)

cat(sprintf("\nEquipos en la tabla: %d | disputaron 24/25: %d | imputados: %d\n",
            nrow(tabla_parametros), sum(tabla_parametros$jugo_2425),
            sum(tabla_parametros$imputado)))

if (any(!tabla_parametros$jugo_2425)) {
  cat("No jugaron la 24/25: ",
      paste(tabla_parametros$equipo[!tabla_parametros$jugo_2425],
            collapse = ", "), "\n", sep = "")
}

if (any(tabla_parametros$imputado)) {
  cat("Con parámetros imputados: ",
      paste(tabla_parametros$equipo[tabla_parametros$imputado],
            collapse = ", "), "\n", sep = "")
}

write.csv(tabla_parametros, "tabla_parametros_modelo.csv", row.names = FALSE)

library(ggrepel)

# TRUE:  misma escala en los dos ejes, con la diagonal a 45 grados
# FALSE: el gráfico ocupa todo el ancho y no lleva diagonal
proporcion_fija <- TRUE

# Datos del gráfico
datos_grafico <- tabla_parametros |>
  mutate(
    caso = case_when(
      imputado   ~ "Parámetros imputados",
      !jugo_2425 ~ "No disputó 2024/25",
      TRUE       ~ "Estimado y evaluado"
    ),
    caso = factor(caso, levels = c("Estimado y evaluado",
                                   "No disputó 2024/25",
                                   "Parámetros imputados"))
  )

# Límites según el rango de los datos
margen  <- 0.06
rango_x <- range(datos_grafico$ataque)  + c(-margen, margen)
rango_y <- range(datos_grafico$defensa) + c(-margen, margen)

g_parametros <- ggplot(datos_grafico, aes(x = ataque, y = defensa)) +
  
  geom_hline(yintercept = 0, linetype = "dashed",
             color = "gray55", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed",
             color = "gray55", linewidth = 0.4) +
  
  geom_point(aes(shape = caso, fill = caso),
             size = 2.6, color = "gray25", stroke = 0.4, alpha = 0.9) +
  
  # ggrepel para que no se superpongan los nombres
  geom_text_repel(
    aes(label = equipo),
    family             = "serif",
    size               = 3.0,
    color              = "gray20",
    segment.color      = "gray65",
    segment.size       = 0.25,
    min.segment.length = 0.25,
    box.padding        = 0.40,
    point.padding      = 0.20,
    max.overlaps       = Inf,    # que no descarte ninguna
    force              = 1.5,
    max.iter           = 20000,
    seed               = 2024
  ) +
  
  scale_shape_manual(values = c("Estimado y evaluado"  = 21,
                                "No disputó 2024/25"   = 24,
                                "Parámetros imputados" = 23)) +
  scale_fill_manual(values  = c("Estimado y evaluado"  = "#2c3e50",
                                "No disputó 2024/25"   = "#bdc3c7",
                                "Parámetros imputados" = "#f39c12")) +
  
  # eje invertido: mejor defensa arriba
  scale_y_reverse(limits = rev(rango_y),
                  expand = expansion(mult = 0.01),
                  labels = scales::label_number(decimal.mark = ",")) +
  scale_x_continuous(limits = rango_x,
                     expand = expansion(mult = 0.01),
                     labels = scales::label_number(decimal.mark = ",")) +
  
  labs(
    title    = "Ataque y defensa estimados, por equipo",
    subtitle = paste0(
      "Modelo de Maher estimado sobre 2021/22-2023/24, en escala logarítmica\n",
      "El origen es el equipo promedio de la liga; arriba y a la derecha, ",
      "mejor en ambas dimensiones"),
    x        = "Parámetro de ataque  (derecha = convierte más)",
    y        = "Parámetro de defensa  (arriba = recibe menos)",
    shape    = NULL,
    fill     = NULL
  ) +
  
  theme_minimal(base_size = 11, base_family = "serif") +
  theme(
    legend.position  = "bottom",
    legend.margin    = margin(t = -4),
    panel.grid.minor = element_blank(),
    plot.title       = element_text(size = 12),
    plot.subtitle    = element_text(color = "gray35", size = 8.5,
                                    margin = margin(b = 8)),
    axis.title       = element_text(size = 9)
  )

# La diagonal va solo con proporción fija
if (proporcion_fija) {
  g_parametros <- g_parametros +
    geom_abline(slope = 1, intercept = 0, linetype = "dotted",
                color = "gray78", linewidth = 0.4) +
    coord_fixed()
}

if (proporcion_fija) {
  ancho <- 7.0; alto <- 6.0
} else {
  ancho <- 8.5; alto <- 5.0
}

ggsave("grafico_09b_parametros_modelo.png", g_parametros,
       width = 6.5, height = 6.4, dpi = 300)
cat("Guardado: grafico_09b_parametros_modelo.png\n")

# 9. Partidos con más acierto y más error del modelo ----
# Según la probabilidad que el modelo le dio al resultado que ocurrió
aciertos_modelo <- datos_largo |>
  filter(ocurrio == 1) |>
  select(date, home_team, away_team, ftr,
         pi_mercado, prob_modelo) |>
  mutate(across(where(is.numeric), ~ round(., 4))) |>
  arrange(desc(prob_modelo))

top10_aciertos <- slice_head(aciertos_modelo, n = 10)
top10_fallos   <- slice_tail(aciertos_modelo, n = 10) |> arrange(prob_modelo)

cat("\n=== Los 10 partidos con más probabilidad para el resultado que ocurrió ===\n")
print(top10_aciertos, n = 10)

cat("\n=== Los 10 partidos con menos probabilidad para el resultado que ocurrió ===\n")
print(top10_fallos, n = 10)

write.csv(top10_aciertos, "tabla_modelo_top10_aciertos.csv", row.names = FALSE)
write.csv(top10_fallos,   "tabla_modelo_top10_fallos.csv",   row.names = FALSE)

# 10. Descriptivos de la temporada 24/25 ----

cat("\n=== Descriptivos de la Premier League 2024/25 ===\n")

# Resultados
dist_resultados <- datos |>
  count(ftr) |>
  mutate(
    resultado   = case_when(
      ftr == "H" ~ "Victoria local",
      ftr == "D" ~ "Empate",
      ftr == "A" ~ "Victoria visitante"
    ),
    porcentaje = round(n / sum(n) * 100, 1)
  ) |>
  select(resultado, n, porcentaje)

cat("\nDistribución de resultados:\n")
print(dist_resultados)

# Goles
stats_goles <- datos |>
  summarise(
    goles_totales       = sum(fthg + ftag),
    goles_por_partido   = round(mean(fthg + ftag), 3),
    goles_local_prom    = round(mean(fthg), 3),
    goles_visitante_prom = round(mean(ftag), 3),
    partidos_sin_goles  = sum(fthg + ftag == 0),
    partidos_mas_5_goles = sum(fthg + ftag > 5)
  )

cat("\nEstadísticas de goles:\n")
print(stats_goles)

# Overround
cat("\nOverround Bet365:\n")
datos |>
  summarise(
    media   = round(mean(overround) * 100, 3),
    mediana = round(median(overround) * 100, 3),
    desvio  = round(sd(overround) * 100, 3)
  ) |>
  print()

# Porcentaje de partidos que ganó el favorito del mercado
pct_favorito_gana <- datos |>
  mutate(
    favorito = case_when(
      pi_H >= pi_D & pi_H >= pi_A ~ "H",
      pi_D >= pi_H & pi_D >= pi_A ~ "D",
      TRUE                         ~ "A"
    ),
    favorito_gano = as.integer(favorito == ftr)
  ) |>
  summarise(
    partidos             = n(),
    favorito_gano_n      = sum(favorito_gano),
    favorito_gano_pct    = round(mean(favorito_gano) * 100, 1),
    # probabilidad media del favorito, para comparar con lo observado
    prob_media_favorito  = round(mean(pmax(pi_H, pi_D, pi_A)) * 100, 1)
  )

cat("\nFavorito según el mercado:\n")
print(pct_favorito_gana)
cat(sprintf("El favorito ganó el %.1f%% de los partidos; el mercado le asignaba\n",
            pct_favorito_gana$favorito_gano_pct))
cat(sprintf("en promedio un %.1f%% de probabilidad. Diferencia: %+.1f pp.\n",
            pct_favorito_gana$prob_media_favorito,
            pct_favorito_gana$favorito_gano_pct -
              pct_favorito_gana$prob_media_favorito))

# Goles por mes
goles_por_mes <- datos |>
  mutate(mes = format(as.Date(date), "%Y-%m")) |>
  group_by(mes) |>
  summarise(
    partidos          = n(),
    goles_por_partido = round(mean(fthg + ftag), 3),
    .groups = "drop"
  ) |>
  arrange(mes)

cat("\nGoles promedio por mes:\n")
print(goles_por_mes, n = Inf)

# Marcadores más frecuentes
top_marcadores <- datos |>
  mutate(marcador = paste0(fthg, "-", ftag)) |>
  count(marcador, name = "frecuencia") |>
  arrange(desc(frecuencia)) |>
  slice_head(n = 10) |>
  mutate(porcentaje = round(frecuencia / nrow(datos) * 100, 1))

cat("\nLos 10 marcadores más frecuentes:\n")
print(top_marcadores)

# Tabla descriptiva completa
tabla_descriptiva <- bind_rows(
  tibble(estadistica = "Partidos totales",                valor = as.character(nrow(datos))),
  tibble(estadistica = "Victorias locales (%)",           valor = as.character(dist_resultados$porcentaje[dist_resultados$resultado == "Victoria local"])),
  tibble(estadistica = "Empates (%)",                     valor = as.character(dist_resultados$porcentaje[dist_resultados$resultado == "Empate"])),
  tibble(estadistica = "Victorias visitante (%)",         valor = as.character(dist_resultados$porcentaje[dist_resultados$resultado == "Victoria visitante"])),
  tibble(estadistica = "Favorito del mercado ganó (%)",   valor = as.character(pct_favorito_gana$favorito_gano_pct)),
  tibble(estadistica = "Goles por partido",               valor = as.character(stats_goles$goles_por_partido)),
  tibble(estadistica = "Goles local promedio",            valor = as.character(stats_goles$goles_local_prom)),
  tibble(estadistica = "Goles visitante promedio",        valor = as.character(stats_goles$goles_visitante_prom)),
  tibble(estadistica = "Partidos sin goles",              valor = as.character(stats_goles$partidos_sin_goles)),
  tibble(estadistica = "Partidos con más de 5 goles",     valor = as.character(stats_goles$partidos_mas_5_goles)),
  tibble(estadistica = "Marcador más frecuente",          valor = top_marcadores$marcador[1]),
  tibble(estadistica = "Overround promedio (%)",          valor = as.character(round(mean(datos$overround) * 100, 3)))
)

write.csv(tabla_descriptiva,  "tabla_descriptiva_temporada.csv",  row.names = FALSE)
write.csv(goles_por_mes,      "tabla_goles_por_mes.csv",          row.names = FALSE)
write.csv(top_marcadores,     "tabla_marcadores_frecuentes.csv",  row.names = FALSE)

cat("\nListo: tablas (.csv) y gráficos (.png) guardados.\n")
