# Tesina - Agustín Valente (904158)
# Tarificación bajo incertidumbre en apuestas deportivas
#
# Script 03: significatividad de rho
# Usa: resultados_dc.rds (script 02)
#
# Se prueba la estimación con distintos valores iniciales, se hace el test de razón
# de verosimilitudes contra rho = 0 y se arma el perfil de verosimilitud.
# Son 12 optimizaciones, tarda entre 20 y 25 minutos. Para una corrida más corta se
# puede achicar grilla_rho en la sección 5.

library(tidyverse)

# 1. Cargar resultados del script 02 ----

dc <- readRDS("resultados_dc.rds")

resultado_dc         <- dc$resultado_dc
log_verosimilitud_dc <- dc$log_verosimilitud_dc
tau                  <- dc$tau   # la usa log_verosimilitud_dc
datos_train          <- dc$datos_train
equipos              <- dc$equipos
n_equipos            <- dc$n_equipos

loglik_dc <- -resultado_dc$value
rho_hat   <- resultado_dc$par[3]

cat("Log-verosimilitud del modelo con tau:", round(loglik_dc, 2), "\n")
cat("Rho estimado (script 02):          ", round(rho_hat, 6), "\n")

# 2. Prueba de robustez de rho ----
# Se reoptimiza desde distintos valores de rho para descartar un óptimo local. Los
# resultados difieren recién en el cuarto decimal; esa dispersión se compara con el
# error estándar en la sección 3.
cat("\n=== Prueba de robustez de rho ===\n")
cat("Se re-optimiza desde distintos valores iniciales de rho.\n\n")

valores_rho_init <- c(-0.5, -0.2, -0.1, 0, 0.1, 0.2)

resultados_robustez <- tibble(
  rho_inicial  = numeric(),
  rho_estimado = numeric(),
  log_verosim  = numeric(),
  convergio    = logical()
)

for (rho_init in valores_rho_init) {
  cat("Rho inicial:", rho_init, "-> optimizando...\n")

  params_test <- c(
    log(mean(datos_train$fthg)),  # media global
    0.1,                          # ventaja local
    rho_init,                     # valor que se va cambiando
    rep(0, n_equipos - 1),        # ataques
    rep(0, n_equipos)             # defensas
  )

  res <- optim(
    par     = params_test,
    fn      = log_verosimilitud_dc,
    datos   = datos_train,
    equipos = equipos,
    method  = "BFGS",
    control = list(maxit = 5000, trace = 0)
  )

  resultados_robustez <- resultados_robustez |>
    add_row(
      rho_inicial  = rho_init,
      rho_estimado = res$par[3],
      log_verosim  = -res$value,
      convergio    = res$convergence == 0
    )
}

cat("\n--- Tabla de resultados ---\n")
resultados_robustez |>
  mutate(rho_estimado = round(rho_estimado, 6),
         log_verosim  = round(log_verosim, 4)) |>
  print()

dispersion_rho <- diff(range(resultados_robustez$rho_estimado))

cat("\n--- Resumen ---\n")
cat("Todos convergieron:                  ", all(resultados_robustez$convergio), "\n")
cat("Dispersión de rho (máx - mín):       ", round(dispersion_rho, 6), "\n")
cat("Dispersión de la log-verosimilitud:  ",
    round(diff(range(resultados_robustez$log_verosim)), 6), "\n")

# Gráfico de robustez
rango_y <- range(resultados_robustez$rho_estimado)
resultados_robustez |>
  ggplot(aes(x = rho_inicial, y = rho_estimado)) +
  geom_hline(yintercept = rho_hat, linetype = "dashed", color = "#e74c3c") +
  geom_point(size = 4, color = "#2c3e50") +
  annotate("text",
           x     = min(valores_rho_init),
           y     = rho_hat + 0.15 * diff(rango_y),
           label = paste("Estimación del Script 02:", round(rho_hat, 5)),
           color = "#e74c3c", hjust = 0, size = 3.5) +
  labs(
    title    = "Robustez del parámetro ρ frente al valor inicial",
    subtitle = "Poisson con corrección τ | Premier League 2021/22 - 2023/24",
    x        = "Valor inicial de rho",
    y        = "Rho estimado"
  ) +
  theme_minimal()

# 3. Test de razón de verosimilitudes (LRT) ----
# H0: rho = 0 (Maher)
# H1: rho distinto de 0 (corrección tau)
# LR = 2 * (logLik_tau - logLik_Maher), chi cuadrado con 1 grado de libertad
cat("\n=== Test de razón de verosimilitudes ===\n")

# Misma verosimilitud del script 02 pero con rho fijo, así los modelos quedan anidados
# params_sin_rho: media_global, ventaja_local, n-1 ataques, n defensas
log_verosim_rho_fijo <- function(params_sin_rho, datos, equipos, rho_fijo) {
  log_verosimilitud_dc(
    c(params_sin_rho[1:2], rho_fijo, params_sin_rho[-(1:2)]),
    datos, equipos
  )
}

estimar_con_rho_fijo <- function(rho_fijo) {
  optim(
    par      = c(log(mean(datos_train$fthg)), 0.1,
                 rep(0, n_equipos - 1), rep(0, n_equipos)),
    fn       = log_verosim_rho_fijo,
    datos    = datos_train,
    equipos  = equipos,
    rho_fijo = rho_fijo,
    method   = "BFGS",
    control  = list(maxit = 5000, trace = 0)
  )
}

cat("Estimando el modelo restringido (Maher, rho = 0)...\n")

resultado_maher <- estimar_con_rho_fijo(0)
loglik_maher    <- -resultado_maher$value

cat("¿Convergió?", if (resultado_maher$convergence == 0) "sí" else "no, revisar", "\n")
cat("Log-verosimilitud Maher (rho = 0):", round(loglik_maher, 4), "\n")
cat("Log-verosimilitud con tau:          ", round(loglik_dc,    4), "\n")

# El modelo completo no puede ajustar peor que el restringido
if (loglik_dc < loglik_maher) {
  warning("El modelo restringido ajusta mejor que el completo (LR < 0). ",
          "La optimización del script 02 no convergió al óptimo. ",
          "Revisar antes de interpretar el test.")
} else {
  cat("Chequeo de anidamiento: OK\n")
}

# Estadístico y p-valor
LR      <- 2 * (loglik_dc - loglik_maher)
p_valor <- pchisq(LR, df = 1, lower.tail = FALSE)

cat("\n--- Resultado del test ---\n")
cat("Estadístico LR:     ", round(LR,      4), "\n")
cat("Grados de libertad:  1\n")
cat("P-valor:            ", round(p_valor, 4), "\n")

cat("\n--- Interpretación ---\n")
if (p_valor < 0.05) {
  cat("Rho es significativo (p =", round(p_valor, 4), "): se justifica la corrección tau.\n")
} else {
  cat("Rho no es significativo (p =", round(p_valor, 4), "): alcanza con el modelo de Maher.\n")
}

# Error estándar aproximado de rho. Si el perfil es cuadrático, LR = (rho / EE)^2
ee_rho_aprox <- abs(rho_hat) / sqrt(LR)

cat("\n--- Escala de la dispersión del optimizador ---\n")
cat("Error estándar aproximado de rho:", round(ee_rho_aprox, 4), "\n")
cat(sprintf("Dispersión entre corridas (sección 2): %.6f = %.2f%% de un EE\n",
            dispersion_rho, dispersion_rho / ee_rho_aprox * 100))

# 4. Parámetros del modelo final, normalizados ----
# Igual que en el script 02: ataques y defensas centrados en 0
p_m             <- resultado_maher$par
media_global_m  <- p_m[1]
ventaja_local_m <- p_m[2]
ataques_m       <- c(0, p_m[3:(n_equipos + 1)])
defensas_m      <- p_m[(n_equipos + 2):(2 * n_equipos + 1)]
names(ataques_m)  <- equipos
names(defensas_m) <- equipos

c_ataque_m  <- mean(ataques_m)
c_defensa_m <- mean(defensas_m)

ataques_m      <- ataques_m  - c_ataque_m
defensas_m     <- defensas_m - c_defensa_m
media_global_m <- media_global_m + c_ataque_m + c_defensa_m

cat("\n--- Parámetros del modelo final (Maher), normalizados ---\n")
cat("Media global (log):", round(media_global_m, 4), "\n")
cat("  -> equipo promedio de local:    ",
    round(exp(media_global_m + ventaja_local_m), 3), "goles\n")
cat("  -> equipo promedio de visitante:",
    round(exp(media_global_m), 3), "goles\n")
cat("Ventaja local (log):", round(ventaja_local_m, 4),
    "-> factor multiplicativo:", round(exp(ventaja_local_m), 3), "\n")
cat("Medias tras normalizar -> ataques:", round(mean(ataques_m), 10),
    "| defensas:", round(mean(defensas_m), 10), "(ambas deben ser 0)\n")

# Medias ajustadas vs observadas, para controlar los índices
lambdas_aj <- exp(media_global_m + ataques_m[datos_train$home_team] +
                  defensas_m[datos_train$away_team] + ventaja_local_m)
mus_aj     <- exp(media_global_m + ataques_m[datos_train$away_team] +
                  defensas_m[datos_train$home_team])

cat(sprintf("\nMedias ajustadas vs observadas -> local: %.4f / %.4f | visitante: %.4f / %.4f\n",
            mean(lambdas_aj), mean(datos_train$fthg),
            mean(mus_aj),     mean(datos_train$ftag)))

if (max(abs(c(mean(lambdas_aj) - mean(datos_train$fthg),
              mean(mus_aj)     - mean(datos_train$ftag)))) > 0.02) {
  warning("Las medias ajustadas no reproducen las observadas. ",
          "Revisar los índices de extracción de ataques y defensas.")
} else {
  cat("Chequeo de medias ajustadas: OK\n")
}

# 5. Perfil de verosimilitud de rho e intervalo de confianza ----
# Para cada rho de la grilla se reestiman los otros 51 parámetros. El IC del 95% son
# los rho con LR menor a 3,841 (cuantil 0,95 de la chi cuadrado con 1 gl).
grilla_rho <- c(-0.15, -0.10, -0.05, 0, 0.05, 0.10, 0.15)

cat("\n=== Perfil de verosimilitud de rho ===\n")
cat("Optimizando", length(grilla_rho), "puntos de la grilla...\n")

perfil_rho <- map_dfr(grilla_rho, function(r) {
  cat("  rho fijo =", r, "\n")
  # rho = 0 ya se estimó en la sección 3
  res <- if (r == 0) resultado_maher else estimar_con_rho_fijo(r)
  tibble(rho = r, loglik_perfil = -res$value, convergio = res$convergence == 0)
})

perfil_rho <- perfil_rho |>
  mutate(LR_perfil = 2 * (loglik_dc - loglik_perfil))

cat("\n--- Perfil de verosimilitud ---\n")
print(perfil_rho |> mutate(across(where(is.numeric), \(x) round(x, 4))))

if (!all(perfil_rho$convergio)) {
  warning("Algún punto de la grilla no convergió. Revisar antes de interpretar el IC.")
}

# IC del 95%, interpolando sobre el perfil
umbral_chi2 <- qchisq(0.95, df = 1)

rama_izq <- perfil_rho |> filter(rho <= rho_hat)
rama_der <- perfil_rho |> filter(rho >= rho_hat)

ic_inf <- if (max(rama_izq$LR_perfil) >= umbral_chi2) {
  approx(x = rama_izq$LR_perfil, y = rama_izq$rho, xout = umbral_chi2)$y
} else NA_real_

ic_sup <- if (max(rama_der$LR_perfil) >= umbral_chi2) {
  approx(x = rama_der$LR_perfil, y = rama_der$rho, xout = umbral_chi2)$y
} else NA_real_

cat("\n--- Intervalo de confianza al 95% para rho ---\n")
if (is.na(ic_inf) || is.na(ic_sup)) {
  cat("La grilla no cubre el umbral chi2 en alguna rama. Ampliar grilla_rho:\n")
  cat("  LR máximo alcanzado - rama izquierda:", round(max(rama_izq$LR_perfil), 3),
      "| rama derecha:", round(max(rama_der$LR_perfil), 3),
      "| umbral:", round(umbral_chi2, 3), "\n")
} else {
  cat(sprintf("  rho_hat = %.5f   IC95 = (%.4f , %.4f)   amplitud = %.4f\n",
              rho_hat, ic_inf, ic_sup, ic_sup - ic_inf))
}

# Comparación con el IC de Wald que sale del error estándar aproximado
cat("\n--- Comparación con la aproximación cuadrática (sección 3) ---\n")
cat(sprintf("  IC95 de Wald aproximado: (%.4f , %.4f)\n",
            rho_hat - qnorm(0.975) * ee_rho_aprox,
            rho_hat + qnorm(0.975) * ee_rho_aprox))

# Gráfico del perfil
perfil_rho |>
  ggplot(aes(x = rho, y = LR_perfil)) +
  geom_line(color = "#2c3e50") +
  geom_point(size = 2.5, color = "#2c3e50") +
  geom_hline(yintercept = umbral_chi2, linetype = "dashed", color = "#e74c3c") +
  geom_vline(xintercept = rho_hat, linetype = "dotted", color = "#2c3e50") +
  annotate("text", x = min(grilla_rho), y = umbral_chi2,
           label = "χ²(1) al 95% = 3,841", color = "#e74c3c",
           hjust = 0, vjust = -0.5, size = 3.5) +
  labs(
    title    = "Verosimilitud perfilada del parámetro ρ",
    subtitle = "Los ρ por debajo de la línea son compatibles con los datos al 95%",
    x        = "ρ",
    y        = "Estadístico LR = 2 (logLik máx − logLik perfilada)"
  ) +
  theme_minimal()

# 6. Guardar para el script 04 ----

log_verosimilitud_maher <- function(params, datos, equipos) {
  log_verosim_rho_fijo(params, datos, equipos, rho_fijo = 0)
}

saveRDS(
  list(
    log_verosimilitud_maher = log_verosimilitud_maher,
    log_verosim_rho_fijo    = log_verosim_rho_fijo,
    loglik_maher            = loglik_maher,
    loglik_dc               = loglik_dc,
    LR                      = LR,
    p_valor                 = p_valor,
    resultado_maher         = resultado_maher,
    rho_hat                 = rho_hat,
    ee_rho_aprox            = ee_rho_aprox,
    perfil_rho              = perfil_rho,
    ic95_rho                = c(inf = ic_inf, sup = ic_sup),
    # parámetros normalizados
    media_global_norm       = media_global_m,
    ventaja_local           = ventaja_local_m,
    ataques_norm            = ataques_m,
    defensas_norm           = defensas_m,
    c_ataque                = c_ataque_m,
    c_defensa               = c_defensa_m,
    resultados_robustez     = resultados_robustez
  ),
  "resultados_lrt.rds"
)

cat("\nGuardado: resultados_lrt.rds\n")
