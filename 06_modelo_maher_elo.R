# Tesina - Agustín Valente (904158)
# Tarificación bajo incertidumbre en apuestas deportivas
#
# Script 06: Maher + Elo y elección del modelo final
# Usa: resultados_maher.rds (script 04), resultados_elo.rds (script 05)
#      resultados_lrt.rds (script 03), solo para comparar la verosimilitud
#
# Se comparan cuatro especificaciones:
#   M0  Maher
#   M1  Maher + diferencial de Elo
#   M2  Maher + diferencial dinámico
#   M3  Maher + diferencial inicial y dinámico
#
#   log(lambda) = media + ventaja_local + ataque_local + defensa_visitante + beta*X
#   log(mu)     = media + ataque_visitante + defensa_local - beta*X
#
# La elección se hace por validación interna: se ajusta con 21/22 y 22/23 y se evalúa
# en 23/24. La 24/25 no se usa para elegir.

library(tidyverse)

set.seed(904158)

# 1. Cargar datos ----

maher <- readRDS("resultados_maher.rds")
elo   <- readRDS("resultados_elo.rds")

datos_train_elo <- elo$datos_train_elo
datos_test_elo  <- elo$datos_test_elo

equipos   <- maher$equipos          # los 25 del entrenamiento
n_equipos <- length(equipos)

cat("Equipos en el modelo (presentes en train):", n_equipos, "\n")
cat("Partidos train:", nrow(datos_train_elo),
    "| Partidos test:", nrow(datos_test_elo), "\n")

stopifnot(all(c(datos_train_elo$home_team, datos_train_elo$away_team) %in% equipos))

# Ipswich es el único sin historial
equipos_test     <- sort(unique(c(datos_test_elo$home_team, datos_test_elo$away_team)))
equipos_nuevos   <- setdiff(equipos_test, equipos)
equipos_ausentes <- setdiff(equipos, equipos_test)

cat("Equipos nuevos en test:", paste(equipos_nuevos, collapse = ", "), "\n")
cat("Equipos de train ausentes en test:", paste(equipos_ausentes, collapse = ", "), "\n")

# 2. Preparación de datos para la verosimilitud ----
# El diferencial se divide por 100, si no beta queda muy chico para BFGS
ESCALA_ELO <- 100

# Cada ajuste usa solo los equipos que aparecen en su muestra. Un equipo sin partidos
# tendría gradiente cero y el Hessiano no se podría invertir. Los que falten al momento
# de predecir se imputan igual que Ipswich.
preparar <- function(d, covariables, eq) {
  list(
    il   = match(d$home_team, eq),
    iv   = match(d$away_team, eq),
    gl   = d$fthg,
    gv   = d$ftag,
    ftr  = d$ftr,
    X    = if (length(covariables) == 0) NULL else
             as.matrix(d[, covariables, drop = FALSE]) / ESCALA_ELO,
    n    = nrow(d)
  )
}

# Especificaciones
ESPECIFICACIONES <- list(
  M0 = list(nombre = "Maher puro",        covs = character(0)),
  M1 = list(nombre = "Maher + ΔElo",      covs = "delta_elo"),
  M2 = list(nombre = "Maher + ΔElo din.", covs = "delta_elo_din"),
  M3 = list(nombre = "Maher + ambas",     covs = c("delta_elo_ini", "delta_elo_din"))
)

# M3 lleva la parte inicial y la dinámica porque delta_elo es la suma de las dos

# 3. Verosimilitud vectorizada ----
# Orden de los parámetros:
#   1. media_global
#   2. ventaja_local
#   3. betas
#   4. ataques, sin el primer equipo (fijo en 0)
#   5. defensas, sin el primer equipo (fijo en 0)
desarmar_params <- function(params, nb, ne) {
  off <- 2 + nb
  list(
    media_global  = params[1],
    ventaja_local = params[2],
    beta          = if (nb > 0) params[3:(2 + nb)] else numeric(0),
    ataques       = c(0, params[(off + 1):(off + ne - 1)]),
    defensas      = c(0, params[(off + ne):(off + 2 * (ne - 1))])
  )
}

neg_loglik <- function(params, dat, nb, ne) {
  p <- desarmar_params(params, nb, ne)

  eta <- if (nb > 0) as.numeric(dat$X %*% p$beta) else 0

  log_lambda <- p$media_global + p$ventaja_local +
                p$ataques[dat$il] + p$defensas[dat$iv] + eta
  log_mu     <- p$media_global +
                p$ataques[dat$iv] + p$defensas[dat$il] - eta

  # por si el optimizador se va a valores extremos
  if (any(!is.finite(log_lambda)) || any(!is.finite(log_mu))) return(1e10)
  if (max(log_lambda, log_mu) > 5) return(1e10)

  -sum(dpois(dat$gl, exp(log_lambda), log = TRUE) +
       dpois(dat$gv, exp(log_mu),     log = TRUE))
}

# 4. Función de ajuste ----

ajustar <- function(datos, covs, n_arranques = 3, verbose = FALSE) {

  # equipos que aparecen en esta muestra
  eq  <- sort(unique(c(datos$home_team, datos$away_team)))
  ne  <- length(eq)
  nb  <- length(covs)
  dat <- preparar(datos, covs, eq)
  np  <- nb + 2 * ne

  mejor <- NULL

  for (s in seq_len(n_arranques)) {
    init <- c(
      log(mean(datos$fthg)),            # media global
      0.15,                             # ventaja local
      rep(0, nb),                       # betas
      rep(0, 2 * (ne - 1))              # ataques y defensas
    )
    # del segundo arranque en adelante se perturba el punto inicial
    if (s > 1) init <- init + rnorm(np, 0, 0.05)

    fit <- try(optim(
      par     = init,
      fn      = neg_loglik,
      dat     = dat, nb = nb, ne = ne,
      method  = "BFGS",
      control = list(maxit = 10000, reltol = 1e-12),
      hessian = TRUE
    ), silent = TRUE)

    if (inherits(fit, "try-error")) next
    if (is.null(mejor) || fit$value < mejor$value) mejor <- fit
  }

  stopifnot(!is.null(mejor))

  p <- desarmar_params(mejor$par, nb, ne)

  # Errores estándar de los betas
  se_beta <- rep(NA_real_, nb)
  if (nb > 0) {
    vcov <- try(solve(mejor$hessian), silent = TRUE)
    if (!inherits(vcov, "try-error")) {
      d <- diag(vcov)[3:(2 + nb)]
      se_beta <- ifelse(d > 0, sqrt(d), NA_real_)
    }
  }

  # Se centran ataques y defensas para reportarlos
  a_c <- mean(p$ataques); d_c <- mean(p$defensas)
  ataques_c  <- p$ataques  - a_c
  defensas_c <- p$defensas - d_c
  media_c    <- p$media_global + a_c + d_c

  names(ataques_c) <- names(defensas_c) <- eq

  list(
    covs          = covs,
    nb            = nb,
    k             = np,
    equipos       = eq,
    n_equipos     = ne,
    loglik        = -mejor$value,
    convergencia  = mejor$convergence,
    par           = mejor$par,
    beta          = p$beta,
    se_beta       = se_beta,
    media_global  = media_c,
    ventaja_local = p$ventaja_local,
    ataques       = ataques_c,
    defensas      = defensas_c,
    n_obs         = nrow(datos)
  )
}

# 5. Probabilidades 1X2 ----

MAX_GOLES <- 25   # igual que en el script 04

probs_1x2 <- function(lambda, mu, max_goles = MAX_GOLES) {
  g <- 0:max_goles

  # outer() pasa primero lambda, por eso la función anónima: dpois(goles, tasa)
  PL <- outer(lambda, g, \(tasa, goles) dpois(goles, tasa))  # n x (G+1)
  PV <- outer(mu,     g, \(tasa, goles) dpois(goles, tasa))

  cumPL <- t(apply(PL, 1, cumsum))
  cumPV <- t(apply(PV, 1, cumsum))

  # P(H) = suma de P(local = i) * P(visitante < i)
  menorPV <- cbind(0, cumPV[, -ncol(cumPV), drop = FALSE])
  menorPL <- cbind(0, cumPL[, -ncol(cumPL), drop = FALSE])

  pH <- rowSums(PL * menorPV)
  pD <- rowSums(PL * PV)
  pA <- rowSums(PV * menorPL)

  tot <- pH + pD + pA                      # corrige la cola truncada
  P <- cbind(prob_H = pH / tot, prob_D = pD / tot, prob_A = pA / tot)

  stopifnot(all(is.finite(P)), max(abs(rowSums(P) - 1)) < 1e-8)
  P
}

# Predicción con un modelo ajustado. Los equipos que no están en la muestra de ajuste
# se imputan con el criterio del script 04 (peso 3 a los que descendieron).
PESO_DESCENDIDOS <- 3

predecir <- function(fit, datos, verbose = FALSE) {

  eq_fit   <- fit$equipos
  eq_pred  <- sort(unique(c(datos$home_team, datos$away_team)))
  nuevos   <- setdiff(eq_pred, eq_fit)
  ausentes <- setdiff(eq_fit,  eq_pred)

  ataques  <- fit$ataques
  defensas <- fit$defensas

  if (length(nuevos) > 0) {
    pesos <- ifelse(eq_fit %in% ausentes, PESO_DESCENDIDOS, 1)
    a_imp <- weighted.mean(fit$ataques,  pesos)
    d_imp <- weighted.mean(fit$defensas, pesos)
    for (e in nuevos) {
      ataques[e]  <- a_imp
      defensas[e] <- d_imp
    }
    if (verbose) {
      cat("   Equipos imputados:", paste(nuevos, collapse = ", "),
          "| ataque =", round(a_imp, 4), "| defensa =", round(d_imp, 4), "\n")
    }
  }

  eta <- 0
  if (fit$nb > 0) {
    X   <- as.matrix(datos[, fit$covs, drop = FALSE]) / ESCALA_ELO
    eta <- as.numeric(X %*% fit$beta)
  }

  a_l <- ataques[datos$home_team];  d_v <- defensas[datos$away_team]
  a_v <- ataques[datos$away_team];  d_l <- defensas[datos$home_team]
  stopifnot(!any(is.na(c(a_l, d_v, a_v, d_l))))

  lambda <- as.numeric(exp(fit$media_global + fit$ventaja_local + a_l + d_v + eta))
  mu     <- as.numeric(exp(fit$media_global + a_v + d_l - eta))

  P <- probs_1x2(lambda, mu)

  datos |>
    mutate(lambda = lambda,
           mu     = mu,
           prob_H = P[, "prob_H"],
           prob_D = P[, "prob_D"],
           prob_A = P[, "prob_A"])
}

# 6. Métricas predictivas ----
# log-loss, RPS (tiene en cuenta el orden H > D > A) y Brier. En las tres, menor es mejor

# Pérdida de cada partido
perdidas <- function(pred) {
  pH <- pred$prob_H; pD <- pred$prob_D; pA <- pred$prob_A
  oH <- as.numeric(pred$ftr == "H")
  oD <- as.numeric(pred$ftr == "D")
  oA <- as.numeric(pred$ftr == "A")

  p_obs <- pH * oH + pD * oD + pA * oA

  tibble(
    ll    = -log(pmax(p_obs, 1e-12)),
    rps_i = ((pH - oH)^2 + ((pH + pD) - (oH + oD))^2) / 2,
    br_i  = (pH - oH)^2 + (pD - oD)^2 + (pA - oA)^2,
    ok    = as.numeric(max.col(cbind(pH, pD, pA)) == max.col(cbind(oH, oD, oA)))
  )
}

metricas <- function(pred) {
  L <- perdidas(pred)
  tibble(
    n        = nrow(pred),
    log_loss = mean(L$ll),
    rps      = mean(L$rps_i),
    brier    = mean(L$br_i),
    acierto  = mean(L$ok)
  )
}

# Contraste pareado (Diebold-Mariano) ----
# Se testea la media de las diferencias de pérdida partido a partido contra M0. Con
# modelos anidados el test es conservador (Clark y West).
comparar_pareado <- function(fits, datos_eval, etiqueta, referencia = "M0") {
  L <- map(fits, \(f) perdidas(predecir(f, datos_eval)))

  imap_dfr(L, \(li, id) {
    if (id == referencia) {
      return(tibble(muestra = etiqueta, modelo = id,
                    dif_log_loss = 0, ic_inf = NA_real_, ic_sup = NA_real_,
                    p_DM = NA_real_, dif_rps = 0, p_DM_rps = NA_real_))
    }
    d_ll  <- li$ll    - L[[referencia]]$ll
    d_rps <- li$rps_i - L[[referencia]]$rps_i
    t_ll  <- t.test(d_ll)
    t_rps <- t.test(d_rps)
    tibble(
      muestra      = etiqueta,
      modelo       = id,
      dif_log_loss = mean(d_ll),
      ic_inf       = t_ll$conf.int[1],
      ic_sup       = t_ll$conf.int[2],
      p_DM         = t_ll$p.value,
      dif_rps      = mean(d_rps),
      p_DM_rps     = t_rps$p.value
    )
  })
}

# 7. Muestras de estimación ----

temporadas_train <- sort(unique(datos_train_elo$temporada))
primera_temp     <- temporadas_train[1]
ultima_train     <- temporadas_train[length(temporadas_train)]

# Entrenamiento completo
train_full <- datos_train_elo

# Sin la primera temporada, donde el Elo todavía no dice mucho
train_sin_burnin <- datos_train_elo |> filter(temporada != primera_temp)

# Validación interna: se ajusta sin la última temporada y se evalúa en ella
val_fit <- datos_train_elo |> filter(temporada != ultima_train)
val_eval <- datos_train_elo |> filter(temporada == ultima_train)

cat("\n--- Muestras ---\n")
cat("Train completo      :", nrow(train_full), "partidos\n")
cat("Train sin", primera_temp, ":", nrow(train_sin_burnin), "partidos\n")
cat("Validación: fit =", nrow(val_fit), "| eval =", nrow(val_eval),
    "(", ultima_train, ")\n")

# Equipos que hay que imputar en cada muestra
cobertura <- function(fit_d, eval_d, etiqueta) {
  eqf <- sort(unique(c(fit_d$home_team,  fit_d$away_team)))
  eqe <- sort(unique(c(eval_d$home_team, eval_d$away_team)))
  cat(sprintf("%-28s | equipos estimados: %2d | a imputar: %s\n",
              etiqueta, length(eqf),
              if (length(setdiff(eqe, eqf)) == 0) "ninguno"
              else paste(setdiff(eqe, eqf), collapse = ", ")))
}

cat("\n--- Cobertura de equipos ---\n")
cobertura(train_full,       datos_test_elo, "train completo -> test")
cobertura(train_sin_burnin, datos_test_elo, paste("sin", primera_temp, "-> test"))
cobertura(val_fit,          val_eval,       "validación -> 2023/24")

# 8. Ajuste dentro de la muestra: LRT, AIC y BIC ----
# Va como referencia. No define el modelo porque los parámetros de equipo se estiman
# con los mismos partidos que el Elo.
ajustar_todas <- function(datos, etiqueta) {
  cat("\nAjustando especificaciones sobre", etiqueta,
      "(", nrow(datos), "partidos )...\n")
  fits <- map(ESPECIFICACIONES, \(e) ajustar(datos, e$covs))
  names(fits) <- names(ESPECIFICACIONES)
  fits
}

tabla_insample <- function(fits, datos, etiqueta) {
  n  <- nrow(datos)
  m0 <- fits$M0

  imap_dfr(fits, \(f, id) {
    LR <- 2 * (f$loglik - m0$loglik)
    df <- f$k - m0$k
    tibble(
      muestra   = etiqueta,
      modelo    = id,
      nombre    = ESPECIFICACIONES[[id]]$nombre,
      k         = f$k,
      loglik    = f$loglik,
      AIC       = -2 * f$loglik + 2 * f$k,
      BIC       = -2 * f$loglik + f$k * log(n),
      LR        = if (df > 0) LR else NA_real_,
      gl        = if (df > 0) df else NA_integer_,
      p_LRT     = if (df > 0) pchisq(LR, df, lower.tail = FALSE) else NA_real_,
      converge  = f$convergencia == 0
    )
  })
}

fits_full   <- ajustar_todas(train_full,       "train completo")
fits_sinbi  <- ajustar_todas(train_sin_burnin, paste("train sin", primera_temp))

insample <- bind_rows(
  tabla_insample(fits_full,  train_full,       "train completo"),
  tabla_insample(fits_sinbi, train_sin_burnin, paste("sin", primera_temp))
)

cat("\n=== Ajuste dentro de la muestra ===\n")
insample |>
  mutate(across(c(loglik, AIC, BIC, LR), \(x) round(x, 2)),
         p_LRT = round(p_LRT, 4)) |>
  print(width = Inf)

# Betas con su error estándar
cat("\n=== Coeficientes beta (entrenamiento completo) ===\n")
imap_dfr(fits_full, \(f, id) {
  if (f$nb == 0) return(NULL)
  tibble(
    modelo    = id,
    covariable = f$covs,
    beta      = f$beta,
    se        = f$se_beta,
    z         = f$beta / f$se_beta,
    p         = 2 * pnorm(-abs(f$beta / f$se_beta))
  )
}) |>
  mutate(across(where(is.numeric), \(x) round(x, 4))) |>
  print(width = Inf)

cat("\nBeta por cada", ESCALA_ELO, "puntos de Elo\n")

# Comparación con el script 03
cat("\n--- Comparación con el script 03 ---\n")
if (file.exists("resultados_lrt.rds")) {
  loglik_prev <- readRDS("resultados_lrt.rds")$loglik_maher
  cat("logLik Maher (script previo):", round(loglik_prev, 3), "\n")
  cat("logLik Maher (reestimado)   :", round(fits_full$M0$loglik, 3), "\n")
  cat("Diferencia                  :",
      round(fits_full$M0$loglik - loglik_prev, 4), "\n")
  if (abs(fits_full$M0$loglik - loglik_prev) > 0.05) {
    cat("Hay diferencia: alguna de las dos optimizaciones no llegó al máximo.\n")
  } else {
    cat("Coinciden.\n")
  }
} else {
  cat("No está resultados_lrt.rds, se omite la comparación.\n")
}

# 9. Selección por validación interna ----

cat("\n=== Validación interna: se evalúa en", ultima_train, "===\n")

fits_val <- map(ESPECIFICACIONES, \(e) ajustar(val_fit, e$covs))
names(fits_val) <- names(ESPECIFICACIONES)

cat("Equipos estimados en la muestra de validación:",
    fits_val$M0$n_equipos, "\n")

validacion <- imap_dfr(fits_val, \(f, id) {
  pred <- predecir(f, val_eval, verbose = (id == "M0"))
  bind_cols(
    tibble(modelo = id, nombre = ESPECIFICACIONES[[id]]$nombre),
    metricas(pred)
  )
})

stopifnot(all(is.finite(validacion$log_loss)))

base_ll <- validacion$log_loss[validacion$modelo == "M0"]

validacion <- validacion |>
  mutate(delta_log_loss = log_loss - base_ll,
         mejora_pct     = 100 * (base_ll - log_loss) / base_ll)

validacion |>
  mutate(across(where(is.numeric), \(x) round(x, 5))) |>
  print(width = Inf)

# La diferencia de log-loss puede ser ruido con 380 partidos, por eso el test pareado
cat("\n--- Contraste pareado contra M0 (validación) ---\n")
dm_val <- comparar_pareado(fits_val, val_eval, "validación")
dm_val |>
  mutate(across(where(is.numeric), \(x) round(x, 5))) |>
  print(width = Inf)

cat("\ndif_log_loss negativo: el modelo predice mejor que M0\n")

# Regla de selección. Se recorren los modelos de menor a mayor log-loss y queda el
# primero que cumpla:
#   (a) menor log-loss que M0
#   (b) contraste pareado con p < 0,10
#   (c) beta con el mismo signo con y sin la 2021/22
#
# El (c) se agregó durante el análisis, al ver que el signo se invertía. No usa datos
# de la 24/25.
ALFA_DM <- 0.10

signo_estable <- function(id) {
  if (length(ESPECIFICACIONES[[id]]$covs) == 0) return(TRUE)
  b_con <- fits_full[[id]]$beta
  b_sin <- fits_sinbi[[id]]$beta
  all(sign(b_con) == sign(b_sin))
}

orden_candidatos <- validacion |> arrange(log_loss) |> pull(modelo)

cat("\n--- Evaluación de candidatos (orden por log-loss de validación) ---\n")

modelo_sel <- "M0"
for (id in orden_candidatos) {
  if (id == "M0") {
    cat("M0: ninguna de las anteriores cumplió los tres requisitos.\n")
    modelo_sel <- "M0"
    break
  }

  p_id <- dm_val$p_DM[dm_val$modelo == id]
  d_id <- dm_val$dif_log_loss[dm_val$modelo == id]
  est  <- signo_estable(id)

  b_con <- fits_full[[id]]$beta
  b_sin <- fits_sinbi[[id]]$beta

  cat(sprintf("\n%s (%s)\n", id, ESPECIFICACIONES[[id]]$nombre))
  cat("  (a) dif log-loss vs M0:", round(d_id, 5),
      if (d_id < 0) "(sí)" else "(no)", "\n")
  cat("  (b) p contraste pareado:", round(p_id, 5),
      if (!is.na(p_id) && p_id < ALFA_DM) "(sí)" else "(no)", "\n")
  cat("  (c) signo de beta estable :",
      paste(round(b_con, 4), "vs", round(b_sin, 4), collapse = " | "),
      if (est) "(sí)" else "(no, se invierte)", "\n")

  if (d_id < 0 && !is.na(p_id) && p_id < ALFA_DM && est) {
    modelo_sel <- id
    cat("  Cumple los tres requisitos.\n")
    break
  } else {
    cat("  Descartado.\n")
  }
}

cat("\n=== Modelo seleccionado:", modelo_sel, "-",
    ESPECIFICACIONES[[modelo_sel]]$nombre, "===\n")

# 10. Sensibilidad a la primera temporada ----
# Se compara el orden de los modelos estimando con y sin la 2021/22
cat("\n=== Sensibilidad: estimación con y sin", primera_temp, "===\n")

sensibilidad <- bind_rows(
  imap_dfr(fits_full, \(f, id) bind_cols(
    tibble(muestra = "train completo", modelo = id), metricas(predecir(f, datos_test_elo))
  )),
  imap_dfr(fits_sinbi, \(f, id) bind_cols(
    tibble(muestra = paste("sin", primera_temp), modelo = id),
    metricas(predecir(f, datos_test_elo))
  ))
)

sensibilidad |>
  select(muestra, modelo, log_loss, rps, brier) |>
  pivot_wider(names_from = muestra, values_from = c(log_loss, rps, brier)) |>
  mutate(across(where(is.numeric), \(x) round(x, 5))) |>
  print(width = Inf)

# Cambio de la ventaja del modelo elegido
ll_wide <- sensibilidad |>
  select(muestra, modelo, log_loss) |>
  pivot_wider(names_from = muestra, values_from = log_loss)

col_con <- "train completo"
col_sin <- paste("sin", primera_temp)

rank_con <- ll_wide$modelo[order(ll_wide[[col_con]])]
rank_sin <- ll_wide$modelo[order(ll_wide[[col_sin]])]

cat("\nRanking con", primera_temp, ":", paste(rank_con, collapse = " > "), "\n")
cat("Ranking sin", primera_temp, ":", paste(rank_sin, collapse = " > "), "\n")

if (modelo_sel != "M0") {
  d_con <- ll_wide[[col_con]][ll_wide$modelo == modelo_sel] -
           ll_wide[[col_con]][ll_wide$modelo == "M0"]
  d_sin <- ll_wide[[col_sin]][ll_wide$modelo == modelo_sel] -
           ll_wide[[col_sin]][ll_wide$modelo == "M0"]
  cat("\nVentaja de", modelo_sel, "sobre M0 en test:\n")
  cat("  estimado con", primera_temp, ":", round(d_con, 5), "\n")
  cat("  estimado sin", primera_temp, ":", round(d_sin, 5), "\n")

  # Primero importa el signo de beta y después la magnitud
  b_con <- fits_full[[modelo_sel]]$beta
  b_sin <- fits_sinbi[[modelo_sel]]$beta
  s_con <- fits_full[[modelo_sel]]$se_beta
  s_sin <- fits_sinbi[[modelo_sel]]$se_beta

  cat("\nbeta estimado según la muestra:\n")
  cat("  con", primera_temp, "(", fits_full[[modelo_sel]]$n_obs, "partidos ):",
      paste(round(b_con, 4), "+/-", round(s_con, 4), collapse = " | "), "\n")
  cat("  sin", primera_temp, "(", fits_sinbi[[modelo_sel]]$n_obs, "partidos ):",
      paste(round(b_sin, 4), "+/-", round(s_sin, 4), collapse = " | "), "\n")

  if (!all(sign(b_con) == sign(b_sin))) {
    cat("\nEl signo de beta se invierte entre muestras.\n")
  } else if (d_con < 0 && d_sin > 0) {
    cat("\nEl signo de beta se mantiene, pero la ventaja se revierte fuera de muestra.\n")
  } else if (d_sin < 0) {
    cat("\nLa ventaja se mantiene en las dos muestras.\n")
  }
} else {
  cat("\nBeta de cada modelo con y sin la primera temporada:\n")
  for (id in c("M1", "M2", "M3")) {
    b1 <- fits_full[[id]]$beta;  b2 <- fits_sinbi[[id]]$beta
    s1 <- fits_full[[id]]$se_beta
    cat(sprintf("   %s: beta(train completo) = %s +/- %s | beta(sin %s) = %s%s\n",
                id,
                paste(round(b1, 4), collapse = ", "),
                paste(round(s1, 4), collapse = ", "),
                primera_temp,
                paste(round(b2, 4), collapse = ", "),
                if (!all(sign(b1) == sign(b2))) "   <-- signo invertido" else ""))
  }
}

# 11. Modelo final y evaluación en la 24/25 ----
# Estos resultados se reportan, no se usan para elegir
fit_final <- fits_full[[modelo_sel]]

resultados_fin <- predecir(fit_final, datos_test_elo)

cat("\n=== Evaluación en la 2024/25 ===\n")
cat("Modelo final:", ESPECIFICACIONES[[modelo_sel]]$nombre, "\n\n")

oos <- imap_dfr(fits_full, \(f, id) bind_cols(
  tibble(modelo = id, nombre = ESPECIFICACIONES[[id]]$nombre),
  metricas(predecir(f, datos_test_elo))
))

oos |>
  mutate(seleccionado = if_else(modelo == modelo_sel, "<--", ""),
         across(where(is.numeric), \(x) round(x, 5))) |>
  print(width = Inf)

cat("\n--- Contraste pareado contra M0 (test 2024/25) ---\n")
dm_oos <- comparar_pareado(fits_full, datos_test_elo, "test 2024/25")
dm_oos |>
  mutate(across(where(is.numeric), \(x) round(x, 5))) |>
  print(width = Inf)

# 12. Calibración del modelo final ----

cat("\n=== 12.1 Calibración agregada por resultado ===\n")

calib_agregada <- resultados_fin |>
  summarise(
    pred_H = mean(prob_H), obs_H = mean(ftr == "H"),
    pred_D = mean(prob_D), obs_D = mean(ftr == "D"),
    pred_A = mean(prob_A), obs_A = mean(ftr == "A")
  ) |>
  pivot_longer(everything(),
               names_to = c(".value", "resultado"),
               names_sep = "_") |>
  mutate(brecha = pred - obs,
         across(where(is.numeric), \(x) round(x, 4)))

print(calib_agregada)

# Cada partido tiene su propia probabilidad, así que la cantidad de ocurrencias es una
# Poisson-binomial. Con binom.test() la varianza quedaría sobreestimada.
cat("\nContraste de calibración (z de Poisson-binomial):\n")
calib_test <- map_dfr(c("H", "D", "A"), \(r) {
  p_i   <- resultados_fin[[paste0("prob_", r)]]
  obs_n <- sum(resultados_fin$ftr == r)
  esp_n <- sum(p_i)
  sd_n  <- sqrt(sum(p_i * (1 - p_i)))
  z     <- (obs_n - esp_n) / sd_n
  tibble(resultado = r,
         observado = obs_n,
         esperado  = round(esp_n, 1),
         sd        = round(sd_n, 2),
         z         = round(z, 3),
         p         = round(2 * pnorm(-abs(z)), 4))
})
print(calib_test)

cat("\n=== 12.2 Calibración por deciles de P(H) ===\n")

resultados_fin |>
  mutate(bin = cut(prob_H, breaks = seq(0, 1, by = 0.1), include.lowest = TRUE)) |>
  group_by(bin) |>
  summarise(n = n(),
            esperado  = round(mean(prob_H), 3),
            observado = round(mean(ftr == "H"), 3),
            .groups = "drop") |>
  print()

cat("\n=== 12.3 Marcadores bajos ===\n")
# El Poisson independiente suele subestimar 0-0 y 1-1, y sobreestimar 1-0 y 0-1
marcadores <- tibble(gl = c(0, 1, 0, 1), gv = c(0, 0, 1, 1)) |>
  mutate(
    marcador  = paste0(gl, "-", gv),
    observado = map2_dbl(gl, gv, \(a, b)
                  mean(resultados_fin$fthg == a & resultados_fin$ftag == b)),
    esperado  = map2_dbl(gl, gv, \(a, b)
                  mean(dpois(a, resultados_fin$lambda) *
                       dpois(b, resultados_fin$mu)))
  ) |>
  mutate(brecha = round(observado - esperado, 4),
         across(c(observado, esperado), \(x) round(x, 4))) |>
  select(marcador, observado, esperado, brecha)

print(marcadores)

# 13. Gráficos ----

# 13.1 Calibración
g_calib <- resultados_fin |>
  mutate(bin = cut(prob_H, breaks = seq(0, 1, by = 0.1), include.lowest = TRUE)) |>
  group_by(bin) |>
  summarise(n = n(), esperado = mean(prob_H),
            observado = mean(ftr == "H"), .groups = "drop") |>
  ggplot(aes(x = esperado, y = observado, size = n)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray40") +
  geom_point(alpha = 0.8, color = "#2980b9") +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(title    = paste0("Calibración de P(victoria local) - ",
                         ESPECIFICACIONES[[modelo_sel]]$nombre),
       subtitle = "Temporada 2024/25 | Puntos bajo la diagonal = sobreestimación del local",
       x = "Probabilidad predicha", y = "Frecuencia observada", size = "n") +
  theme_minimal()

print(g_calib)

# 13.2 Cuánto cambian las probabilidades al sumar el Elo
pred_M0  <- predecir(fits_full$M0, datos_test_elo)
pred_sel <- resultados_fin
comparable <- modelo_sel != "M0"

if (comparable) {
  dif_p <- pred_sel$prob_H - pred_M0$prob_H

  g_comparacion <- tibble(p_M0 = pred_M0$prob_H, p_sel = pred_sel$prob_H,
                          dif = dif_p) |>
    ggplot(aes(x = p_M0, y = p_sel, color = abs(dif))) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#e74c3c") +
    geom_point(alpha = 0.6, size = 1.6) +
    scale_color_viridis_c(option = "viridis", direction = -1) +
    coord_equal() +
    labs(title    = paste0("P(victoria local): Maher puro vs ",
                           ESPECIFICACIONES[[modelo_sel]]$nombre),
         subtitle = paste0("Temporada 2024/25 | desplazamiento medio: ",
                           round(mean(abs(dif_p)), 4),
                           " | máximo: ", round(max(abs(dif_p)), 3)),
         x = "P(H) - Maher puro",
         y = paste0("P(H) - ", ESPECIFICACIONES[[modelo_sel]]$nombre),
         color = "|Δ|") +
    theme_minimal()

  print(g_comparacion)

  cat("\n=== Cuánto cambian las probabilidades con el Elo ===\n")
  cat("Desplazamiento de P(H) respecto de Maher puro:\n")
  cat("  medio  :", round(mean(abs(dif_p)), 4), "\n")
  cat("  mediano:", round(median(abs(dif_p)), 4), "\n")
  cat("  máximo :", round(max(abs(dif_p)), 4), "\n")
}

# 13.3 Log-loss por especificación
g_metricas <- bind_rows(
  validacion |> select(modelo, log_loss) |> mutate(muestra = paste("Validación", ultima_train)),
  oos        |> select(modelo, log_loss) |> mutate(muestra = "Test 2024/25")
) |>
  ggplot(aes(x = modelo, y = log_loss, fill = muestra)) +
  geom_col(position = "dodge", alpha = 0.85) +
  coord_cartesian(ylim = c(min(c(validacion$log_loss, oos$log_loss)) * 0.98,
                           max(c(validacion$log_loss, oos$log_loss)) * 1.02)) +
  scale_fill_manual(values = c("#2980b9", "#e74c3c")) +
  labs(title    = "Log-loss por especificación",
       subtitle = "Menor es mejor | La selección se hizo sobre validación, no sobre test",
       x = NULL, y = "Log-loss", fill = NULL) +
  theme_minimal()

print(g_metricas)

# 14. Guardar ----

# Parámetros con Ipswich imputado
eq_fit_final <- fit_final$equipos
nuevos_final <- setdiff(equipos_test, eq_fit_final)
ausent_final <- setdiff(eq_fit_final, equipos_test)

pesos_imp    <- ifelse(eq_fit_final %in% ausent_final, PESO_DESCENDIDOS, 1)
ataques_fin  <- fit_final$ataques
defensas_fin <- fit_final$defensas
for (eq in nuevos_final) {
  ataques_fin[eq]  <- weighted.mean(fit_final$ataques,  pesos_imp)
  defensas_fin[eq] <- weighted.mean(fit_final$defensas, pesos_imp)
}

# Los parámetros guardados tienen que dar las mismas tasas que resultados_fin
eta_chk <- if (fit_final$nb > 0) {
  as.numeric(
    (as.matrix(datos_test_elo[, fit_final$covs, drop = FALSE]) / ESCALA_ELO) %*%
      fit_final$beta
  )
} else 0

lambda_chk <- as.numeric(exp(
  fit_final$media_global + fit_final$ventaja_local +
    ataques_fin[datos_test_elo$home_team] +
    defensas_fin[datos_test_elo$away_team] + eta_chk
))

stopifnot(max(abs(lambda_chk - resultados_fin$lambda)) < 1e-10)
cat("\nChequeo de los parámetros guardados: OK\n")

saveRDS(
  list(
    resultados_fin    = resultados_fin,
    modelo_final      = modelo_sel,
    nombre_modelo     = ESPECIFICACIONES[[modelo_sel]]$nombre,
    covariables       = fit_final$covs,
    escala_elo        = ESCALA_ELO,

    media_global_fin  = fit_final$media_global,
    ventaja_local_fin = fit_final$ventaja_local,
    beta_fin          = fit_final$beta,
    se_beta_fin       = fit_final$se_beta,
    ataques_fin       = ataques_fin,
    defensas_fin      = defensas_fin,

    # comparación de modelos
    fits_train_full   = fits_full,
    fits_sin_burnin   = fits_sinbi,
    fits_validacion   = fits_val,
    tabla_insample    = insample,
    tabla_validacion  = validacion,
    tabla_oos         = oos,
    tabla_sensibilidad= sensibilidad,

    # contrastes pareados
    dm_validacion     = dm_val,
    dm_test           = dm_oos,

    # diagnósticos
    calibracion       = calib_agregada,
    calibracion_test  = calib_test,
    marcadores_bajos  = marcadores,

    criterio_seleccion = paste(
      "Tres requisitos simultáneos: (a) menor log-loss",
      "sobre validación interna (fit hasta", ultima_train, "excluida,",
      "evaluación sobre", ultima_train, "); (b) contraste pareado de",
      "Diebold-Mariano contra M0 que respalde la mejora (alfa =", ALFA_DM,
      "); (c) signo de beta estable entre las muestras de estimación con y",
      "sin", primera_temp, ". Los requisitos (a) y (b) se fijaron antes de",
      "estimar las especificaciones; el (c) se incorporó durante el análisis",
      "como exigencia estándar de estabilidad paramétrica y opera solo sobre",
      "las muestras de estimación. El test 2024/25 no participó de la selección."),

    estabilidad_beta = imap_dfr(ESPECIFICACIONES, \(e, id) {
      if (length(e$covs) == 0) return(NULL)
      tibble(modelo = id, covariable = e$covs,
             beta_train_completo = fits_full[[id]]$beta,
             se_train_completo   = fits_full[[id]]$se_beta,
             beta_sin_burnin     = fits_sinbi[[id]]$beta,
             se_sin_burnin       = fits_sinbi[[id]]$se_beta,
             signo_estable = sign(fits_full[[id]]$beta) ==
                             sign(fits_sinbi[[id]]$beta))
    }),

    advertencias = c(
      "En M1 el signo de beta cambia al sacar la 2021/22, por eso no se elige.",
      "El Poisson independiente puede subestimar 0-0 y 1-1 (ver marcadores_bajos).",
      paste("LRT, AIC y BIC no se usan para elegir: los parámetros de equipo se",
            "estiman con los mismos partidos que el Elo."),
      "Ipswich imputado con el criterio del script 04 (peso 3 a los descendidos)."
    )
  ),
  "resultados_modelo_final.rds"
)

cat("\nGuardado: resultados_modelo_final.rds\n")
cat("Modelo final:", modelo_sel, "-", ESPECIFICACIONES[[modelo_sel]]$nombre, "\n")
if (fit_final$nb > 0) {
  cat("beta (por", ESCALA_ELO, "pts de dif. de Elo):",
      paste(fit_final$covs, "=", round(fit_final$beta, 4), collapse = " | "), "\n")
}
