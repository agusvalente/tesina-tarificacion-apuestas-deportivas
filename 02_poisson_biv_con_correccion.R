# Tesina - Agustín Valente (904158)
# Tarificación bajo incertidumbre en apuestas deportivas
#
# Script 02: modelo de Poisson con la corrección tau de Dixon y Coles
# Usa: datos_train.rds y datos_test.rds (script 01)
#
# Es el modelo de Maher (1982) más la corrección para marcadores bajos (parámetro
# rho). No se implementa la ponderación temporal que también proponen Dixon y
# Coles (1997), queda como limitación del trabajo.

library(tidyverse)

# 1. Cargar datos ----

datos_train <- readRDS("datos_train.rds")   # 21/22 a 23/24
datos_test  <- readRDS("datos_test.rds")    # 24/25

equipos   <- sort(unique(c(datos_train$home_team, datos_train$away_team)))
n_equipos <- length(equipos)

cat("Partidos de entrenamiento:", nrow(datos_train), "\n")
cat("Equipos en entrenamiento: ", n_equipos, "\n")

# Partidos por equipo. Por los ascensos y descensos aparecen 25 equipos y no todos
# jugaron las tres temporadas, así que algunos parámetros son menos precisos.
partidos_por_equipo <- datos_train |>
  pivot_longer(c(home_team, away_team), values_to = "equipo") |>
  count(equipo, name = "partidos") |>
  arrange(partidos, equipo)

cat("\n--- Partidos por equipo en el entrenamiento ---\n")
print(partidos_por_equipo, n = Inf)

cat(sprintf(
  "\nRango: %d a %d partidos. Equipos con menos de 114 partidos (no jugaron\nlas tres temporadas): %d de %d.\n",
  min(partidos_por_equipo$partidos),
  max(partidos_por_equipo$partidos),
  sum(partidos_por_equipo$partidos < 114),
  n_equipos
))

# 2. Función de log-verosimilitud con corrección tau ----
# Goles_local     ~ Poisson(lambda)
# Goles_visitante ~ Poisson(mu)
#
#   log(lambda) = media_global + ataque_local + defensa_visitante + ventaja_local
#   log(mu)     = media_global + ataque_visitante + defensa_local
#
# Fijar en 0 el ataque del primer equipo no alcanza para identificar el modelo:
# si se suma d a media_global y se resta d a todas las defensas, lambda y mu no
# cambian. Por eso después de estimar se centran ataques y defensas en 0 (3.1).

# Corrección tau: solo afecta a 0-0, 1-0, 0-1 y 1-1
tau <- function(goles_l, goles_v, lambda, mu, rho) {
  if      (goles_l == 0 & goles_v == 0) { 1 - lambda * mu * rho }
  else if (goles_l == 1 & goles_v == 0) { 1 + mu * rho          }
  else if (goles_l == 0 & goles_v == 1) { 1 + lambda * rho      }
  else if (goles_l == 1 & goles_v == 1) { 1 - rho               }
  else                                  { 1                      }
}

log_verosimilitud_dc <- function(params, datos, equipos) {

  n_equipos <- length(equipos)

  media_global  <- params[1]
  ventaja_local <- params[2]
  rho           <- params[3]

  # el ataque del primer equipo queda fijo en 0
  ataques  <- c(0, params[4:(n_equipos + 2)])
  names(ataques) <- equipos

  defensas <- params[(n_equipos + 3):(2 * n_equipos + 2)]
  names(defensas) <- equipos

  log_lik <- 0

  for (i in seq_len(nrow(datos))) {
    local     <- datos$home_team[i]
    visitante <- datos$away_team[i]
    goles_l   <- datos$fthg[i]
    goles_v   <- datos$ftag[i]

    lambda <- exp(media_global + ataques[local]     + defensas[visitante] + ventaja_local)
    mu     <- exp(media_global + ataques[visitante] + defensas[local])

    correccion <- tau(goles_l, goles_v, lambda, mu, rho)

    # Si tau sale del dominio se penaliza de forma creciente. Con una constante el
    # gradiente es cero y BFGS se puede trabar.
    if (correccion <= 0) return(1e6 + 1e6 * abs(correccion))

    log_lik <- log_lik +
      log(correccion) +
      dpois(goles_l, lambda, log = TRUE) +
      dpois(goles_v, mu,     log = TRUE)
  }

  return(-log_lik)  # optim() minimiza
}

# 3. Optimización ----

params_init_dc <- c(
  log(mean(datos_train$fthg)),  # media global
  0.1,                          # ventaja local
  -0.1,                         # rho, negativo en Dixon y Coles
  rep(0, n_equipos - 1),        # ataques (el primero está fijo)
  rep(0, n_equipos)             # defensas
)

cat("\nOptimizando (puede tardar 2-3 minutos)...\n")

resultado_dc <- optim(
  par     = params_init_dc,
  fn      = log_verosimilitud_dc,
  datos   = datos_train,
  equipos = equipos,
  method  = "BFGS",
  control = list(maxit = 5000, trace = 1)
)

cat("\n¿Convergió?", if (resultado_dc$convergence == 0) "sí" else "no, revisar", "\n")
cat("Log-verosimilitud:", round(-resultado_dc$value, 2), "\n")

# Parámetros sin normalizar
params_dc     <- resultado_dc$par
media_global  <- params_dc[1]
ventaja_local <- params_dc[2]
rho           <- params_dc[3]
ataques       <- c(0, params_dc[4:(n_equipos + 2)])
defensas      <- params_dc[(n_equipos + 3):(2 * n_equipos + 2)]
names(ataques)  <- equipos
names(defensas) <- equipos

# 3.1 Normalización ----
# Se centran ataques y defensas para que el 0 sea el promedio de la liga:
#   ataque > 0  marca más que el promedio
#   defensa < 0 recibe menos que el promedio
# lambda, mu, rho y la verosimilitud no cambian.
c_ataque  <- mean(ataques)
c_defensa <- mean(defensas)

ataques      <- ataques  - c_ataque
defensas     <- defensas - c_defensa
media_global <- media_global + c_ataque + c_defensa

cat("\n--- Normalización de identificación ---\n")
cat("Desplazamiento de ataques:  ", round(c_ataque,  4), "\n")
cat("Desplazamiento de defensas: ", round(c_defensa, 4), "\n")
cat("Medias tras normalizar -> ataques:", round(mean(ataques), 10),
    "| defensas:", round(mean(defensas), 10), "(ambas deben ser 0)\n")

cat("\n--- Parámetros globales (normalizados) ---\n")
cat("Media global (log):", round(media_global, 4), "\n")
cat("  -> equipo promedio de visitante:", round(exp(media_global), 3), "goles\n")
cat("  -> equipo promedio de local:    ",
    round(exp(media_global + ventaja_local), 3), "goles\n")
cat("Ventaja local (log):", round(ventaja_local, 4),
    "-> factor multiplicativo:", round(exp(ventaja_local), 3), "\n")
cat("Rho (corrección tau):", round(rho, 4), "\n")

# Medias ajustadas vs observadas. Tienen que dar casi iguales; si no, hay un error
# en los índices. Ojo que exp(media_global + ventaja_local) no es comparable con la
# media observada: es la tasa entre dos equipos promedio y queda por debajo
# (desigualdad de Jensen).
lambdas_aj <- exp(media_global + ataques[datos_train$home_team] +
                  defensas[datos_train$away_team] + ventaja_local)
mus_aj     <- exp(media_global + ataques[datos_train$away_team] +
                  defensas[datos_train$home_team])

cat("\n--- Contraste: medias ajustadas vs observadas ---\n")
cat(sprintf("  Goles de local     - ajustado: %.4f | observado: %.4f | dif: %+.4f\n",
            mean(lambdas_aj), mean(datos_train$fthg),
            mean(lambdas_aj) - mean(datos_train$fthg)))
cat(sprintf("  Goles de visitante - ajustado: %.4f | observado: %.4f | dif: %+.4f\n",
            mean(mus_aj), mean(datos_train$ftag),
            mean(mus_aj) - mean(datos_train$ftag)))

if (max(abs(c(mean(lambdas_aj) - mean(datos_train$fthg),
              mean(mus_aj)     - mean(datos_train$ftag)))) > 0.02) {
  warning("Las medias ajustadas no reproducen las observadas. ",
          "Revisar los índices de extracción de ataques y defensas.")
}

# Dos equipos promedio
cat(sprintf("\n  Par promedio-promedio -> local: %.3f | visitante: %.3f\n",
            exp(media_global + ventaja_local), exp(media_global)))
cat("  (quedan por debajo de las medias observadas por Jensen)\n")

# 4. Verificación de la dirección plana ----
# Se mueve media_global en d y las defensas en -d: la verosimilitud no debería cambiar
idx_defensas <- (n_equipos + 3):(2 * n_equipos + 2)
nll_opt      <- log_verosimilitud_dc(params_dc, datos_train, equipos)

chequeo_plano <- map_dfr(c(-1.3, -0.5, 0.5, 2.0), function(d) {
  p        <- params_dc
  p[1]     <- p[1] + d
  p[idx_defensas] <- p[idx_defensas] - d
  tibble(d = d,
         nll_desplazada = log_verosimilitud_dc(p, datos_train, equipos),
         diferencia     = log_verosimilitud_dc(p, datos_train, equipos) - nll_opt)
})

cat("\n--- Chequeo de la dirección plana ---\n")
cat("NLL en el óptimo:", format(nll_opt, digits = 12), "\n")
print(chequeo_plano)

if (max(abs(chequeo_plano$diferencia)) < 1e-6) {
  cat("La dirección es plana, las diferencias son error numérico.\n")
} else {
  warning("La dirección no resultó plana. Revisar los índices de idx_defensas ",
          "antes de usar los parámetros normalizados.")
}

# 5. Guardar para el script 03 ----
# resultado_dc se guarda sin normalizar porque así lo lee el script 03
saveRDS(
  list(
    resultado_dc          = resultado_dc,
    log_verosimilitud_dc  = log_verosimilitud_dc,
    tau                   = tau,
    datos_train           = datos_train,
    datos_test            = datos_test,
    equipos               = equipos,
    n_equipos             = n_equipos,
    rho                   = rho,
    # parámetros normalizados
    media_global_norm     = media_global,
    ventaja_local         = ventaja_local,
    ataques_norm          = ataques,
    defensas_norm         = defensas,
    c_ataque              = c_ataque, 
    c_defensa             = c_defensa
  ),
  "resultados_dc.rds"
)

saveRDS(partidos_por_equipo, "partidos_por_equipo.rds")

cat("\nArchivos guardados: resultados_dc.rds y partidos_por_equipo.rds\n")
