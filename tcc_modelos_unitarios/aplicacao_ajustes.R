########################################################
## Pacotes
########################################################

library(readr)
library(dplyr)
library(ggplot2)
library(viridis)
library(sf)
library(rnaturalearth)
library(rnaturalearthdata)
library(numDeriv)
library(xtable)

########################################################
## Funções essenciais
########################################################

.clamp01 <- function(x, eps = 1e-15) pmax(pmin(x, 1 - eps), eps)

.beta_moments_init <- function(y) {
  y <- .clamp01(y, 1e-8)
  m <- mean(y); v <- var(y)
  if (!is.finite(v) || v <= 0) return(c(alpha1 = 1, alpha2 = 1))
  t <- m*(1-m)/v - 1
  a <- max(m*t, 0.3)
  b <- max((1-m)*t, 0.3)
  c(alpha1 = a, alpha2 = b)
}

## Função geral para AIC corrigido
AICc_unit <- function(logLik, k, n) {
  AIC <- 2*k - 2*logLik
  AIC + (2*k*(k + 1)) / (n - k - 1)
}

########################################################
## Funções de densidade/verossimilhança – g(x)
########################################################

g_function <- function(x, alpha1, alpha2, lambda1, lambda2) {
  x <- .clamp01(x, 1e-15)
  
  term1_num <- x^(alpha1 - 1) * (1 - x)^(alpha2 - 1)
  term1_den <- ((1/lambda2 - 1/lambda1) * x + 1/lambda1)^(alpha1 + alpha2)
  term1 <- term1_num / term1_den
  
  term2_num <- (1 - x)^(alpha1 - 1) * x^(alpha2 - 1)
  term2_den <- ((1/lambda2 - 1/lambda1) * (1 - x) + 1/lambda1)^(alpha1 + alpha2)
  term2 <- term2_num / term2_den
  
  term1 + term2
}

########################################################
## Modelo W
########################################################

log_likelihood_W <- function(params, w_data) {
  alpha1 <- params[1]; alpha2 <- params[2]
  lambda1 <- params[3]; lambda2 <- params[4]; r <- params[5]
  if (any(params <= 0)) return(1e9)
  
  w_data <- .clamp01(w_data, 1e-15)
  n <- length(w_data)
  
  w_r_i <- (1 + w_data^(1 / (2 * r))) / 2
  
  log_g_values <- log(g_function(w_r_i, alpha1, alpha2, lambda1, lambda2))
  if (any(!is.finite(log_g_values))) return(1e10)
  
  logL <- -n*log(4) - n*log(r) -
    n*alpha2*log(lambda1) - n*alpha1*log(lambda2) -
    n*lbeta(alpha1, alpha2) +
    (1/(2*r) - 1)*sum(log(w_data)) +
    sum(log_g_values)
  
  -logL
}

dW_unit <- function(w, alpha1, alpha2, lambda1, lambda2, r, log = FALSE) {
  w <- .clamp01(w, 1e-15)
  w_r <- (1 + w^(1 / (2 * r))) / 2
  
  log_const <- -log(4) - log(r) -
    alpha2 * log(lambda1) - alpha1 * log(lambda2) -
    lbeta(alpha1, alpha2)
  
  log_f <- log_const +
    (1/(2*r) - 1) * log(w) +
    log(g_function(w_r, alpha1, alpha2, lambda1, lambda2))
  
  if (log) log_f else exp(log_f)
}

########################################################
## Modelo Z
########################################################

log_likelihood_Z <- function(params, z_data) {
  alpha1 <- params[1]; alpha2 <- params[2]
  lambda1 <- params[3]; lambda2 <- params[4]; r <- params[5]
  if (any(params <= 0)) return(1e9)
  
  z_data <- .clamp01(z_data, 1e-15)
  n <- length(z_data)
  
  z_r_i <- (1 + sqrt(1 - (1 - z_data)^(1/r))) / 2
  
  log_g_values <- log(g_function(z_r_i, alpha1, alpha2, lambda1, lambda2))
  if (any(!is.finite(log_g_values))) return(1e10)
  
  term_log_1_z <- sum(log(1 - z_data))
  term_log_sqrt <- sum(log(1 - (1 - z_data)^(1 / r)))
  
  logL <- -n*log(4) - n*log(r) -
    n*alpha2*log(lambda1) - n*alpha1*log(lambda2) -
    n*lbeta(alpha1, alpha2) +
    (1/r - 1)*term_log_1_z -
    0.5*term_log_sqrt +
    sum(log_g_values)
  
  -logL
}

dZ_unit <- function(z, alpha1, alpha2, lambda1, lambda2, r, log = FALSE) {
  z <- .clamp01(z, 1e-15)
  z_r <- (1 + sqrt(1 - (1 - z)^(1 / r))) / 2
  
  log_const <- -log(4) - log(r) -
    alpha2 * log(lambda1) - alpha1 * log(lambda2) -
    lbeta(alpha1, alpha2)
  
  log_term1 <- (1/r - 1) * log(1 - z)
  log_term2 <- -0.5 * log(1 - (1 - z)^(1 / r))
  
  log_f <- log_const + log_term1 + log_term2 +
    log(g_function(z_r, alpha1, alpha2, lambda1, lambda2))
  
  if (log) log_f else exp(log_f)
}

########################################################
## Funções de otimização (MLE W e Z)
########################################################

mle_W <- function(w_data, initial_params) {
  optim(par = initial_params,
        fn = log_likelihood_W,
        w_data = w_data,
        method = "L-BFGS-B",
        lower = rep(1e-6, 5),
        control = list(maxit = 2000))
}

mle_Z <- function(z_data, initial_params) {
  optim(par = initial_params,
        fn = log_likelihood_Z,
        z_data = z_data,
        method = "L-BFGS-B",
        lower = rep(1e-6, 5),
        control = list(maxit = 2000))
}

########################################################
## Função principal para ajuste com multi-start (W/Z)
########################################################

.fit_select_best <- function(y, model = c("W","Z"),
                             r_grid = c(0.5, 0.75, 1, 1.5, 2, 3, 4),
                             lam_grid = c(1),
                             extra_inits = NULL) {
  model <- match.arg(model)
  y <- .clamp01(y, 1e-12)
  n <- length(y)
  
  ab <- .beta_moments_init(y)
  alpha1_0 <- max(ab["alpha1"], 0.5)
  alpha2_0 <- max(ab["alpha2"], 0.5)
  
  grid <- expand.grid(r = r_grid,
                      lambda1 = lam_grid,
                      lambda2 = lam_grid,
                      KEEP.OUT.ATTRS = FALSE)
  if (!is.null(extra_inits)) {
    grid <- dplyr::bind_rows(grid, as.data.frame(extra_inits)) |>
      dplyr::distinct()
  }
  
  candid <- vector("list", nrow(grid))
  
  for (i in seq_len(nrow(grid))) {
    r0 <- grid$r[i]
    l1 <- grid$lambda1[i]
    l2 <- grid$lambda2[i]
    init <- c(alpha1_0, alpha2_0, l1, l2, r0)
    
    opt <- if (model == "W") mle_W(y, init) else mle_Z(y, init)
    
    conv <- (opt$convergence == 0 && is.finite(opt$value))
    logLik <- if (conv) -opt$value else -Inf
    k <- 5
    
    if (conv) {
      AIC  <- 2*k - 2*logLik
      AICc <- AICc_unit(logLik, k, n)
      BIC  <- log(n)*k - 2*logLik
    } else {
      AIC  <- Inf
      AICc <- Inf
      BIC  <- Inf
    }
    
    candid[[i]] <- list(
      par     = opt$par,
      value   = opt$value,
      conv    = conv,
      logLik  = logLik,
      AIC     = AIC,
      AICc    = AICc,
      BIC     = BIC,
      counts  = opt$counts,
      message = opt$message
    )
  }
  
  ok <- which(vapply(candid, function(x) isTRUE(x$conv), logical(1)))
  if (length(ok) == 0) stop("Nenhuma otimização convergiu. Amplie a grade de chutes.")
  
  ## selecionar o melhor pelo AICc
  best_idx <- ok[ which.min(vapply(candid[ok], `[[`, numeric(1), "AICc")) ]
  best <- candid[[best_idx]]
  
  list(
    model     = model,
    par       = setNames(best$par, c("alpha1","alpha2","lambda1","lambda2","r")),
    logLik    = best$logLik,
    AIC       = best$AIC,
    AICc      = best$AICc,
    BIC       = best$BIC,
    converged = best$conv
  )
}

## Wrappers finais

fit_W_real <- function(y, r_grid = c(0.5,0.75,1,1.5,2,3,4),
                       lam_grid = c(1), extra_inits = NULL) {
  .fit_select_best(y, model = "W",
                   r_grid = r_grid, lam_grid = lam_grid,
                   extra_inits = extra_inits)
}

fit_Z_real <- function(y, r_grid = c(0.5,0.75,1,1.5,2,3,4),
                       lam_grid = c(1), extra_inits = NULL) {
  .fit_select_best(y, model = "Z",
                   r_grid = r_grid, lam_grid = lam_grid,
                   extra_inits = extra_inits)
}

########################################################
## Modelo Kumaraswamy
########################################################

fit_kumar <- function(y) {
  y <- .clamp01(y)
  
  dkumar <- function(y, a, b, log = FALSE) {
    y <- .clamp01(y, 1e-15)
    if (log) {
      log_a <- log(a); log_b <- log(b)
      term1 <- (a - 1) * log(y)
      term2 <- (b - 1) * log1p(-y^a)
      log_a + log_b + term1 + term2
    } else {
      a * b * y^(a - 1) * (1 - y^a)^(b - 1)
    }
  }
  
  nll_kumar <- function(par, y) {
    a <- par[1]; b <- par[2]
    if (a <= 1e-8 || b <= 1e-8) return(1e10)
    if (!is.finite(a) || !is.finite(b)) return(1e10)
    
    log_dens <- dkumar(y, a, b, log = TRUE)
    if (any(!is.finite(log_dens))) return(1e10)
    
    -sum(log_dens)
  }
  
  m <- mean(y); v <- var(y)
  if (v > 0) {
    init <- c(max(1, m), max(1, (1 - m)))
  } else {
    init <- c(1, 1)
  }
  
  opt <- optim(init, nll_kumar, y = y,
               method = "L-BFGS-B",
               lower = c(1e-6, 1e-6),
               upper = c(100, 100),
               control = list(maxit = 2000))
  
  n <- length(y)
  logLik <- -opt$value
  k <- 2
  
  AIC  <- 2*k - 2*logLik
  AICc <- AICc_unit(logLik, k, n)
  BIC  <- log(n)*k - 2*logLik
  
  list(
    model     = "Kumaraswamy",
    par       = c(a = opt$par[1], b = opt$par[2]),
    logLik    = logLik,
    AIC       = AIC,
    AICc      = AICc,
    BIC       = BIC,
    converged = opt$convergence == 0
  )
}

## Versão solta de dkumar (para uso fora)
dkumar <- function(y, a, b, log = FALSE) {
  y <- .clamp01(y, 1e-15)
  if (log) {
    log_a <- log(a); log_b <- log(b)
    term1 <- (a - 1) * log(y)
    term2 <- (b - 1) * log1p(-y^a)
    log_a + log_b + term1 + term2
  } else {
    a * b * y^(a - 1) * (1 - y^a)^(b - 1)
  }
}

########################################################
## Modelo Beta
########################################################

fit_beta <- function(y) {
  y <- .clamp01(y, 1e-15)
  
  nll_beta <- function(par, y) {
    a <- par[1]; b <- par[2]
    if (a <= 1e-8 || b <= 1e-8) return(1e10)
    if (!is.finite(a) || !is.finite(b)) return(1e10)
    
    log_dens <- dbeta(y, a, b, log = TRUE)
    if (any(!is.finite(log_dens))) return(1e10)
    
    -sum(log_dens)
  }
  
  m <- mean(y); v <- var(y)
  if (v > 0) {
    t <- m*(1-m)/v - 1
    init <- c(max(m*t, 0.1), max((1-m)*t, 0.1))
  } else {
    init <- c(1, 1)
  }
  
  opt <- optim(init, nll_beta, y = y,
               method = "L-BFGS-B",
               lower = c(1e-6, 1e-6),
               control = list(maxit = 2000))
  
  n <- length(y)
  logLik <- -opt$value
  k <- 2
  
  AIC  <- 2*k - 2*logLik
  AICc <- AICc_unit(logLik, k, n)
  BIC  <- log(n)*k - 2*logLik
  
  list(
    model     = "Beta",
    par       = c(a = opt$par[1], b = opt$par[2]),
    logLik    = logLik,
    AIC       = AIC,
    AICc      = AICc,
    BIC       = BIC,
    converged = opt$convergence == 0
  )
}

########################################################
## Dados reais (Gini 2021) e ajuste dos modelos
########################################################

economic_ineq <- read_csv("C:/Users/polma/OneDrive - unb.br/Área de Trabalho/TCC/novaAPLICACAO/economic-inequality-gini-index.csv")

gini_data <- economic_ineq %>%
  select(Entity, Code, Year, gini = `Gini coefficient (2021 prices)`) %>%
  filter(!is.na(gini), !is.na(Code))

y <- gini_data %>%
  filter(Year == 2021) %>%
  pull(gini)

length(y)  # deve dar 78

## Ajustar modelos
fitW <- fit_W_real(y)
fitZ <- fit_Z_real(y)
fitB <- fit_beta(y)
fitK <- fit_kumar(y)

## Tabela comparativa com AIC e AICc
comparison <- data.frame(
  Modelo = c("W", "Z", "Beta", "Kumaraswamy"),
  logLik = c(fitW$logLik, fitZ$logLik, fitB$logLik, fitK$logLik),
  AIC    = c(fitW$AIC,    fitZ$AIC,    fitB$AIC,    fitK$AIC),
  AICc   = c(fitW$AICc,   fitZ$AICc,   fitB$AICc,   fitK$AICc),
  BIC    = c(fitW$BIC,    fitZ$BIC,    fitB$BIC,    fitK$BIC)
)

comparison <- comparison[order(comparison$AICc), ]
comparison

########################################################
## Histograma + curvas ajustadas
########################################################

parW <- fitW$par
parZ <- fitZ$par
parB <- fitB$par
parK <- fitK$par  # a, b

df_y <- data.frame(y = y)

x_grid <- seq(min(y), max(y), length.out = 1000)

dens_W <- dW_unit(
  x_grid,
  alpha1  = parW["alpha1"],
  alpha2  = parW["alpha2"],
  lambda1 = parW["lambda1"],
  lambda2 = parW["lambda2"],
  r       = parW["r"]
)

dens_Z <- dZ_unit(
  x_grid,
  alpha1  = parZ["alpha1"],
  alpha2  = parZ["alpha2"],
  lambda1 = parZ["lambda1"],
  lambda2 = parZ["lambda2"],
  r       = parZ["r"]
)

dens_B <- dbeta(x_grid, parB["a"], parB["b"])
dens_K <- dkumar(x_grid, parK["a"], parK["b"])

df_dens <- data.frame(
  x     = rep(x_grid, 4),
  dens  = c(dens_W, dens_Z, dens_B, dens_K),
  Modelo = factor(rep(c("W", "Z", "Beta", "Kumaraswamy"),
                      each = length(x_grid)))
)

## Histograma + curvas coloridas
ggplot(df_y, aes(x = y)) +
  geom_histogram(aes(y = ..density..),
                 bins = 30,
                 fill = "#f0f0f0",
                 color = "grey48") +
  geom_line(data = df_dens,
            aes(x = x, y = dens, color = Modelo),
            linewidth = 1) +
  scale_color_viridis_d() +
  xlab("Gini") +
  ylab("Densidade") +
  labs(color = "Modelo") +
  theme_minimal() +
  theme(panel.grid = element_blank())

## Histograma + curvas em preto com linetype
ggplot(df_y, aes(x = y)) +
  geom_histogram(aes(y = ..density..),
                 bins = 30,
                 fill = "#f0f0f0",
                 color = "black") +
  geom_line(data = df_dens,
            aes(x = x, y = dens, linetype = Modelo),
            color = "black",
            linewidth = 0.9) +
  scale_linetype_manual(values = c(
    "solid", "dashed", "dotted", "dotdash"
  )) +
  labs(x = "Gini",
       y = "Densidade",
       linetype = "Modelo") +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    legend.position = "right"
  )

########################################################
## Resíduos (GCS e RQ) e QQ-plots
########################################################

# CDF Beta
pBeta_unit <- function(y, a, b) {
  y <- .clamp01(y, 1e-8)
  pbeta(y, shape1 = a, shape2 = b)
}

# CDF Kumaraswamy
pKumar_unit <- function(y, a, b) {
  y <- .clamp01(y, 1e-8)
  1 - (1 - y^a)^b
}

# CDF numérica para W
pW_unit_num <- function(w, alpha1, alpha2, lambda1, lambda2, r) {
  w <- .clamp01(w, 1e-8)
  sapply(w, function(t) {
    integrate(
      f = dW_unit,
      lower = 0,
      upper = t,
      alpha1 = alpha1,
      alpha2 = alpha2,
      lambda1 = lambda1,
      lambda2 = lambda2,
      r = r,
      rel.tol = 1e-6,
      abs.tol = 0
    )$value
  })
}

# CDF numérica para Z
pZ_unit_num <- function(z, alpha1, alpha2, lambda1, lambda2, r) {
  z <- .clamp01(z, 1e-8)
  sapply(z, function(t) {
    integrate(
      f = dZ_unit,
      lower = 0,
      upper = t,
      alpha1 = alpha1,
      alpha2 = alpha2,
      lambda1 = lambda1,
      lambda2 = lambda2,
      r = r,
      rel.tol = 1e-6,
      abs.tol = 0
    )$value
  })
}

# Resíduos para W
residuals_W <- function(y, fitW) {
  parW <- fitW$par
  Fhat <- pW_unit_num(
    y,
    alpha1  = parW["alpha1"],
    alpha2  = parW["alpha2"],
    lambda1 = parW["lambda1"],
    lambda2 = parW["lambda2"],
    r       = parW["r"]
  )
  Fhat <- .clamp01(Fhat, 1e-10)
  GCS <- -log(1 - Fhat)
  RQ  <- qnorm(Fhat)
  list(GCS = GCS, RQ = RQ, Fhat = Fhat)
}

# Resíduos para Z
residuals_Z <- function(y, fitZ) {
  parZ <- fitZ$par
  Fhat <- pZ_unit_num(
    y,
    alpha1  = parZ["alpha1"],
    alpha2  = parZ["alpha2"],
    lambda1 = parZ["lambda1"],
    lambda2 = parZ["lambda2"],
    r       = parZ["r"]
  )
  Fhat <- .clamp01(Fhat, 1e-10)
  GCS <- -log(1 - Fhat)
  RQ  <- qnorm(Fhat)
  list(GCS = GCS, RQ = RQ, Fhat = Fhat)
}

# Resíduos para Beta
residuals_Beta <- function(y, fitB) {
  parB <- fitB$par
  Fhat <- pBeta_unit(y, a = parB["a"], b = parB["b"])
  Fhat <- .clamp01(Fhat, 1e-10)
  GCS <- -log(1 - Fhat)
  RQ  <- qnorm(Fhat)
  list(GCS = GCS, RQ = RQ, Fhat = Fhat)
}

# Resíduos para Kumaraswamy
residuals_Kumar <- function(y, fitK) {
  parK <- fitK$par
  Fhat <- pKumar_unit(y, a = parK["a"], b = parK["b"])
  Fhat <- .clamp01(Fhat, 1e-10)
  GCS <- -log(1 - Fhat)
  RQ  <- qnorm(Fhat)
  list(GCS = GCS, RQ = RQ, Fhat = Fhat)
}

# QQ-plot para GCS (Exp(1))
plot_qq_GCS <- function(res, model_lab) {
  df <- data.frame(r = res)
  ggplot(df, aes(sample = r)) +
    stat_qq(distribution = qexp) +
    stat_qq_line(distribution = qexp) +
    xlab("Quantis teóricos Exp(1)") +
    ylab("Quantis dos resíduos GCS") +
    ggtitle(paste("Resíduos GCS —", model_lab)) +
    theme_minimal()
}

# QQ-plot para RQ (Normal)
plot_qq_RQ <- function(res, model_lab) {
  df <- data.frame(r = res)
  ggplot(df, aes(sample = r)) +
    stat_qq(distribution = qnorm) +
    stat_qq_line(distribution = qnorm) +
    xlab("Quantis teóricos N(0,1)") +
    ylab("Quantis dos resíduos RQ") +
    ggtitle(paste("Resíduos RQ —", model_lab)) +
    theme_minimal()
}

resW <- residuals_W(y, fitW)
resZ <- residuals_Z(y, fitZ)
resB <- residuals_Beta(y, fitB)
resK <- residuals_Kumar(y, fitK)

## QQ-plots simples (ggplot)
plot_qq_GCS(resW$GCS, "Modelo W")
plot_qq_RQ (resW$RQ , "Modelo W")

plot_qq_GCS(resZ$GCS, "Modelo Z")
plot_qq_RQ (resZ$RQ , "Modelo Z")

plot_qq_GCS(resB$GCS, "Modelo Beta")
plot_qq_RQ (resB$RQ , "Modelo Beta")

plot_qq_GCS(resK$GCS, "Modelo Kumaraswamy")
plot_qq_RQ (resK$RQ , "Modelo Kumaraswamy")

########################################################
## QQ envelopes (base R)
########################################################

qq_envelope_resid <- function(r,
                              qfun,
                              rfun,
                              dist_lab = "Exp(1)",
                              model_lab = "Modelo",
                              resid_lab = "GCS",
                              B = 500,
                              alpha = 0.05,
                              sub_label = NULL) {
  
  r <- sort(r)
  n <- length(r)
  if (n < 5) stop("Poucos resíduos para QQ-plot.")
  
  p <- (1:n - 0.5) / n
  theo_q <- qfun(p)
  
  sim_mat <- replicate(B, sort(rfun(n)))
  lower      <- apply(sim_mat, 1, quantile, probs = alpha/2)
  upper      <- apply(sim_mat, 1, quantile, probs = 1 - alpha/2)
  median_sim <- apply(sim_mat, 1, median)
  
  plot(theo_q, r,
       xlab = "quantil teórico",
       ylab = "quantil empírico",
       pch  = 16,
       cex  = 0.6)
  
  lines(theo_q, lower, lty = 1)
  lines(theo_q, upper, lty = 1)
  lines(theo_q, median_sim, lty = 2)
  
  if (is.null(sub_label)) {
    sub_label <- paste0(model_lab, " – ", resid_lab)
  }
  mtext(sub_label, side = 1, line = 4.0, cex = 0.8)
}

par(mfrow = c(2, 2))

qq_envelope_resid(resW$RQ,
                  qfun = qnorm,
                  rfun = rnorm,
                  model_lab = "W",
                  resid_lab = "RQ",
                  sub_label = "W – RQ")
qq_envelope_resid(resZ$RQ,
                  qfun = qnorm,
                  rfun = rnorm,
                  model_lab = "Z",
                  resid_lab = "RQ",
                  sub_label = "Z – RQ")
qq_envelope_resid(resB$RQ,
                  qfun = qnorm,
                  rfun = rnorm,
                  model_lab = "Beta",
                  resid_lab = "RQ",
                  sub_label = "Beta – RQ")
qq_envelope_resid(resK$RQ,
                  qfun = qnorm,
                  rfun = rnorm,
                  model_lab = "Kumaraswamy",
                  resid_lab = "RQ",
                  sub_label = "Kumaraswamy – RQ")

par(mfrow = c(2, 2))

qq_envelope_resid(resW$GCS, qexp, rexp,
                  model_lab = "W", resid_lab = "GCS",
                  sub_label = "W – GCS")
qq_envelope_resid(resZ$GCS, qexp, rexp,
                  model_lab = "Z", resid_lab = "GCS",
                  sub_label = "Z – GCS")
qq_envelope_resid(resB$GCS, qexp, rexp,
                  model_lab = "Beta", resid_lab = "GCS",
                  sub_label = "Beta – GCS")
qq_envelope_resid(resK$GCS, qexp, rexp,
                  model_lab = "Kumaraswamy", resid_lab = "GCS",
                  sub_label = "(Kumaraswamy – GCS")

########################################################
## Erros padrão (numDeriv) e tabela final
########################################################

nll_W <- function(par, data) {
  log_likelihood_W(par, w_data = data)   # já retorna -logL
}

nll_Z <- function(par, data) {
  log_likelihood_Z(par, z_data = data)
}

nll_beta <- function(par, data) {
  a <- par[1]; b <- par[2]
  if (a <= 1e-8 || b <= 1e-8) return(1e10)
  if (!is.finite(a) || !is.finite(b)) return(1e10)
  log_dens <- dbeta(data, a, b, log = TRUE)
  if (any(!is.finite(log_dens))) return(1e10)
  -sum(log_dens)
}

nll_kumar <- function(par, data) {
  a <- par[1]; b <- par[2]
  if (a <= 1e-8 || b <= 1e-8) return(1e10)
  if (!is.finite(a) || !is.finite(b)) return(1e10)
  log_dens <- dkumar(data, a, b, log = TRUE)
  if (any(!is.finite(log_dens))) return(1e10)
  -sum(log_dens)
}

calculate_final_se <- function(nll, par, data, model_name) {
  cat("\n--- Calculando EP para", model_name, "---\n")
  
  tryCatch({
    H <- numDeriv::hessian(nll, x = par, data = data, method = "Richardson")
    eigen_vals <- eigen(H)$values
    min_eigen <- min(eigen_vals)
    if (min_eigen <= 0) {
      reg_constant <- abs(min_eigen) + 1e-6
      H_reg <- H + diag(reg_constant, nrow(H))
    } else {
      H_reg <- H
    }
    vcov <- solve(H_reg)
    se <- sqrt(pmax(0, diag(vcov)))
    cat("EP regularizado:", se, "\n")
    return(se)
  }, error = function(e) {
    cat("Hessiana regularizada falhou:", e$message, "\n")
    cat("Usando bootstrap simplificado...\n")
    n <- length(data)
    boot_par <- matrix(NA, nrow = 50, ncol = length(par))
    for (i in 1:50) {
      try({
        boot_sample <- sample(data, n, replace = TRUE)
        opt <- optim(par, nll, data = boot_sample, 
                     method = "L-BFGS-B", lower = rep(1e-6, length(par)),
                     control = list(maxit = 500))
        if (opt$convergence == 0) boot_par[i, ] <- opt$par
      }, silent = TRUE)
    }
    boot_par <- boot_par[complete.cases(boot_par), ]
    if (nrow(boot_par) >= 10) {
      se_boot <- apply(boot_par, 2, sd)
      cat("EP bootstrap:", se_boot, "\n")
      return(se_boot)
    } else {
      cat("Bootstrap falhou, retornando NAs\n")
      return(rep(NA, length(par)))
    }
  })
}

cat("\n=== CÁLCULO DOS ERROS PADRÃO FINAIS ===\n")

se_W_final <- calculate_final_se(nll_W, fitW$par, y, "W")
se_Z_final <- calculate_final_se(nll_Z, fitZ$par, y, "Z") 
se_B_final <- calculate_final_se(nll_beta, fitB$par, y, "Beta")
se_K_final <- calculate_final_se(nll_kumar, fitK$par, y, "Kumar")

names(se_W_final) <- names(fitW$par)
names(se_Z_final) <- names(fitZ$par)
names(se_B_final) <- names(fitB$par)
names(se_K_final) <- names(fitK$par)

fmt_improved <- function(est, se) {
  if (is.na(se) || se > 100 || se/abs(est) > 10) {
    sprintf("%.3f \n(n.e.)", est)
  } else if (se < 0.001) {
    sprintf("%.3f \n(%.1e)", est, se)
  } else {
    sprintf("%.3f \n(%.3f)", est, se)
  }
}

tab_improved <- rbind(
  `alpha[1]` = c(
    fmt_improved(fitW$par["alpha1"], se_W_final["alpha1"]),
    fmt_improved(fitZ$par["alpha1"], se_Z_final["alpha1"]),
    fmt_improved(fitB$par["a"], se_B_final["a"]),
    fmt_improved(fitK$par["a"], se_K_final["a"])
  ),
  `alpha[2]` = c(
    fmt_improved(fitW$par["alpha2"], se_W_final["alpha2"]),
    fmt_improved(fitZ$par["alpha2"], se_Z_final["alpha2"]),
    fmt_improved(fitB$par["b"], se_B_final["b"]),
    fmt_improved(fitK$par["b"], se_K_final["b"])
  ),
  `lambda[1]` = c(
    fmt_improved(fitW$par["lambda1"], se_W_final["lambda1"]),
    fmt_improved(fitZ$par["lambda1"], se_Z_final["lambda1"]),
    "—", "—"
  ),
  `lambda[2]` = c(
    fmt_improved(fitW$par["lambda2"], se_W_final["lambda2"]),
    fmt_improved(fitZ$par["lambda2"], se_Z_final["lambda2"]),
    "—", "—"
  ),
  `r` = c(
    fmt_improved(fitW$par["r"], se_W_final["r"]),
    fmt_improved(fitZ$par["r"], se_Z_final["r"]),
    "—", "—"
  ),
  `LogLik` = sprintf("%.2f", c(fitW$logLik, fitZ$logLik, fitB$logLik, fitK$logLik)),
  `AIC`    = sprintf("%.2f", c(fitW$AIC, fitZ$AIC, fitB$AIC, fitK$AIC)),
  `BIC`    = sprintf("%.2f", c(fitW$BIC, fitZ$BIC, fitB$BIC, fitK$BIC))
)

colnames(tab_improved) <- c("W", "Z", "Beta", "Kumaraswamy")

cat("\n=== TABELA MELHORADA ===\n")
print(tab_improved)

# tab_latex <- xtable(
#   tab_improved,
#   align  = c("l", "c", "c", "c", "c"),
#   caption = "Estimativas de máxima verossimilhança (erro padrão entre parênteses, quando disponível) e critérios de seleção de modelos para os dados do índice de Gini em 2021.",
#   label   = "tab:ajuste_gini2021"
# )
# 
# print(
#   tab_latex,
#   include.rownames = TRUE,
#   include.colnames = TRUE,
#   caption.placement = "top",
#   booktabs = TRUE,
#   sanitize.text.function = identity
# )

########################################################
## Análise descritiva + mapa do Gini
########################################################

gini_map <- economic_ineq %>%
  select(
    Entity,
    Code,
    Year,
    gini = `Gini coefficient (2021 prices)`
  ) %>%
  filter(!is.na(gini),
         !is.na(Code))

year_choice <- 2021

gini_year <- gini_map %>%
  filter(Year == year_choice)

world <- ne_countries(scale = "medium", returnclass = "sf")
world_gini <- world %>%
  left_join(gini_year, by = c("iso_a3" = "Code"))

world_gini_robin <- st_transform(world_gini, crs = "+proj=robin")

min_g <- floor(min(world_gini$gini, na.rm = TRUE)*100) / 100
max_g <- ceiling(max(world_gini$gini, na.rm = TRUE)*100) / 100

breaks_gini <- seq(min_g, max_g, length.out = 6)

ggplot(world_gini_robin) +
  geom_sf(aes(fill = gini), color = NA) +
  scale_fill_viridis_c(
    name = "Índice de Gini",
    breaks = breaks_gini,
    labels = scales::number_format(accuracy = 0.01),
    na.value = "grey70"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text = element_blank(),
    axis.title = element_blank(),
    legend.position = "right",
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(size = 10)
  )

skewness <- function(x) {
  x <- x[is.finite(x)]
  m <- mean(x)
  s <- sd(x)
  mean((x - m)^3) / s^3
}

kurtosis_excess <- function(x) {
  x <- x[is.finite(x)]
  m <- mean(x)
  s <- sd(x)
  mean((x - m)^4) / s^4 - 3
}

gini_year <- gini_map %>% filter(Year == 2021)
y <- gini_year$gini

Mean    <- mean(y)
Median  <- median(y)
SD      <- sd(y)
CV      <- SD / Mean * 100
CS      <- skewness(y)
CK      <- kurtosis_excess(y)
Minimum <- min(y)
Maximum <- max(y)
Size    <- length(y)

summary_table <- data.frame(
  Mean    = round(Mean, 3),
  Median  = round(Median, 3),
  SD      = round(SD, 3),
  CV      = paste0(round(CV, 3), "%"),
  CS      = round(CS, 3),
  CK      = round(CK, 3),
  Minimum = round(Minimum, 3),
  Maximum = round(Maximum, 3),
  Size    = Size
)

summary_table

tabela_resumo <- data.frame(
  Media    = round(Mean, 3),
  Mediana  = round(Median, 3),
  `DP` = round(SD, 3),
  `CV` = paste0(round(CV, 3), "%"),
  Assimetria = round(CS, 3),
  Curtose   = round(CK, 3),
  Mínimo    = round(Minimum, 3),
  Máximo    = round(Maximum, 3),
  Tamanho   = Size
)

tabela_resumo


