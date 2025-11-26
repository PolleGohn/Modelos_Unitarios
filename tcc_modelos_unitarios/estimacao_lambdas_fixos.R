################################################################################
## Simulação Monte Carlo – λ1 e λ2 FIXOS | APENAS UM CENÁRIO
## COM GRÁFICOS PADRONIZADOS
################################################################################

## Pacotes
require(ggplot2)
library(dplyr)

################################################################################
## Função auxiliar G(x) (eq. 4.2.3)
################################################################################
g_function <- function(x, alpha1, alpha2, lambda1, lambda2) {
  x <- pmax(pmin(x, 1 - 1e-15), 1e-15)
  term1_num <- x^(alpha1 - 1) * (1 - x)^(alpha2 - 1)
  term1_den <- ((1/lambda2 - 1/lambda1) * x + 1/lambda1)^(alpha1 + alpha2)
  term1     <- term1_num / term1_den
  
  term2_num <- (1 - x)^(alpha1 - 1) * x^(alpha2 - 1)
  term2_den <- ((1/lambda2 - 1/lambda1) * (1 - x) + 1/lambda1)^(alpha1 + alpha2)
  term2     <- term2_num / term2_den
  term1 + term2
}

################################################################################
## Log-verossimilhanças negativas COM LAMBDAS FIXOS (params = c(alpha1, alpha2, r))
################################################################################
log_likelihood_W_fixed <- function(params, w_data, lambda1, lambda2) {
  alpha1 <- params[1]; alpha2 <- params[2]; r <- params[3]
  if (any(!is.finite(params)) || any(params <= 0) ||
      any(!is.finite(c(lambda1, lambda2))) || any(c(lambda1, lambda2) <= 0)) return(1e9)
  w_data <- pmax(pmin(w_data, 1 - 1e-15), 1e-15)
  n   <- length(w_data)
  w_r <- (1 + w_data^(1 / (2 * r))) / 2
  gv  <- g_function(w_r, alpha1, alpha2, lambda1, lambda2)
  if (any(!is.finite(gv)) || any(gv <= 0)) return(1e10)
  logL <- -n*log(4) - n*log(r) - n*alpha2*log(lambda1) - n*alpha1*log(lambda2) -
    n*lbeta(alpha1, alpha2) + (1/(2*r) - 1)*sum(log(w_data)) + sum(log(gv))
  -logL
}

log_likelihood_Z_fixed <- function(params, z_data, lambda1, lambda2) {
  alpha1 <- params[1]; alpha2 <- params[2]; r <- params[3]
  if (any(!is.finite(params)) || any(params <= 0) ||
      any(!is.finite(c(lambda1, lambda2))) || any(c(lambda1, lambda2) <= 0)) return(1e9)
  z_data <- pmax(pmin(z_data, 1 - 1e-15), 1e-15)
  n   <- length(z_data)
  z_r <- (1 + sqrt(1 - (1 - z_data)^(1/r))) / 2
  gv  <- g_function(z_r, alpha1, alpha2, lambda1, lambda2)
  if (any(!is.finite(gv)) || any(gv <= 0)) return(1e10)
  logL <- -n*log(4) - n*log(r) - n*alpha2*log(lambda1) - n*alpha1*log(lambda2) -
    n*lbeta(alpha1, alpha2) + (1/r - 1)*sum(log(1 - z_data)) -
    0.5*sum(log(1 - (1 - z_data)^(1/r))) + sum(log(gv))
  -logL
}

################################################################################
## MLE com λ FIXOS (otimizando apenas c(alpha1, alpha2, r))
################################################################################
mle_W_fixed <- function(w_data, init, lambda1, lambda2) {
  optim(par = init, fn = log_likelihood_W_fixed,
        w_data = w_data, lambda1 = lambda1, lambda2 = lambda2,
        method = "L-BFGS-B", lower = c(1e-6, 1e-6, 1e-6),
        control = list(maxit = 2000))
}

mle_Z_fixed <- function(z_data, init, lambda1, lambda2) {
  optim(par = init, fn = log_likelihood_Z_fixed,
        z_data = z_data, lambda1 = lambda1, lambda2 = lambda2,
        method = "L-BFGS-B", lower = c(1e-6, 1e-6, 1e-6),
        control = list(maxit = 2000))
}

################################################################################
## Geradores (sem latentes)
################################################################################
generate_W_data <- function(n, alpha1, alpha2, lambda1, lambda2, r) {
  X <- rgamma(n, shape = alpha1, rate = lambda1)
  Y <- rgamma(n, shape = alpha2, rate = lambda2)
  W <- if (r == 0.5) (abs(Y - X) / (X + Y)) else ((Y - X) / (X + Y))^(2 * r)
  W
}

generate_Z_data <- function(n, alpha1, alpha2, lambda1, lambda2, r) {
  X <- rgamma(n, shape = alpha1, rate = lambda1)
  Y <- rgamma(n, shape = alpha2, rate = lambda2)
  Z <- if (r == 0.5) 1 - (sqrt(X * Y) / (0.5 * (X + Y))) else 1 - ((X * Y)^r / (0.5 * (X + Y))^(2 * r))
  Z
}

################################################################################
## FUNÇÃO PARA RODAR UM CENÁRIO ESPECÍFICO COM GRÁFICOS PADRONIZADOS
################################################################################
run_scenario_fixed_lambda <- function(model_to_run, alpha1_true, alpha2_true, 
                                      lambda1_fixed, lambda2_fixed,
                                      scenario_name = "") {
  
  set.seed(123)
  
  # Configuração da simulação
  N_simulations <- 500
  sample_sizes  <- c(50, 100, 250, 500)
  r_values      <- c(0.5, 1.0, 2.0, 4.0)
  
  # Resultados (APENAS α1, α2, r serão estimados)
  param_names_est <- c("alpha1", "alpha2", "r")
  summary_results <- data.frame()
  
  for (r_val in r_values) {
    for (n in sample_sizes) {
      cat(sprintf("\n--- %s | α1=%.1f, α2=%.1f, r=%.1f, n=%d (λ1=%.1f, λ2=%.1f fixos) ---\n",
                  model_to_run, alpha1_true, alpha2_true, r_val, n, 
                  lambda1_fixed, lambda2_fixed))
      
      results_matrix <- matrix(NA, nrow = N_simulations, ncol = length(param_names_est))
      colnames(results_matrix) <- param_names_est
      
      for (i in 1:N_simulations) {
        # Gerar dados
        data <- if (model_to_run == "W") {
          generate_W_data(n, alpha1_true, alpha2_true, lambda1_fixed, lambda2_fixed, r_val)
        } else {
          generate_Z_data(n, alpha1_true, alpha2_true, lambda1_fixed, lambda2_fixed, r_val)
        }
        
        # Chutes iniciais (usando valores verdadeiros)
        init <- c(alpha1_true, alpha2_true, r_val)
        
        # Estimar
        fit <- if (model_to_run == "W") {
          mle_W_fixed(data, init, lambda1_fixed, lambda2_fixed)
        } else {
          mle_Z_fixed(data, init, lambda1_fixed, lambda2_fixed)
        }
        
        if (fit$convergence == 0 && all(is.finite(fit$par))) {
          results_matrix[i, ] <- fit$par
        }
        
        if (i %% 20 == 0) cat("  ...", i, "/", N_simulations, "\n")
      }
      
      # Calcular métricas (APENAS para α1, α2, r)
      results <- na.omit(as.data.frame(results_matrix))
      n_converged <- nrow(results)
      
      if (n_converged > 1) {
        true_vec <- c(alpha1 = alpha1_true, alpha2 = alpha2_true, r = r_val)
        
        for (param in param_names_est) {
          Bias <- mean(results[[param]]) - true_vec[param]
          SD   <- sd(results[[param]])
          RMSE <- sqrt(mean((results[[param]] - true_vec[param])^2))
          
          tmp <- data.frame(
            alpha1_true = alpha1_true,
            alpha2_true = alpha2_true,
            lambda1_fixed = lambda1_fixed,
            lambda2_fixed = lambda2_fixed,
            r_value = r_val,
            sample_size = n,
            n_converged = n_converged,
            Parameter = param,
            TrueValue = true_vec[param],
            Bias = Bias,
            SD = SD,
            RMSE = RMSE
          )
          summary_results <- rbind(summary_results, tmp)
        }
      }
    }
  }
  
  ##############################################################################
  ## PRINT DOS RESULTADOS
  ##############################################################################
  cat("\n\n", strrep("=", 80), "\n")
  cat(sprintf("RESULTADOS FINAIS - %s\n", scenario_name))
  cat(sprintf("Modelo: %s | α1=%.1f, α2=%.1f | λ1=%.1f, λ2=%.1f (FIXOS)\n", 
              model_to_run, alpha1_true, alpha2_true, lambda1_fixed, lambda2_fixed))
  cat(strrep("=", 80), "\n\n")
  
  # Print formatado dos resultados
  for (param in param_names_est) {
    cat(sprintf("\n--- PARÂMETRO: %s ---\n", param))
    param_data <- summary_results %>% filter(Parameter == param)
    
    for (r_val in r_values) {
      cat(sprintf("\n  r = %.1f:\n", r_val))
      r_data <- param_data %>% filter(r_value == r_val)
      
      for (n in sample_sizes) {
        n_data <- r_data %>% filter(sample_size == n)
        if (nrow(n_data) > 0) {
          cat(sprintf("    n = %3d: Bias = %8.4f, SD = %8.4f, RMSE = %8.4f (convergiu: %3d/500)\n",
                      n, n_data$Bias, n_data$SD, n_data$RMSE, n_data$n_converged))
        }
      }
    }
  }
  
  ##############################################################################
  ## GRÁFICOS PADRONIZADOS
  ##############################################################################
  
  # Colocar em Greek letters (PADRONIZADO)
  summary_results_greek <- summary_results %>%
    mutate(
      Parameter_parsed = case_when(
        Parameter == "alpha1"  ~ "hat(alpha)[1]",
        Parameter == "alpha2"  ~ "hat(alpha)[2]",
        Parameter == "r"       ~ "hat(r)",
        TRUE ~ as.character(Parameter)
      )
    )
  
  # Criar LegendLabel (PADRONIZADO)
  alpha1_val <- unique(summary_results_greek$alpha1_true)
  alpha2_val <- unique(summary_results_greek$alpha2_true)
  
  summary_results_greek <- summary_results_greek %>%
    mutate(
      LegendLabel = paste0(
        "alpha[1]==", alpha1_val,
        "~~alpha[2]==", alpha2_val,
        "~~r==", r_value
      )
    )
  
  ## GRÁFICO 1: Viés vs Tamanho da Amostra (PADRONIZADO)
  plot_bias <- ggplot(summary_results_greek,
                      aes(x = sample_size, y = Bias,
                          color = LegendLabel, group = LegendLabel)) +
    geom_line() +
    geom_point(size = 2) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
    facet_wrap(~Parameter_parsed, scales = "free_y", labeller = label_parsed) +
    labs(
      title = expression(paste("Viés do Estimador vs. Tamanho da Amostra")),
      x = "Tamanho da Amostra (n)",
      y = "Viés",
      color = expression(paste("Parâmetros "))
    ) +
    theme_classic() +
    theme(
      plot.title   = element_text(hjust = 0.5),
      strip.text   = element_text(size = 12),
      legend.text  = element_text(size = 9),
      legend.position = "right",        # <<< MUDANÇA
      legend.box      = "vertical",       # <<< opcional: empilha linhas
      legend.margin = margin(t = 5, r = 20, b = 5, l = 5)
    ) +
    scale_color_discrete(labels = function(x) parse(text = x)) +
    guides(color = guide_legend(ncol = 1))    # <<< uma coluna, vertical
  
  
  ## GRÁFICO 2: RMSE vs Tamanho da Amostra (PADRONIZADO)
  plot_rmse <- ggplot(summary_results_greek,
                      aes(x = sample_size, y = RMSE,
                          color = LegendLabel, group = LegendLabel)) +
    geom_line() +
    geom_point(size = 2) +
    facet_wrap(~Parameter_parsed, scales = "free_y", labeller = label_parsed) +
    labs(
      title = "RMSE do Estimador vs. Tamanho da Amostra",
      x = "Tamanho da Amostra (n)",
      y = "Raiz do Erro Quadrático Médio (RMSE)",
      color = expression(paste("Parâmetros "))
    ) +
    theme_classic() +
    theme(
      plot.title   = element_text(hjust = 0.5),
      strip.text   = element_text(size = 12),
      legend.text  = element_text(size = 9),
      legend.position = "right",        # <<< MUDANÇA
      legend.box      = "vertical",
      legend.margin = margin(t = 5, r = 20, b = 5, l = 5)
    ) +
    scale_color_discrete(labels = function(x) parse(text = x)) +
    guides(color = guide_legend(ncol = 1))     # <<< legenda vertical
  
  # Mostrar gráficos
  print(plot_bias)
  print(plot_rmse)
  #print(plot_convergence)
  
  #cat("\n\n", strrep("=", 80), "\n")
  #cat("GRÁFICOS PADRONIZADOS GERADOS PARA ESTE CENÁRIO\n")
  #cat(strrep("=", 80), "\n")
  
  # Print dos resultados completos
  cat("\n\n--- RESULTADOS COMPLETOS DA SIMULAÇÃO MONTE CARLO ---\n")
  print(summary_results, row.names = FALSE)
  
  return(summary_results)
}

################################################################################
## RODAR APENAS UM CENÁRIO (ESCOLHA QUAL QUER)
################################################################################

# Escolha apenas UM desses cenários para rodar:

#Cenário 1: (0.5, 0.5) com λ fixos
summary_results <- run_scenario_fixed_lambda(
  model_to_run = "W", # Z ou W
  alpha1_true = 0.5, alpha2_true = 0.5,
  lambda1_fixed = 1.0, lambda2_fixed = 1.0,
  scenario_name = "Cenário (0.5, 0.5)"
)

# # Cenário 2: (0.8, 1.0) com λ fixos
# summary_results <- run_scenario_fixed_lambda(
#   model_to_run = "Z", # Z ou W
#   alpha1_true = 0.8, alpha2_true = 1.0,
#   lambda1_fixed = 1.0, lambda2_fixed = 1.0,
#   scenario_name = "Cenário (0.8, 1.0)"
# )

# # Cenário 3: (1.5, 1.3) com λ fixos
# summary_results <- run_scenario_fixed_lambda(
#   model_to_run = "W", # Z ou W
#   alpha1_true = 1.5, alpha2_true = 1.3,
#   lambda1_fixed = 1.0, lambda2_fixed = 1.0,
#   scenario_name = "Cenário (1.5, 1.3)"
# )

# # Cenário 4: (2.0, 2.0) com λ fixos
#  summary_results <- run_scenario_fixed_lambda(
#    model_to_run = "Z", # Z ou W
#    alpha1_true = 2.0, alpha2_true = 2.0,
#    lambda1_fixed = 1.0, lambda2_fixed = 1.0,
#    scenario_name = "Cenário (2.0, 2.0)"
#  )