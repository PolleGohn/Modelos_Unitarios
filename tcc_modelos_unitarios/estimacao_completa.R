
# ESTIMAÇÃO COMPLETA
################################################################################
## Packages
################################################################################

require(ggplot2)
library(dplyr)



################################################################################
## Função auxiliar G(x) baseada na equação (4.2.3)
################################################################################

g_function <- function(x, alpha1, alpha2, lambda1, lambda2) {
  x <- pmax(pmin(x, 1 - 1e-15), 1e-15)
  
  term1_num <- x^(alpha1 - 1) * (1 - x)^(alpha2 - 1)
  term1_den <- ((1/lambda2 - 1/lambda1) * x + 1/lambda1)^(alpha1 + alpha2)
  term1 <- term1_num / term1_den
  
  term2_num <- (1 - x)^(alpha1 - 1) * x^(alpha2 - 1)
  term2_den <- ((1/lambda2 - 1/lambda1) * (1 - x) + 1/lambda1)^(alpha1 + alpha2)
  term2 <- term2_num / term2_den
  
  return(term1 + term2)
}

################################################################################
## Log-verossimilhança negativa para a distribuição W (equação 4.5.1)
################################################################################

log_likelihood_W <- function(params, w_data) {
  alpha1 <- params[1]; alpha2 <- params[2]; lambda1 <- params[3]; lambda2 <- params[4]; r <- params[5]
  if(any(params <= 0)) return(1e9) 
  
  w_data <- pmax(pmin(w_data, 1 - 1e-15), 1e-15)
  n <- length(w_data)
  
  w_r_i <- (1 + w_data^(1 / (2 * r))) / 2
  
  log_g_values <- log(g_function(w_r_i, alpha1, alpha2, lambda1, lambda2))
  
  if (any(!is.finite(log_g_values))) {
    return(1e10)
  }
  
  logL <- -n * log(4) - n * log(r) - n * alpha2 * log(lambda1) - n * alpha1 * log(lambda2) -
    n * lbeta(alpha1, alpha2) + (1 / (2 * r) - 1) * sum(log(w_data)) +
    sum(log_g_values)
  
  return(-logL)
}

################################################################################
## Log-verossimilhança negativa para a distribuição Z (equação 4.5.2)
################################################################################


log_likelihood_Z <- function(params, z_data) {
  alpha1 <- params[1]; alpha2 <- params[2]; lambda1 <- params[3]; lambda2 <- params[4]; r <- params[5]
  if(any(params <= 0)) return(1e9) #
  
  #z_data <- pmax(pmin(z_data, 1 - 1e-15), 1e-15)
  n <- length(z_data)
  
  z_r_i <- (1 + sqrt(1 - (1 - z_data)^(1/r))) / 2
  
  log_g_values <- log(g_function(z_r_i, alpha1, alpha2, lambda1, lambda2))
  
  if (any(!is.finite(log_g_values))) {
    return(1e10)
  }
  
  term_log_1_z <- sum(log(1 - z_data))
  term_log_sqrt <- sum(log(1 - (1 - z_data)^(1 / r)))
  
  logL <- -n * log(4) - n * log(r) - n * alpha2 * log(lambda1) - n * alpha1 * log(lambda2) -
    n * lbeta(alpha1, alpha2) + (1 / r - 1) * term_log_1_z -
    0.5 * term_log_sqrt + sum(log_g_values)
  
  return(-logL)
}

################################################################################
## Estimação de Máxima Verossimilhança (MLE) para W
################################################################################

mle_W <- function(w_data, initial_params) {
  optim(
    par = initial_params,
    fn = log_likelihood_W,
    w_data = w_data,
    method = "L-BFGS-B",
    lower = rep(1e-6, 5), 
    control = list(maxit = 2000)
  )
}

################################################################################
## Estimação de Máxima Verossimilhança (MLE) para Z
################################################################################

mle_Z <- function(z_data, initial_params) {
  optim(
    par = initial_params,
    fn = log_likelihood_Z,
    z_data = z_data,
    method = "L-BFGS-B",
    lower = rep(1e-6, 5),
    control = list(maxit = 2000)
  )
}

################################################################################
## Gera dados da distribuição W
################################################################################

generate_W_data <- function(n, params) {
  alpha1 <- params[1]; alpha2 <- params[2]; lambda1 <- params[3]; lambda2 <- params[4]; r <- params[5]
  
  X <- rgamma(n, shape = alpha1, rate = lambda1)
  Y <- rgamma(n, shape = alpha2, rate = lambda2)
  
  if(r == 1/2) W <- (abs(Y - X) / (X + Y))
  if(r != 1/2) W <- ((Y - X) / (X + Y))^(2 * r)
  return(W)
}





################################################################################
## Gera dados da distribuição Z
################################################################################

generate_Z_data <- function(n, params) {
  alpha1 <- params[1]; alpha2 <- params[2]; lambda1 <- params[3]; lambda2 <- params[4]; r <- params[5]
  
  X <- rgamma(n, shape = alpha1, rate = lambda1)
  Y <- rgamma(n, shape = alpha2, rate = lambda2)
  
  if(r == 1/2) Z <- 1 - (sqrt(X * Y) / (0.5 * (X + Y)) )  
  if(r != 1/2) Z <- 1 - ((X * Y)^r / (0.5 * (X + Y))^(2 * r))    
  
  
  return(Z)
}


################################################################################
## MV da gama
################################################################################

estimate_gamma_mle <- function(x) {
  log_likelihood <- function(par) {
    alpha <- par[1]
    lambda <- par[2]
    
    if (alpha <= 0 || lambda <= 0) return(Inf)
    
    n <- length(x)
    ll <- n * (alpha * log(lambda) - lgamma(alpha)) +
      (alpha - 1) * sum(log(x)) - lambda * sum(x)
    
    return(-ll)  # negativo para minimizar
  }
  
  # chute inicial razoável com método dos momentos
  alpha0 <- mean(x)^2 / var(x)
  lambda0 <- mean(x) / var(x)
  
  resultado <- optim(
    par = c(alpha0, lambda0),
    fn = log_likelihood,
    method = "BFGS"
  )
  
  return(list(alpha = resultado$par[1], lambda = resultado$par[2]))
}



################################################################################
## Simulação Monte Carlo para o MLE da Distribuição W
################################################################################

# Cenários:
#(alpha1,alpha2)=(0.5,0.5)#
#(alpha1,alpha2)=(0.8,1.0)#
#(alpha1,alpha2)=(1.5,1.3)#
#(alpha1,alpha2)=(2.0,2.0)#



## Reprodutibilidade 
set.seed(123)

### Parâmetros "verdadeiros" fixos (exceto r)
base_true_params <- c(alpha1 = 2.0, alpha2 = 2.0, lambda1 = 1.0, lambda2 = 1.0) # trocar oos valores de alpha para mudar cenários
param_names <- c(names(base_true_params), "r")

### Configurações da simulação
N_simulations <- 500
sample_sizes <- c(50, 100, 250, 500)
r_values <- c(0.5, 1.0, 2.0, 4.0)

### Armazenar os resultados resumidos
summary_results_df <- data.frame()

for (r_val in r_values) {
  true_params <- c(base_true_params, r = r_val)
  names(true_params) <- param_names
  
  for (n in sample_sizes) {
    cat(paste0("\n--- Rodando Simulação para r = ", r_val, " e Tamanho de Amostra n = ", n, " ---\n"))
    
    ### Armazenar as estimativas de cada simulação
    results_matrix <- matrix(NA, nrow = N_simulations, ncol = length(true_params))
    colnames(results_matrix) <- param_names
    
    for (i in 1:N_simulations) {
      try({
        
        ### Gerar dados da distribuição W ou Z
        sample_data <- generate_W_data(n, params = true_params) ####### <---------- TROCAR AQUI
        #sample_data <- generate_Z_data(n, params = true_params)
        
        ## Estimar parâmetros via MLE para W ou Z
        mle_fit <- mle_W(w_data = sample_data, initial_params = true_params) ####### <---------- TROCAR AQUI
        #mle_fit <- mle_Z(z_data = sample_data, initial_params = true_params) 
        
        ### Armazenar resultados se a otimização convergiu
        if (mle_fit$convergence == 0) {
          results_matrix[i, ] <- mle_fit$par
        }
      }, silent = TRUE)
      
      if (i %% 20 == 0) cat(paste0("  ... simulação ", i, " de ", N_simulations, " concluída\n"))
    }
    
    ### Cálculo das Métricas 
    results <- na.omit(as.data.frame(results_matrix))
    n_converged <- nrow(results)
    
    if (n_converged > 1) {
      bias_vec <- sapply(1:length(true_params), function(j) mean(results[, j]) - true_params[j])
      sd_vec <- sapply(1:length(true_params), function(j) sd(results[, j]))
      rmse_vec <- sapply(1:length(true_params), function(j) sqrt(mean((results[, j] - true_params[j])^2)))
      
      temp_summary <- data.frame(
        r_value = r_val,
        sample_size = n,
        n_converged = n_converged,
        Parameter = param_names,
        TrueValue = true_params,
        Bias = bias_vec,
        SD = sd_vec,
        RMSE = rmse_vec
      )
      summary_results_df <- rbind(summary_results_df, temp_summary)
    }
  }
}


### Mostrar resultados
cat("\n\n--- Resultados Finais da Simulação Monte Carlo ---\n")
print(summary_results_df, row.names = FALSE)

#saveRDS(summary_results_df , file = "result_W_0801.rds")
#saveRDS(summary_results_df , file = "result_Z_semClamp.rds")

### Colocar em greek letters
summary_results_df_greek <- summary_results_df %>%
  mutate(
    Parameter_parsed = case_when(
      Parameter == "alpha1"  ~ "hat(alpha)[1]",
      Parameter == "alpha2"  ~ "hat(alpha)[2]",
      Parameter == "lambda1" ~ "hat(lambda)[1]",
      Parameter == "lambda2" ~ "hat(lambda)[2]",
      Parameter == "r"      ~ "hat(r)",
      TRUE ~ as.character(Parameter) 
    )
  )

### Viés vs. Tamanho da Amostra
plot_bias <- ggplot(summary_results_df_greek, aes(x = sample_size, y = Bias, color = factor(r_value), group = factor(r_value))) +
  geom_line() +
  geom_point(size = 2) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  facet_wrap(~Parameter_parsed, scales = "free_y", labeller = label_parsed) +
  labs(
    title = "Viés do Estimador vs. Tamanho da Amostra",
    x = "Tamanho da Amostra (n)",
    y = "Viés",
    color = expression(paste("Valor de ", r))
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5),
    strip.text = element_text(size = 12)
  )
print(plot_bias)


### RMSE vs. Tamanho da Amostra 
plot_rmse <- ggplot(summary_results_df_greek, aes(x = sample_size, y = RMSE, color = factor(r_value), group = factor(r_value))) +
  geom_line() +
  geom_point(size = 2) +
  facet_wrap(~Parameter_parsed, scales = "free_y", labeller = label_parsed) +
  labs(
    title = "RMSE do Estimador vs. Tamanho da Amostra",
    x = "Tamanho da Amostra (n)",
    y = "Raiz do Erro Quadrático Médio (RMSE)",
    color = expression(paste("Valor de ", r))
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5),
    strip.text = element_text(size = 12)
  )

print(plot_rmse)
