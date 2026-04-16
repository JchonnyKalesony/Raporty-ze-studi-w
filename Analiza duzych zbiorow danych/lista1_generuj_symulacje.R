# generuj_symulacje.R
library(MASS)
library(dplyr)

set.seed(42)

# Parametry
n <- 1000
p <- 950
sigma_x <- 1 / sqrt(n)
R <- 1000

# Generowanie macierzy planu
macierz_planu <- mvrnorm(
  n = n,
  mu = rep(0, p),
  Sigma = diag(sigma_x^2, p)
)

beta_true <- c(rep(3, 5), rep(0, p - 5))
model_sizes <- c(5, 10, 20, 100, 500, 950)
model_names <- c("p=5", "p=10", "p=20", "p=100", "p=500", "p=950")

# Funkcja analizy
analiza_modelu <- function(X, Y, k, n, alpha = 0.05) {
  X_sub <- X[, 1:k, drop = FALSE]
  
  XtX_inv <- solve(t(X_sub) %*% X_sub)
  beta_hat <- XtX_inv %*% t(X_sub) %*% Y
  
  Y_hat <- X_sub %*% beta_hat
  residuals <- Y - Y_hat
  sigma2_hat <- sum(residuals^2) / (n - k)
  cov_beta <- sigma2_hat * XtX_inv
  se_beta <- sqrt(diag(cov_beta))
  
  t_stat <- beta_hat / se_beta
  p_values <- 2 * (1 - pt(abs(t_stat), df = n - k))
  
  t_val <- qt(1 - alpha / 2, df = n - k)
  ci_width <- 2 * t_val * se_beta[1]
  
  true_nonzero <- c(rep(TRUE, min(5, k)), rep(FALSE, max(k - 5, 0)))
  
  # Bez korekty
  reject_raw <- p_values < alpha
  true_raw <- sum(reject_raw & true_nonzero)
  false_raw <- sum(reject_raw & !true_nonzero)
  
  # Bonferroni
  alpha_bonf <- alpha / k
  reject_bonf <- p_values < alpha_bonf
  true_bonf <- sum(reject_bonf & true_nonzero)
  false_bonf <- sum(reject_bonf & !true_nonzero)
  
  # BH
  m <- k
  p_sorted <- sort(p_values)
  progi <- (1:m) / m * alpha
  i0 <- suppressWarnings(max(which(p_sorted <= progi)))
  if (is.infinite(i0) || i0 < 1) i0 <- 0
  reject_bh <- if (i0 > 0) p_values <= p_sorted[i0] else rep(FALSE, m)
  true_bh <- sum(reject_bh & true_nonzero)
  false_bh <- sum(reject_bh & !true_nonzero)
  
  list(
    k = k,
    se_beta1 = se_beta[1],
    ci_width_beta1 = ci_width,
    true_raw = true_raw,
    false_raw = false_raw,
    true_bonf = true_bonf,
    false_bonf = false_bonf,
    true_bh = true_bh,
    false_bh = false_bh
  )
}

# SYMULACJA
cat("Rozpoczynam symulację 1000 eksperymentów...\n")

wyniki_all <- list()

for (sym in 1:R) {
  if (sym %% 100 == 0) cat(sym, "z", R, "\n")
  
  eps_sim <- rnorm(n, mean = 0, sd = 1)
  Y_sim <- macierz_planu %*% beta_true + eps_sim
  
  wyniki_iter <- list()
  for (i in seq_along(model_sizes)) {
    wyniki_iter[[model_names[i]]] <- analiza_modelu(macierz_planu, Y_sim, model_sizes[i], n)
  }
  
  wyniki_all[[sym]] <- data.frame(
    iter = sym,
    model = model_names,
    k = model_sizes,
    se_beta1 = sapply(wyniki_iter, function(x) x$se_beta1),
    ci_width = sapply(wyniki_iter, function(x) x$ci_width_beta1),
    true_raw = sapply(wyniki_iter, function(x) x$true_raw),
    false_raw = sapply(wyniki_iter, function(x) x$false_raw),
    true_bonf = sapply(wyniki_iter, function(x) x$true_bonf),
    false_bonf = sapply(wyniki_iter, function(x) x$false_bonf),
    true_bh = sapply(wyniki_iter, function(x) x$true_bh),
    false_bh = sapply(wyniki_iter, function(x) x$false_bh)
  )
}

df_all <- do.call(rbind, wyniki_all)

# Zapisujemy wyniki
saveRDS(macierz_planu, "macierz_planu.rds")
saveRDS(beta_true, "beta_true.rds")
saveRDS(df_all, "wyniki_symulacji.rds")
saveRDS(list(
  n = n,
  p = p,
  sigma_x = sigma_x,
  model_sizes = model_sizes,
  model_names = model_names
), "parametry.rds")

cat("Gotowe, wyniki zapisane do plików RDS\n")

getwd()
list.files()
