# Bootstrap dimension selection for Nabi et al.'s Simulation 2 polynomial model.
# Source: https://github.com/raziehna/multidimensional-treatments/tree/608fc3540e3ef9e05b1e7c9dd6639192d68e2740/Simulations/Sim2
# Example: nabi_select_dimension(Y, X, C, B = 50, case = 2, seed = 1)
# X has six exposures, C has four confounders. Case 1 uses the mixed-treatment
# GPS and case 2 uses the Gaussian GPS. Both use the original GLM and AIPW score.
# The original driver writes bootstrap_scores. The paper (section 4) selects
# the dimension maximizing its column mean; exact ties here favor smaller d.
#
# MIT License
#
# Copyright (c) 2022 Razieh Nabi
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.

nabi_select_dimension <- local({
  get_r_beta <- function(beta, A_sample, p, d, A, C, Y, y_ac, Yrep,
                         Sigma, alpha, fA_fAC, weight, augment){
    n = length(Y)
    beta = matrix(beta, nrow=p)
    d = ncol(beta)

    y_aTb = rep(0, n)
    for (i in 1:d){
      y_aTb = y_aTb + A^i%*%beta[, i]
    }
    U = list() # list of p*d matrices
    U_AC = list()
    for(i in 1:n){
      U[[i]] = (Y[i] - y_aTb[i])*(alpha[[i]])
      U_AC[[i]] = (y_ac[i] - y_aTb[i])*(alpha[[i]])
    }

    if (augment == TRUE){
     samp_size = nrow(A_sample)

     alp = rep(1, samp_size)
     for(j in 1:d) alp = cbind(alp, (A_sample)^j)
     alp = alp[, -1]
     alpha_samp = matrix( alp , nrow =  nrow(A_sample) , byrow = FALSE )
     y_aTb_samp = rep(0, samp_size)
     for (i in 1:d) y_aTb_samp = y_aTb_samp + A_sample^i%*%beta[, i]
     q_U_AC = list()
     for (i in 1:n){
      y_ac_sample = Yrep[((i-1)*samp_size+1):(i*samp_size)]
      q_U_AC[[i]] = t(t(y_ac_sample - y_aTb_samp)%*%alpha_samp)/samp_size
      q_U_AC[[i]] = matrix( q_U_AC[[i]], nrow = p)
     }
    }

    temp = matrix(rep(0, p*d), nrow = p)
    for (i in 1:n){
      if (weight == FALSE){
        s = U[[i]]
      }else{
         if (augment == FALSE){
           s = fA_fAC[i]*U[[i]]
         }else{
           s = fA_fAC[i]*(U[[i]] - U_AC[[i]]) + q_U_AC[[i]]
         }
      }
      temp = s + temp
    }
    r_beta = temp/n
    r_beta = as.vector(r_beta)
    return(r_beta)
  }

  get_first_derivatives <- function(beta, A_sample, p, d, A, C, Y, y_ac, Yrep,
                                    Sigma, alpha, fA_fAC, delta, weight, augment){

    beta = as.vector(beta)
    K = length(beta)

    deriv = c()
    for (k in 1:K){
      e = matrix(rep(0, K), ncol = d)
      e[k] = 1

      bk_plus = beta + delta*e
      bk_minus = beta - delta*e

      r_bk_plus = get_r_beta(bk_plus, A_sample, p, d, A, C, Y, y_ac, Yrep,
                             Sigma, alpha, fA_fAC, weight, augment)
      r_bk_minus = get_r_beta(bk_minus, A_sample, p, d, A, C, Y, y_ac, Yrep,
                              Sigma, alpha, fA_fAC, weight, augment)

      first_d = (sum((r_bk_plus)^2) - sum((r_bk_minus)^2))/(2*delta)
      deriv = c(deriv, first_d)
    }
    return(deriv)
  }

  get_second_derivatives <- function(beta, A_sample, p, d, A, C, Y, y_ac, Yrep,
                                     Sigma, alpha, fA_fAC, delta, weight, augment){

    beta = as.vector(beta)
    K = length(beta)

    second_deriv = matrix(rep(0, K^2), nrow = K)
    for (k in 1:K){
      e = matrix(rep(0, K), ncol = d)
      e[k] = 1

      bk_plus = beta + delta*e
      bk_minus = beta - delta*e

      r_bk_plus = get_first_derivatives(bk_plus, A_sample, p, d, A, C, Y, y_ac, Yrep,
                                        Sigma, alpha, fA_fAC, delta, weight, augment)
      r_bk_minus = get_first_derivatives(bk_minus, A_sample, p, d, A, C, Y, y_ac, Yrep,
                                         Sigma, alpha, fA_fAC, delta, weight, augment)

      second_deriv[k,] = {r_bk_plus - r_bk_minus}/(2*delta)
    }
    return(second_deriv)
  }

  update_beta <- function(beta, first_deriv, second_deriv, mu, lambda){
    p = length(first_deriv)
    second_deriv = second_deriv + mu*diag(p)
    vec_beta_new= as.vector(beta) - lambda*solve(second_deriv, tol = 1e-24)%*%first_deriv
    beta_new = matrix(vec_beta_new, nrow = nrow(beta))
    return(beta_new)
  }

  run_analysis <- function(beta, A_sample, threshold, delta, mu, lambda, A, C, Y,
                           y_ac, Yrep, Sigma, alpha, fA_fAC, weight, augment){

    p = nrow(beta)
    d = ncol(beta)

    count = 1
    repeat{

      first_deriv = get_first_derivatives(beta, A_sample, p, d, A, C, Y, y_ac, Yrep,
                                          Sigma, alpha, fA_fAC, delta, weight, augment)
      second_deriv = get_second_derivatives(beta, A_sample, p, d, A, C, Y, y_ac, Yrep,
                                            Sigma, alpha, fA_fAC, delta, weight, augment)

      step_size =  lambda/count
      beta_new = update_beta(beta, first_deriv, second_deriv, mu, step_size)

      diff_parameters = sqrt(sum((beta_new - beta)^2))

      beta = beta_new

      if (diff_parameters <= threshold | count > 30) break
      count = count + 1
    }

    return(list(est_beta=beta_new))
  }

  get_fA_fAC <- function(n, p, case, C, A, Y, dat, method,  samp_size){

   Sigma = cov(dat)

   sigA = Sigma[5:(4+p), 5:(4+p)]
   pA = mvtnorm::dmvnorm(A, mean=rep(0, p), sigma=sigA)

   A_sample = MASS::mvrnorm(samp_size, rep(0, p), sigA)

   sig11 = Sigma[1:4, 1:4]
   sig12 = Sigma[5:(4+p), 1:4]
   sig21 = Sigma[1:4, 5:(4+p)]
   sig22 = Sigma[5:(4+p), 5:(4+p)]
   sigAC = sig22 - sig12%*%solve(sig11)%*%sig21
   if (case == 2){
    muA = C%*%t(sig12%*%solve(sig11))
    pA_C = rep(0, n)
    for (i in 1:n) pA_C[i] = mvtnorm::dmvnorm(A[i, ], mean = muA[i, ], sigma=sigAC)

   }else{ # Case 1, mixed treatments
    C1 = C[, 1]
    C2 = C[, 2]
    C3 = C[, 3]
    C4 = C[, 4]
    mu_A1 = C1 + C2 + C3 + C4
    mu_A2 = - C1 + C2 - C3 + C4
    mu_A = data.frame(A1=mu_A1, A2=mu_A2)
    mu_A = apply(mu_A, 2, as.vector)
    fA1A2 = rep(0, n)
    fA3 = rep(0, n)
    fA4 = rep(0, n)
    fA5 = rep(0, n)
    fA6 = rep(0, n)
    for (i in 1:n){
     fA1A2[i] = mvtnorm::dmvnorm(A[i, 1:2], mean = mu_A[i, ], sigma=sigAC[1:2, 1:2])
     fA3[i] = dnorm(A[i,3], mean=abs(A[i,1]+A[i,2]), sd=sqrt(abs(A[i, 1])))
     fA4[i] = dnorm(A[i,4], mean=sqrt(abs(A[i,1]+A[i,2])), sd=sqrt(abs(A[i, 2])))
    }
    idx_A5 = which(A[, 5] == 1)
    fA5[idx_A5] = exp(A[idx_A5,2])/(1 + exp(A[idx_A5,2]))
    fA5[-idx_A5] = 1 - exp(A[-idx_A5,2])/(1 + exp(A[-idx_A5,2]))
    idx_A6 = which(A[, 6] == 1)
    fA6[idx_A6] = pnorm(A[idx_A6,2])
    fA6[-idx_A6] = 1 - pnorm(A[-idx_A6,2])
    pA_C = fA1A2*fA3*fA4*fA5*fA5*fA6

   }

   fA_fAC = pA/pA_C
   object = boxplot(fA_fAC, plot=FALSE)
   up_bound = if (length(object$out)) min(object$out) else max(fA_fAC)
   fA_fAC[fA_fAC <= 0.0001] = 0.0001
   fA_fAC[fA_fAC >= up_bound] = up_bound

   return(list(fA_fAC=fA_fAC, A_sample=A_sample))

  }

  get_regression <- function(n, p, C, A, Y, dat, method, samp_size, A_sample){

   Crep = matrix(rep(C, each=samp_size), nrow=n*samp_size)
   Arep = A_sample[rep(seq(nrow(A_sample)), n), ]

   if (method == "GLM"){

    Csum = rowSums(C)
    AC = matrix(0, n, p)
    for (i in 1:p) AC[, i] = A[, i]*Csum
    colnames(AC) = paste0("CA", 1:p)
    A2 = A^2
    colnames(A2)= paste0("Asq", 1:p)
    datY = data.frame(A, A2, C, Csum, AC, Y)
    fmla_Y = as.formula(paste0(paste0("Y~-1+"), paste0("A", 1:p, collapse = "+"), "+",
                               paste0(colnames(A2), collapse = "+"), "+ C1 + C2 + C3 + C4 +",
                               paste0(colnames(AC), collapse = "+"), collapse = "+"))
    glm_y = glm(fmla_Y, datY, family="gaussian")
    beta_y = glm_y$coefficients
    if (sum(is.na(beta_y)) != 0){
     beta_y[5] = beta_y[5]/2
     beta_y[6] = beta_y[6]/2
     if (p == 6){
       beta_y[11] = beta_y[5]
       beta_y[12] = beta_y[6]
     }else{
       beta_y[17] = beta_y[5]
       beta_y[18] = beta_y[6]
      }
     }

    y_ac = A%*%beta_y[1:p] + A^2%*%beta_y[(p+1):(2*p)] + C%*%beta_y[(2*p+1):(2*p+4)] + A%*%beta_y[(2*p+5):length(beta_y)]*Csum

    Yrep = Arep%*%beta_y[1:p] + Arep^2%*%beta_y[(p+1):(2*p)] + Crep%*%beta_y[(2*p+1):(2*p+4)] + Arep%*%beta_y[(2*p+5):length(beta_y)]*rowSums(Crep)

   }
   return(list(y_ac = y_ac,
               Yrep = Yrep))
  }

  function(Y, X, C, B, case = 2L, dimensions = seq_len(ncol(X) - 1L), seed = NULL) {
    X <- as.matrix(X)
    C <- as.matrix(C)
    n <- nrow(X)
    p <- ncol(X)
    if (p != 6L || ncol(C) != 4L || nrow(C) != n || length(Y) != n ||
        !all(is.finite(c(X, C, Y)))) stop("Expected six exposures, four confounders and one outcome per row")
    if (length(case) != 1L || !case %in% 1:2) stop("case must be 1 or 2")
    if (length(B) != 1L || !is.finite(B) || B < 1 || B != floor(B)) stop("B must be a positive integer")
    if (!length(dimensions) || any(!dimensions %in% seq_len(p - 1L)) || anyDuplicated(dimensions))
      stop("Supply distinct candidate dimensions between 1 and p - 1")
    dimensions <- sort(dimensions)
    colnames(C) <- paste0("C", seq_len(ncol(C)))
    colnames(X) <- paste0("A", seq_len(p))
    if (!is.null(seed)) set.seed(seed)

    fit_sample <- function(rows) {
      A <- X[rows, , drop = FALSE]
      covariates <- C[rows, , drop = FALSE]
      y <- as.numeric(Y[rows])
      dat <- data.frame(covariates, A, Y = y)
      gps <- get_fA_fAC(n, p, case, covariates, A, y, dat, "dmvnorm", 100)
      outcome <- get_regression(n, p, covariates, A, y, dat, "GLM", 100, gps$A_sample)
      lapply(dimensions, function(d) {
        alpha <- lapply(seq_len(n), function(i) sapply(seq_len(d), function(j) A[i, ]^j))
        start <- matrix(round(rnorm(p * d), 3), nrow = p)
        run_analysis(start, gps$A_sample, 1, 0.001, 0.01, 1, A, covariates, y,
                     outcome$y_ac, outcome$Yrep, cov(dat), alpha, gps$fA_fAC,
                     weight = TRUE, augment = TRUE)$est_beta
      })
    }

    indices <- function(A, beta) {
      vapply(seq_len(ncol(beta)), function(j) drop((A^j) %*% beta[, j]), numeric(nrow(A)))
    }

    original <- fit_sample(seq_len(n))
    scores <- matrix(NA_real_, B, length(dimensions), dimnames = list(NULL, dimensions))
    for (b in seq_len(B)) {
      rows <- sample.int(n, n, replace = TRUE)
      boot <- fit_sample(rows)
      for (k in seq_along(dimensions)) {
        u <- indices(X[rows, , drop = FALSE], original[[k]])
        v <- indices(X[rows, , drop = FALSE], boot[[k]])
        # Squared canonical correlations are the eigenvalues in main_sim2.R.
        # Preserve the upstream two-decimal filter before averaging.
        r2 <- stats::cancor(u, v)$cor^2
        keep <- round(r2, 2) != 0
        scores[b, k] <- mean(r2[keep])
      }
    }
    stability <- colMeans(scores)
    if (!any(is.finite(stability))) stop("No candidate has a defined mean bootstrap stability")
    list(estimated_dimension = dimensions[which.max(stability)],
         stability = stability, bootstrap_scores = scores)
  }
})
