ind.set<- function(n.vec, k.vec){
  ind.re <- NULL
  for(k in k.vec){
    if(k==1){
      ind.re<-c(ind.re,1: n.vec[1])
    }else{
      ind.re<- c(ind.re, (sum(n.vec[1:(k-1)])+1): sum(n.vec[1:k]))
    }
  }
  ind.re
}

set_data_inds <- function(gamma, n.vec){
  # Set up indices according to the gamma vector
  k.vec = which(gamma == 1) + 1
  ni.vec <- which(gamma == 0) + 1
  ind.kA <- ind.set(n.vec = n.vec, k.vec = k.vec)
  ni.vec <- which(gamma == 0) + 1
  ind.ni <- ind.set(n.vec = n.vec, k.vec = ni.vec)
  informative <- !is.null(ind.kA)
  noninformative <- !is.null(ind.ni)
  return(list(informative = informative, noninformative = noninformative,
              ind.kA = ind.kA, ind.ni = ind.ni))
}

normalize_log_probabilities <- function(log_p1, log_p0, scale = 1) {
  log_p1 <- scale * log_p1
  log_p0 <- scale * log_p0
  max_log_p <- max(log_p1, log_p0)
  exp_p1 <- exp(log_p1 - max_log_p)
  exp_p0 <- exp(log_p0 - max_log_p)
  norm_p1 <- exp_p1 / (exp_p1 + exp_p0)
  norm_p0 <- exp_p0 / (exp_p1 + exp_p0)
  return(c(norm_p1, norm_p0))
}

#' Precompute XtX and Xty for all source studies
precompute_XtXXty <- function(X, y, K, n.vec){
  list_XtX <- list()
  list_Xty <- list()
  for(k in 1:K){
    ind.k <- ind.set(n.vec = n.vec, k.vec = k + 1)
    X_k <- X[ind.k,]
    y_k <- y[ind.k]
    list_XtX[[k]] <- t(X_k) %*% X_k
    list_Xty[[k]] <- t(X_k) %*% y_k
  }
  return(list(list_XtX = list_XtX, list_Xty = list_Xty))
}

#' Construct candidate sets from sparsity index (Li et al., 2020)
construct_candidate_set <- function(X, y, n.vec) {
  M= length(n.vec)-1
  #step 2
  Rhat <- rep(0, M+1)
  p<- ncol(X)
  ind.1<-ind.set(n.vec,1)
  for(k in 2: (M+1)){
    ind.k<-ind.set(n.vec,k)
    Xty.k <- t(X[ind.k,])%*%y[ind.k]/n.vec[k] - t(X[ind.1,])%*%y[ind.1]/ n.vec[1]
    margin.T<-sort(abs(Xty.k),decreasing=T)
    Rhat[k] <-  sum(margin.T^2)
  }
  Tset <- which(Rhat[-1] <= quantile(Rhat[-1], probs = 0.25))
  Tset<- list()
  k0=0
  kk.list<-unique(rank(Rhat[-1]))
  #cat(rank(Rhat[-1]),'\n')
  for(kk in 1:length(kk.list)){#use Rhat as the selection rule
    Tset[[k0+kk]]<- which(rank(Rhat[-1]) <= kk.list[kk])
  }
  k0=length(Tset)
  Tset<- unique(Tset)
  return(Tset)
}


safe_log_det <- function(M, label = "") {
  M_sym <- 0.5 * (M + t(M))
  detM <- determinant(M_sym, logarithm = TRUE)
  # if (detM$sign <= 0 || !is.finite(detM$modulus)) {
  #   warning(sprintf("Matrix not positive definite in log_det(%s)", label))
  #   return(-1e10)
  # }
  if (!is.finite(detM$modulus)){
    dd <- -1e10
  }else{
    dd <- as.numeric(detM$modulus)
    }
  return(dd)
}

#' Active set of predictors for the approximate marginal likelihood
#'
#' Predictors whose average prior variance exceeds `cut1`, plus `n_random`
#' predictors chosen at random, with at least `min_cols` predictors in all cases.
#' The same active set must be used for the current and the proposed source
#' configuration in a Metropolis-Hastings comparison; otherwise the ratio
#' compares marginal likelihoods computed on different predictors.
#' @noRd
ml_active_set <- function(d_A, d_Ab, d_delta, cut1 = 0.1, n_random = 10, min_cols = 10) {
  p  <- length(d_A)
  vp <- (d_A + d_Ab + d_delta) / 3.0
  keep <- vp > cut1
  keep[sample(seq_len(p), min(n_random, p))] <- TRUE
  if (sum(keep) < min(min_cols, p)) keep[order(vp, decreasing = TRUE)[seq_len(min(min_cols, p))]] <- TRUE
  keep
}

#' Compute the marginal likelihood
#'
#' @param keep Optional logical vector (length p) giving the active set of
#'   predictors. Pass the same `keep` when comparing two source configurations.
#'   If `NULL`, an active set is drawn inside this call.
#' @export
approx_marginal_likelihood <- function(
    y0, yA, yAb,
    X0, XA, XAb,
    d_A, d_Ab, d_delta, cut1 = 0.1, keep = NULL)
{
  eps <- 1e-8

  n0  <- length(y0)
  nA  <- length(yA)
  nAb <- length(yAb)

  # filtering effective zeros (active set; shared across a comparison when supplied)
  if (is.null(keep)) keep <- ml_active_set(d_A, d_Ab, d_delta, cut1 = cut1)
  X0  <- X0[, keep, drop = FALSE]
  XA  <- XA[, keep, drop = FALSE]
  XAb <- XAb[, keep, drop = FALSE]

  d_A     <- d_A[keep]
  d_Ab    <- d_Ab[keep]
  d_delta <- d_delta[keep]

  # guard against zeros / negatives (shouldn't happen, but avoids explosions)
  d_A     <- pmax(d_A, 1e-12)
  d_Ab    <- pmax(d_Ab, 1e-12)
  d_delta <- pmax(d_delta, 1e-12)

  p <- ncol(X0)

  # Exponents: integrating theta ~ N(0, sigma2 D) and sigma2 ~ IG(1/2, 1/2) out of
  # y ~ N(Z theta, sigma2 I) gives Gamma((n+1)/2) ((q+1)/2)^(-(n+1)/2), which does not
  # depend on the number of columns (previously (n+p-1)/2). The omitted |D|^(-1/2) and
  # (2 pi)^(-n/2) terms cancel in the gamma ratio when both configurations use the
  # same active set.
  # --- Loglik_Ab ---
  M_Ab <- crossprod(XAb) + diag(1 / d_Ab, p)
  M_Ab <- 0.5 * (M_Ab + t(M_Ab)) + eps * diag(p)

  Xty_Ab <- crossprod(XAb, yAb)

  R_Ab <- chol(M_Ab)
  tmp_Ab <- backsolve(R_Ab, forwardsolve(t(R_Ab), Xty_Ab))
  logdet_Ab <- 2 * sum(log(diag(R_Ab)))

  quad_Ab <- drop(sum(yAb^2) - crossprod(Xty_Ab, tmp_Ab))

  loglik_Ab <-
    lgamma(0.5 * (nAb + 1)) -
    0.5 * logdet_Ab -
    0.5 * (nAb + 1) * log(0.5 * (quad_Ab + 1))

  # --- Loglik_A ---
  Z0 <- matrix(0, nrow = nA, ncol = p)
  Z  <- rbind(cbind(X0, X0), cbind(XA, Z0))
  yy <- c(y0, yA)

  M_Z <- crossprod(Z) + diag(1 / c(d_A, d_delta), 2 * p)
  M_Z <- 0.5 * (M_Z + t(M_Z)) + eps * diag(2 * p)

  Zty <- crossprod(Z, yy)

  R_Z <- chol(M_Z)
  tmp_Z <- backsolve(R_Z, forwardsolve(t(R_Z), Zty))
  logdet_MZ <- 2 * sum(log(diag(R_Z)))

  quad_Z <- drop(sum(yy^2) - crossprod(Zty, tmp_Z))

  loglik_A <-
    lgamma(0.5 * (nA + n0 + 1)) -
    0.5 * logdet_MZ -
    0.5 * (nA + n0 + 1) * log(0.5 * (quad_Z + 1))

  loglik_Ab + loglik_A
}







