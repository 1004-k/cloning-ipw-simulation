# Logistic regression by Newton-Raphson with frequency weights and step halving.
#
# ccw_logit() is compiled from cpp/fast_logit.cpp when Rcpp, RcppEigen and a
# C++ toolchain are available. Otherwise ccw_logit_r() is used. Both follow the
# same algorithm and convergence rules, so fitted probabilities agree to
# numerical precision; the R version is slower. Set the environment variable
# CCW_PURE_R=1 to force the R version.

# Solve info %*% delta = score with the LDLT factorization used by the compiled
# solver (Eigen's LDLT): symmetric pivoting on the largest remaining diagonal
# entry, no conditioning threshold, failure only when a zero pivot is followed by
# a nonzero one, and a pseudo-inverse of zero pivots when solving. Nearly
# singular information matrices (for example under separation) therefore give
# a Newton step, as in the compiled solver, rather than an error.
solve_information <- function(info, score) {
  A <- as.matrix(info)
  p <- nrow(A)
  transposition <- seq_len(p)
  ok <- TRUE
  if (p > 1L) {
    found_zero_pivot <- FALSE
    for (k in seq_len(p)) {
      # Pivot on the largest stored diagonal entry among the remaining rows.
      j <- k - 1L + which.max(abs(diag(A)[k:p]))
      transposition[k] <- j
      if (j != k) {
        if (k > 1L) {
          head <- seq_len(k - 1L)
          tmp <- A[k, head]; A[k, head] <- A[j, head]; A[j, head] <- tmp
        }
        if (j < p) {
          tail <- (j + 1L):p
          tmp <- A[tail, k]; A[tail, k] <- A[tail, j]; A[tail, j] <- tmp
        }
        tmp <- A[k, k]; A[k, k] <- A[j, j]; A[j, j] <- tmp
        if (j - k > 1L) {
          between <- (k + 1L):(j - 1L)
          tmp <- A[between, k]; A[between, k] <- A[j, between]; A[j, between] <- tmp
        }
      }
      rest <- if (k < p) (k + 1L):p else integer(0)
      if (k > 1L) {
        head <- seq_len(k - 1L)
        temp <- diag(A)[head] * A[k, head]
        A[k, k] <- A[k, k] - sum(A[k, head] * temp)
        if (length(rest)) {
          A[rest, k] <- A[rest, k] - drop(A[rest, head, drop = FALSE] %*% temp)
        }
      }
      pivot_is_valid <- abs(A[k, k]) > 0
      if (k == 1L && !pivot_is_valid) {
        # The whole diagonal is zero: nothing to factorize.
        transposition <- seq_len(p)
        lower <- A[lower.tri(A)]
        ok <- all(lower == 0)
        break
      }
      if (length(rest)) {
        if (pivot_is_valid) {
          A[rest, k] <- A[rest, k] / A[k, k]
        } else {
          ok <- ok && all(A[rest, k] == 0)
        }
      }
      if (found_zero_pivot && pivot_is_valid) {
        ok <- FALSE
      } else if (!pivot_is_valid) {
        found_zero_pivot <- TRUE
      }
    }
  }
  if (!ok) stop("Information matrix factorization failed", call. = FALSE)
  L <- A
  L[upper.tri(L)] <- 0
  diag(L) <- 1
  d <- diag(A)
  x <- as.numeric(score)
  for (k in seq_len(p)) {
    tmp <- x[k]; x[k] <- x[transposition[k]]; x[transposition[k]] <- tmp
  }
  x <- forwardsolve(L, x)
  keep <- abs(d) > .Machine$double.xmin
  x[keep] <- x[keep] / d[keep]
  x[!keep] <- 0
  x <- backsolve(t(L), x)
  for (k in rev(seq_len(p))) {
    tmp <- x[k]; x[k] <- x[transposition[k]]; x[transposition[k]] <- tmp
  }
  as.numeric(x)
}

ccw_logit_r <- function(X, y, freq, beta, maxit = 50L) {
  X <- as.matrix(X)
  storage.mode(X) <- "double"
  y <- as.numeric(y)
  freq <- as.numeric(freq)
  beta <- as.numeric(beta)
  loglik <- function(b) {
    e <- drop(X %*% b)
    sum(freq * (y * e - (pmax(e, 0) + log1p(exp(-abs(e))))))
  }
  ll <- loglik(beta)
  converged <- FALSE
  iteration <- 0L
  while (iteration < maxit) {
    eta <- drop(X %*% beta)
    prob <- 1 / (1 + exp(-eta))
    w <- freq * pmax(prob * (1 - prob), 1e-15)
    score <- drop(crossprod(X, freq * (y - prob)))
    info <- crossprod(X, X * w)
    delta <- solve_information(info, score)
    step <- 1
    candidate <- loglik(beta + delta)
    # Comparisons involving NaN are false, as in the compiled solver.
    while (isTRUE(candidate < ll - 1e-8) && step > 1e-8) {
      step <- step / 2
      candidate <- loglik(beta + step * delta)
    }
    beta <- beta + step * delta
    change <- abs(candidate - ll) / (1 + abs(ll))
    ll <- candidate
    if (isTRUE(change < 1e-10) && isTRUE(max(abs(step * delta)) < 1e-6)) {
      converged <- TRUE
      break
    }
    iteration <- iteration + 1L
  }
  prob <- 1 / (1 + exp(-drop(X %*% beta)))
  list(coefficients = beta, fitted.values = prob,
       converged = converged, iterations = iteration + 1L)
}

load_logit_solver <- function(source_file = "cpp/fast_logit.cpp",
                              cache_dir = ".rcpp_cache") {
  if (identical(Sys.getenv("CCW_PURE_R"), "1")) {
    message("CCW_PURE_R=1: using the R implementation of the logistic solver.")
  } else if (!requireNamespace("Rcpp", quietly = TRUE) ||
             !requireNamespace("RcppEigen", quietly = TRUE)) {
    message("Rcpp or RcppEigen is not installed; using the R implementation of the ",
            "logistic solver.")
  } else {
    compiled <- tryCatch({
      Rcpp::sourceCpp(source_file, cacheDir = cache_dir, env = globalenv())
      TRUE
    }, error = function(e) {
      message("Compiled logistic solver unavailable (", conditionMessage(e),
              "); using the R implementation.")
      FALSE
    })
    if (compiled) return(invisible("compiled"))
  }
  assign("ccw_logit", ccw_logit_r, envir = globalenv())
  invisible("R")
}
