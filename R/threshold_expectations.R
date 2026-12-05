plsMapOrderedToExpectations <- function(z, probs = NULL, eps = 1e-5) {
  # Map ordered categories to the conditional means of a standard normal
  # latent response, i.e., E[y* | tau_{i-1} < y* <= tau_i].
  x <- as.integer(as.ordered(z))

  # observed category proportions
  freq <- as.numeric(table(x))
  K    <- length(freq)
  n    <- sum(freq)

  pls_stopif(K < 2, "Need at least 2 ordered categories for variable!")

  # cumulative probs for interior thresholds (K-1 of them)
  if (is.null(probs)) probs <- cumsum(freq)[-K] / n
  C <- sort(probs[probs < 1])

  # thresholds on standard-normal scale
  tauf <- stats::qnorm(C)
  tau  <- c(-Inf, tauf, Inf)

  # truncated-normal means for each category interval (a_i, b_i]
  # mu_i = (phi(a_i) - phi(b_i)) / (Phi(b_i) - Phi(a_i))
  a     <- tau[1:K]
  b     <- tau[2:(K+1)]
  denom <- pmax(stats::pnorm(b) - stats::pnorm(a), eps)
  mu    <- (stats::dnorm(a) - stats::dnorm(b)) / denom

  # map each observed category to its conditional mean
  y <- rep(NA_real_, length(x))
  for (i in seq_len(K)) y[x == i] <- mu[i]

  attr(y, "thresholds") <- stats::setNames(tauf, paste0("y|t", seq_len(K - 1)))
  y
}
