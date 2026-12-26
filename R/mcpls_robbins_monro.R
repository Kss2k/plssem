# The code below was originally adapted from the `SimDesign` package
# https://github.com/philchalmers/SimDesign/blob/main/R/RobbinsMonro.R
# The SimDesign package depends on the `qs2` package, which currently
# 04.25.2026 has some installation issues on r-release-macos-x86_64
# We only use the RobbinsMonro function, which does not depend on the
# `qs2` package. In the future we might revert back to `SimDesign::RobbinsMonro`.
robbinsMonro1951 <- function(p,
                             f,
                             ...,
                             k = 3,
                             tol = 0.00001,
                             min.iter = 100L,
                             max.iter = 500L,
                             lower = NULL,
                             upper = NULL,
                             verbose = interactive(),
                             polyak.juditsky = FALSE,
                             pj.extrapolate = TRUE,
                             # 1/2 < b <= 1 gives sum(a_t) = Inf and sum(a_t^2) < Inf,
                             # and b < 1 is needed for Polyak-Juditsky averaging
                             fn.a = \(iter, a = 1, b = 2/3, c = 0, ...) a / (iter + c)^b,
                             fn.args = list(),
                             k.dyn.bound = 5,
                             diverge.factor = 10,
                             diverge.min.iter = 10L,
                             diverge.ema.decay = 0.9,
                             diag.secant = FALSE,
                             ds.eps = 1e-8,
                             ds.clip = 10) {

  if (max.iter < min.iter)
    max.iter <- min.iter

  history.p <- rbind(p, matrix(NA, nrow=max.iter, ncol=length(p)))
  history.f <- history.p
  history.f[1L, ] <- NA_real_

  k.succ <- 0
  pbar.last <- pbar <- p
  diverged <- FALSE

  # Track the best (smallest-residual) point seen so far so a run that starts
  # converging normally but later diverges (e.g. a non-monotone `f()`) can be caught
  best.p           <- p
  best.resid.norm  <- Inf

  # Divergence is judged on an EMA-smoothed residual norm.
  resid.ema      <- NULL
  best.resid.ema <- Inf

  # Diagonal secant method, which can flip a coordinate's step
  # direction automatically when its local relationship is non-monotone.
  p.prev  <- NULL
  fp.prev <- NULL

  if (is.null(lower)) lower <- rep(-Inf, length(p))
  if (is.null(upper)) upper <- rep( Inf, length(p))

  for (i in seq_len(max.iter)) {
    a  <- do.call(fn.a, c(list(iter = i), fn.args))
    fp <- f(p, ...)

    resid.norm <- sqrt(sum(fp^2))
    if (resid.norm < best.resid.norm)
      best.resid.norm <- resid.norm

    if (is.null(resid.ema)) {
      resid.ema <- resid.norm
    } else {
      resid.ema <- diverge.ema.decay * resid.ema + 
        (1 - diverge.ema.decay) * resid.norm
    }

    if (resid.ema < best.resid.ema) {
      best.resid.ema <- resid.ema
      best.p <- p
    }

    if (diag.secant && !is.null(p.prev)) {
      delta.p  <- p - p.prev
      delta.fp <- fp - fp.prev
      a.ds     <- delta.p / delta.fp

      # fall back to the standard step if the secant is degenerate: a
      # non-finite ratio, a flat response (`delta.fp` near zero), or no
      # actual movement (`delta.p` near zero, e.g. a coordinate clamped at a
      # bound for consecutive iterations) - the last case still divides out
      # to a finite `a.ds == 0` under noisy `fp`, which would otherwise
      # freeze that coordinate's step at exactly zero indefinitely, even
      # after the bound stops binding.
      bad <- !is.finite(a.ds) | abs(delta.fp) < ds.eps | abs(delta.p) < ds.eps
      a.ds[bad] <- a

      # keep the secant step from taking a wild jump
      a.max <- ds.clip * a
      a.ds  <- pmax(pmin(a.ds, a.max), -a.max)

      step <- a.ds * fp

    } else {
      step <- a * fp # standard step, or no secant yet on the first iteration
    }

    if (diag.secant) {
      p.prev  <- p
      fp.prev <- fp
    }

    p <- p - step

    # Does f() return (dynamic) bounduaries?
    lower.fp <- attr(fp, "lower")
    upper.fp <- attr(fp, "upper")

    # Combine bounds
    lower.i <- if (!is.null(lower.fp)) pmax(lower, lower.fp) else lower
    upper.i <- if (!is.null(upper.fp)) pmin(upper, upper.fp) else upper

    # clamp
    p[p < lower.i] <- lower.i[p < lower.i]
    p[p > upper.i] <- upper.i[p > upper.i]

    history.p[i + 1L, ] <- p
    history.f[i + 1L, ] <- fp
    change <- max(abs(history.p[i,]-p))

    if (polyak.juditsky) {
      pbar.last <- pbar
      pbar <- pjRunningAverage(history.p)
      change <- max(abs(pbar.last - pbar))
    }

    if (verbose) {
      if (polyak.juditsky) {
        msg <- MSG_STRINGS$strings$SimDesign.RobbinsMonro0
        messagef(msg, i, change)
      } else {
        msg <- MSG_STRINGS$strings$SimDesign.RobbinsMonro1
        messagef(msg, i, change)
      }
    }

    if (i > min.iter && all(change < tol)) {
      k.succ <- k.succ + 1L
      if (k.succ == k) break
    } else k.succ <- 0L

    if (i > diverge.min.iter && resid.ema > diverge.factor * best.resid.ema) {
      diverged <- TRUE
      break
    }
  }

  converged <- i < max.iter && !diverged
  history.p <- history.p[0L:i + 1L, , drop=FALSE]
  history.f <- history.f[seq_len(i) + 1L, , drop=FALSE] # drop the empty row 1

  if (verbose) messagef("\n")

  if (polyak.juditsky) {

    # Get approximation, irrespective of the dynamic bounds
    if (pj.extrapolate) {
      pbar <- pbar0 <- getConvergencePoints(
        history = history.p, lower = lower, upper = upper
      )
    } else {
      pbar0 <- pbar
    }

    # Check dynamic bounds
    has.dyn.bound <- !is.null(lower.fp) || !is.null(upper.fp)

    if (has.dyn.bound) for (.i in seq_len(k.dyn.bound)) {
      fp <- f(pbar, ...)

      # Get dynamic bounds
      lower.fp <- attr(fp, "lower")
      upper.fp <- attr(fp, "upper")

      # Combine bounds
      lower.i <- if (!is.null(lower.fp)) pmax(lower, lower.fp) else lower
      upper.i <- if (!is.null(upper.fp)) pmin(upper, upper.fp) else upper

      if (all(pbar >= lower.i & pbar <= upper.i))
        break # nothing needs to be done

      # see if any previously discarded values in pbar0 are
      # within the current bounds
      inside0 <- pbar0 >= lower.i & pbar0 <= upper.i
      pbar[inside0] <- pbar0[inside0]

      # clamp and try again
      pbar[pbar < lower.i] <- lower.i[pbar < lower.i]
      pbar[pbar > upper.i] <- upper.i[pbar > upper.i]
    }
  }

  # if we have a divergent solution, we should set p to best.p
  # only relevant if polyak.juditsky=FALSE
  if (diverged)
    p <- best.p

  ret <- list(
    iter            = i,
    root            = if (polyak.juditsky) pbar else p,
    history.p       = history.p,
    history.f       = history.f,
    lower           = lower.i,
    upper           = upper.i,
    converged       = converged,
    polyak.juditsky = polyak.juditsky,
    diverged        = diverged,
    resid.norm      = best.resid.norm,
    best.p          = best.p
  )

  ret
}


pjRunningAverage <- function(history) {
  colMeans(history, na.rm=TRUE)
}


getConvergencePoint <- function(y, t = seq_along(y)) {
  c.aitken <- aitkenAccelerate(y)

  tryCatch({
    fit <- stats::nls(
      y ~ c + a * exp(-k * t),
      start = list(
        c = mean(utils::tail(y, 3)),
        a = y[1] - mean(utils::tail(y, 3)),
        k = 0.1
      ),
      algorithm = "port",
      lower = c(c = -Inf, a = -Inf, k = 0)
    )

    c.nls <- coef(fit)[["c"]]
    span  <- diff(range(y))
    k.fit <- coef(fit)[["k"]]

    # Fall back to Aitken if nls converged to an implausible solution:
    # wild extrapolation beyond the observed range, near-zero decay rate
    # (c poorly identified), or large disagreement with Aitken
    bad.range <- c.nls < min(y) - span || c.nls > max(y) + span
    bad.k     <- k.fit < sqrt(.Machine$double.eps)
    bad.agree <- abs(c.nls - c.aitken) > 0.5 * span

    if (bad.range || bad.k || bad.agree) c.aitken else c.nls
  }, error = \(e) c.aitken)
}


# Aitken's delta^2 sequence acceleration applied to all triplets in the history,
# returning the median over valid estimates. More robust than a single nls()
# call when trajectories are noisy: no tuning needed, no optimisation.
# The median naturally discards wild estimates from transient-phase triplets,
# so no tail-window selection is needed.
aitkenAccelerate <- function(y) {
  n <- length(y)
  if (n < 3L) return(mean(y, na.rm = TRUE))

  ests <- vapply(X = seq_len(n - 2L), FUN = function(i) {

    p0 <- y[i]
    p1 <- y[i + 1L]
    p2 <- y[i + 2L]

    denom <- p2 - 2 * p1 + p0
    if (abs(denom) < .Machine$double.eps^0.5)
      return(NA_real_)

    p0 - (p1 - p0)^2 / denom

  }, FUN.VALUE = numeric(1L))

  valid <- ests[is.finite(ests)]
  if (length(valid) == 0L)
    return(mean(y, na.rm = TRUE))

  stats::median(valid)
}


getConvergencePoints <- function(history, lower = NULL, upper = NULL) {
  history <- history[
    stats::complete.cases(history), , drop = FALSE
  ]

  pbar <- apply(X = history, MARGIN = 2, FUN = getConvergencePoint)

  if (!is.null(lower))
    pbar[pbar < lower] <- lower[pbar < lower]

  if (!is.null(upper))
    pbar[pbar > upper] <- upper[pbar > upper]

  pbar
}


solveMcRoot <- function(p,
                        f,
                        lower,
                        upper,
                        tol,
                        min.iter,
                        max.iter,
                        verbose,
                        polyak.juditsky,
                        pj.extrapolate,
                        fn.args,
                        diag.secant,
                        ...) {
  if (polyak.juditsky && !pj.extrapolate) {
    # If we're not using a Nonlinear Regression to solve for the convergence
    # point, we will get a biased root with Polyak-Juditsky averaging, if
    # we have no warmup
    if (verbose) pls_msg_note("Warming up...")

    mcfit <- robbinsMonro1951(
      p                = p,
      f                = f,
      tol              = 10 * tol,
      min.iter         = 5L,
      max.iter         = 20L,
      verbose          = verbose,
      polyak.juditsky  = FALSE,
      fn.args          = fn.args,
      lower            = lower,
      upper            = upper,
      diag.secant      = diag.secant,
      ...
    )

    p <- mcfit$root # keep names - `robbinsMonro1951()` relies on them for `history.f`
  }

  mcfit <- robbinsMonro1951(
    p                = p,
    f                = f,
    tol              = tol,
    min.iter         = min.iter,
    max.iter         = max.iter,
    verbose          = verbose,
    polyak.juditsky  = polyak.juditsky,
    fn.args          = fn.args,
    pj.extrapolate   = pj.extrapolate,
    lower            = lower,
    upper            = upper,
    diag.secant      = diag.secant,
    ...
  )

  if ((mcfit$iter >= max.iter && !polyak.juditsky) || mcfit$diverged) {

    if (mcfit$diverged) {
      # Might signal a non-monotone f(). Try switching to diag.secant,
      # which actually can account for a non-monotone f()
      retry.ds <- !diag.secant

      pls_msg_warn(
        "The root-finding algorithm appears to be diverging!\n",
        "Restarting from the best point found so far, with",
        if (retry.ds) "the diagonal-secant step method..." else "Polyak Juditsky averaging..."
      )

    } else {
      retry.ds <- diag.secant

      pls_msg_warn(
        "Maximum number of (initial) iterations reached!\n",
        sprintf("Attempting to use Polyak Juditsky averaging...")
      )
    }

    start.p <- if (retry.ds) mcfit$best.p else mcfit$root
    mcfit <- robbinsMonro1951(
      p                = start.p, # keep names - see the warmup above
      f                = f,
      tol              = tol,
      min.iter         = min.iter,
      max.iter         = max.iter,
      verbose          = verbose,
      polyak.juditsky  = TRUE,
      fn.args          = fn.args,
      pj.extrapolate   = pj.extrapolate,
      lower            = lower,
      upper            = upper,
      diag.secant      = retry.ds,
      ...
    )
  }

  # Parameters at (one of) their bounds. The bounded root is then the best
  # attainable solution within the bounds of the problem (i.e., no root
  # exists within the bounds), which is admissible as a point estimate, but
  # the (delta method) standard errors are unreliable.
  mcfit$at.bound <- getMcParamsAtBound(mcfit$root, lower = mcfit$lower,
                                       upper = mcfit$upper, names = names(p))

  # Check status of (last) mcfit
  mcfit$ok <- TRUE

  if (mcfit$diverged) {
    pls_msg_warn(
      "The root-finding algorithm diverged and did not recover!\n",
      "Parameter estimates might be unreliable!"
    )

    mcfit$ok <- FALSE

  } else if (mcfit$iter >= max.iter) {
    pls_msg_warn(
      "Maximum number of iterations reached!\n",
      "Parameter estimates might be unreliable!"
    )

    mcfit$ok <- FALSE
  }

  mcfit
}


# Names of the parameters at (one of) their bounds. The Polyak-Juditsky
# average of iterates clamped at a bound is (close to) the bound
getMcParamsAtBound <- function(root, lower, upper, names = NULL, tol = 1e-3) {
  root <- as.vector(root)
  if (is.null(names)) names <- paste0("p", seq_along(root))

  at.lower <- is.finite(lower) & root <= lower + tol
  at.upper <- is.finite(upper) & root >= upper - tol

  names[at.lower | at.upper]
}


# Free loadings of single-indicator factors. Their (standardized) loading is 1,
# so they always end at the upper bound, which is not a sign of a boundary
# solution
getMcSingleIndicatorLoadings <- function(par) {
  load   <- par[par$op == "=~", , drop = FALSE]
  single <- load$lhs %in% names(which(table(load$lhs) == 1L))

  getParNamesFromParTable(load)[single & load$is.free]
}


warnMcParamsAtBound <- function(at.bound) {
  pls_warnif(length(at.bound),
    "Some parameters are at the bounds of the root-finding algorithm:",
    paste(at.bound, collapse = ", "), "\n",
    "The estimates are the best attainable solution within the bounds,",
    "but their standard errors are unreliable!"
  )
}
