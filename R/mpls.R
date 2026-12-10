mpls <- function(syntax,
                 data,
                 cluster,
                 diag.secant = FALSE,
                 polyak.juditsky = TRUE,
                 pj.extrapolate = TRUE,
                 tol = if (polyak.juditsky) 0.0001 else 0.001,
                 fn.args = list(),
                 max.iter = 1000L,
                 min.iter = 50L,
                 verbose = interactive(),
                 ordered = NULL,
                 consistent = FALSE,
                 small.sample = FALSE,
                 small.sample.max.k = 100L,
                 small.sample.point.estimate = c("mean", "median"),
                 mc.reps = 20000,
                 rng.seed = NULL,
                 resample = FALSE,
                 resample.method = c("bootstrap", "jackknife"),
                 resample.parallel = c("no", "multicore", "multisession"),
                 resample.ncores = 1L,
                 resample.iseed = NULL,
                 boot.R = 500L,
                 jack.groups = NULL,
                 delta.jacobian.k = NULL,
                 delta.eps = 5e-3,
                 level2.cov = c("means", "muml"),
                 approach.weights = c("pls", "pca"),
                 level2.approach.weights = c("pca", "pls"),
                 missing = c("listwise", "mean", "kNN"),
                 knn.k = 5,
                 ...) {
  pls_stopif(length(cluster) != 1 || !is.character(cluster),
    "cluster must be a character string of length 1!"
  )

  small.sample.point.estimate <- match.arg(small.sample.point.estimate)
  resample.method   <- match.arg(resample.method)
  resample.parallel <- match.arg(resample.parallel)

  # Check misspecified user arguments
  if (resample)
    checkBootParallelArgs(parallel = resample.parallel, ncores = resample.ncores)

  level2.cov <- match.arg(level2.cov)
  missing <- match.arg(tolower(missing), c("listwise", "mean", "knn"))
  approach.weights <- match.arg(tolower(approach.weights), c("pls", "pca"))
  level2.approach.weights <- match.arg(tolower(level2.approach.weights), c("pca", "pls"))

  parsed <- parseMultilevelModelArguments(
    syntax  = syntax,
    data    = data,
    cluster = cluster
  )

  data       <- parsed$data
  vars.all   <- parsed$vars.all
  parTableL1 <- parsed$level.1 
  parTableL2 <- parsed$level.2

  pls_stopif(all(is.na(data[[cluster]])), "cluster is all NA!")

  # ordered variables (binary factors are converted to ordered variables)
  data    <- checkAndFixDTypesPLS_Data(data, check = parsed$ovs.all)
  is.ord  <- vapply(data[parsed$ovs.all], FUN.VALUE = logical(1L), FUN = is.ordered)
  ordered <- intersect(union(ordered, parsed$ovs.all[is.ord]), parsed$ovs.all)

  for (ord in ordered)
    data[[ord]] <- as.integer(as.ordered(data[[ord]]))

  # missing data, including missing clusters
  data <- handleMissingData(
    data       = data[vars.all],
    indicators = parsed$ovs.all,
    cluster    = cluster,
    missing    = missing,
    knn.k      = knn.k,
    ordered    = ordered
  )

  # Get the total standard deviations (for the unstandardized solutions)
  sds.total <- getMultilevelTotalStandardDeviations(
    data    = data,
    vars    = parsed$ovs.all,
    ordered = ordered
  )

  # index the clusters as 1, ..., G (rows, or whole clusters, might be removed)
  data[[cluster]] <- as.integer(as.factor(data[[cluster]]))
  clusterIdx      <- data[[cluster]]

  # data must be sorted by the clusters
  data <- as.matrix(data[order(clusterIdx), vars.all,drop=FALSE])
  thresholdStruct0 <- ThresholdStruct(data, ordered = ordered)
  data.ord <- data[, ordered, drop = FALSE] # (unstandardized) categories, see `.resample()`
  data[,parsed$ovs.all] <- Rfast::standardise(data[,parsed$ovs.all])
  clusterIdx <- data[,cluster, drop=TRUE]
  n <- NROW(data)

  checkLevel1WithinVariance(data, vars = parsed$ovs.1, clusterIdx = clusterIdx)

  # fit auxiliary models
  baseFits <- fitAuxiliaryMLM_PLS(
    parsed                  = parsed,
    data                    = data,
    rpar                    = parsed$rpar,
    cluster                 = cluster,
    clusterIdx              = clusterIdx,
    consistent              = consistent,
    level2.cov              = level2.cov,
    approach.weights        = approach.weights,
    level2.approach.weights = level2.approach.weights,
    ...
  )

  # (level 1, level 2)
  is.hi.ord <- vapply(
    X         = baseFits[c("level.1", "level.2")],
    FUN       = \(fit) isTRUE(combinedModel(fit)@info$is.high.ord),
    FUN.VALUE = logical(1L)
  )

  use.full.rescov <- vapply(
    X = baseFits[c("level.1", "level.2")],
    FUN = \(fit) combinedModel(fit)@info$path.estimator == "gls",
    FUN.VALUE = logical(1L)
  )

  # The simulated data consists of `times` replicates of the
  # observed cluster structure, stacked on top of each other. With
  # `small.sample = TRUE`, each replicate is refitted separately, with the
  # same sample size and number of clusters as the observed data
  clusterSizes <- table(clusterIdx)
  nclusters    <- length(clusterSizes)
  mc.reps.l1   <- max(mc.reps - mc.reps %% n, n) # must be a multiple of n
  times        <- max(floor(mc.reps.l1 / n), 1)

  if (small.sample) {
    times      <- min(times, max(round(small.sample.max.k), 1))
    mc.reps.l1 <- times * n
  }

  clusterSizes.sim <- rep(clusterSizes, times)
  clusterIdx.sim <- rep(seq_along(clusterSizes.sim), clusterSizes.sim)

  # get target parameters
  par0L1 <- getFreeParamsTable(combinedModel(baseFits$level.1))
  par0L2 <- getFreeParamsTable(combinedModel(baseFits$level.2))

  # The main effects and covariances of the cross-level moderators are zero
  # (see `parseMultilevelModelArguments()`), only their products are free
  isCross <- par0L1$is.free & (par0L1$lhs %in% parsed$cross | par0L1$rhs %in% parsed$cross)
  par0L1[isCross, "est"]     <- 0
  par0L1[isCross, "is.free"] <- FALSE

  par1L1 <- par0L1[c("lhs", "op", "rhs", "est", "is.free")]
  par1L2 <- par0L2[c("lhs", "op", "rhs", "est", "is.free")]
  freeL1 <- par0L1$is.free
  freeL2 <- par0L2$is.free

  # icc
  # `icc0` is cor(x, cluster mean), which is not the ICC itself. It is only used
  # as the calibration target. With a (mean) cluster size of nbar we have
  # cor^2 ~= icc + (1 - icc) / nbar, which we invert to get a starting value.
  icc0 <- baseFits$icc
  nbar <- n / length(clusterSizes)
  lower.icc <- rep(0, length(icc0))
  upper.icc <- rep(1, length(icc0))
  start.icc <- pmin(pmax((icc0^2 - 1 / nbar) / (1 - 1 / nbar), 0.01), 0.99)

  # random slopes (standard deviations)
  rslopes   <- parsed$rslopes
  rsd0      <- baseFits$rsd
  lower.rsd <- rep(0, length(rsd0))
  upper.rsd <- rep(1, length(rsd0))

  target <- c(
    par0L1[freeL1, "est"],
    par0L2[freeL2, "est"],
    icc0,
    rsd0
  )

  # (naive) statistics of the auxiliary fits, which are matched to `target`
  .stats <- function(refit) {
    par2L1 <- getFreeParamsTable(combinedModel(refit$level.1))
    par2L2 <- getFreeParamsTable(combinedModel(refit$level.2))
    c(par2L1[freeL1, "est"], par2L2[freeL2, "est"], refit$icc, refit$rsd)
  }

  # starting parameters
  start <- c(par1L1[par1L1$is.free, "est"], par1L2[par1L2$is.free, "est"], start.icc, rsd0)

  # names of the calibrated parameters (as in the reported values, see `.values()`)
  names(start) <- c(
    getParNamesFromParTable(par1L1)[par1L1$is.free],
    paste0(getParNamesFromParTable(par1L2)[par1L2$is.free], ".l2"),
    names(prefixNames(icc0, prefix = "icc.")),
    names(prefixNames(rsd0, prefix = "rsd."))
  )
  lower <- c(getMcLowerBounds(par1L1), getMcLowerBounds(par1L2), lower.icc, lower.rsd)
  upper <- c(getMcUpperBounds(par1L1), getMcUpperBounds(par1L2), upper.icc, upper.rsd)

  .parStruct <- function(p) {
    parxL1 <- par1L1
    parxL2 <- par1L2
    iccx   <- icc0
    rsdx   <- rsd0

    n0 <- sum(parxL1$is.free)
    n1 <- sum(parxL2$is.free)
    n2 <- length(icc0)

    parxL1[parxL1$is.free, "est"] <- p[seq_len(n0)]
    parxL2[parxL2$is.free, "est"] <- p[n0 + seq_len(n1)]
    iccx[] <- p[n0 + n1 + seq_along(icc0)]
    rsdx[] <- p[n0 + n1 + n2 + seq_along(rsd0)]

    list(level.1 = parxL1, level.2 = parxL2, icc = iccx, rsd = rsdx)
  }

  # Clustered simulation, with `times` replicates of the observed cluster
  # structure (used for the calibration)
  .simulate <- function(p, seed = rng.seed) {
    parStruct <- .parStruct(p)

    sim <- simulateMultilevelData(
      parStruct    = parStruct,
      parsed       = parsed,
      clusterSizes = clusterSizes,
      times        = times,
      seed         = seed,
      is.hi.ord    = is.hi.ord,
      full         = use.full.rescov
    )

    simL1 <- sim$sim.l1
    simL2 <- sim$sim.l2

    # the random slope rows are appended after the level 1 parameters
    nL1   <- NROW(parStruct$level.1)
    idxL1 <- seq_len(nL1)
    idxR  <- nL1 + seq_len(NROW(rslopes))

    sim$lower <- c(
      simL1$lower[idxL1][freeL1], simL2$lower[freeL2], lower.icc,
      pmax(simL1$lower[idxR], lower.rsd)
    )

    sim$upper <- c(
      simL1$upper[idxL1][freeL1], simL2$upper[freeL2], upper.icc,
      pmin(simL1$upper[idxR], upper.rsd)
    )

    sim
  }

  # Separate (standardized) simulations of the levels, without the cluster
  # structure. Used for the final parameter values (see `updateMultilevelFit()`)
  .simulateLevels <- function(p, seed = rng.seed) {
    simulateMultilevelLevels(
      parStruct   = .parStruct(p),
      rslopes     = rslopes,
      N.l1        = mc.reps,
      N.l2        = mc.reps,
      seed        = seed,
      standardize = TRUE,
      is.hi.ord   = is.hi.ord,
      full        = use.full.rescov,
      cross       = parsed$cross
    )
  }

  .f <- function(p, sim = NULL, seed = rng.seed, thresholdStruct = thresholdStruct0) {
    if (is.null(sim))
      sim <- .simulate(p, seed = seed)

    sim.ov <- ordinalizeMultilevelData(
      ov              = sim$ov,
      thresholdStruct = thresholdStruct
    )

    .estimates <- function(rows = seq_len(NROW(sim.ov)), offset = 0L) {
      refit <- refitAuxiliaryMLM_PLS(
        fits           = baseFits,
        parsed         = parsed,
        data.sim       = sim.ov[rows, , drop = FALSE],
        rpar           = parsed$rpar,
        cluster        = cluster,
        clusterIdx.sim = clusterIdx.sim[rows] - offset,
        level2.cov     = level2.cov
      )

      .stats(refit)
    }

    if (small.sample) {
      est <- averageMcReplicates(
        k              = times,
        point.estimate = small.sample.point.estimate,
        catch          = TRUE,
        fun            = \(i) .estimates(
          rows   = (i - 1L) * n + seq_len(n),
          offset = (i - 1L) * nclusters
        )
      )

    } else {
      est <- .estimates()
    }

    out <- est - target

    attr(out, "lower") <- sim$lower
    attr(out, "upper") <- sim$upper

    out
  }
  
  mcfit <- solveMcRoot(
    p               = start,
    f               = .f,
    lower           = lower,
    upper           = upper,
    tol             = tol,
    min.iter        = min.iter,
    max.iter        = max.iter,
    verbose         = verbose,
    polyak.juditsky = polyak.juditsky,
    pj.extrapolate  = pj.extrapolate,
    fn.args         = fn.args,
    diag.secant     = diag.secant
  )

  root      <- c(mcfit$root)
  parStruct <- .parStruct(root)

  # Decompose scale at between and within level for unstandardized solutions
  sds.levels <- getMultilevelStandardDeviations(
    parStruct    = parStruct,
    sds.total    = sds.total,
    sds0.within  = combinedModel(baseFits$level.1)@info$scale,
    sds0.between = combinedModel(baseFits$level.2)@info$scale,
    rpar         = parsed$rpar
  )

  # The arguments needed for updating (and resampling) the fit at the root,
  # see `updateMultilevelFit()` and `resampleMPLS_Fit()`
  update.args <- list(
    parStruct       = parStruct,
    baseFits        = baseFits,
    parsed          = parsed,
    thresholdStruct = thresholdStruct0,
    cluster         = cluster,
    clusterSizes    = clusterSizes,
    level2.cov      = level2.cov,
    is.hi.ord       = is.hi.ord,
    full            = use.full.rescov,
    mc.reps         = mc.reps,
    seed            = rng.seed,
    iterations      = mcfit$iter,
    sds.levels      = sds.levels,
    params.only     = TRUE
  )

  updated <- do.call(updateMultilevelFit, update.args)
  level.1 <- updated$level.1
  level.2 <- updated$level.2
  thresholdStruct <- updated$thresholdStruct

  parTableInput <- rbind(
    cbind(parsed$level.1, level = 1L),
    cbind(parsed$level.2, level = 2L)
  )

  is.ord    <- length(ordered) > 0L
  estimator <- paste0("MC-", if (is.ord) "Ord" else "", "PLSc-MLM")

  converged  <- mcfit$ok
  admissible <- converged && isAdmissible(level.1) && isAdmissible(level.2)

  mcfit$at.bound <- setdiff(mcfit$at.bound, c(
    getMcSingleIndicatorLoadings(par1L1),
    paste0(getMcSingleIndicatorLoadings(par1L2), ".l2")
  ))
  warnMcParamsAtBound(mcfit$at.bound)

  # With small ICCs the between level contains little information about the
  # between-level parameters (e.g., with ICC <= .05 and few clusters)
  icc.small <- names(parStruct$icc)[parStruct$icc < MLM_SMALL_ICC]
  pls_warnif(length(icc.small),
    sprintf("Small estimated intraclass correlations (< %.2f):", MLM_SMALL_ICC),
    paste(icc.small, collapse = ", "), "\n",
    "The between-level parameters might be weakly identified!"
  )

  model <- PlsMultilevelModel(
    level.1         = level.1,
    level.2         = level.2,
    info            = list(
      estimator               = estimator,
      cluster                 = cluster,
      n                       = n,
      nclusters               = nclusters,
      ordered                 = ordered,
      rslopes                 = rslopes,
      cross                   = parsed$cross,
      small.sample            = small.sample,
      level2.cov              = level2.cov,
      approach.weights        = approach.weights,
      level2.approach.weights = level2.approach.weights,
      missing                 = missing,
      mc.reps                 = mc.reps,
      rng.seed                = rng.seed
    ),
    data            = data,
    thresholdStruct = thresholdStruct,
    status          = list(
      iterations    = mcfit$iter,
      converged     = converged,
      diverged      = mcfit$diverged,
      is.admissible = admissible,
      at.bound      = mcfit$at.bound,
      mpls.update.args = update.args
    ),
    params          = list(
      icc        = parStruct$icc,
      rsd        = parStruct$rsd,
      thresholds = thresholdStruct@thresholds
    ),
    fit             = list(mcfit = mcfit),
    factorScores    = list(
      level.1 = modelFactorScores(combinedModel(level.1)),
      level.2 = modelFactorScores(combinedModel(level.2))
    ),
    parTableInput   = parTableInput
  )

  model@parTable <- getParTableMultilevel(model)
  model@params$values <- getCoefsMultilevel(model)

  if (!resample)
    return(model)

  # Standard errors (delta method). The category proportions of the ordered
  # variables are treated as additional (observed) statistics as in `mcpls()`
  #   dp = J0^-1 (dT - Jp dc)
  #   dy = J1 dp + Gp dc
  probs0 <- thresholdStruct0@proportions

  # (continuous) total scores of the separate simulations of the levels
  .levelsOV <- function(p, sim) {
    combineMultilevelData(
      sim    = sim,
      parsed = parsed,
      icc    = .parStruct(p)$icc,
      idx.l2 = seq_len(NROW(sim$sim.l1$all))
    )
  }

  .values <- function(p, sim) {
    parStruct <- .parStruct(p)

    l1 <- finalizeMultilevelLevel(baseFits$level.1, parStruct$level.1, sim$sim.l1, iterations = 0L)
    l2 <- finalizeMultilevelLevel(baseFits$level.2, parStruct$level.2, sim$sim.l2, iterations = 0L)

    if (length(ordered)) {
      thr <- updateThresholds(thr = thresholdStruct0, sim.cont = .levelsOV(p, sim))@thresholds
    } else {
      thr <- numeric(0L)
    }

    c(
      getLevelParamValues(l1, l2, cross = parsed$cross),
      thr,
      prefixNames(parStruct$icc, prefix = "icc."),
      prefixNames(parStruct$rsd, prefix = "rsd.")
    )
  }

  # Jacobians of the root equation Jp and the parameter values Gp
  # with respect to the category proportions
  .probs <- function(seed) {
    simL <- .simulateLevels(root, seed = seed)

    calcMcThresholdJacobians(
      .f              = \(p, thresholdStruct, sim) c(.f(p, sim = sim, thresholdStruct = thresholdStruct)),
      .simulate       = NULL,
      p0              = root,
      p1              = values,
      thresholdStruct = thresholdStruct0,
      sim             = .simulate(root, seed = seed),
      sim.cont        = .levelsOV(root, simL)
    )
  }

  .resample <- function(b) {
    tryCatch({
      sampled <- resampleIndices(
        n               = n,
        resample.method = resample.method,
        .i              = b,
        cluster.idx     = clusterIdx,
        partition       = jack.partition
      )

      rows <- sampled$rows
      cl   <- sampled$cluster

      Xb <- data[rows, , drop = FALSE]
      Xb[, cluster] <- cl
      Xb[, parsed$ovs.all] <- Rfast::standardise(Xb[, parsed$ovs.all, drop = FALSE])

      stats <- .stats(refitAuxiliaryMLM_PLS(
        fits           = baseFits,
        parsed         = parsed,
        data.sim       = Xb,
        rpar           = parsed$rpar,
        cluster        = cluster,
        clusterIdx.sim = cl,
        level2.cov     = level2.cov
      ))

      # the proportions are computed from the (unstandardized) categories
      probs <- updateProportions(
        thresholdStruct0,
        data = data.ord[rows, , drop = FALSE]
      )

      c(stats, probs@proportions)

    }, error = \(e) structure(rep(NA_real_, length(target) + length(probs0)),
                              error = conditionMessage(e)))
  }

  .fg <- function(p, seed) {
    # The (calibration) statistics require the cluster structure.
    # The final parameter values are based on separate simulations of the levels.
    list(
      f = c(.f(p, sim = .simulate(p, seed = seed))),
      g = .values(p, sim = .simulateLevels(p, seed = seed))
    )
  }

  if (is.null(resample.iseed)) resample.iseed <- floor(stats::runif(1L, min = 0, max = 999999999))

  jack.partition <- NULL
  if (resample.method == "jackknife") {
    # The groups (of clusters) must be the same for all replicates (and workers)
    set.seed(resample.iseed)
    jack.partition <- getJackknifePartition(n.units = nclusters, n.groups = jack.groups)
    R <- max(jack.partition)

  } else {
    R <- boot.R
  }

  if (is.null(delta.jacobian.k))
    delta.jacobian.k <- max(floor(R / 100L), 1)

  method.label <- if (resample.method == "jackknife") "Jackknife" else "Bootstrap"

  if (verbose) pls_msg_note(sprintf("%s auxiliary models...", method.label))
  results <- runMcReplicates(
    R        = R,
    fun      = .resample,
    parallel = resample.parallel,
    ncores   = resample.ncores,
    verbose  = verbose,
    iseed    = resample.iseed,
    label    = method.label
  )

  errors <- unlist(lapply(results, FUN = attr, which = "error"))
  T0     <- do.call(rbind, results)

  n.failed <- sum(!stats::complete.cases(T0))
  pls_stopif(n.failed >= R - 1L, # at least two replicates are needed
    sprintf("%d (out of %d) %s replicate(s) failed!", n.failed, R, tolower(method.label)),
    if (length(errors)) paste("First error:", errors[[1L]])
  )

  pls_warnif(n.failed > 0L,
    sprintf("%d (out of %d) %s replicate(s) failed!", n.failed, R, tolower(method.label)),
    if (length(errors)) paste("First error:", errors[[1L]])
  )

  colnames(T0) <- c(names(start), names(probs0))

  # The jackknife variance is (R - 1) / R * sum((theta_i - theta_bar)^2),
  # whereas `stats::cov()` divides by R - 1 (see `bootstrap()`)
  scale.factor <- 1
  if (resample.method == "jackknife") {
    R.complete   <- R - n.failed
    scale.factor <- (R.complete - 1)^2 / R.complete
  }

  V0 <- scale.factor * stats::cov(T0, use = "complete.obs")

  if (verbose) pls_msg_note("Calculating Jacobian...")
  seeds  <- floor(stats::runif(delta.jacobian.k, min = 0, max = 9999999))
  values <- .values(root, sim = .simulateLevels(root))

  JAC <- calcMcJacobians(
    .fg         = .fg,
    seeds       = seeds,
    p0          = root,
    p1          = values,
    lower       = lower,
    upper       = upper,
    eps         = delta.eps,
    parallel    = resample.parallel,
    ncores      = resample.ncores,
    verbose     = verbose,
    iseed       = resample.iseed,
    .probs      = if (length(probs0)) .probs else NULL,
    probs.names = names(probs0)
  )

  J0 <- JAC$J0
  J1 <- JAC$J1

  if (length(probs0)) {
    Jp <- JAC$Jp
    Gp <- JAC$Gp
  } else {
    Jp <- Gp <- NULL
  }

  vcov <- deltaMcVcov(
    J0.inv = invertMcJacobian(J0),
    V      = V0,
    J1     = J1,
    Jp     = Jp,
    Gp     = Gp
  )

  se   <- sqrt(pmax(diag(vcov), 0))
  se[se <= 1e-10] <- NA_real_ # fixed/constant parameters

  isIcc <- startsWith(names(se), "icc.")
  isRsd <- startsWith(names(se), "rsd.")
  isPar <- !isIcc & !isRsd

  model@params$vcov   <- plssemMatrix(vcov[isPar, isPar, drop = FALSE], is.public = TRUE)
  model@params$se     <- se[isPar]
  model@params$icc.se <- stats::setNames(se[isIcc], names(parStruct$icc))
  model@params$rsd.se <- stats::setNames(se[isRsd], names(parStruct$rsd))
  model@parTable      <- setParTableMultilevelSE(model@parTable, se = se[isPar])

  model@boot <- list(
    method    = resample.method,
    R         = R,
    iseed     = resample.iseed,
    naive     = T0,
    vcov.naive = V0,
    J0        = J0,
    J1        = J1,
    Jp        = Jp,
    Gp        = Gp
  )

  model
}


prefixNames <- function(x, prefix) {
  if (!length(x)) return(numeric(0L))
  stats::setNames(x, paste0(prefix, names(x)))
}


# Named values of the parameters at both levels (level 2 names are suffixed by
# `.l2`), in the same order as `getCoefsMultilevel()`.
getLevelParamValues <- function(level.1, level.2, cross = NULL) {
  pt1 <- dropCrossLevelRows(parameter_estimates(level.1), cross = cross)
  pt2 <- parameter_estimates(level.2)

  c(
    stats::setNames(pt1$est, paste0(pt1$lhs, pt1$op, pt1$rhs)),
    stats::setNames(pt2$est, paste0(pt2$lhs, pt2$op, pt2$rhs, ".l2"))
  )
}


setParTableMultilevelSE <- function(parTable, se) {
  nm <- paste0(parTable$lhs, parTable$op, parTable$rhs)
  l2 <- which(parTable$level == 2L)
  nm[l2] <- paste0(nm[l2], ".l2")

  parTable$se       <- unname(se[nm])
  parTable$z        <- parTable$est / parTable$se
  parTable$pvalue   <- 2 * stats::pnorm(-abs(parTable$z))
  parTable$ci.lower <- parTable$est - CI_QUANTILE * parTable$se
  parTable$ci.upper <- parTable$est + CI_QUANTILE * parTable$se

  plssemParTable(parTable)
}


# Update a level model with the calibrated parameters (similar to `mcpls()`),
# and store its parameter table (similar to `pls()`).
finalizeMultilevelLevel <- function(model, parTable, sim, iterations, sds.level = NULL) {
  combined <- combinedModel(model)

  combined <- updateModelFromFreeParTableMC(
    parTable        = parTable,
    model           = combined,
    mc.reps         = NROW(sim$all),
    thresholdStruct = combined@thresholdStruct,
    ordered         = NULL,
    sim             = sim,
    params.only     = TRUE
  )

  if (!is.null(sds.level)) {
    nm <- intersect(names(sds.level), names(combined@info$scale))
    combined@info$scale[nm] <- sds.level[nm]
  }

  combined@status$iterations <- iterations
  combined@parTable <- getParTableEstimates(combined)

  if (hasCombinedModel(model) || hasHigherOrderModel(model)) {
    model@combinedModel <- combined
    return(model)
  }

  combined
}


# Simulate levels seperately
simulateMultilevelLevels <- function(parStruct,
                                     rslopes,
                                     N.l1,
                                     N.l2,
                                     idx.l2 = seq_len(N.l1),
                                     seed = NULL,
                                     standardize = FALSE,
                                     is.hi.ord = c(FALSE, FALSE),
                                     full = c(FALSE, FALSE),
                                     cross = NULL) {
  # The levels must use different seeds, otherwise a fixed seed yields
  # identical draws (and thus correlated components) at both levels.
  seed.l1 <- if (is.null(seed)) NULL else seed + 1L

  simL2 <- simulateDataParTable(
    parTable     = parStruct$level.2,
    N            = N.l2,
    seed         = seed,
    check.hi.ord = is.hi.ord[[2L]],
    standardize  = standardize,
    full         = full[[2L]]
  )

  parTableSimL1 <- parStruct$level.1

  if (NROW(rslopes)) {

    # treat the random effect as an interaction term, where the coefficient
    # is the standard deviation of the random effect
    parTableSimL1 <- rbind(parTableSimL1, data.frame(
      lhs     = rslopes$lhs,
      op      = "~",
      rhs     = paste0(rslopes$name, ":", rslopes$rhs),
      est     = unname(parStruct$rsd[rslopes$name]),
      is.free = FALSE
    ))
  }

  # The random slopes and cross-level moderators are simulated at level 2
  exo       <- c(rslopes$name, cross)
  exogenous <- if (length(exo)) as.data.frame(simL2$all[idx.l2, exo, drop = FALSE])

  simL1 <- simulateDataParTable(
    parTable     = parTableSimL1,
    N            = N.l1,
    seed         = seed.l1,
    check.hi.ord = is.hi.ord[[1L]],
    standardize  = standardize,
    full         = full[[1L]],
    exogenous    = exogenous
  )

  list(sim.l1 = simL1, sim.l2 = simL2)
}


# Simulate levels in conjunction (used for calibration)
simulateMultilevelData <- function(parStruct,
                                   parsed,
                                   clusterSizes,
                                   times,
                                   seed = NULL,
                                   standardize = FALSE,
                                   is.hi.ord = c(FALSE, FALSE),
                                   full = c(FALSE, FALSE)) {
  sizes.sim <- rep(clusterSizes, times)
  idx.sim   <- rep(seq_along(sizes.sim), sizes.sim)

  sim <- simulateMultilevelLevels(
    parStruct   = parStruct,
    rslopes     = parsed$rslopes,
    N.l1        = length(idx.sim),
    N.l2        = length(sizes.sim),
    idx.l2      = idx.sim,
    seed        = seed,
    standardize = standardize,
    is.hi.ord   = is.hi.ord,
    full        = full,
    cross       = parsed$cross
  )

  sim$ov <- combineMultilevelData(
    sim    = sim,
    parsed = parsed,
    icc    = parStruct$icc,
    idx.l2 = idx.sim
  )

  sim$clusterIdx <- idx.sim
  sim
}


# Combine the simulated levels into the (total) observed variables
combineMultilevelData <- function(sim, parsed, icc, idx.l2) {
  sim.ov.l1 <- toOriginalNames(sim$sim.l1$ov)
  sim.ov.l2 <- toOriginalNames(sim$sim.l2$ov)[idx.l2, , drop = FALSE]
  mix <- parsed$ovs.both

  if (!length(mix)) { # no variables with both a within and a between component
    return(cbind(
      sim.ov.l1[, parsed$ovs.only.1, drop = FALSE],
      sim.ov.l2[, parsed$ovs.only.2, drop = FALSE]
    ))
  }

  cbind(
    sim.ov.l1[, parsed$ovs.only.1, drop = FALSE],
    sim.ov.l2[, parsed$ovs.only.2, drop = FALSE],
    sweep(sim.ov.l1[, mix, drop = FALSE], MARGIN = 2, STATS = sqrt(1 - icc), FUN = "*") +
    sweep(sim.ov.l2[, mix, drop = FALSE], MARGIN = 2, STATS = sqrt(icc), FUN = "*")
  )
}


ordinalizeMultilevelData <- function(ov, thresholdStruct) {
  if (!length(thresholdStruct@ordered))
    return(ov)

  ordinalizeDataFrame(df = as.data.frame(ov), thresholdStruct = thresholdStruct)
}


updateMultilevelFit <- function(parStruct,
                                baseFits,
                                parsed,
                                thresholdStruct,
                                cluster,
                                clusterSizes,
                                level2.cov = "means",
                                is.hi.ord = c(FALSE, FALSE),
                                full = c(FALSE, FALSE),
                                mc.reps = 20000,
                                seed = NULL,
                                iterations = 0L,
                                sds.levels = list(sds.within = NULL, sds.between = NULL),
                                params.only = FALSE) {
  sim <- simulateMultilevelLevels(
    parStruct   = parStruct,
    rslopes     = parsed$rslopes,
    N.l1        = mc.reps,
    N.l2        = mc.reps,
    seed        = seed,
    standardize = TRUE,
    is.hi.ord   = is.hi.ord,
    full        = full,
    cross       = parsed$cross
  )

  level.1 <- finalizeMultilevelLevel(
    model = baseFits$level.1, parTable = parStruct$level.1,
    sim = sim$sim.l1, iterations = iterations,
    sds.level = sds.levels$sds.within
  )

  level.2 <- finalizeMultilevelLevel(
    model = baseFits$level.2, parTable = parStruct$level.2,
    sim = sim$sim.l2, iterations = iterations,
    sds.level = sds.levels$sds.between
  )

  # thresholds of the latent response (total) scores
  ov <- combineMultilevelData(
    sim    = sim,
    parsed = parsed,
    icc    = parStruct$icc,
    idx.l2 = seq_len(mc.reps)
  )

  out <- list(
    level.1         = level.1,
    level.2         = level.2,
    thresholdStruct = updateThresholds(thr = thresholdStruct, sim.cont = ov)
  )

  if (params.only)
    return(out)

  n    <- sum(clusterSizes)
  simC <- simulateMultilevelData(
    parStruct    = parStruct,
    parsed       = parsed,
    clusterSizes = clusterSizes,
    times        = max(floor(mc.reps / n), 1L),
    seed         = seed,
    is.hi.ord    = is.hi.ord,
    full         = full
  )

  refit <- refitAuxiliaryMLM_PLS(
    fits           = baseFits,
    parsed         = parsed,
    data.sim       = ordinalizeMultilevelData(simC$ov, thresholdStruct = thresholdStruct),
    rpar           = parsed$rpar,
    cluster        = cluster,
    clusterIdx.sim = simC$clusterIdx,
    level2.cov     = level2.cov
  )

  out$S.expected <- list(
    level.1 = indCorrMatrix(refit$level.1),
    level.2 = indCorrMatrix(refit$level.2)
  )

  out$S.observed <- list(
    level.1 = indCorrMatrix(baseFits$level.1),
    level.2 = indCorrMatrix(baseFits$level.2)
  )

  out
}


# Resample the fit at the estimated parameters (e.g., with a larger `mc.reps`),
# similar to `resampleMCPLS_Fit()`
resampleMPLS_Fit <- function(model, ...) {
  args     <- model@status$mpls.update.args
  new.args <- list(...)
  args[names(new.args)] <- new.args

  # unless specified, we also compute the expected correlation matrices
  if (is.null(new.args$params.only))
    args$params.only <- FALSE

  updated <- do.call(updateMultilevelFit, args)

  model@level.1         <- updated$level.1
  model@level.2         <- updated$level.2
  model@thresholdStruct <- updated$thresholdStruct
  model@params$thresholds <- updated$thresholdStruct@thresholds
  model@fit$S.expected  <- updated$S.expected
  model@fit$S.observed  <- updated$S.observed

  model@parTable      <- getParTableMultilevel(model)
  model@params$values <- getCoefsMultilevel(model)

  model
}


getParTableMultilevel <- function(model) {
  pt1 <- dropCrossLevelRows(parameter_estimates(model@level.1), cross = model@info$cross)
  pt2 <- parameter_estimates(model@level.2)

  pt1$level <- rep(1L, NROW(pt1))
  pt2$level <- rep(2L, NROW(pt2))

  parTable <- rbind(as.data.frame(pt1), as.data.frame(pt2))

  # The thresholds are defined for the total (latent response) scores, and
  # are thus level agnostic (`level = NA`), similar to custom parameters.
  thr <- model@params$thresholds

  if (length(thr)) {
    split <- stringr::str_split_fixed(names(thr), pattern = "\\|", n = 2L)

    rows <- parTable[rep(NA_integer_, length(thr)), , drop = FALSE]
    rows$lhs   <- split[, 1L]
    rows$op    <- "|"
    rows$rhs   <- split[, 2L]
    rows$label <- ""
    rows$est   <- unname(thr)
    rows$level <- NA_integer_

    parTable <- rbind(parTable, rows)
  }

  plssemParTable(parTable)
}


# The (fixed) main effects and covariances of the cross-level moderators
# at level 1 are not reported, only their products
dropCrossLevelRows <- function(parTable, cross) {
  parTable[!(parTable$lhs %in% cross | parTable$rhs %in% cross), , drop = FALSE]
}


# Parameters at level 2 get a `.l2` suffix, as the same parameter
# (e.g., `y1~~y1`) can appear at both levels.
getCoefsMultilevel <- function(model) {
  pt <- model@parTable
  nm <- paste0(pt$lhs, pt$op, pt$rhs)
  l2 <- which(pt$level == 2L)
  nm[l2] <- paste0(nm[l2], ".l2")

  stats::setNames(pt$est, nm)
}


parseMultilevelModelArguments <- function(syntax, data, cluster) {
  lines <- stringr::str_split_1(syntax, pattern = "\n|;")
  lines <- stringr::str_remove(lines, pattern = "#.*$") # comments
  lines <- stringr::str_trim(lines)
  lines <- lines[lines != ""]

  # Check input formatting...
  idxl2 <- which(grepl("^level\\s*:\\s*2$", lines))
  pls_stopif(!length(lines), "model syntax is empty!")
  pls_stopif(!grepl("^level\\s*:\\s*1", lines[[1]]), "first line must be `level: 1`")
  pls_stopif(!length(idxl2), "`level: 2` must be specified!")
  pls_stopif(idxl2 <= 2, "level: 1 must have more than one line")
  pls_stopif(idxl2 == length(lines), "level: 2 must have more than one line")

  # currently only two-level models are supported
  idxln <- setdiff(which(grepl("^level\\s*:\\s*.*$", lines)), c(1, idxl2))
  pls_stopif(length(idxln),
    "Currently only two-level models are supported!",
    "I.e., only `level: 1` and `level: 2`. Found the following",
    "statements: ", paste0("`", lines[idxln], "`", collapse = ", ")
  )

  s1 <- paste0(lines[2:(idxl2-1)], collapse = "\n")
  s2 <- paste0(lines[(idxl2+1):length(lines)], collapse = "\n")

  parTableL1 <- modsem::modsemify(s1)
  parTableL2 <- modsem::modsemify(s2)

  # The level 2 model is fitted with `strict = FALSE` (see below), so we do
  # the checks of `specifyModel()` here instead.
  nm <- unique(c(parTableL1$lhs, parTableL1$rhs, parTableL2$lhs, parTableL2$rhs))
  pls_stopif(any(hasTempAffixes(nm)),
    "Some variables have reserved keywords/patterns!",
    "Variables:", paste0(nm[hasTempAffixes(nm)], collapse = ", ")
  )

  hasIntr <- c(parTableL1$op, parTableL2$op) == "~1"
  pls_stopif(any(hasIntr),
    "Estimation of intercepts is not available!",
    "Intercepts:", paste0(c(parTableL1$lhs, parTableL2$lhs)[hasIntr], "~1", collapse = ", ")
  )

  # Random slopes are defined at level 1 (e.g., fw ~ rv(s1)*x1), and enter
  # the level 2 model as (observed) variables (approximated in level 1)
  isRand  <- isRandomEffectMod(parTableL1$mod)
  rslopes <- data.frame(
    name = extractRandomEffectName(parTableL1$mod[isRand]),
    lhs  = parTableL1$lhs[isRand],
    rhs  = parTableL1$rhs[isRand]
  )
  rpar <- rslopes$name

  pls_stopif(any(rpar %in% c(parTableL1$lhs, parTableL1$rhs)),
    "Random slopes cannot share names with variables at level 1!",
    "Random slopes:", paste0(rpar, collapse = ", ")
  )

  # Random slopes which don't appear in the level 2 model are declared as
  # (observed) exogenous variables (`s ~ 1`), such that they covary with the
  # other exogenous variables at level 2. This includes random slopes which
  # only appear in (co-)variances (e.g., `s1 ~~ s2`), as `~~` doesn't declare
  # structural variables.
  isDeclL2  <- parTableL2$op %in% c("~", "=~", "<~")
  missingL2 <- setdiff(rpar, c(parTableL2$lhs[isDeclL2], parTableL2$rhs[isDeclL2]))

  if (length(missingL2)) {
    s2 <- paste0(c(s2, paste0(missingL2, " ~ 1")), collapse = "\n")
    parTableL2 <- modsem::modsemify(s2)
  }

  # As in lavaan, random slopes can't be measured at level 2
  measrL2 <- intersect(rpar, parTableL2$lhs[parTableL2$op %in% c("=~", "<~")])
  pls_stopif(length(measrL2),
    "Random slopes cannot have indicators at level 2:", paste0(measrL2, collapse = ", "),
    "\nCross-level interactions with variables at level 2 can be specified as",
    "products at level 1 instead (e.g., `y ~ x + x:Zb`)."
  )

  # Cross-level interactions (e.g., `y ~ x + x:Zb`), where `Zb` is a level 2
  # variable which isn't used elsewhere at level 1. `Zb` enters level 1 as a
  # (level 2) score, see `addCrossLevelScores()`, with a main effect which
  # is fixed to zero, as the within components are orthogonal to `Zb`.
  prods <- parTableL1[parTableL1$op == "~" & grepl(":", parTableL1$rhs), , drop = FALSE]
  vars1 <- c(parTableL1$lhs, setdiff(parTableL1$rhs, prods$rhs))
  vars2 <- c(parTableL2$lhs, parTableL2$rhs)
  elems <- stringr::str_split(prods$rhs, pattern = ":")
  isL2  <- lapply(elems, FUN = \(e) e %in% vars2 & !e %in% vars1)
  nL2   <- vapply(isL2, FUN.VALUE = integer(1L), FUN = sum)
  isXL  <- nL2 > 0L

  pls_stopif(any(isXL & (lengths(elems) != 2L | nL2 != 1L)),
    "Cross-level interactions must be the product of a level 1 and a level 2 variable!",
    "Products:", paste0(prods$rhs[isXL], collapse = ", ")
  )

  moderators <- unlist(Map(\(e, l) e[l], elems[isXL], isL2[isXL]))
  cross      <- unique(moderators)

  if (length(cross))
    s1 <- paste0(c(s1, unique(paste0(prods$lhs[isXL], " ~ ", moderators))), collapse = "\n")

  ovsL1 <- getOVs(parTableL1)
  ovsL2 <- setdiff(getOVs(parTableL2), rpar)

  data <- as.data.frame(data)

  vars.all <- c(cluster, union(ovsL1, ovsL2))
  missing <- setdiff(vars.all, colnames(data))
  pls_stopif(length(missing),
    "Missing variables in `data`:", paste0(missing, collapse = ", ")
  )

  list(
    level.1    = parTableL1,
    level.2    = parTableL2,
    syntax.1   = s1,
    syntax.2   = s2,
    ovs.1      = ovsL1,
    ovs.2      = ovsL2,
    ovs.only.1 = setdiff(ovsL1, ovsL2),
    ovs.only.2 = setdiff(ovsL2, ovsL1),
    ovs.both   = intersect(ovsL1, ovsL2),
    ovs.all    = union(ovsL1, ovsL2),
    vars.all   = vars.all,
    rpar       = rpar,
    rslopes    = rslopes,
    cross      = cross,
    data       = data
  )
}


# Single block PCA scores (standardized over the clusters) of the cross-level
# moderators, which are added to the level 1 data (constant within clusters)
addCrossLevelScores <- function(decomp, parsed, clusterIdx) {
  dataL1 <- decomp$level.1
  dataL2 <- decomp$level.2
  cross  <- parsed$cross
  pt     <- parsed$level.2

  if (!length(cross))
    return(dataL1)

  # observed indicators (of higher-order variables, the first-order indicators)
  getObsInds <- function(nm) {
    inds <- pt$rhs[pt$lhs == nm & pt$op %in% c("=~", "<~")]
    if (!length(inds)) nm else unique(unlist(lapply(inds, getObsInds)))
  }

  scores <- vapply(cross, FUN.VALUE = numeric(NROW(dataL2)), FUN = \(nm) {
    inds <- getObsInds(nm)

    X <- Rfast::standardise(dataL2[, inds, drop = FALSE])
    w <- 1

    if (length(inds) > 1L) {
      w <- eigen(stats::cor(X), symmetric = TRUE)$vectors[, 1L]
      if (sum(w) < 0) w <- -w # fixed sign, such that the scores are comparable
    }

    drop(Rfast::standardise(X %*% w))
  })

  cbind(dataL1, scores[clusterIdx, , drop = FALSE])
}


groupMean <- function(x, g) {
  drop(rowsum(x, g, reorder = FALSE)) / tabulate(g)
}


checkLevel1WithinVariance <- function(data, vars, clusterIdx, tol = 1e-8) {
  if (!length(vars))
    return(invisible(NULL))

  X <- data[, vars, drop = FALSE] # standardized
  M <- rowsum(X, clusterIdx, reorder = FALSE) / tabulate(clusterIdx)
  within.var <- colMeans((X - M[clusterIdx, , drop = FALSE])^2)
  constant   <- vars[within.var < tol]

  pls_stopif(length(constant),
    "Variables at level 1 must vary within the clusters!",
    "The following variables are constant within the clusters:",
    paste0(constant, collapse = ", "),
    "Their effects must be specified at level 2 (e.g., `fb ~ w`), and",
    "cross-level interactions as products at level 1 (e.g., `fw ~ x + x:w`),",
    "or as random slopes (e.g., `fw ~ rv(\"s\")*x` at level 1, and `s ~ w`",
    "at level 2)."
  )

  invisible(NULL)
}


decompData <- function(data, ovs.1, ovs.2, cluster, clusterIdx) {
  k <- length(unique(clusterIdx))
  n <- NROW(data)

  dataL1 <- matrix(
    NA_real_, nrow = n, ncol = length(ovs.1) + 1L,
    dimnames = list(NULL, c(ovs.1, cluster))
  )
  dataL1[,cluster] <- clusterIdx

  dataL2 <- matrix(
    NA_real_, nrow = k, ncol = length(ovs.2),
    dimnames = list(NULL, ovs.2)
  )

  vars <- union(ovs.1, ovs.2)
  ovs.both <- intersect(ovs.1, ovs.2)
  icc <- stats::setNames(numeric(length(ovs.both)), ovs.both)

  for (nm in vars) {
    # x is standardized
    x <- data[,nm,drop=TRUE]

    is.l1 <- nm %in% ovs.1
    is.l2 <- nm %in% ovs.2

    if (is.l2) {
      x.l2 <- groupMean(x, g = clusterIdx)
      dataL2[,nm] <- x.l2
    }

    if (is.l1 && is.l2) {
      x.l2.full <- x.l2[clusterIdx]
      x.l1 <- x - x.l2.full # currently not alligned
      dataL1[,nm] <- x.l1
      icc[[nm]] <- stats::cor(x, x.l2.full)

    } else if (is.l1) {
      # exists only at level 1
      dataL1[,nm] <- x
    }
  }

  list(
    level.1 = dataL1,
    level.2 = dataL2,
    icc     = icc
  )
}


fitAuxiliaryMLM_PLS <- function(parsed,
                                data,
                                cluster,
                                clusterIdx,
                                rpar,
                                consistent = FALSE,
                                level2.cov = "means",
                                approach.weights = "pls",
                                level2.approach.weights = "pca",
                                ...) {
  decomp <- decompData(
    data       = data,
    ovs.1      = parsed$ovs.1,
    ovs.2      = parsed$ovs.2,
    cluster    = cluster,
    clusterIdx = clusterIdx
  )

  dataL1 <- addCrossLevelScores(decomp, parsed = parsed, clusterIdx = clusterIdx)
  dataL2 <- decomp$level.2

  fit0L1 <- pls(
    syntax           = parsed$syntax.1,
    data             = dataL1,
    consistent       = consistent,
    cluster          = cluster,
    approach.weights = approach.weights,
    ...
  )

  slopes <- getRandomSlopes(fit0L1, rpar = rpar, k = NROW(dataL2))
  dataL2 <- cbind(dataL2, slopes)

  # `strict = FALSE` allows the `s ~ 1` declarations of random slopes
  fit0L2 <- pls(
    syntax           = parsed$syntax.2,
    data             = dataL2,
    consistent       = consistent,
    strict           = FALSE,
    approach.weights = level2.approach.weights,
    ...
  )

  if (level2.cov != "means") {
    indCorrMatrix(fit0L2) <- getLevel2CorMat(
      dataL1     = dataL1,
      dataL2     = dataL2,
      clusterIdx = clusterIdx,
      ovs.both   = intersect(parsed$ovs.1, parsed$ovs.2),
      vars       = colnames(fit0L2@data),
      level2.cov = level2.cov
    )

    fit0L2 <- estimatePLS_Inner(fit0L2)
  }

  list(
    level.1 = fit0L1,
    level.2 = fit0L2,
    icc     = decomp$icc,
    rsd     = slopeSDs(slopes, rpar = rpar)
  )
}


refitAuxiliaryMLM_PLS <- function(fits, parsed, data.sim, rpar, cluster, clusterIdx.sim,
                                  level2.cov = "means") {
  decomp <- decompData(
    data       = data.sim,
    ovs.1      = parsed$ovs.1,
    ovs.2      = parsed$ovs.2,
    cluster    = cluster,
    clusterIdx = clusterIdx.sim
  )

  varsL1 <- colnames(fits$level.1@data)
  varsL2 <- colnames(fits$level.2@data)

  dataL1 <- addCrossLevelScores(decomp, parsed = parsed, clusterIdx = clusterIdx.sim)
  dataL2 <- decomp$level.2

  fit1 <- fits$level.1
  fit2 <- fits$level.2

  # Level 1. The cluster is needed for the random slopes (lmer)
  X1 <- Rfast::standardise(toInternalNames(dataL1, vars = varsL1))
  colnames(X1) <- varsL1
  attr(X1, "cluster") <- as.data.frame(dataL1[, cluster, drop = FALSE])

  modelData(fit1)     <- X1
  indCorrMatrix(fit1) <- Rfast::cova(X1)
  fit1 <- estimatePLS_Inner(fit1)

  # Level 2. The (estimated) random slopes from level 1 enter as variables
  slopes <- getRandomSlopes(fit1, rpar = rpar, k = NROW(dataL2))
  dataL2 <- cbind(dataL2, slopes)

  X2 <- Rfast::standardise(toInternalNames(dataL2, vars = varsL2))
  colnames(X2) <- varsL2

  modelData(fit2) <- X2

  if (level2.cov == "means") {
    indCorrMatrix(fit2) <- Rfast::cova(X2)
  } else {
    indCorrMatrix(fit2) <- getLevel2CorMat(
      dataL1     = dataL1,
      dataL2     = dataL2,
      clusterIdx = clusterIdx.sim,
      ovs.both   = intersect(parsed$ovs.1, parsed$ovs.2),
      vars       = varsL2,
      level2.cov = level2.cov
    )
  }

  fit2 <- estimatePLS_Inner(fit2)

  list(
    level.1 = fit1,
    level.2 = fit2,
    icc     = decomp$icc,
    rsd     = slopeSDs(slopes, rpar = rpar)
  )
}


getLevel2CorMat <- function(dataL1, dataL2, clusterIdx, ovs.both, vars,
                            level2.cov = "muml") {
  S <- stats::cov(dataL2)

  if (level2.cov == "muml" && length(ovs.both)) {
    # Muthen, 1994. Also used for the starting values of two-level models in lavaan
    #  S_PW    = sum_j sum_i (y_ij - ybar_j)(y_ij - ybar_j)' / (N - G)
    #  S_B     = sum_j n_j (ybar_j - ybar)(ybar_j - ybar)' / (G - 1)
    #  Sigma_B = (S_B - S_PW) / c,   c = (N - sum_j n_j^2 / N) / (G - 1)
    n  <- NROW(dataL1)
    G  <- NROW(dataL2)
    nj <- tabulate(clusterIdx, nbins = G)

    W <- dataL1[, ovs.both, drop = FALSE] # within deviations
    M <- dataL2[, ovs.both, drop = FALSE] # cluster means
    D <- sweep(M, MARGIN = 2L, STATS = colSums(M * nj) / n) # deviations from the grand mean

    S.PW <- crossprod(W) / (n - G)
    S.B  <- crossprod(D * sqrt(nj)) / (G - 1)
    c    <- (n - sum(nj^2) / n) / (G - 1)

    S[ovs.both, ovs.both] <- (S.B - S.PW) / c
    S <- clipEigenvalues(S)
  }

  original <- removeTempAffixes(vars)
  S <- stats::cov2cor(S[original, original, drop = FALSE])
  dimnames(S) <- list(vars, vars)

  S
}


# cluster specific slopes (fixed + random effects), ordered by cluster index
getRandomSlopes <- function(fit, rpar, k) {
  if (!length(rpar))
    return(NULL)

  randef <- modelFit(fit)$randef
  pls_stopif(is.null(randef), "Random slopes were not estimated at level 1!")

  randef[as.character(seq_len(k)), rpar, drop = FALSE]
}


slopeSDs <- function(slopes, rpar) {
  if (is.null(slopes))
    return(stats::setNames(numeric(0), character(0)))

  apply(slopes[, rpar, drop = FALSE], MARGIN = 2L, FUN = stats::sd)
}


toOriginalNames <- function(X) {
  original <- removeTempAffixes(colnames(X))
  keep     <- !duplicated(original)

  X <- X[, keep, drop = FALSE]
  colnames(X) <- original[keep]
  X
}


toInternalNames <- function(X, vars) {
  X <- X[, removeTempAffixes(vars), drop = FALSE]
  colnames(X) <- vars
  X
}


# Does the model syntax define a multilevel model (`level: 1`, `level: 2` blocks)?
isMultilevelSyntax <- function(syntax) {
  if (!is.character(syntax) || !length(syntax))
    return(FALSE)

  lines <- stringr::str_split_1(paste0(syntax, collapse = "\n"), pattern = "\n|;")
  any(grepl("^level\\s*:", stringr::str_trim(lines)))
}


getMultilevelTotalStandardDeviations <- function(data, vars, ordered = NULL) {
  sds <- stats::setNames(vapply(
    X         = vars,
    FUN.VALUE = numeric(1L),
    FUN       = \(v) stats::sd(data[[v]], na.rm = TRUE)
  ), nm = vars)

  sds[intersect(ordered, vars)] <- 1
  sds
}


getMultilevelStandardDeviations <- function(parStruct,
                                            sds.total,
                                            sds0.within,  # (naive) within scale estimate
                                            sds0.between, # (naive) between scale estimate
                                            rpar = NULL, # random slopes
                                            icc.default = 0.5,
                                            sd.default = 1.0,
                                            ztol = 1e-8) {
  icc <- parStruct$icc

  if (any(!is.finite(icc))) {
    pls_msg_warn(
      "non-finite values in `icc`, model might not have converged!",
      sprintf("assuming `icc=%.3f` for unstandardized solutions!", icc.default)
    )

    icc[!is.finite(icc)] <- icc.default
  }

  # The levels might use temporary names for some variables (e.g., observed
  # variables in the structural model), which have the same total sds
  tmp   <- unique(c(names(sds0.within), names(sds0.between)))
  tmp   <- tmp[hasTempAffixes(tmp)]
  clean <- removeTempAffixes(tmp)
  keep  <- which(clean %in% names(sds.total))

  if (length(keep)) {
    sds.total <- c(
      sds.total,
      stats::setNames(sds.total[clean[keep]], nm = tmp[keep])
    )
  }

  # Start with naive estimates. The total data is standardized before it is
  # decomposed, so we need to rescale by the total sds. For variables which are
  # purely within or purely between these are then the correct estimates
  # (variables at level 2 are constant within the clusters, so the rescaled
  # sds are over the clusters, rather than the observations).
  sds1.within  <- sds0.within
  sds1.between <- sds0.between

  wnm <- intersect(names(sds1.within), names(sds.total))
  bnm <- intersect(names(sds1.between), names(sds.total))
  sds1.within[wnm]  <- sds1.within[wnm]  * sds.total[wnm]
  sds1.between[bnm] <- sds1.between[bnm] * sds.total[bnm]

  # Map across both temp and non-temp names
  nmw.tmp   <- names(sds1.within)
  nmb.tmp   <- names(sds1.between)
  nmw.clean <- removeTempAffixes(nmw.tmp)
  nmb.clean <- removeTempAffixes(nmb.tmp)

  # Variables at both levels are decomposed by their (estimated) iccs
  for (i in names(icc)) {
    sd.total.i <- tryCatch(sds.total[[i]], error = \(e) NA_real_)

    # fallback to default if we're unable to get the total variance
    if (is.null(sd.total.i) || is.na(sd.total.i))
      sd.total.i <- sd.default

    sd.total.i <- max(sd.total.i, ztol)
    icc.i <- max(icc[[i]], ztol)

    widx <- which(nmw.tmp == i | nmw.clean == i)
    bidx <- which(nmb.tmp == i | nmb.clean == i)

    if (length(widx) && length(bidx)) {
      sds1.within[widx]  <- sqrt(1 - icc.i) * sd.total.i
      sds1.between[bidx] <- sqrt(icc.i) * sd.total.i
    }
  }

  # The variance of the random slopes depend on the level 1
  # So we first need to unstandardize level 1, then the random slopes
  # at level 2. See `unstandardized_estimates()`
  isRand <- removeTempAffixes(names(sds1.between)) %in% rpar
  sds1.between[isRand] <- 1

  list(
    sds.within = sds1.within,
    sds.between = sds1.between
  )
}


# Estimated ICCs below this value give a warning about weakly identified
# between-level parameters
MLM_SMALL_ICC <- 0.05


MLM_PLS_ARGS <- c(
  consistent                     = "consistent",
  missing                        = "missing",
  knn.k                          = "knn.k",
  mc.max.iter                    = "max.iter",
  mc.min.iter                    = "min.iter",
  mc.tol                         = "tol",
  mc.polyak.juditsky             = "polyak.juditsky",
  mc.pj.extrapolate              = "pj.extrapolate",
  mc.fn.args                     = "fn.args",
  mc.diag.secant                 = "diag.secant",
  mc.reps                        = "mc.reps",
  mc.small.sample                = "small.sample",
  mc.small.sample.max.k          = "small.sample.max.k",
  mc.small.sample.point.estimate = "small.sample.point.estimate",
  mc.delta.jacobian.k            = "delta.jacobian.k",
  tolerance                      = "tolerance",
  max.iter.0_5                   = "max.iter.0_5",
  inner.weights                  = "inner.weights",
  approach.weights               = "approach.weights",
  default.path.estimator         = "default.path.estimator"
)


MLM_UNSUPPORTED_ARGS <- c(
  "standardize", "mcpls", "probit",
  "reliabilities", "mc.rescov", "mc.delta.se", "resample.optimize",
  "resample.drop.inadmissible", "mc.resample.control",
  "boot.optimize", "boot.drop.inadmissible", "mc.boot.control" # deprecated
)
