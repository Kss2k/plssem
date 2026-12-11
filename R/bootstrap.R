bootstrap <- function(model,
                      zero.tol        = 1e-10,
                      verbose         = model@info$verbose,
                      parallel        = model@info$boot$parallel,
                      ncores          = model@info$boot$ncores,
                      R               = getNumberOfResamples(model),
                      iseed           = model@info$boot$iseed,
                      resample.method = model@info$boot$method,
                      drop.inadmissible = isTRUE(model@info$boot$drop.inadmissible)) {

  if (is.null(parallel)) parallel <- "no"
  parallel <- match.arg(parallel, c("no", "multicore", "multisession", "snow"))
  if (parallel == "snow") parallel <- "multisession"

  if (is.null(resample.method)) resample.method <- "bootstrap"
  method.label <- if (resample.method == "jackknife") "Jackknife" else "Bootstrap"

  data        <- model@data
  cluster     <- model@info$cluster
  is.probit   <- model@info$is.probit
  is.mcpls    <- model@info$is.mcpls
  ordered     <- model@info$ordered
  results     <- vector("list", R)
  mc.delta.se <- model@info$mc.args$delta.se
 
  # Check misspecified user arguments
  checkBootParallelArgs(parallel = parallel, ncores = ncores)

  baseModel <- model

  if (mc.delta.se && is.mcpls) {
    combinedModel(baseModel) <- NULL
    isMCPLS(baseModel, recursive = TRUE) <- FALSE
  }

  # The base fit may itself be inadmissible. Reset the admissibility status on
  # the template such that the replicates don't inherit the inadmissibility flag
  isAdmissible(baseModel, recursive = TRUE) <- TRUE

  boot.optimize <- isTRUE(model@info$boot$optimize)
  mc.boot.control <- prepMCBootControl(
    boot.control  = model@info$boot$mc.resample.control,
    boot.optimize = boot.optimize,
    model         = model
  )

  combinedCoefs <- combinedModel(model)@params$values

  probsTemplate <- model@thresholdStruct@proportions
  parTemplate <- stats::setNames(
    rep(NA_real_, length(combinedCoefs)),
    names(combinedCoefs)
  )

  formatBootPars <- function(par) {
    out <- parTemplate

    want <- names(combinedCoefs)
    have <- names(par)
    common <- intersect(have, want)

    if (length(common))
      out[common] <- par[common]

    out
  }

  P_START <- model@info$mc.args$p.start

  .bootf <- function(i) {
    tryCatch({
      sampleData <- resample(
        X               = data,
        resample.method = resample.method,
        cluster         = cluster,
        .i              = i,
        partition       = jack.partition
      )

      sampleS <- getCorrMat(sampleData, ordered = ordered, probit = is.probit)
      model.b <- baseModel

      # The proportions must be computed before re-standardizing the data
      model.b@thresholdStruct <- updateThresholds(updateProportions(
        thr  = baseModel@thresholdStruct,
        data = sampleData
      ))

      # The resampled data is not standardized itself, so we re-standardize it,
      # like the observed data (the correlation matrix is unaffected)
      if (isTRUE(baseModel@info$standardized))
        sampleData <- restandardizeDataMatrix(sampleData)

      model.b@data       <- sampleData
      model.b@matrices$S <- sampleS

      boot.p.start <- if (mc.boot.control$reuse.p.start) P_START else NULL

      utils::capture.output(type = "message", { # capture real time output

        model.b <- suppressWarnings(estimatePLS(
          model = model.b,
          # args passed onto mcpls
          min.iter        = mc.boot.control$min.iter,
          max.iter        = mc.boot.control$max.iter,
          fixed.seed      = mc.boot.control$fixed.seed,
          verbose         = mc.boot.control$verbose,
          polyak.juditsky = mc.boot.control$polyak.juditsky,
          pj.extrapolate  = mc.boot.control$pj.extrapolate,
          tol             = mc.boot.control$tol,
          mc.reps         = mc.boot.control$mc.reps,
          p.start         = boot.p.start
        ))

      })

      par <- formatBootPars(modelParams(combinedModel(model.b))$values)
      probs <- model.b@thresholdStruct@proportions

      inadmissible <- !isAdmissible(model.b)

      if (inadmissible && drop.inadmissible) {
        # drop the replicate by treating it like a failed fit; the all-NA row
        # is excluded from the (co-)variances via `use = "complete.obs"` below
        out <- c(parTemplate, probsTemplate + NA_real_)
      } else {
        out <- c(par, probs)
      }

      attr(out, "id") <- i
      attr(out, "inadmissible") <- inadmissible
      out

    }, error = \(e) {
      pls_msg_warn(
        paste0(method.label, " replicate ", i, " failed: ", conditionMessage(e))
      )

      out <- c(parTemplate, probsTemplate + NA_real_)
      attr(out, "id") <- i
      attr(out, "inadmissible") <- NA # errored before admissibility is known
      out
    })
  }

  # iseed:
  # this is adapted from the lavaan package
  # - iseed is used for both serial and parallel
  # - if iseed is not set, iseed is generated + .Random.seed created/updated
  #     -> tmp.seed <- NA
  # - if iseed is set: don't touch .Random.seed (if it exists)
  #     -> tmp.seed <- .Random.seed (if it exists)
  #     -> tmp.seed <- NULL (if it does not exist)

  if (is.null(iseed)) {
    if (!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      stats::runif(1)
    }

    # identical(temp.seed, NA): Will not change .Random.seed in GlobalEnv
    temp.seed <- NA
    iseed <- stats::runif(1, 0, 999999999)

  } else {
    if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      temp.seed <-
        get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)

    } else {
      # is.null(temp.seed): Will remove .Random.seed in GlobalEnv
      #                     if serial.
      #                     If parallel, .Random.seed will not be touched.
      temp.seed <- NULL
    }
  }

  # Restore the RNG state of the caller, which is reset by the jackknife
  # partition below, and by `runMcReplicates()` when running serially
  on.exit({
    if (is.null(temp.seed)) {
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
        rm(".Random.seed", envir = .GlobalEnv)

    } else if (!identical(temp.seed, NA)) {
      assign(".Random.seed", temp.seed, envir = .GlobalEnv)
    }
  }, add = TRUE)

  # The jackknife groups must be the same for all replicates (and workers),
  # so the (random) partition is drawn once, here
  jack.partition <- NULL
  if (resample.method == "jackknife") {
    set.seed(iseed)
    n.units <- getNumberOfResampleUnits(data, cluster = cluster)
    jack.partition <- getJackknifePartition(n.units = n.units, n.groups = R)
  }

  if (verbose) pls_msg_note(paste0(method.label, "..."))

  results <- runMcReplicates(
    R        = R,
    fun      = .bootf,
    parallel = parallel,
    ncores   = ncores,
    verbose  = verbose,
    iseed    = iseed,
    label    = method.label
  )

  ids <- vapply(results, FUN.VALUE = integer(1L), FUN = \(x) attr(x, "id"))

  inadmissible <- vapply(
    results, FUN.VALUE = logical(1L),
    FUN = \(x) isTRUE(attr(x, "inadmissible"))
  )
  n.inadmissible <- sum(inadmissible)

  if (n.inadmissible) {
    verb <- if (drop.inadmissible) "Dropped" else "Kept"
    pls_msg_warn(sprintf(
      "%s %d (out of %d) %s replicate(s) with inadmissible solutions.",
      verb, n.inadmissible, R, tolower(method.label)
    ))
  }

  pls_warnif(drop.inadmissible && (R - n.inadmissible) < 2L,
    sprintf("Fewer than 2 admissible %s replicates remain after dropping", tolower(method.label)),
    "inadmissible solutions; standard errors cannot be estimated reliably."
  )

  resultsMat <- do.call(rbind, results)
  rownames(resultsMat) <- ids
  colnames(resultsMat) <- c(names(combinedModel(model)@params$values), names(probsTemplate))

  # `stats::cov()` divides by R - 1, whereas the jackknife variance is
  # (R - 1) / R * sum((theta_i - theta_bar)^2). Failed (and dropped)
  # replicates are excluded, so R is the number of complete replicates.
  scale.factor <- 1
  if (resample.method == "jackknife") {
    R.complete   <- sum(stats::complete.cases(resultsMat))
    scale.factor <- (R.complete - 1)^2 / R.complete
  }

  vcov.joint <- scale.factor * stats::cov(resultsMat, use = "complete.obs")
  par.names <- names(combinedModel(model)@params$values)
  prob.names <- intersect(names(probsTemplate), colnames(vcov.joint))
  vcov <- vcov.joint[par.names, par.names, drop = FALSE]

  if (mc.delta.se) {
    combined <- combinedModel(model)
    params <- modelParams(combined)

    if (!is.null(params$Jacobian0)) {
      Jacobian0 <- params$Jacobian0
      pars.free <- intersect(colnames(Jacobian0), colnames(vcov.joint))

      J0 <- Jacobian0[pars.free, pars.free, drop = FALSE]

      tryCatch({
        J0.inv <- invertMcJacobian(J0)

        if (!is.null(params$Jacobian1)) {
          Jacobian1 <- params$Jacobian1

          pars.all <- intersect(rownames(Jacobian1), colnames(vcov))
          missing0 <- setdiff(colnames(vcov), rownames(Jacobian1))
          missing1 <- setdiff(pars.free, colnames(Jacobian1))

          pls_warnif(length(missing0),
            "Missing entries in Jacobian for some parameters:",
            paste0(missing0, collapse = ", ")
          )

          pls_stopif(length(missing1), # this really shouldn't happen!
            "Missing entries in Jacobian for some free parameters:",
            paste0(missing1, collapse = ", ")
          )

          J1 <- Jacobian1[pars.all, pars.free, drop = FALSE]

          if (length(prob.names)) {
            Jp <- params$JacobianProbs0[pars.free, prob.names, drop = FALSE]
            Gp <- params$JacobianProbs1[pars.all, prob.names, drop = FALSE]
            vcov.sub <- vcov.joint[
              c(pars.free, prob.names), c(pars.free, prob.names), drop = FALSE
            ]

          } else {
            Jp <- Gp <- NULL
            vcov.sub <- vcov.joint[pars.free, pars.free, drop = FALSE]
          }

          vcov.mc.full <- deltaMcVcov(J0.inv, V = vcov.sub, J1 = J1, Jp = Jp, Gp = Gp)

          vcov[] <- 0
          vcov[pars.all, pars.all] <- vcov.mc.full[pars.all, pars.all]

        } else {
          # Just use standard errors for free parameters
          vcov.sub <- vcov.joint[pars.free, pars.free, drop = FALSE]
          vcov.mc.free <- deltaMcVcov(J0.inv, V = vcov.sub)
          vcov[] <- 0
          vcov[pars.free, pars.free] <- vcov.mc.free[pars.free, pars.free]

        }

      }, error = function(e) {
        pls_msg_warn(
          "Calculation of delta standard errors failed!",
          "Consider trying `mc.delta.se=FALSE` instead.",
          "Message:", conditionMessage(e)
        )

        vcov[] <<- NA_real_
      })

      # The (co-)variances structure of the interaction terms, is often
      # not a function of the free model parameters (though some are).
      # E.g., the variance of a quadratic terms should analytically always be 2,
      # and X~X:Z should always be zero. The delta-method should therefore not
      # add any information here. However, it might seem like it, due to sampling error.
      # Here we just remove these from the vcov
      pars   <- rownames(vcov)
      is.cov <- grepl("~~", pars)
      is.int <- grepl(":", pars)

      split  <- stringr::str_split_fixed(
        pars[is.cov & is.int], pattern = "~~", n = 2
      )

      if (NROW(split)) {
        split.sub <- split[
          !is.na(split[,1L]) & !is.na(split[,2L]), , drop = FALSE
        ]

        if (NROW(split.sub)) {
          rm <- paste0(split.sub[,1L], "~~", split.sub[,2L])
          vcov[rm,] <- 0
          vcov[,rm] <- 0
        }
      }

    }
  }

  se <- sqrt(diag(vcov))
  se[se <= zero.tol] <- NA_real_

  list(
    se = se, boot = resultsMat[, par.names, drop = FALSE], vcov = vcov,
    vcov.probs = vcov.joint[prob.names, prob.names],
    boot.probs = resultsMat[,prob.names, drop = FALSE]
  )
}


checkBootParallelArgs <- function(parallel, ncores) {
  pls_warnif(
    parallel != "no" && ncores <= 1L,
    "The `resample.ncores` argument has to be larger than 1 for parallel",
    "resampling to be enabled! Try `resample.ncores = 2`"
  )

  pls_warnif(
    parallel == "no" && ncores > 1L,
    'The `resample.parallel` must be "multicore" or "multisession" for parallel',
    'resampling to be enabled! Try `resample.parallel="multisession"`'
  )
}


deltaMcVcov <- function(J0.inv, V, J1 = NULL, Jp = NULL, Gp = NULL) {
  # implicit delta method:
  #   dp = J0^-1 da - J0^-1 Jp dc
  #   dy = J1 dp + Gp dc
  D <- if (is.null(J1)) J0.inv else J1 %*% J0.inv

  if (!is.null(Jp))
    D <- cbind(D, Gp - D %*% Jp)

  D %*% V %*% t(D)
}


runMcReplicates <- function(R, fun, parallel, ncores, verbose, iseed, label = "Bootstrap") {
  workers <- if (parallel == "no") 1L else ncores
  if (workers <= 1L) set.seed(iseed)

  plapply(
    X        = seq_len(R),
    FUN      = fun,
    parallel = parallel,
    ncores   = ncores,
    verbose  = verbose,
    iseed    = iseed,
    label    = label
  )
}


invertMcJacobian <- function(J, rcond.tol = 1e-10) {
  condition <- tryCatch(rcond(J), error = function(e) 0)

  if (!is.finite(condition) || condition < rcond.tol) {
    pls_msg_warn(
      "MC-PLS root-equation Jacobian is ill-conditioned; ",
      "using a generalized inverse for delta-method standard errors."
    )
    return(MASS::ginv(J))
  }

  tryCatch(
    solve(J),
    error = function(e) {
      pls_msg_warn(
        "Unable to invert the MC-PLS root-equation Jacobian; ",
        "using a generalized inverse for delta-method standard errors."
      )
      MASS::ginv(J)
    }
  )
}


restandardizeDataMatrix <- function(X) {
  Y <- Rfast::standardise(X)
  dimnames(Y) <- dimnames(X)
  attr(Y, "cluster") <- attr(X, "cluster")
  Y
}


# Number of replicates: `boot.R` for the bootstrap, whereas for the jackknife
# it is the number of observations (or clusters), or `jack.groups` if smaller.
getNumberOfResamples <- function(model) {
  info <- model@info$boot

  if (!identical(info$method, "jackknife"))
    return(info$R)

  n.units <- getNumberOfResampleUnits(model@data, cluster = model@info$cluster)
  min(n.units, info$jack.groups)
}


resample <- function(X, resample.method = "bootstrap", .i = NULL, cluster = NULL,
                     partition = NULL) {
  idx <- resampleIndices(
    n               = NROW(X),
    resample.method = resample.method,
    .i              = .i,
    cluster.idx     = getResampleUnits(X, cluster = cluster),
    partition       = partition
  )

  Y <- X[idx$rows, , drop = FALSE]

  if (!is.null(idx$cluster))
    attr(Y, "cluster") <- stats::setNames(data.frame(idx$cluster), cluster)

  Y
}


# Rows of replicate `.i`, and (if clustered) the new cluster index of each row.
# `cluster.idx` gives the cluster (1, ..., G, in order of appearance) of each
# row, or is `NULL` if the rows themselves are resampled. The clusters are
# re-indexed as 1, ..., G', such that a cluster drawn twice (bootstrap) is
# treated as two different clusters. `partition` assigns each unit (row or
# cluster) to a jackknife group (see `getJackknifePartition()`).
resampleIndices <- function(n,
                            resample.method = c("bootstrap", "jackknife"),
                            .i              = NULL,
                            cluster.idx     = NULL,
                            partition       = NULL) {
  resample.method <- match.arg(tolower(resample.method), c("bootstrap", "jackknife"))

  if (resample.method == "jackknife") {
    units <- if (is.null(cluster.idx)) seq_len(n) else cluster.idx
    if (is.null(partition)) partition <- seq_len(max(units)) # delete-1

    pls_stopif(is.null(.i) || .i > max(partition),
      "`.i` must be given, and at most the number of jackknife groups!"
    )

    rows <- which(partition[units] != .i)

    if (is.null(cluster.idx))
      return(list(rows = rows, cluster = NULL))

    kept <- cluster.idx[rows]
    return(list(rows = rows, cluster = match(kept, unique(kept))))
  }

  if (is.null(cluster.idx))
    return(list(rows = sample(n, size = n, replace = TRUE), cluster = NULL))

  G      <- max(cluster.idx)
  drawn  <- sample(G, size = G, replace = TRUE)
  blocks <- split(seq_len(n), cluster.idx)[drawn]

  list(
    rows    = unlist(blocks, use.names = FALSE),
    cluster = rep(seq_along(drawn), times = lengths(blocks))
  )
}


# Cluster (1, ..., G, in order of appearance) of each row in `X`, or `NULL`
# if `X` is not clustered
getResampleUnits <- function(X, cluster = NULL) {
  if (is.null(cluster))
    return(NULL)

  pls_stopif(length(cluster) > 1L,
    "resampling of multiple cluster variables is not implemented (yet)!"
  )

  cluster.vals <- attr(X, "cluster")[, cluster, drop = TRUE]
  pls_stopif(NROW(cluster.vals) != NROW(X), "Cluster must be of same length as data!")

  match(cluster.vals, unique(cluster.vals))
}


# Number of units (observations, or clusters) in `X`
getNumberOfResampleUnits <- function(X, cluster = NULL) {
  units <- getResampleUnits(X, cluster = cluster)
  if (is.null(units)) NROW(X) else max(units)
}


# Assigns each unit (observation or cluster) to one of `n.groups` groups. If
# there are as many groups as units we get the delete-1 jackknife, otherwise
# the units are randomly partitioned into (roughly) equally sized groups.
getJackknifePartition <- function(n.units, n.groups = NULL) {
  if (is.null(n.groups) || n.groups >= n.units)
    return(seq_len(n.units))

  sample(rep_len(seq_len(n.groups), n.units))
}


CONFIG_BOOT_CONTROL <- list(
  mc.reps.mult    = 0.5,   # fraction of `mc.reps` used in each replicate
  pj.extrapolate  = TRUE,
  # A fixed seed lets the MC error of a replicate persist across its
  # iterations, instead of averaging out. This MC error then inflates
  # the variance of the bootstrap distribution, and thereby the standard errors.
  fixed.seed      = FALSE,
  reuse.p.start   = TRUE,
  verbose         = FALSE
)


prepMCBootControl <- function(boot.control, boot.optimize, model) {
  mc.args <- model@info$mc.args

  # Settings of the main MC-PLS procedure
  control <- list(
    min.iter        = mc.args$min.iter,
    max.iter        = mc.args$max.iter,
    mc.reps         = mc.args$mc.reps,
    tol             = mc.args$tol,
    polyak.juditsky = mc.args$polyak.juditsky,
    pj.extrapolate  = mc.args$pj.extrapolate,
    fixed.seed      = mc.args$fixed.seed,
    reuse.p.start   = FALSE,
    verbose         = CONFIG_BOOT_CONTROL$verbose
  )

  # If we don't optimize, we use the same settings as the main procedure
  if (!boot.optimize)
    return(control)

  control$mc.reps        <- floor(CONFIG_BOOT_CONTROL$mc.reps.mult * mc.args$mc.reps)
  control$pj.extrapolate <- CONFIG_BOOT_CONTROL$pj.extrapolate
  control$fixed.seed     <- CONFIG_BOOT_CONTROL$fixed.seed
  control$reuse.p.start  <- CONFIG_BOOT_CONTROL$reuse.p.start

  if (is.null(boot.control))
    boot.control <- list()

  unknown <- setdiff(names(boot.control), names(control))
  pls_warnif(length(unknown),
    "Ignoring unknown field(s) in `mc.resample.control`:",
    paste0(unknown, collapse = ", ")
  )

  known <- boot.control[intersect(names(boot.control), names(control))]
  utils::modifyList(control, known)
}
