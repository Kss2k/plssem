devtools::load_all()

# Standardized estimates of the loadings and regressions of `fit.pls`, and the
# corresponding (standardized) estimates of `fit.lav`, matched by parameter and level
compareStdSolutions <- function(fit.pls, fit.lav, levels = 1:2) {
  pt.pls <- parameter_estimates(fit.pls)
  pt.pls <- pt.pls[pt.pls$op %in% c("=~", "~") & pt.pls$level %in% levels, ]

  pt.lav <- lavaan::parameterEstimates(fit.lav, standardized = TRUE)

  key <- \(pt) paste(pt$lhs, pt$op, pt$rhs, pt$level)

  data.frame(
    par    = paste(pt.pls$lhs, pt.pls$op, pt.pls$rhs),
    level  = pt.pls$level,
    pls    = pt.pls$est,
    lavaan = pt.lav$std.all[match(key(pt.pls), key(pt.lav))]
  )
}

model <- '
    level: 1
        fw =~ y1 + y2 + y3
        fw ~ x1 + x2 + x3
    level: 2
        fb =~ y1 + y2 + y3
        fb ~ w1 + w2
'

set.seed(23124)
testthat::expect_no_error({
  fit.pls <- pls(model, data = randomSlopes, cluster = "cluster", bootstrap = TRUE)
  fit.lav <- lavaan::sem(model, data = randomSlopes, cluster = "cluster")
})

testthat::test_that("pls() and lavaan give similar standardized estimates (two-level model)", {
  est <- compareStdSolutions(fit.pls, fit.lav)
  testthat::expect_false(anyNA(est$lavaan))

  # level 1 has many more observations than level 2, so we use a stricter
  # tolerance at level 1 (the standard errors are approx. 0.01-0.03 at level 1,
  # and 0.04-0.09 at level 2)
  diff <- abs(est$pls - est$lavaan)
  testthat::expect_lt(max(diff[est$level == 1]), 0.02)
  testthat::expect_lt(max(diff[est$level == 2]), 0.05)
})

modelr <- '
    level: 1
        fw =~ y1 + y2 + y3
        fw ~ rv("s1")*x1 + rv("s2")*x2 + x3
    level: 2
        fb =~ y1 + y2 + y3
        fb ~ w1 + w2
        # the random slopes are latent variables at the between level
        s1 + s2 ~ w1 + w2
'

set.seed(23984)
testthat::expect_no_error({
  fit.pls <- pls(modelr, data = randomSlopes, cluster = "cluster", bootstrap = TRUE)
  fit.lav <- lavaan::sem(modelr, data = randomSlopes, cluster = "cluster")
})

# Unstandardized estimates of the free loadings and regressions of `fit.pls`,
# and the corresponding estimates (and standard errors) of `fit.lav`. In lavaan
# the fixed effects of the random slopes are the intercepts of the slopes
# (`fw ~ x1` is fixed to zero, and the fixed effect is `s1 ~1`), so these are
# matched using `slopes`
compareUnstdSolutions <- function(fit.pls, fit.lav, slopes = character(0)) {
  pt.pls <- as.data.frame(unstandardized_estimates(fit.pls))
  pt.pls <- pt.pls[pt.pls$op %in% c("=~", "~") & !is.na(pt.pls$se), ]

  pt.lav <- lavaan::parameterEstimates(fit.lav)
  pt.lav <- pt.lav[!(paste(pt.lav$lhs, pt.lav$op, pt.lav$rhs) %in% names(slopes)), ]

  key     <- \(pt) paste(pt$lhs, pt$op, pt$rhs, pt$level)
  key.lav <- key(pt.lav)
  for (par in names(slopes)) {
    s <- slopes[[par]]
    key.lav[pt.lav$lhs == s & pt.lav$op == "~1"] <- paste(par, 1)
  }

  i <- match(key(pt.pls), key.lav)
  data.frame(
    par    = paste(pt.pls$lhs, pt.pls$op, pt.pls$rhs),
    level  = pt.pls$level,
    pls    = pt.pls$est,
    lavaan = pt.lav$est[i],
    se     = pt.lav$se[i]
  )
}

testthat::test_that("pls() and lavaan give similar unstandardized estimates (random slopes)", {
  # lavaan doesn't give standardized estimates for random slopes models, so
  # we compare the unstandardized estimates instead (both use the first
  # indicator as the scaling indicator)
  est <- compareUnstdSolutions(fit.pls, fit.lav,
                               slopes = c("fw ~ x1" = "s1", "fw ~ x2" = "s2"))
  testthat::expect_false(anyNA(est$lavaan))
  testthat::expect_true(all(c("fw ~ x1", "s1 ~ w1", "s2 ~ w2") %in% est$par))

  # the estimates are on different scales, so the differences are compared
  # to the standard errors of lavaan (they are all less than half a SE)
  testthat::expect_true(all(abs(est$pls - est$lavaan) < est$se))
})

# Unstandardized estimates (continuous data, random slopes)
testthat::expect_no_error({
  unstandardized_estimates(fit.pls)
  unstandardized_estimates(fit.pls, se = "none")
  unstandardized_estimates(fit.pls, unstandardized = "w1") # between-only variable
  summary(fit.pls, unstandardized = TRUE)
})

# Unstandardized estimates (ordered data, random slopes)
set.seed(9241)
testthat::expect_no_error({
  fit.ord <- pls(modelr, data = randomSlopesOrdered, cluster = "cluster",
                 ordered = colnames(randomSlopesOrdered), bootstrap = TRUE, boot.R = 20)
  unstandardized_estimates(fit.ord)
  unstandardized_estimates(fit.ord, se = "none")
  unstandardized_estimates(fit.ord, unstandardized = "lv")
  unstandardized_estimates(fit.ord, unstandardized = c("fw", "y1", "w1"))
  summary(fit.ord, unstandardized = TRUE)
})

# Level 2 variables (constant within the clusters) can't be used at level 1
modelw <- '
    level: 1
        fw =~ y1 + y2 + y3
        fw ~ x1 + w1
    level: 2
        fb =~ y1 + y2 + y3
        fb ~ w2
'

testthat::test_that("level 2 variables in the level 1 model give an error", {
  testthat::expect_error(
    pls(modelw, data = randomSlopes, cluster = "cluster", verbose = FALSE),
    regexp = "constant within the clusters"
  )
})
