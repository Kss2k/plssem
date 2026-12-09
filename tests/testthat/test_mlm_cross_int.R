devtools::load_all()


simMultilevelData <- function(
  model.lvl.1,
  model.lvl.2,
  iccs,
  k = 100,
  n = 50,
  exo = NULL
) {

  # Level 2
  pt.l2 <- modsem::modsemify(model.lvl.2)
  pt.l2$est <- as.numeric(pt.l2$mod)

  sim.l2 <- simulateDataParTable(
    parTable = pt.l2,
    N = k
  )
  
  clust.idx <- rep(seq_len(k), each = n)

  if (!is.null(exo)) {
    exogenous <- sim.l2$all[clust.idx,exo,drop=FALSE]
  } else {
    exogenous <- NULL
  }

  # Level 1
  pt.l1 <- modsem::modsemify(model.lvl.1)
  pt.l1$est <- as.numeric(pt.l1$mod)

  sim.l1 <- simulateDataParTable(
    parTable = pt.l1,
    N = k * n,
    exogenous = exogenous
  )

  # Total
  XL1 <- as.matrix(sim.l1$ov)
  XL2 <- as.matrix(sim.l2$ov[clust.idx,,drop=FALSE])

  ovs.l1 <- setdiff(colnames(XL1), colnames(XL2))
  ovs.l2 <- setdiff(colnames(XL2), colnames(XL1))
  ovs.both <- intersect(colnames(XL2), colnames(XL1))

  X <- as.data.frame(cbind(
    XL1[, ovs.l1, drop = FALSE],
    XL2[, ovs.l2, drop = FALSE],
    sweep(XL1[, ovs.both, drop = FALSE], MARGIN = 2, STATS = sqrt(1 - iccs[ovs.both]), FUN = "*") +
    sweep(XL2[, ovs.both, drop = FALSE], MARGIN = 2, STATS = sqrt(iccs[ovs.both]), FUN = "*")
  ))
  X$cluster <- clust.idx
  rownames(X) <- NULL

  attr(X, "admissible.l1") <- sim.l1$is.admissible
  attr(X, "admissible.l2") <- sim.l2$is.admissible

  X
}

set.seed(313152)
data <- simMultilevelData(
  model.lvl.1 = '
    X =~ 0.9 * x1 + 0.8 * x2 + 0.7 * x3
    Z =~ 0.9 * z1 + 0.8 * z2 + 0.7 * z3
    Y =~ 0.9 * y1 + 0.8 * y2 + 0.7 * y3
    Y ~  0.5 * X + 0.3 * Z + 0.4 * X:Zb
    X ~~ 0.2 * Z
  ',
  model.lvl.2 = '
    X  =~ 0.7 * x1 + 0.9 * x2 + 0.8 * x3
    Zb =~ 0.7 * z1 + 0.9 * z2 + 0.8 * z3
    Y  =~ 0.7 * y1 + 0.9 * y2 + 0.8 * y3
    Y ~ 0.3 * X + 0.6 * Zb
    X ~~ 0.3 * Zb
  ',
  iccs = c(
    x1 = 0.3, x2 = 0.33, x3 = 0.4,
    z1 = 0.3, z2 = 0.33, z3 = 0.4,
    y1 = 0.3, y2 = 0.33, y3 = 0.4
  ),
  k = 100,
  n = 50,
  exo = "Zb"
)


model <- '
  level: 1
    X =~ x1 + x2 + x3
    Z =~ z1 + z2 + z3
    Y =~ y1 + y2 + y3
    Y ~ X + Z + X:Zb
  level: 2
    X  =~ x1 + x2 + x3
    Zb =~ z1 + z2 + z3
    Y  =~ y1 + y2 + y3
    Y ~ X + Zb
'

fit <- pls(model, data = data, cluster = "cluster")
summary(fit)

testthat::test_that("cross-level interactions (measured at level 2) are recovered", {
  pe  <- as.data.frame(parameter_estimates(fit))
  est <- \(lhs, op, rhs, level = 1L)
    pe$est[pe$lhs == lhs & pe$op == op & pe$rhs == rhs & pe$level == level]

  testthat::expect_lt(abs(est("Y", "~", "X:Zb") - 0.4), 0.05)
  testthat::expect_lt(abs(est("Y", "~", "X") - 0.5), 0.05)
  testthat::expect_lt(abs(est("Y", "~", "Z") - 0.3), 0.05)

  # the (fixed) main effect of the moderator at level 1 is not reported
  testthat::expect_length(est("Y", "~", "Zb"), 0L)
})


testthat::test_that("random slopes measured at level 2 give an error (as in lavaan)", {
  model.rv <- sub("Y ~ X + Z + X:Zb", "Y ~ rv(\"Zb\")*X + Z", model, fixed = TRUE)

  testthat::expect_error(
    pls(model.rv, data = data, cluster = "cluster"),
    regexp = "Random slopes cannot have indicators at level 2"
  )
})
