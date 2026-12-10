devtools::load_all()

m <- '
  X =~ x1 + x2 + x3
  Z =~ z1 + z2 + z3
  Y =~ y1 + y2 + y3

  Y ~ X + Z + b * X:Z + a * X:X
  c := b + a
'

testthat::expect_no_error({
  fit <- pls(m, modsem::oneInt, resample = FALSE, boot.R = 100,
             resample.parallel = "snow", resample.ncores = 1)
  summary(fit, unstandardized = TRUE)
})


testthat::expect_no_error({
  fit <- pls(m, oneIntOrdered, resample = TRUE, boot.R = 500,
             resample.parallel = "multicore", resample.ncores = 4)
  summary(fit, unstandardized = TRUE)
})

pls_predict(fit, approach = "earliest")
