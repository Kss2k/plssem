devtools::load_all()

head(titanic)

m <- "Survived ~ Age + Sex + Age:Sex"
testthat::expect_no_error({
  fit <- pls(m, data = titanic, ordered = c("Survived", "Sex"),
           resample = TRUE, resample.parallel = "multicore",
           resample.ncores = 4, boot.R = 50)

  pls_predict(fit, benchmark = c("acc"))
})


testthat::expect_no_error({
  fit <- pls(m, data = titanic, ordered = c("Survived"),
             resample = TRUE, resample.parallel = "multicore",
             resample.ncores = 4, boot.R = 50, missing = "kNN", knn.k = 10)
})

testthat::expect_no_error({
  fit <- pls(m, data = titanic, ordered = c("Survived"),
             resample = FALSE, missing = "mean")
})

testthat::expect_error(pls("Survived ~ Embarked", data = titanic),
                       regexp = "Please recode .*")
