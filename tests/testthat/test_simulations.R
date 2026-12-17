test_that("unstructured_pop can produce blue noise populations", {
    test_blue <- map(1:1000, ~unstructured_pop(start = 5000, timesteps = 50,
        survPhi = -0.5, survMean = 0.4, survSd = 0.05, fecundPhi = 0,
        fecundMean = 1.5, fecundSd = 0.2)) %>% map(setDT) %>%
      map(~.[, `:=`(est_surv = survivors/population, est_fecund = newborns/survivors)]) %>%
      map_dbl(~autocorrelation(.$est_surv))
    expect_true(mean(test_blue) < -0.2)
})

test_that("unstructured_pop can produce red noise populations", {
    test_red <- map(1:1000, ~unstructured_pop(start = 5000, timesteps = 50,
        survPhi = 0.5, survMean = 0.4, survSd = 0.05, fecundPhi = 0,
        fecundMean = 1.5, fecundSd = 0.2)) %>% map(setDT) %>%
      map(~.[, `:=`(est_surv = survivors/population, est_fecund = newborns/survivors)]) %>%
      map_dbl(~autocorrelation(.$est_surv))
    expect_true(mean(test_red) > 0.2)
})

test_that("matrix_model can produce cross-correlated autocorrelated populations without demographic stochasticity", {
  meanMat <- matrix(c(0.6087097, 0.2480645, 1.6687097, 0.4335484), ncol=2)
  sdMat <- matrix(c(0.0442929, 0.03251947, 0.34437133, 0.10898160), ncol=2)
  phiMat <- matrix(c(-0.20349906,  0.05242292, -0.20349906,  0.02614703), ncol=2)
  covMatrix <- matrix(c(1.0000000, -0.4251527,  0.5000000, -0.4412049,
                        -0.4251527,  1.0000000, -0.4251527, -0.4000000,
                        0.5000000, -0.4251527,  1.0000000, -0.4412049,
                        -0.4412049, -0.4000000, -0.4412049,  1.0000000), byrow=T, ncol = 4) %>%
    cor2cov(sigma = as.vector(sdMat))
  matrixStructure <- matrix(c("transition", "transition", "fecundity", "transition"), ncol = 2)
  test <- matrix_model(list(meanMat, sdMat, phiMat), c(100, 100), 50, covMatrix,
                       matrixStructure = matrixStructure)
  expect_true(sum(test[nrow(test), 2:3]) > sum(test[1, 2:3]))
})

test_that("output of stdev_transform transforms back to the natural scale", {
  mu <- 0.5
  sigma <- 0.2
  mu.log <- log(mu)
  sigma.log <- stdev_transform(mu, sigma, "log")
  rand <- rnorm(1000, mu.log, sigma.log) %>% exp()
  expect_true(sd(rand)>=sigma && sd(rand)<0.25)
})

test_that("stdev_transform handles zero SD, the logit scale, and bad input", {
  expect_equal(stdev_transform(0.5, 0, "log"), 0)
  mu <- 0.3
  sigma <- 0.05
  rand <- plogis(rnorm(10000, qlogis(mu), stdev_transform(mu, sigma, "qlogis")))
  expect_true(abs(sd(rand) - sigma) < 0.01)
  expect_error(stdev_transform(0.5, 0.1, "sqrt"), "Inadmissible value")
})

# autocorr_sim ----------------------------------------------------------------

test_that("autocorr_sim returns one labelled simulation per parameter combination and replicate", {
  set.seed(42)
  sims <- autocorr_sim(timesteps = 20, start = 200, survPhi = c(-0.3, 0.3),
                       fecundPhi = 0.1, survMean = c(0.3, 0.5), survSd = 0.1,
                       fecundMean = 1.1, fecundSd = 0.2, replicates = 3)
  expect_length(sims, 2 * 2 * 3)
  expect_true(all(map_lgl(sims, is.data.table)))
  expect_true(all(map_int(sims, nrow) == 20))
  expected_cols <- c("population", "survivors", "newborns", "start", "timesteps",
                     "survPhi", "fecundPhi", "survMean", "survSd", "fecundMean",
                     "fecundSd", "est_surv", "est_fecund")
  expect_true(all(expected_cols %in% names(sims[[1]])))
  # every parameter combination appears once per replicate
  combos <- map_chr(sims, ~ paste(.$survPhi[1], .$survMean[1]))
  expect_true(all(table(combos) == 3))
  expect_equal(sims[[1]]$est_surv, sims[[1]]$survivors / sims[[1]]$population)
})

test_that("autocorr_sim validates its inputs", {
  args <- list(timesteps = 10, start = 100, survPhi = 0, fecundPhi = 0,
               survMean = 0.5, survSd = 0.1, fecundMean = 1, fecundSd = 0.1,
               replicates = 2)
  call_with <- function(...) {
    a <- utils::modifyList(args, list(...))
    do.call(autocorr_sim, a)
  }
  expect_error(do.call(autocorr_sim, args[-1]), "All parameters must be specified")
  expect_error(call_with(start = "100"), "All parameters must be numeric")
  expect_error(call_with(survMean = 1.2), "Survival mean and SD must be between 0 and 1")
  expect_error(call_with(survSd = -0.1), "Survival mean and SD must be between 0 and 1")
  expect_error(call_with(fecundMean = -1), "Fertility mean and SD")
  expect_error(call_with(replicates = 0), "Replicates must be at least 1")
})

# matrix_model ----------------------------------------------------------------

meanMat <- matrix(c(0.55, 0.6, 0.24, 0.4), byrow = TRUE, ncol = 2)
sdMat <- matrix(c(0.3, 0.35, 0.05, 0.1), byrow = TRUE, ncol = 2)
phiMat <- matrix(c(-0.2, -0.2, 0, 0), byrow = TRUE, ncol = 2)
mm_df <- data.frame(mean = as.vector(t(meanMat)), sd = as.vector(t(sdMat)),
                    autocorrelation = as.vector(t(phiMat)))

test_that("matrix_model returns a correctly shaped data table", {
  set.seed(1)
  out <- matrix_model(list(meanMat, sdMat, phiMat), c(100, 100), 25)
  expect_true(is.data.table(out))
  expect_equal(names(out), c("timestep", "stage1", "stage2", "total"))
  expect_equal(nrow(out), 25)
  expect_equal(out$timestep, 1:25)
  expect_equal(out$total, out$stage1 + out$stage2)
  expect_equal(unlist(out[1, .(stage1, stage2)], use.names = FALSE), c(100, 100))
})

test_that("matrix_model accepts data frame input, with or without custom column names", {
  set.seed(2)
  out <- matrix_model(mm_df, c(100, 100), 10)
  expect_equal(dim(out), c(10, 4))
  renamed <- setNames(data.frame(mm_df), c("Mean", "SD", "phi"))
  out2 <- matrix_model(renamed, c(100, 100), 10,
                       colNames = c(mean = "Mean", sd = "SD", autocorrelation = "phi"))
  expect_equal(dim(out2), c(10, 4))
})

test_that("matrix_model rejects invalid data frame input", {
  bad_names <- setNames(data.frame(mm_df), c("mu", "sigma", "phi"))
  expect_error(matrix_model(bad_names, c(100, 100), 10), "name data frame columns")
  expect_error(matrix_model(data.frame(mm_df), c(100, 100, 100), 10),
               "Number of stages")
  bad_mean <- data.frame(mm_df)
  bad_mean$mean[1] <- -1
  expect_error(matrix_model(bad_mean, c(100, 100), 10), "Invalid values in mean column")
  bad_sd <- data.frame(mm_df)
  bad_sd$sd[1] <- 0
  expect_error(matrix_model(bad_sd, c(100, 100), 10), "Invalid values in SD column")
})

test_that("matrix_model rejects invalid list input", {
  expect_error(matrix_model(list(meanMat, sdMat, phiMat, phiMat), c(100, 100), 10),
               "only have 3 elements")
  expect_error(matrix_model(list(-meanMat, sdMat, phiMat), c(100, 100), 10),
               "Invalid values in mean matrix")
  expect_error(matrix_model(list(meanMat, -sdMat, phiMat), c(100, 100), 10),
               "Invalid values in SD matrix")
  expect_error(matrix_model(list(meanMat, sdMat, matrix(0, 3, 3)), c(100, 100), 10),
               "not equal dimensions")
  expect_error(matrix_model(1:4, c(100, 100), 10), "Invalid data type")
  zeroMean <- matrix(c(0, 1.5, 0.5, 0.6), byrow = TRUE, ncol = 2)
  expect_error(matrix_model(list(zeroMean, sdMat, phiMat), c(100, 100), 10),
               "element\\(s\\) \\[1,1\\] have a mean of zero but a non-zero SD")
  fixedSd <- matrix(c(0.3, 0.35, 0, 0), byrow = TRUE, ncol = 2)
  expect_error(matrix_model(list(meanMat, fixedSd, phiMat), c(100, 100), 10),
               "element\\(s\\) \\[2,1\\], \\[2,2\\] have an SD of zero but a non-zero mean")
})

test_that("matrix_model rejects an unknown survivalOverflow method", {
  expect_error(matrix_model(list(meanMat, sdMat, phiMat), c(100, 100), 10,
                            survivalOverflow = "clip"),
               "survivalOverflow must be set")
})

test_that("both survivalOverflow methods keep survival at or below 1", {
  # High, variable survival so that overflow is likely in some timesteps
  hiMean <- matrix(c(1.2, 1.2, 0.5, 0.45), byrow = TRUE, ncol = 2)
  hiSd <- matrix(c(0.1, 0.1, 0.2, 0.2), byrow = TRUE, ncol = 2)
  for (method in c("scale", "redraw")) {
    set.seed(3)
    out <- matrix_model(list(hiMean, hiSd, matrix(0, 2, 2)), c(100, 100), 20,
                        survivalOverflow = method)
    expect_equal(nrow(out), 20)
    expect_true(all(is.finite(out$total)))
    # with no fecundity, stage 2 can never exceed the previous total
    expect_true(all(out$stage2[-1] <= out$total[-20] + 1e-8))
  }
})

test_that("matrix_model supports structural zeros and repeat elements", {
  set.seed(4)
  zeroMean <- matrix(c(0, 1.5, 0.5, 0.6), byrow = TRUE, ncol = 2)
  zeroSd <- matrix(c(0, 0.2, 0.1, 0.1), byrow = TRUE, ncol = 2)
  out <- matrix_model(list(zeroMean, zeroSd, matrix(0, 2, 2)), c(100, 100), 10)
  expect_equal(dim(out), c(10, 4))
  out_redraw <- matrix_model(list(zeroMean, zeroSd, matrix(0, 2, 2)), c(100, 100), 10,
                             survivalOverflow = "redraw")
  expect_equal(dim(out_redraw), c(10, 4))

  repMean <- matrix(c(1.2, 1.2, 0.5, 0.45), byrow = TRUE, ncol = 2)
  repSd <- matrix(c(0.2, 0.2, 0.1, 0.1), byrow = TRUE, ncol = 2)
  repPhi <- matrix(c(0.3, 0.3, 0, 0), byrow = TRUE, ncol = 2)
  out2 <- matrix_model(list(repMean, repSd, repPhi), c(100, 100), 10,
                       repeatElements = matrix(c(1, 1, 3, 4), byrow = TRUE, ncol = 2))
  expect_equal(dim(out2), c(10, 4))
})

test_that("matrix_model transforms each non-zero element with its own mean and SD", {
  # Regression test: when a structural zero precedes other elements, each remaining
  # element must keep its own transformed mean. The dominant eigenvalue of the mean
  # matrix is ~1.217; misaligned transformations gave ~1.06.
  set.seed(5)
  zeroMean <- matrix(c(0, 1.5, 0.5, 0.6), byrow = TRUE, ncol = 2)
  zeroSd <- matrix(c(0, 0.01, 0.01, 0.01), byrow = TRUE, ncol = 2)
  out <- matrix_model(list(zeroMean, zeroSd, matrix(0, 2, 2)), c(100, 100), 60)
  growth <- out$total[60] / out$total[59]
  expect_equal(growth, max(Mod(eigen(zeroMean)$values)), tolerance = 0.03)
})
