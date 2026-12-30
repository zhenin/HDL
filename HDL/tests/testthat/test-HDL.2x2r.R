# HDL.rg is replaced by a stub, so no LD reference panel is needed.
# Each GWAS data frame carries an id; the stub returns preset results per pair.
g <- function(id) data.frame(SNP = "rs1", A1 = "A", A2 = "G", N = 100, Z = 0, id = id)

jk <- function(rg) rbind(Heritability_1 = 0.25, Heritability_2 = 0.25,
                         Genetic_Covariance = rg * 0.25, Genetic_Correlation = rg)

run <- function(est, jk12 = NULL, jk21 = NULL, se = 0.1, ...) {
  stub <- function(gwas1.df, gwas2.df, ..., jackknife.df = FALSE) {
    key <- paste0(gwas1.df$id, gwas2.df$id)
    out <- list(rg = est[[key]], rg.se = se, P = 0.5)
    if (jackknife.df) out$jackknife.df <- list(X1Y2 = jk12, X2Y1 = jk21)[[key]]
    out
  }
  testthat::local_mocked_bindings(HDL.rg = stub, .package = "HDL")
  capture.output(res <- HDL.2x2r(g("X1"), g("Y1"), g("X2"), g("Y2"), LD.path = "", ...))
  res
}
est <- list(X1Y1 = 0.1, X2Y2 = 0.6, X1Y2 = 0.6, X2Y1 = 0.1, X1X2 = 0.9, Y1Y2 = 0.9)

test_that("the error correlation comes from paired blocks", {
  set.seed(1); a <- rnorm(61, 0.6, 0.01); b <- 0.5 * a + rnorm(61, 0, 0.01)
  x <- run(est, jk(a), jk(b))$asymmetry
  expect_equal(x$err.cor, cor(a, b))
  expect_equal(x$Delta.se, sqrt(0.02 - 2 * cor(a, b) * 0.01))
  expect_equal(x$n.block, 61)
})

test_that("infinite replicates are dropped from both runs without misaligning blocks", {
  set.seed(2); a <- rnorm(61, 0.6, 0.01); b <- a + rnorm(61, 0, 0.01)
  ja <- jk(a); ja["Heritability_1", 5] <- 0
  ja["Genetic_Correlation", ] <- suppressWarnings(rep_len(a[-5], 61))  # as HDL.rg returns it
  x <- run(est, ja, jk(b))$asymmetry
  expect_equal(x$err.cor, cor(a[-5], b[-5]))
  expect_equal(x$n.block, 60)
})

test_that("a supplied error correlation is used", {
  x <- run(est, err.cor = 0)$asymmetry
  expect_equal(x$Delta.se, sqrt(0.02))
  expect_equal(x$err.cor.source, "user")
  expect_error(run(est, err.cor = 2), "err.cor")
})

test_that("the test is NA when the error correlation is unavailable", {
  x <- run(est)
  expect_true(is.na(x$asymmetry$P))
  expect_false(is.na(x$asymmetry$Delta))
})

test_that("the trait with the smaller contribution is first", {
  x <- run(est, err.cor = 0)$trait.order
  expect_equal(c(x$s.X, x$s.Y), c(0, -0.25))
  expect_equal(x$first, "X")
  rev <- modifyList(est, list(X1Y2 = 0.1, X2Y1 = 0.6))
  expect_equal(run(rev, err.cor = 0)$trait.order$first, "Y")
})
