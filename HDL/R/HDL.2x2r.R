#' Two-by-two genetic correlation (2x2r) analysis using HDL
#'
#' Estimates six genetic correlations from four GWAS summary statistics
#' (two traits X, Y \eqn{\times} two samples) using HDL, tests whether the
#' two reciprocal cross-sample correlations differ, and orders the two
#' traits by how much of their between-sample difference is shared with the
#' other trait.
#'
#' @param gwasX1.df A data frame of GWAS summary statistics for trait X in
#'   sample 1. Must contain columns \code{SNP}, \code{A1}, \code{A2},
#'   \code{N}, and either \code{Z} or both \code{b} and \code{se}.
#' @param gwasY1.df A data frame of GWAS summary statistics for trait Y in
#'   sample 1. Same format as \code{gwasX1.df}.
#' @param gwasX2.df A data frame of GWAS summary statistics for trait X in
#'   sample 2. Same format as \code{gwasX1.df}.
#' @param gwasY2.df A data frame of GWAS summary statistics for trait Y in
#'   sample 2. Same format as \code{gwasX1.df}.
#' @param LD.path Path to the directory containing the LD reference panel
#'   (eigenvalues and eigenvectors). See \code{\link{HDL.rg}} for details.
#' @param Nref Sample size of the LD reference panel. Default is 335,265
#'   (UK Biobank).
#' @param N0.11 Number of overlapping individuals between the \code{gwasX1}
#'   and \code{gwasY1} cohorts (sample overlap within sample 1). Set to
#'   \code{0} if the two traits were measured in non-overlapping individuals.
#'   Default: \code{NULL}, which internally uses
#'   \code{min(gwasX1.df$N, gwasY1.df$N)} (the HDL default).
#' @param N0.22 Number of overlapping individuals between the \code{gwasX2}
#'   and \code{gwasY2} cohorts (sample overlap within sample 2). Same
#'   semantics as \code{N0.11}. Default: \code{NULL}.
#' @param output.file Path to a file where the summary results should be
#'   written. If \code{""} (default), results are printed to the console only.
#' @param eigen.cut Eigenvalue threshold passed to \code{\link{HDL.rg}} for
#'   each of the six calls. Either \code{"automatic"} (default) or a numeric
#'   value between 0 and 1.
#' @param fill.missing.N How to handle SNPs with missing sample size. One of
#'   \code{NULL} (default, remove such SNPs), \code{"min"}, \code{"max"}, or
#'   \code{"median"}. Passed to \code{\link{HDL.rg}}.
#' @param lim Optimisation tolerance passed to \code{\link{HDL.rg}}.
#'   Default: \code{exp(-18)}.
#' @param verbose Logical, \code{FALSE} by default. Whether to print the
#'   genetic covariance optimisation process on the console. Passed to
#'   \code{\link{HDL.rg}}.
#' @param err.cor Correlation between the estimation errors of
#'   \eqn{r_G^{12}} and \eqn{r_G^{21}}, a single number in \eqn{[-1, 1]}.
#'   Default: \code{NULL}, which estimates it for this trait pair by paired
#'   block jackknife. When many trait pairs are analysed, a value shrunk
#'   towards the across-pair mean can be supplied instead (see Details).
#'
#' @details
#' The 2\eqn{\times}2r design estimates six pairwise genetic correlations
#' from the four input GWAS by calling \code{\link{HDL.rg}} on every
#' relevant pair:
#'
#' \tabular{lll}{
#'   \strong{Symbol} \tab \strong{Pair} \tab \strong{N0 assumption} \cr
#'   \eqn{r_G^{11}} \tab X(s1) vs Y(s1) \tab user-specified (\code{N0.11}) \cr
#'   \eqn{r_G^{22}} \tab X(s2) vs Y(s2) \tab user-specified (\code{N0.22}) \cr
#'   \eqn{r_G^{12}} \tab X(s1) vs Y(s2) \tab 0 (cross-sample) \cr
#'   \eqn{r_G^{21}} \tab X(s2) vs Y(s1) \tab 0 (cross-sample) \cr
#'   \eqn{r_G^X}    \tab X(s1) vs X(s2) \tab 0 (cross-sample) \cr
#'   \eqn{r_G^Y}    \tab Y(s1) vs Y(s2) \tab 0 (cross-sample) \cr
#' }
#'
#' \eqn{r_G^X} and \eqn{r_G^Y} quantify the genetic similarity of each
#' trait across the two samples and can be used to assess cohort
#' heterogeneity before interpreting asymmetry.
#'
#' \strong{Asymmetry test.}
#' The reciprocal contrast is
#' \deqn{\Delta = r_G^{12} - r_G^{21}.}
#' Under \eqn{H_0: \Delta = 0} the test statistic
#' \deqn{z_\Delta = \Delta \,/\, \sqrt{\mathrm{se}_{12}^2 + \mathrm{se}_{21}^2
#'   - 2 \rho \, \mathrm{se}_{12} \, \mathrm{se}_{21}}}
#' is compared with a standard normal distribution (two-sided test). Here
#' \eqn{\rho} is the correlation between the estimation errors of the two
#' correlations. It can differ from 0 even when the two samples do not
#' overlap, because both estimates use the same genome-wide LD blocks. By
#' default \eqn{\rho} is estimated by deleting the same LD block from both
#' \code{\link{HDL.rg}} runs in turn. If it cannot be estimated, the test
#' returns \code{NA}. Setting \code{err.cor = 0} treats the two estimates as
#' independent.
#'
#' The estimate of \eqn{\rho} from a single trait pair is noisy. In a scan of
#' many pairs, collect \code{asymmetry$err.cor} across pairs, shrink the
#' values towards their mean, and recompute the test with the shrunk values.
#'
#' \strong{Trait order.}
#' Write \eqn{D = r_G^{22} - r_G^{11}} for the within-sample contrast. The
#' contributions of the between-sample difference of X and of Y to the four
#' correlations are \eqn{s_X = (\Delta - D)/4} and
#' \eqn{s_Y = -(\Delta + D)/4}. The trait with the smaller absolute
#' contribution is placed first: X when \eqn{\Delta} and \eqn{D} have the
#' same sign, Y when their signs differ. The order is descriptive and is
#' informative only when the asymmetry is supported.
#'
#' The order is not a causal direction. An effect of X on Y that differs
#' between samples and a shared pathway whose association with Y differs
#' between samples can give the same four correlations. A causal reading
#' requires independent evidence that excludes such alternatives.
#'
#' @return An invisible list with the following elements:
#' \describe{
#'   \item{\code{estimates.df}}{A data frame with columns \code{rG},
#'     \code{Estimate}, \code{SE}, and \code{P} for all six genetic
#'     correlations.}
#'   \item{\code{asymmetry}}{A named list: \code{Delta} (point estimate),
#'     \code{Delta.se} (SE), \code{z} (test statistic), \code{P}
#'     (two-sided p-value), \code{err.cor} (error correlation used in
#'     \code{Delta.se}), \code{err.cor.source} (\code{"jackknife"} or
#'     \code{"user"}), \code{n.block} (number of LD blocks used to estimate
#'     \code{err.cor}, \code{NA} if it was supplied).}
#'   \item{\code{trait.order}}{A named list: \code{delta.within}
#'     (\eqn{r_G^{22} - r_G^{11}}), \code{s.X} and \code{s.Y} (see Details),
#'     \code{first} (\code{"X"}, \code{"Y"} or \code{NA}), \code{note}.}
#'   \item{\code{rg.list}}{Named list of the six raw \code{HDL.rg} result
#'     objects (\code{rG.11}, \code{rG.22}, \code{rG.12}, \code{rG.21},
#'     \code{rG.X}, \code{rG.Y}).}
#' }
#'
#' @author Yi Zheng, Xia Shen
#'
#' @references
#' Ning Z, Pawitan Y, Shen X (2020). High-definition likelihood inference of
#' genetic correlations across human complex traits. \emph{Nature Genetics}.
#'
#' @seealso \code{\link{HDL.rg}}
#' @import dplyr
#'
#' @examples
#' \dontrun{
#' res <- HDL.2x2r(
#'   gwasX1.df = gwasX1, gwasY1.df = gwasY1,
#'   gwasX2.df = gwasX2, gwasY2.df = gwasY2,
#'   LD.path   = "/path/to/LD/reference",
#'   N0.11 = 0, N0.22 = 0   # traits measured independently within each sample
#' )
#' res$estimates.df
#' res$asymmetry
#' res$trait.order
#' }
#' @export

HDL.2x2r <- function(
    gwasX1.df, gwasY1.df, gwasX2.df, gwasY2.df,
    LD.path,
    Nref          = 335265,
    N0.11         = NULL,
    N0.22         = NULL,
    output.file   = "",
    eigen.cut     = "automatic",
    fill.missing.N = NULL,
    lim           = exp(-18),
    verbose       = FALSE,
    err.cor       = NULL
) {

  if (!is.null(err.cor) &&
      (!is.numeric(err.cor) || length(err.cor) != 1 || is.na(err.cor) || abs(err.cor) > 1))
    stop("err.cor must be NULL or a single number between -1 and 1.")

  ## ---- initialise output file -------------------------------------------- ##
  time.start <- date()
  .log <- function(..., append = TRUE) {
    msg <- paste0(...)
    cat(msg)
    if (output.file != "") cat(msg, file = output.file, append = append)
  }

  .log("HDL.2x2r analysis starts on ", time.start, "\n", append = FALSE)

  ## ---- resolve N0 defaults ------------------------------------------------ ##
  if (is.null(N0.11)) N0.11 <- min(c(gwasX1.df$N, gwasY1.df$N), na.rm = TRUE)
  if (is.null(N0.22)) N0.22 <- min(c(gwasX2.df$N, gwasY2.df$N), na.rm = TRUE)

  ## ---- helper: run one HDL.rg call ---------------------------------------- ##
  .run_hdl <- function(g1, g2, N0, label, jackknife.df = FALSE) {
    .log("\n--- Estimating ", label, " ---\n")
    tryCatch(
      HDL.rg(
        gwas1.df       = g1,
        gwas2.df       = g2,
        LD.path        = LD.path,
        Nref           = Nref,
        N0             = N0,
        output.file    = "",        # managed here, not inside HDL.rg
        eigen.cut      = eigen.cut,
        fill.missing.N = fill.missing.N,
        lim            = lim,
        verbose        = verbose,
        jackknife.df   = jackknife.df
      ),
      error = function(e) {
        .log("WARNING: HDL.rg failed for ", label, ": ", conditionMessage(e), "\n")
        NULL
      }
    )
  }

  ## ---- run all six pairs -------------------------------------------------- ##
  res.11 <- .run_hdl(gwasX1.df, gwasY1.df, N0 = N0.11,
                     label = "r_G^{11} [X(s1) vs Y(s1)]")
  res.22 <- .run_hdl(gwasX2.df, gwasY2.df, N0 = N0.22,
                     label = "r_G^{22} [X(s2) vs Y(s2)]")
  res.12 <- .run_hdl(gwasX1.df, gwasY2.df, N0 = 0,
                     label = "r_G^{12} [X(s1) vs Y(s2)]",
                     jackknife.df = is.null(err.cor))
  res.21 <- .run_hdl(gwasX2.df, gwasY1.df, N0 = 0,
                     label = "r_G^{21} [X(s2) vs Y(s1)]",
                     jackknife.df = is.null(err.cor))
  res.X  <- .run_hdl(gwasX1.df, gwasX2.df, N0 = 0,
                     label = "r_G^X  [X(s1) vs X(s2)]")
  res.Y  <- .run_hdl(gwasY1.df, gwasY2.df, N0 = 0,
                     label = "r_G^Y  [Y(s1) vs Y(s2)]")

  ## ---- compile estimates table -------------------------------------------- ##
  .extract <- function(res, name) {
    if (is.null(res))
      return(data.frame(rG = name, Estimate = NA_real_, SE = NA_real_,
                        P = NA_real_, stringsAsFactors = FALSE))
    data.frame(rG = name, Estimate = res$rg, SE = res$rg.se, P = res$P,
               stringsAsFactors = FALSE)
  }

  estimates.df <- rbind(
    .extract(res.11, "r_G^{11}"),
    .extract(res.22, "r_G^{22}"),
    .extract(res.12, "r_G^{12}"),
    .extract(res.21, "r_G^{21}"),
    .extract(res.X,  "r_G^X"),
    .extract(res.Y,  "r_G^Y")
  )
  rownames(estimates.df) <- NULL

  ## ---- asymmetry test ----------------------------------------------------- ##
  rg12   <- estimates.df$Estimate[estimates.df$rG == "r_G^{12}"]
  rg21   <- estimates.df$Estimate[estimates.df$rG == "r_G^{21}"]
  se12   <- estimates.df$SE[estimates.df$rG == "r_G^{12}"]
  se21   <- estimates.df$SE[estimates.df$rG == "r_G^{21}"]

  Delta    <- rg12 - rg21
  if (is.null(err.cor)) {
    err.cor.source <- "jackknife"
    jk      <- .paired.jackknife.cor(res.12, res.21)
    err.cor <- jk$cor
    n.block <- jk$n.block
    if (is.na(err.cor))
      .log("WARNING: the error correlation could not be estimated by paired block jackknife; ",
           "the asymmetry test is NA.\n")
  } else {
    err.cor.source <- "user"
    n.block <- NA_integer_
  }
  Delta.se <- sqrt(se12^2 + se21^2 - 2 * err.cor * se12 * se21)
  z.asym   <- Delta / Delta.se
  P.asym   <- 2 * pnorm(-abs(z.asym))

  asymmetry <- list(
    Delta          = Delta,
    Delta.se       = Delta.se,
    z              = z.asym,
    P              = P.asym,
    err.cor        = err.cor,
    err.cor.source = err.cor.source,
    n.block        = n.block
  )

  ## ---- trait order (descriptive, not a causal direction) ------------------ ##
  rg11         <- estimates.df$Estimate[estimates.df$rG == "r_G^{11}"]
  rg22         <- estimates.df$Estimate[estimates.df$rG == "r_G^{22}"]
  delta.within <- rg22 - rg11
  s.X          <- (Delta - delta.within) / 4
  s.Y          <- -(Delta + delta.within) / 4

  first <- NA_character_
  if (is.finite(s.X) && is.finite(s.Y) && abs(s.X) != abs(s.Y))
    first <- if (abs(s.X) < abs(s.Y)) "X" else "Y"

  note <- if (is.na(first)) {
    "The trait order is undefined."
  } else if (is.na(P.asym) || P.asym >= 0.05) {
    "Asymmetry is not supported at P < 0.05, so the trait order is not informative."
  } else {
    paste0("The between-sample difference of ", first,
           " is shared less with the other trait. This order is not a causal direction.")
  }

  trait.order <- list(
    delta.within = delta.within,
    s.X          = s.X,
    s.Y          = s.Y,
    first        = first,
    note         = note
  )

  ## ---- print summary ------------------------------------------------------ ##
  .fmt <- function(x) {
    if (is.na(x)) return("NA")
    if (abs(x) < 1e-4) formatC(x, format = "e", digits = 2) else round(x, 4)
  }

  .log("\n\n========== HDL.2x2r Results ==========\n")
  .log("\nSix genetic correlations:\n")
  .log(sprintf("  %-12s  %8s  %8s  %12s\n", "rG", "Estimate", "SE", "P"))
  for (i in seq_len(nrow(estimates.df))) {
    .log(sprintf("  %-12s  %8s  %8s  %12s\n",
                 estimates.df$rG[i],
                 .fmt(estimates.df$Estimate[i]),
                 .fmt(estimates.df$SE[i]),
                 .fmt(estimates.df$P[i])))
  }

  .log("\nAsymmetry test (H0: Delta = r_G^{12} - r_G^{21} = 0):\n")
  .log("  Delta    = ", .fmt(Delta),    "\n")
  .log("  Delta.se = ", .fmt(Delta.se), "\n")
  .log("  z        = ", .fmt(z.asym),   "\n")
  .log("  P        = ", formatC(P.asym, format = "e", digits = 2), "\n")

  .log("  Error correlation = ", .fmt(err.cor), " (", err.cor.source, ")\n")

  .log("\nTrait order: ", if (is.na(first)) "NA" else paste(first, "first"), "\n")
  .log("  ", note, "\n")
  .log("======================================\n\n")

  end.time <- date()
  .log("Analysis finished at ", end.time, "\n")

  ## ---- return ------------------------------------------------------------- ##
  invisible(list(
    estimates.df     = estimates.df,
    asymmetry        = asymmetry,
    trait.order      = trait.order,
    rg.list = list(
      rG.11 = res.11,
      rG.22 = res.22,
      rG.12 = res.12,
      rG.21 = res.21,
      rG.X  = res.X,
      rG.Y  = res.Y
    )
  ))
}

## Correlation between the estimation errors of two HDL.rg runs, from
## delete-one-block estimates paired by LD block. The rg replicates are rebuilt
## from the h2 and covariance rows because HDL.rg drops infinite rg replicates,
## which would misalign that row with the blocks.
.paired.jackknife.cor <- function(res1, res2) {
  none <- list(cor = NA_real_, n.block = 0L)
  if (is.null(res1$jackknife.df) || is.null(res2$jackknife.df)) return(none)
  .rg <- function(jk) suppressWarnings(
    jk["Genetic_Covariance", ] / sqrt(jk["Heritability_1", ] * jk["Heritability_2", ])
  )
  r1 <- .rg(res1$jackknife.df)
  r2 <- .rg(res2$jackknife.df)
  if (length(r1) != length(r2)) return(none)
  keep <- is.finite(r1) & is.finite(r2)
  if (sum(keep) < 3) return(list(cor = NA_real_, n.block = sum(keep)))
  list(cor = suppressWarnings(cor(r1[keep], r2[keep])), n.block = sum(keep))
}
