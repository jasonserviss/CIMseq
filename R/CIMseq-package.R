#' @details
#' \strong{Core Workflow:}
#' \enumerate{
#'   \item \strong{Data Container Setup:} Construct \code{\link{CIMseqSinglets}}
#'     and \code{\link{CIMseqMultiplets}} objects from raw count matrices,
#'     dimensionality reductions, cell-type classifications, and optional ERCC
#'     spike-in controls (or convert directly from Seurat via
#'     \code{\link{seuratToCIMseq}}).
#'   \item \strong{Multiplet Deconvolution:} Infer constituent cell-type
#'     proportions per multiplet via \code{\link{CIMseqSwarm}} using either
#'     warm-started Monte Carlo particle swarm optimization
#'     (\code{\link{analyticalSwarmInit}}) or deterministic Poisson
#'     Expectation-Maximization (\code{method = "analytical"}).
#'   \item \strong{Interaction Enrichment & Differential Expression:} Test for
#'     statistically enriched cell-cell contacts with
#'     \code{\link{calculateEdgeStats}} (directional binomial) or
#'     \code{\link{calculateEdgeStatsPerm}} (degree-preserving Curveball
#'     permutation), and identify contact-induced transcriptional shifts with
#'     \code{\link{calculateInteractionDE}}.
#'   \item \strong{Visualization:} Explore marker expression, ERCC scaling,
#'     differential expression, and tissue connectomes using
#'     \code{\link{plotCountsERCC}}, \code{\link{plotUnsupervisedClass}},
#'     \code{\link{plotInteractionDE}}, \code{\link{plotSwarmCircos}}, and
#'     \code{\link{plotSwarmGraph}}.
#' }
#'
#' @references
#' Andrews, N., Serviss, J. T., Geyer, N., Andersson, A. B., Dzwonkowska, E.,
#' Šutevski, I., He, X., Sandberg, R., & Enge, M. (2021). An unsupervised method
#' for physical cell interaction profiling of complex tissues.
#' \emph{Nature Methods}, 18(8), 912–920. \doi{10.1038/s41592-021-01196-2}
#'
#' @keywords internal
#'
#' @import methods
#' @import ggplot2
#' @useDynLib CIMseq
#' @importFrom Rcpp evalCpp
#' @exportPattern "^[[:alpha:]]+"
"_PACKAGE"

## quiets concerns of R CMD check re: the .'s that appear in pipelines
if (getRversion() >= "2.15.1") utils::globalVariables(c("."))
globalVariables("nodes") # tidygraph activate
globalVariables("edges") # tidygraph activate
