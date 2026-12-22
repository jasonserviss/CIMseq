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
#' @useDynLib CIMseq


"_PACKAGE"

## quiets concerns of R CMD check re: the .'s that appear in pipelines
if (getRversion() >= "2.15.1") utils::globalVariables(c("."))
globalVariables("nodes") # tidygraph activate
globalVariables("edges") # tidygraph activate

## usethis namespace: start
#' @import methods
#' @import ggplot2
#' @import ggraph
#' @import circlize
#' @importFrom Rcpp evalCpp
#' @importFrom tibble as_tibble tibble add_column column_to_rownames
#'   rownames_to_column
#' @importFrom dplyr bind_rows bind_cols filter "%>%" mutate
#'   group_by ungroup summarize pull rename select arrange if_else n row_number
#'   slice_head ntile desc case_when mutate_if everything distinct
#'   all_of enquo quo_name full_join left_join inner_join right_join
#' @importFrom purrr flatten reduce map map_dbl map_dfr pmap pmap_chr pmap_dbl
#'   map2 map2_dbl map2_int set_names
#' @importFrom tidyr unnest gather spread unite separate replace_na nest
#' @importFrom stringr str_replace
#' @importFrom readr parse_factor
#' @importFrom ggthemes theme_few scale_colour_economist
#' @importFrom stats median setNames rnorm dpois binom.test p.adjust pt optim
#'   runif cor as.dist
#' @importFrom rlang .data ":=" "!!"
#' @importFrom future.apply future_lapply
#' @importFrom matrixStats rowSums2 rowMeans2 colSums2 rowVars rowMaxs
#' @importFrom viridis scale_colour_viridis viridis
#' @importFrom grDevices col2rgb rgb colorRampPalette
#' @importFrom gridBase baseViewports
#' @importFrom graphics frame par layout
#' @importFrom igraph graph_from_data_frame
#' @importFrom tidygraph as_tbl_graph activate
#' @importFrom S4Vectors show
#' @importFrom utils head combn
#' @importFrom Rtsne Rtsne
#' @importFrom Seurat Idents Cells Embeddings
## usethis namespace: end
NULL
