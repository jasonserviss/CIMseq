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
#' @import circlize
#' @import ggplot2
#' @import ggraph
#' @import methods
#' @importFrom dplyr "%>%" all_of arrange bind_cols bind_rows case_when desc
#'   distinct enquo everything filter full_join group_by if_else inner_join
#'   left_join mutate mutate_if n ntile pull quo_name rename right_join
#'   row_number select slice_head summarise summarize ungroup
#' @importFrom future.apply future_lapply
#' @importFrom ggthemes scale_colour_economist theme_few
#' @importFrom graphics frame layout par
#' @importFrom grDevices col2rgb colorRampPalette rgb
#' @importFrom gridBase baseViewports
#' @importFrom igraph graph_from_data_frame
#' @importFrom matrixStats colSums2 rowMaxs rowMeans2 rowSums2 rowVars
#' @importFrom purrr flatten map map_dbl map_dfr map2 map2_dbl map2_int pmap
#'   pmap_chr pmap_dbl reduce set_names
#' @importFrom Rcpp evalCpp
#' @importFrom readr parse_factor
#' @importFrom rlang "!!" ":=" .data
#' @importFrom Rtsne Rtsne
#' @importFrom S4Vectors show
#' @importFrom S7 "method<-" class_data.frame new_S3_class new_generic
#' @importFrom Seurat Cells Embeddings Idents
#' @importFrom stats as.dist binom.test cor dpois median optim p.adjust pt
#'   rnorm runif setNames
#' @importFrom stringr str_replace
#' @importFrom tibble add_column as_tibble column_to_rownames is_tibble
#'   rownames_to_column tibble
#' @importFrom tidygraph activate as_tbl_graph
#' @importFrom tidyr gather nest pivot_longer pivot_wider replace_na separate
#'   spread unite unnest
#' @importFrom utils combn head
#' @importFrom viridis scale_colour_viridis viridis
#' @useDynLib CIMseq

"_PACKAGE"

## quiets concerns of R CMD check re: the .'s that appear in pipelines
if (getRversion() >= "2.15.1") utils::globalVariables(c("."))
globalVariables("nodes") # tidygraph activate
globalVariables("edges") # tidygraph activate

NULL
