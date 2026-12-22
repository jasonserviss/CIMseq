#' Permutation-based edge statistics for CIMseqSwarm objects
#'
#' Tests for statistically enriched cell-type interactions in deconvolved
#' multiplets using a degree-preserving null model. By holding both multiplet
#' sizes (row sums) and cell-type connection frequencies (column sums) constant,
#' \code{calculateEdgeStatsPerm} controls for abundant or broadly adherent
#' ("sticky") cell types that can inflate false-positive interactions under
#' independence assumptions.
#'
#' @param swarm A \code{\link{CIMseqSwarm}} object.
#' @param singlets A \code{\link{CIMseqSinglets}} object.
#' @param multiplets A \code{\link{CIMseqMultiplets}} object.
#' @param theoretical.max integer; See \code{\link{estimateCells}}.
#' @param n.perm Integer number of degree-preserving permutations to perform
#'   (default \code{1000L}).
#' @param seed Optional integer random seed for reproducibility (default
#'   \code{11L}).
#' @param ... Additional arguments (currently unused).
#'
#' @return A \code{\link[tibble]{tibble}} containing interaction statistics for
#'   each cell-type pair:
#'   \describe{
#'     \item{from, to}{Interacting cell-type names.}
#'     \item{weight}{Observed number of multiplets containing both cell types.}
#'     \item{expected}{Mean co-occurrence count across permuted networks.}
#'     \item{score}{Log2 enrichment ratio \code{log2((weight + 1) / (expected + 1))}.}
#'     \item{pval}{Empirical one-sided p-value \code{(1 + sum(perm >= weight)) / (1 + n.perm)}.}
#'     \item{padj}{Benjamini-Hochberg adjusted p-value.}
#'   }
#' @export

calculateEdgeStatsPerm <- function(
  swarm, singlets, multiplets, theoretical.max = Inf,
  n.perm = 1000L, seed = 11L, ...
) {
  i <- j <- NULL
  
  # Set RNG seed if supplied for reproducible empirical p-values
  set.seed(seed)

  # Convert continuous deconvolution fractions to a binary incidence matrix
  # (rows = multiplets, columns = cell types; 1 = cell type present)
  adj <- adjustFractions(
    singlets, multiplets, swarm, binary = TRUE,
    theoretical.max = theoretical.max
  )
  adj <- adj[rowSums(adj) >= 2L, , drop = FALSE]
  storage.mode(adj) <- "integer"

  # Enumerate unique undirected cell-type pairs (from < to) so each edge
  # is tested once without double-counting in FDR correction
  ct <- colnames(adj)
  pairs <- subset(
    expand.grid(i = seq_along(ct), j = seq_along(ct)),
    ct[i] < ct[j]
  )
  idx <- cbind(pairs$i, pairs$j)

  # Count observed multiplets containing both cell types via cross-product
  obs <- crossprod(adj)[idx]

  # Burn-in the Markov chain with random degree-preserving Curveball swaps
  curr <- .curveball_step(adj, max(100L, nrow(adj) * 2L))

  # Generate n.perm null matrices (fixing multiplet sizes and cell-type degrees)
  # and record co-occurrence counts for each unique cell-type pair
  null_mat <- vapply(seq_len(n.perm), function(b) {
    curr <<- .curveball_step(curr, max(10L, nrow(adj) %/% 2L))
    crossprod(curr)[idx]
  }, numeric(nrow(pairs)))
  
  # Compute expected edge counts as the mean co-occurrence across permutations
  exp_edges <- rowMeans(null_mat)

  # Compute one-sided empirical p-values with +1 pseudocount (Phipson & Smyth)
  # and adjust for multiple testing across unique cell-type pairs using FDR
  p_adj <- stats::p.adjust(
    (1 + rowSums(null_mat >= obs)) / (1 + n.perm),
    method = "fdr"
  )

  # Build results tibble for unique undirected pairs (from < to)
  res_u <- tibble::tibble(
    from = ct[pairs$i],
    to = ct[pairs$j],
    weight = as.integer(obs),
    pval = p_adj,
    expected.edges = exp_edges,
    score = obs / exp_edges
  )

  # Mirror (to, from) rows so downstream plotting and edge-lookup functions
  # expecting directed keys find both orientations
  res_m <- tibble::tibble(
    from = res_u$to,
    to = res_u$from,
    weight = res_u$weight,
    pval = res_u$pval,
    expected.edges = res_u$expected.edges,
    score = res_u$score
  )

  dplyr::bind_rows(res_u, res_m)
}


#' Degree-Preserving Binary Matrix Permutation Step (Curveball Algorithm)
#'
#' Performs \code{n_steps} pairwise row trades on a binary incidence matrix
#' using the Curveball algorithm (Strona et al., 2014). At each step, two rows
#' are sampled uniformly without replacement and their non-overlapping \code{1}
#' entries are pooled and randomly redistributed while preserving each row's
#' original sum (multiplet size) and each column's total sum (cell-type
#' connection degree).
#'
#' @param mat Integer binary matrix (e.g., multiplets as rows and cell types
#'   as columns) containing only \code{0L} and \code{1L}.
#' @param n_steps Integer specifying the number of pairwise row-swap
#'   iterations to perform (default \code{50L}).
#'
#' @return An integer binary matrix of the same dimensions as \code{mat} with
#'   identical row and column sums.
#'
#' @references
#' Strona, G., Nappo, D., Boccacci, F., Fattorini, S., & San-Miguel-Ayanz, J.
#' (2014). A fast and unbiased procedure to randomize ecological binary
#' matrices with fixed row and column totals. \emph{Nature Communications},
#' 5, 4114.
#'
#' @keywords internal

.curveball_step <- function(mat, n_steps = 50L) {
  nr <- nrow(mat)
  # Require at least two multiplets (rows) to perform a pairwise trade
  if (nr < 2L) return(mat)

  for (s in seq_len(n_steps)) {
    # Sample two distinct multiplets (rows) uniformly without replacement
    p <- sample.int(nr, 2L)
    r1 <- mat[p[1L], ]
    r2 <- mat[p[2L], ]

    # Identify cell types (columns) present exclusively in row 1 or row 2;
    # shared presences (1 & 1) and shared absences (0 & 0) stay fixed
    o1 <- which(r1 == 1L & r2 == 0L)
    o2 <- which(r1 == 0L & r2 == 1L)

    # Skip if either row has no exclusive cell types to trade
    if (length(o1) == 0L || length(o2) == 0L) next

    # Pool all exclusive cell-type indices and randomly partition them back
    # into two sets of the original sizes (length(o1) and length(o2)),
    # preserving both row sums (multiplet sizes) and column sums (degrees)
    pool <- c(o1, o2)
    keep1 <- sample(pool, length(o1))

    # Reset exclusive positions and assign the newly traded presences
    r1[pool] <- 0L
    r2[pool] <- 0L
    r1[keep1] <- 1L
    r2[setdiff(pool, keep1)] <- 1L

    # Write updated rows back into the incidence matrix
    mat[p[1L], ] <- r1
    mat[p[2L], ] <- r2
  }
  mat
}



#' Directional Cell-Type Interaction Statistics
#'
#' Evaluates pairwise cell-type enrichment across deconvolved multiplets using
#' an asymmetric, one-sided exact binomial test conditioned on each source
#' (\code{from}) cell type's outgoing connections.
#'
#' @details
#' For each ordered cell-type pair \eqn{(A \rightarrow B)}, cell presence in
#' multiplets is first discretized via \code{\link{adjustFractions}}. Let
#' \eqn{N_A} denote the total heterotypic edges involving source class \eqn{A},
#' and let \eqn{p_{B \mid \neq A}} denote partner class \eqn{B}'s relative
#' frequency among all non-\eqn{A} multiplet assignments. Expected connections
#' are computed as \eqn{E_{AB} = N_A \cdot p_{B \mid \neq A}}, and enrichment
#' is tested via \code{\link[stats]{binom.test}} with
#' \code{alternative = "greater"}, followed by Benjamini--Hochberg FDR
#' adjustment across all directed pairs.
#' @param swarm A \code{\link{CIMseqSwarm}} object.
#' @param singlets A \code{\link{CIMseqSinglets}} object.
#' @param multiplets A \code{\link{CIMseqMultiplets}} object.
#' @param theoretical.max Numeric upper bound on estimated cells per multiplet
#'   passed to \code{\link{adjustFractions}} (default \code{Inf}).
#' @param ... Additional arguments forwarded to \code{\link{adjustFractions}}
#'   (such as \code{min.cells}).
#'
#' @return A \code{\link[tibble]{tibble}} with one row per ordered cell-type
#'   pair containing \code{from}, \code{to}, \code{weight} (observed edge
#'   count), \code{pval} (FDR-adjusted one-sided enrichment p-value),
#'   \code{to.freq} (conditional partner frequency), \code{expected.edges},
#'   and \code{score} (\code{weight / expected.edges}).
#'
#' @importFrom dplyr group_by mutate ungroup select
#' @importFrom matrixStats rowSums2 colSums2
#' @importFrom purrr map2_int pmap_dbl
#' @importFrom rlang .data
#' @importFrom stats binom.test p.adjust
#' @examples
#' res <- calculateEdgeStats(
#'   CIMseqSwarm_test, CIMseqSinglets_test, CIMseqMultiplets_test
#' )
#' @export


calculateEdgeStats <- function(
  swarm, singlets, multiplets, theoretical.max = Inf, ...
){
  adj <- adjustFractions(
    singlets, multiplets, swarm, binary = TRUE,
    theoretical.max = theoretical.max
  )

  #calculate weight
  edges <- .calculateWeight(adj)

  #calculate p-value
  out <- .calculateP(adj, edges)

  return(out)
}

.calculateWeight <- function(adj, ...) {
  from <- to <- NULL
  
  expand.grid(
    from = colnames(adj), to = colnames(adj),
    stringsAsFactors = FALSE
  ) %>%
    filter(from != to) %>% #doesn't calculate self edges
    mutate(weight = map2_int(from, to, function(f, t) {
      sub <- adj[, colnames(adj) %in% c(f, t)]
      length(which(rowSums2(sub) == 2))
    }))
}

#' Directional Binomial Enrichment Test for Cell-Type Edges
#'
#' Computes expected edge counts, enrichment scores, and FDR-adjusted
#' one-sided p-values for ordered cell-type pairs conditioned on each source
#' (\code{from}) cell type's outgoing heterotypic connections.
#'
#' @details
#' For each ordered cell-type pair \eqn{(A \rightarrow B)} (\eqn{A \neq B}),
#' enrichment is conditioned on source cell type \eqn{A}'s total outgoing
#' heterotypic connections \eqn{N_A = \sum_{C \neq A} W_{AC}}, where
#' \eqn{W_{AB}} is the observed number of multiplets containing both \eqn{A}
#' and \eqn{B}. Partner \eqn{B}'s conditional baseline probability is defined as
#' \eqn{p_{B \mid \neq A} = d_B / \sum_{C \neq A} d_C}, where \eqn{d_C} is the
#' total number of multiplets in which cell type \eqn{C} is detected, yielding
#' expected edge count \eqn{E_{AB} = N_A p_{B \mid \neq A}} and enrichment
#' \code{score} \eqn{W_{AB} / E_{AB}}.
#'
#' Under the null hypothesis \eqn{H_0: p_{AB} \le p_{B \mid \neq A}}, source
#' cell type \eqn{A} partners with other cell types at random in proportion to
#' their conditional baseline frequencies (\eqn{W_{AB} \sim \mathrm{Binomial}(N_A, p_{B \mid \neq A})}).
#' Against the one-sided alternative \eqn{H_1: p_{AB} > p_{B \mid \neq A}} that
#' \eqn{A} preferentially interacts with \eqn{B}, exact upper-tail p-values are
#' computed via \code{\link[stats]{binom.test}} with
#' \code{alternative = "greater"} (returning \code{1} when \eqn{W_{AB} = 0} or
#' \eqn{N_A = 0}) and adjusted across all directed pairs using
#' Benjamini--Hochberg false discovery rate (\code{method = "fdr"}).
#'
#' @param fractions Integer binary matrix (multiplets \eqn{\times} cell types)
#'   produced by \code{\link{adjustFractions}}.
#' @param edges A data frame or tibble of ordered pairs (\code{from}, \code{to})
#'   and observed edge counts (\code{weight}) produced by
#'   \code{.calculateWeight}.
#'
#' @return A \code{\link[tibble]{tibble}} containing \code{from}, \code{to},
#'   \code{weight}, \code{to.freq}, \code{expected.edges}, \code{score}, and
#'   FDR-adjusted \code{pval}.
#'
#' @keywords internal

.calculateP <- function(fractions, edges) {
  freq <- colSums2(fractions)
  names(freq) <- colnames(fractions)
  edges <- edges %>%
    dplyr::group_by(.data$from) %>%
    dplyr::mutate(
      n.from = sum(.data$weight),
      to.freq = freq[.data$to] / sum(freq[names(freq) != .data$from[1L]]),
      expected.edges = .data$n.from * .data$to.freq,
      score = .data$weight / .data$expected.edges,
      pval = purrr::pmap_dbl(
        list(.data$weight, .data$n.from, .data$to.freq), \(k, n, p) 
        if (n == 0L || k == 0L) {
          1
        } else { 
          stats::binom.test(k, n, p, "greater")$p.value
        })
    ) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(pval = stats::p.adjust(.data$pval, method = "fdr")) %>%
    dplyr::select(-"n.from")
  edges
}

# .calculateP <- function(fractions, edges) {
#   from <- to <- weight <- NULL
#   # 1. Keep only unique undirected pairs (from < to) before testing & FDR
#   weights_unique <- .calculateWeight(fractions) %>%
#     dplyr::filter(.data$from < .data$to)
#   
#   total_connections <- sum(fractions)
#   
#   # 2. Compute symmetric hypergeometric p-values & FDR once per unique pair
#   stats_unique <- weights_unique %>%
#     dplyr::rowwise() %>%
#     dplyr::mutate(
#       m = sum(fractions[, .data$from]),
#       n = total_connections - .data$m,
#       k = sum(fractions[, .data$to]),
#       pval = stats::phyper(
#         q = .data$weight - 1,
#         m = .data$m,
#         n = .data$n,
#         k = .data$k,
#         lower.tail = FALSE
#       ),
#       # Handle 0-weight edges cleanly (phyper(-1, ...) == 1)
#       pval = dplyr::if_else(.data$weight == 0, 1, .data$pval)
#     ) %>%
#     dplyr::ungroup() %>%
#     dplyr::select(-"m", -"n", -"k") %>%
#     dplyr::mutate(pval = stats::p.adjust(.data$pval, method = "fdr"))
#     
#   # 3. Mirror (to, from) rows so downstream joins expecting directed keys still work
#   stats_mirrored <- stats_unique %>%
#     dplyr::rename(from = "to", to = "from") %>%
#     dplyr::select("from", "to", "weight", "pval")
#   
#   stats <- dplyr::bind_rows(stats_unique, stats_mirrored)
#   
#   # 4. Add back old columns to conform with plotting
#   #calculate expected edges
#   class.freq <- colSums2(fractions) #multiplet estimated cell type frequency
#   names(class.freq) <- colnames(fractions)
#   
#   edges <- edges %>%
#   nest(data = -from) %>%
#   mutate(to.freq = map2(.data$from, .data$data, function(f, d) {
#       freq <- class.freq[names(class.freq) != f]
#       rel <- freq / sum(freq)
#       rel[pull(d, to)]
#   })) %>%
#   mutate(expected.edges = map2(.data$to.freq, .data$data, ~sum(pull(.y, weight)) * .x)) %>%
#   unnest(cols = c("data", "to.freq", "expected.edges"))
#   
#   #calculate score = observed / expected
#   edges <- edges %>%
#   mutate(score = .data$weight / .data$expected.edges) %>%
#   select(!weight)
#   
#   full_join(stats, edges, by = c("from", "to"))
# }

# .calculateP <- function(
#   edges, mat, ...
# ){
#   data <- to.freq <- p.adjust <- pval <- NULL
#   from <- to <- weight <- expected.edges <- NULL
#
#
#   #calculate expected edges
#   class.freq <- colSums2(mat) #multiplet estimated cell type frequency
#   names(class.freq) <- colnames(mat)
#
#   edges <- edges %>%
#     nest(data = -from) %>%
#     mutate(to.freq = map2(from, data, function(f, d) {
#       freq <- class.freq[names(class.freq) != f]
#       rel <- freq / sum(freq)
#       rel[pull(d, to)]
#     })) %>%
#     mutate(expected.edges = map2(to.freq, data, ~sum(pull(.y, weight)) * .x)) %>%
#     unnest(cols = c("data", "to.freq", "expected.edges"))
#
#
#   #calculate score = observed / expected
#   edges <- mutate(edges, score = weight / expected.edges)
#
#   #calculate p-value
#   edges %>%
#     mutate(pval = map_dbl(1:nrow(.),
#       ~phyper(
#         q = edges$weight[.x],
#         m = class.freq[edges$to[.x]],
#         n = sum(class.freq) - class.freq[edges$to[.x]],
#         k = sum(edges$weight[edges$from == edges$from[.x]]),
#         lower.tail = FALSE
#       )
#     )) %>%
#     mutate(pval = p.adjust(pval, 'fdr'))
# }

# .calculateP.poisson <- function(
#   edges, mat, ...
# ){
#   from <- to <- jp <- weight <- expected.edges <- NULL
#   #calculate total number of edges
#   total.edges <- sum(edges[, "weight"])
#   
#   #calculate expected edges
#   class.freq <- colSums2(mat) #multiplet estimated cell type frequency
#   names(class.freq) <- colnames(mat)
#   
#   allProbs <- expand.grid(
#     from = names(class.freq), to = names(class.freq),
#     stringsAsFactors = FALSE
#   ) %>%
#     filter(from != to) %>%
#     mutate(edges = map2_dbl(from, to, function(f, t) {
#       abs <- class.freq[names(class.freq) != t]
#       rel <- abs / sum(abs)
#       as.numeric(rel[f]) * class.freq[t]
#     }))
#   
#   edges <- mutate(edges, expected.edges = map2_dbl(from, to, function(f, t){
#     allProbs[allProbs$from == f & allProbs$to == t, "expected"]
#   }))
#   
#   #calculate p-value based on observed (weight) vs. expected (expected.edges)
#   edges <- mutate(edges, pval = ppois(
#     q = weight, lambda = expected.edges, lower.tail = FALSE
#   ))
#   
#   #calculate score = observed / expected
#   edges <- mutate(edges, score = weight / expected.edges)
#   edges
# }

#' calcResiduals
#'
#' Calculates the residuals for each gene and multiplet after deconvolution
#' based on the CIMseqSwarm results.
#'
#' @name calcResiduals
#' @rdname calcResiduals
#' @param singlets A CIMseqSinglets object.
#' @param multiplets A CIMseqMultiplets object.
#' @param swarm A CIMseqSwarm object.
#' @param include character;  If residuals should only be calculated for a
#' subset of the multiplets, include their names here. Default is to calculate
#' for all multiplets.
#' @param fractions matrix; A matrix of fractions. By default the fractions in
#' the CIMseqSwarm object are used.
#' @param seed provided to future.seed arg in future_lapply
#' @param ... additional arguments to pass on
#' @return Residuals (add more description).
#' @author Jason T. Serviss
#'
NULL

#' @rdname calcResiduals
#' @export
#' @importFrom purrr reduce set_names
#' @importFrom future.apply future_lapply
#' @importFrom dplyr bind_cols
#' @importFrom tibble add_column
#' @importFrom tidyr gather

calcResiduals <- function(
  singlets, multiplets, swarm, include = NULL, fractions = NULL, seed = 11, ...
){
  residual <- gene <- NULL
  if(is.null(fractions)) {
    frac <- getData(swarm, "fractions")
  } else {
    frac <- fractions
  }
  selectInd <- getData(multiplets, "features")
  n <- getData(swarm, "arguments")[['nSyntheticMultiplets']]
  idx <- getData(swarm, "singlet.idx")
  sm <- appropriateSinglets(singlets, idx, selectInd)
  
  mulCPM <- getData(multiplets, "counts.cpm")
  if(!is.null(include) & length(include) > 1) mulCPM <- mulCPM[, include]
  if(!is.null(include) & length(include) == 1) {
    mulCPM <- matrix(
      mulCPM[, include],
      nrow = nrow(mulCPM),
      dimnames = list(rownames(mulCPM), include))
  }
  
  multiplets <- matrix(
    mulCPM[selectInd, ],
    ncol = ncol(mulCPM),
    dimnames = list(rownames(mulCPM)[selectInd], colnames(mulCPM))
  )
  
  future_lapply(
    X = 1:ncol(multiplets), future.seed = seed, FUN = function(i) {
      as.numeric(frac[rownames(frac) == colnames(multiplets)[i], ]) %>%
        adjustAccordingToFractions(., sm) %>%
        multipletSums() %>%
        vecToMat(nrow(multiplets), n) %>% #double check that this is happening as expected
        calculateCostDensity(round(multiplets[, i]), .) %>%
        calculateLogRowMeans() %>%
        fixNegInf() %>%
        `*`(-1) %>%
        matrix_to_tibble(drop = TRUE)
  }) %>%
    reduce(., bind_cols) %>%
    set_names(colnames(multiplets)) %>%
    add_column(gene = rownames(multiplets), .before = 1) %>%
    gather(sample, residual, -gene)
}

#' getMultipletsForEdge
#'
#' Returns the names of the multiplets that are associated with an edge.
#'
#'
#' @name getMultipletsForEdge
#' @rdname getMultipletsForEdge
#' @param swarm CIMseqSwarm; A CIMseqSwarm object.
#' @param singlets CIMseqSinglets; A CIMseqSinglets object.
#' @param multiplets CIMseqMultiplets; A CIMseqMultiplets object.
#' @param edges data.frame; Edges of interest. Edges are indicated by the nodes
#' they connect with one node in column one and the other node in column 2.
#' @param theoretical.max integer; See \code{\link{estimateCells}}.
#' @param ... additional arguments to pass on
#' @return If the edges argument only includes one row, a vector of multiplet
#'    names is returned. If several edges are interrogated a list is returned
#'    with one element per edge containing the names of the multiplets.
#' @author Jason T. Serviss
#' @examples
#'
#' output <- getMultipletsForEdge(
#' CIMseqSwarm_test,
#' CIMseqSinglets_test,
#' CIMseqMultiplets_test,
#' data.frame("A375", "HOS")
#' )
#'
NULL

#' @rdname getMultipletsForEdge
#' @export

setGeneric("getMultipletsForEdge", function(
  swarm, ...
){
  standardGeneric("getMultipletsForEdge")
})

#' @rdname getMultipletsForEdge
#' @importFrom rlang .data
#' @importFrom dplyr mutate_if
#' @importFrom purrr map_dfr
#' @importFrom matrixStats rowSums2
#' @importFrom tibble tibble
#' @export

setMethod("getMultipletsForEdge", "CIMseqSwarm", function(
  swarm, singlets, multiplets, edges, theoretical.max = Inf, ...
){
  
  edges <- mutate_if(edges, is.factor, as.character)
  fractions <- adjustFractions(
    singlets, multiplets, swarm, theoretical.max = theoretical.max
  )
  
  map_dfr(1:nrow(edges), function(i) {
    e <- as.character(edges[i, ])
    sub <- fractions[, e, drop = FALSE]
    rs <- matrixStats::rowSums2(sub)
    multiplets <- rownames(sub)[rs == 2]
    tibble(
      sample = multiplets,
      from = rep(e[1], length(multiplets)),
      to = rep(e[2], length(multiplets))
    )
  })
})

#' getEdgesForMultiplet
#'
#' Returns the edges detected in a multiplet.
#'
#' @name getEdgesForMultiplet
#' @rdname getEdgesForMultiplet
#' @aliases getEdgesForMultiplet
#' @param swarm A CIMseqSwarm object.
#' @param singlets A CIMseqSinglets object.
#' @param multiplets A CIMseqMultiplets object.
#' @param multipletName character; The name of the multiplet of interest.
#' @param theoretical.max integer; See \code{\link{estimateCells}}.
#' @param drop logical; Remove self connections?
#' @param ... additional arguments to pass on
#' @return Edge names. Note that multiplets that contain no connections are not
#'  included in the output and neither are self connections.
#' @author Jason T. Serviss
#' @examples
#'
#' output <- getEdgesForMultiplet(
#' CIMseqSwarm_test, CIMseqSinglets_test, CIMseqMultiplets_test,
#' "m.NJB00204.G04"
#' )
#'
NULL

#' @rdname getEdgesForMultiplet
#' @export
#' @importFrom rlang .data
#' @importFrom dplyr filter everything mutate select
#' @importFrom purrr map2
#' @importFrom tibble as_tibble tibble
#' @importFrom tidyr unnest

setGeneric("getEdgesForMultiplet", function(
  swarm, ...
){
  standardGeneric("getEdgesForMultiplet")
})

#' @rdname getEdgesForMultiplet
#' @export

setMethod("getEdgesForMultiplet", "CIMseqSwarm", function(
  swarm, singlets, multiplets, multipletName = NULL, theoretical.max = Inf,
  drop = TRUE, ...
){
  from <- to <- NULL
  if(is.null(multipletName)) multipletName <- rownames(getData(swarm, "fractions"))
  
  mat <- adjustFractions(
    singlets, multiplets, swarm, binary = TRUE,
    theoretical.max = theoretical.max
  )
  
  edges <- expand.grid(
    from = colnames(mat), to = colnames(mat),
    stringsAsFactors = FALSE
  ) %>%
    as_tibble()
  
  if(drop) edges <- filter(edges, from != to)
  if(!drop) rs <- rowSums2(mat)
  
  data <- edges %>%
    mutate(sample = map2(from, to, function(f, t) {
      if(f == t) {
        rownames(mat)[mat[, colnames(mat) == f] == 1 & rs == 1]
      } else {
        sub <- mat[, colnames(mat) %in% c(f, t)]
        rownames(mat)[which(rowSums2(sub) == 2)]
      }
    })) %>%
    unnest(cols = "sample") %>%
    filter(sample %in% multipletName) %>%
    select(sample, everything())
  
  if(nrow(data) == 0) return(tibble(sample = multipletName, from = NA, to = NA))

  return(data)
})

#' getCellsForMultiplet
#'
#' Returns the names of the cell types detected in a multiplet.
#'
#'
#' @name getCellsForMultiplet
#' @rdname getCellsForMultiplet
#' @aliases getCellsForMultiplet
#' @param swarm A CIMseqSwarm object.
#' @param singlets A CIMseqSinglets object.
#' @param multiplets A CIMseqMultiplets object.
#' @param multipletName character; The name of the multiplet of interest.
#' @param drop logical; Remove self connections?
#' @param ... additional arguments to pass on
#' @return Edge names.
#' @author Jason T. Serviss
#' @examples
#'
#' output <- getCellsForMultiplet(
#'   CIMseqSwarm_test, CIMseqSinglets_test, CIMseqMultiplets_test,
#'   "m.NJB00204.G04"
#' )
#'
NULL

#' @rdname getCellsForMultiplet
#' @export
#' @importFrom rlang .data
#' @importFrom purrr map2
#' @importFrom dplyr mutate select distinct pull bind_rows all_of
#' @importFrom tidyr unnest
#' @importFrom tibble tibble

setGeneric("getCellsForMultiplet", function(
  swarm, ...
){
  standardGeneric("getCellsForMultiplet")
})

#' @rdname getCellsForMultiplet
#' @export

setMethod("getCellsForMultiplet", "CIMseqSwarm", function(
  swarm, singlets, multiplets, multipletName = NULL, drop = TRUE, ...
){
  if(is.null(multipletName)) {
    multipletName <- colnames(getData(multiplets, "counts"))
  }
  from <- to <- NULL
  
  getEdgesForMultiplet(
    swarm, singlets, multiplets, multipletName, drop = drop
  ) %>%
    mutate(cells = map2(from, to, \(x, y) c(x, y))) %>%
    select(!all_of(c("from", "to"))) %>%
    unnest(cols = "cells") %>%
    distinct()
})

#' calculateInteractionDE
#'
#' Identifies genes whose expression in physically interacting multiplets
#' deviates significantly from the expected linear mixture of constituent
#' singlet cell types.
#'
#' @name calculateInteractionDE
#' @rdname calculateInteractionDE
#' @aliases calculateInteractionDE
#' @param swarm CIMseqSwarm; A CIMseqSwarm object.
#' @param singlets CIMseqSinglets; A CIMseqSinglets object.
#' @param multiplets CIMseqMultiplets; A CIMseqMultiplets object.
#' @param from character; Length 1 string specifying the first interacting cell type.
#' @param to character; Length 1 string specifying the second interacting cell type.
#' @param control.edges character; Background multiplets used for contrast:
#'   "other" (all multiplets containing from or to except from--to),
#'   "homotypic" (multiplets containing only from or only to), or
#'   "none" (one-sample test comparing observed vs. expected baseline directly).
#' @param theoretical.max integer; See \code{\link{estimateCells}}.
#' @param min.multiplets integer; Minimum number of target multiplets required.
#' @param min.expr numeric; Minimum mean observed or expected CPM required to test a gene.
#' @param pseudocount numeric; Pseudocount added before log2 fold-change calculation.
#' @param alpha numeric; Adjusted p-value threshold used to label direction ("up"/"down").
#' @param p.adjust.method character; Method passed to \code{\link[stats]{p.adjust}}.
#' @param ... additional arguments to pass on.
#' @return A tibble with differential expression statistics per gene.
#' @export
    
setGeneric("calculateInteractionDE", function(
    swarm, singlets, multiplets, ...
) {
    standardGeneric("calculateInteractionDE")
})

#' @rdname calculateInteractionDE
#' @export
#' @importFrom dplyr arrange bind_cols case_when desc filter mutate
#' @importFrom matrixStats rowMeans2 rowVars
#' @importFrom rlang .data
#' @importFrom stats median p.adjust pt
#' @importFrom tibble tibble

setMethod("calculateInteractionDE",
    c("CIMseqSwarm", "CIMseqSinglets", "CIMseqMultiplets"), function(
    swarm, singlets, multiplets, from, to,
    control.edges = c("other", "homotypic", "none"), theoretical.max = NULL,
    min.multiplets = 3L, min.expr = 1, pseudocount = 1, alpha = 0.05,
    p.adjust.method = "fdr", ...
) {
    control.edges <- match.arg(control.edges)
    if (length(from) != 1L || length(to) != 1L || from == to) {
        stop("'from' and 'to' must be single, distinct cell type names.")
    }
    sng_classes <- getData(singlets, "classification")
    unique_classes <- sort(unique(sng_classes))
    if (!all(c(from, to) %in% unique_classes)) {
        stop("'from' and 'to' must exist in singlet classifications.")
    }
    
    # 1. Continuous and binary cell assignments per multiplet
    adj_cont <- adjustFractions(
        singlets, multiplets, swarm,
        binary = FALSE, theoretical.max = theoretical.max
    )
    adj_bin <- adjustFractions(
        singlets, multiplets, swarm,
        binary = TRUE, theoretical.max = theoretical.max
    )
    
    # Identify target (from + to) multiplets
    is_target <- (adj_bin[, from] == 1L) & (adj_bin[, to] == 1L)
    if (sum(is_target, na.rm = TRUE) < min.multiplets) {
        stop(paste0(
            "Fewer than min.multiplets (", min.multiplets,
            ") detected for interaction ", from, "--", to, "."
        ))
    }

    # Identify control multiplets if requested
    if (control.edges == "other") {
        is_control <- ((adj_bin[, from] == 1L) | (adj_bin[, to] == 1L)) & !is_target
    } else if (control.edges == "homotypic") {
        has_from_only <- (adj_bin[, from] == 1L) & (matrixStats::rowSums2(adj_bin) == 1L)
        has_to_only <- (adj_bin[, to] == 1L) & (matrixStats::rowSums2(adj_bin) == 1L)
        is_control <- has_from_only | has_to_only
    } else {
        is_control <- rep(FALSE, nrow(adj_bin))
    }
    
    if (control.edges != "none" && sum(is_control) < min.multiplets) {
        warning(paste0(
            "Fewer than min.multiplets (", min.multiplets,
            ") control multiplets found; falling back to control.edges = 'none'."
        ))
        control.edges <- "none"
    }
    
    # 2. Compute class-mean singlet CPM profiles (genes x classes)
    sng_cpm <- getData(singlets, "counts.cpm")
    mul_cpm <- getData(multiplets, "counts.cpm")
    common_genes <- intersect(rownames(sng_cpm), rownames(mul_cpm))
    sng_cpm <- sng_cpm[common_genes, , drop = FALSE]
    mul_cpm <- mul_cpm[common_genes, rownames(adj_cont), drop = FALSE]
    
    class_means <- vapply(unique_classes, function(cl) {
        matrixStats::rowMeans2(sng_cpm[, sng_classes == cl, drop = FALSE])
    }, numeric(length(common_genes)))
    
    rownames(class_means) <- common_genes
    
    # 3. Compute expected compositional baseline per multiplet (genes x multiplets)
    # Scale expected profile to match observed multiplet library sum (e.g. 1e6 or 1e4)
    exp_raw <- class_means %*% t(adj_cont[, unique_classes, drop = FALSE])
    exp_sums <- colSums(exp_raw)
    obs_sums <- colSums(mul_cpm)
    scale_vec <- ifelse(exp_sums > 0, obs_sums / exp_sums, 1)
    exp_cpm <- sweep(exp_raw, 2, scale_vec, FUN = `*`)
    
    # 4. Filter low-abundance noise genes before testing
    obs_target <- mul_cpm[, is_target, drop = FALSE]
    exp_target <- exp_cpm[, is_target, drop = FALSE]
    mean_obs <- matrixStats::rowMeans2(obs_target)
    mean_exp <- matrixStats::rowMeans2(exp_target)
    keep <- (mean_obs >= min.expr) | (mean_exp >= min.expr)
    if (!any(keep)) {
        stop("No genes passed the min.expr threshold.")
    }
    obs_target <- obs_target[keep, , drop = FALSE]
    exp_target <- exp_target[keep, , drop = FALSE]
    mean_obs <- mean_obs[keep]
    mean_exp <- mean_exp[keep]
    genes_kept <- common_genes[keep]
    
    # Log2 residual shift per multiplet: log2((obs + psi) / (exp + psi))
    res_target <- log2((obs_target + pseudocount) / (exp_target + pseudocount))
    
    n1 <- ncol(res_target)
    
    if (control.edges == "none") {
      # Group-mean log2FC aligns directly with mean.obs and mean.exp
      log2fc <- log2((mean_obs + pseudocount) / (mean_exp + pseudocount))
      # One-sample moderated t-test on per-multiplet log2 residuals
      m1 <- matrixStats::rowMeans2(res_target)
      s2 <- matrixStats::rowVars(res_target)
      df <- n1 - 1
      s0_2 <- max(stats::median(s2, na.rm = TRUE), 1e-4)
      d0 <- 3
      s2_mod <- (d0 * s0_2 + df * s2) / (d0 + df)
      se <- sqrt(s2_mod / n1)
      t_stat <- ifelse(se > 0, m1 / se, 0)
      pval <- 2 * stats::pt(-abs(t_stat), df = df + d0)
      n2 <- 0L
    } else {
      # Two-sample moderated t-test: target residuals vs. control residuals
      obs_ctrl <- mul_cpm[keep, is_control, drop = FALSE]
      exp_ctrl <- exp_cpm[keep, is_control, drop = FALSE]
      res_ctrl <- log2((obs_ctrl + pseudocount) / (exp_ctrl + pseudocount))
      n2 <- ncol(res_ctrl)
      # Group-mean log2FC contrast aligns directly with group means
      mean_obs_ctrl <- matrixStats::rowMeans2(obs_ctrl)
      mean_exp_ctrl <- matrixStats::rowMeans2(exp_ctrl)
      log2fc <- log2((mean_obs + pseudocount) / (mean_exp + pseudocount)) -
        log2((mean_obs_ctrl + pseudocount) / (mean_exp_ctrl + pseudocount))
      m1 <- matrixStats::rowMeans2(res_target)
      m2 <- matrixStats::rowMeans2(res_ctrl)
      diff_res <- m1 - m2
      v1 <- matrixStats::rowVars(res_target)
      v2 <- matrixStats::rowVars(res_ctrl)
      df <- n1 + n2 - 2
      s2_pooled <- ((n1 - 1) * v1 + (n2 - 1) * v2) / df
      s0_2 <- max(stats::median(s2_pooled, na.rm = TRUE), 1e-4)
      d0 <- 3
      s2_mod <- (d0 * s0_2 + df * s2_pooled) / (d0 + df)
      se <- sqrt(s2_mod * (1 / n1 + 1 / n2))
      t_stat <- ifelse(se > 0, diff_res / se, 0)
      pval <- 2 * stats::pt(-abs(t_stat), df = df + d0)
    }
    
    padj <- stats::p.adjust(pval, method = p.adjust.method)
    
    tibble::tibble(
        gene = genes_kept,
        from = from,
        to = to,
        n.target = n1,
        n.control = n2,
        mean.obs = mean_obs,
        mean.exp = mean_exp,
        log2FC = log2fc,
        stat = t_stat,
        pval = pval,
        padj = padj,
        direction = dplyr::case_when(
            padj < alpha & log2FC > 0 ~ "up",
            padj < alpha & log2FC < 0 ~ "down",
            TRUE ~ "ns"
        )
    ) %>%
    dplyr::arrange(.data$padj, dplyr::desc(abs(.data$log2FC)))
})

