#'@include All-classes.R
NULL

#' CIMseqSwarm
#'
#' Multiplet deconvolution.
#'
#'
#' @name CIMseqSwarm
#' @rdname CIMseqSwarm
#' @param singlets CIMseqSinglets; A CIMseqSinglets object.
#' @param multiplets CIMseqMultiplets; A CIMseqMultiplets object.
#' @param method Character string specifying the deconvolution solver to use;
#'   either \code{"monte.carlo"} (default) or \code{"analytical"}. When
#'   \code{"monte.carlo"}, particle swarm optimization (PSO) is used to
#'   minimize the synthetic-multiplet Poisson negative log-likelihood, warm-started
#'   via \code{\link{analyticalSwarmInit}} unless custom \code{init} values are
#'   supplied. When \code{"analytical"}, deterministic multiplicative
#'   expectation-maximization updates are used to solve for cell-type
#'   fractions on the probability simplex directly from class mean profiles.
#' @param maxiter integer; The maximum optimization iterations.
#' @param swarmsize integer; The number of swarm particals.
#' @param nSyntheticMultiplets Numeric; Value indicating the number of synthetic
#'  multiplets to generate during deconvolution.
#' @param seed integer; Seed to set before running.
#' @param norm logical; Indicates if the sum of fractions should equal 1.
#' @param report logical; Indicates if additional reporting from the
#'   optimization should be included.
#' @param reportRate integer; If report is TRUE, the iteration interval for 
#'  which a report should be generated.
#' @param singlet.idx list; Singlet indexes to be used to choose singlets and
#'  synthesize synthetic multiplets. Facilitates using the same synthetic set
#'  e.g. with repeated runs or permutation.
#' @param singlet.idx list; Indexes indicating singlets that were subset to
#'  synthesize synthetic multiplets. Facilitates recreation of the synthetic
#'  multiplets downstream.
#' @param swarm.init Optional list of numeric initialization matrices (one per
#'   multiplet, each of dimension \eqn{K \times S} where \eqn{K} is the number
#'   of singlet classes and \eqn{S} is \code{swarmsize}) specifying initial
#'   particle positions on the probability simplex for
#'   \code{method = "monte.carlo"}. Defaults to \code{NULL}, which
#'   automatically generates a warm-started swarm via
#'   \code{\link{analyticalSwarmInit}}. Ignored when \code{method = "analytical"}.
#'
#' @param psoControl list; Additional arguments to \code{\link{pso.2.0}} function.
#' @param cells.per.multiplet integer; See \code{\link{estimateCells}}.
#' @param local.prop numeric; default 0.35. see \code{\link{analyticalSwarmInit}}.
#' @param sd.local numeric; default 0.1. see \code{\link{analyticalSwarmInit}}.
#' @param sd.global numeric; default 0.25. see \code{\link{analyticalSwarmInit}}.
#'
#' @param fractions matrix; The deconvolution results.
#' @param costs numeric; The costs after optimization.
#' @param convergence character; The convergence output from
#' \code{\link{pso.2.0}}. One value per multiplet.
#' @param stats tbl_df; The stats output from \code{\link{pso.2.0}}.
#' @param arguments list; Arguments passed to the CIMseqSwarm function.
#' @param x CIMseqSwarm; A CIMseqSwarm object.
#' @param object CIMseqSwarm; A CIMseqSwarm to show.
#' @param n character; Data to extract from CIMseqSwarm object.
#' @param .Object Internal object.
#' @param ... additional arguments to pass on.
#' @return CIMseqSwarm output.
#' @author Jason T. Serviss
#' @examples
#'
#' #use demo data
#'
NULL

#' @rdname CIMseqSwarm
#' @export

setGeneric("CIMseqSwarm", function(
  singlets, multiplets, ...
){
  standardGeneric("CIMseqSwarm")
})

#' @importFrom future.apply future_lapply
#' @importFrom pso psoptim
#' @importFrom matrixStats rowSums2 rowMeans2
#' @importFrom dplyr "%>%" bind_rows mutate
#' @importFrom purrr map map_dbl
#' @importFrom tibble tibble as_tibble add_column
#' @importFrom tidyr unnest
#' @rdname CIMseqSwarm
#' @export

setMethod("CIMseqSwarm", c("CIMseqSinglets", "CIMseqMultiplets"), function(
  singlets, multiplets, method = c("monte.carlo", "analytical"),
  maxiter = 100, swarmsize = 150, nSyntheticMultiplets = 500, seed = 11,
  norm = TRUE, cells.per.multiplet = NA_real_, singlet.idx = NULL,
  swarm.init = NULL, local.prop = 0.35, sd.local = 0.1, sd.global = 0.25, 
  report = FALSE, reportRate = NA, psoControl = list(),
  ...
){
  method <- match.arg(method)
  #check for same genes in singlets counts and multiplets counts
  
  #input and input checks
  sngCPM <- getData(singlets, "counts.cpm")
  mulCPM <- getData(multiplets, "counts.cpm")
    
  #calculate fractions
  classes <- getData(singlets, "classification")
  fractions <- rep(NA, length(unique(classes)))
  
  #input check
  .inputCheck1(swarm.init, mulCPM)

  #subset top genes for use with optimization
  #sholud also check user input select.ind
  select.ind <- getData(multiplets, "features")
  
  if (method == "analytical") {
      res <- .analyticalDeconv(singlets, multiplets, features = select.ind)
      frac <- res[[1]]
      costs <- res[[2]]

      # Wrap fractions, evaluated costs, singlet.idx, and arguments into CIMseqSwarm
      return(new(
        "CIMseqSwarm",
        fractions = frac,
        costs = costs,
        convergence = rep('analytical', nrow(frac)),
        stats = tibble(),
        singlet.idx = list(),
        arguments = tibble(),
        cells.per.multiplet = NA_real_
      ))
    }
  
  mul <- matrix(
    mulCPM[select.ind, ],
    ncol = ncol(mulCPM),
    dimnames = list(rownames(mulCPM)[select.ind], colnames(mulCPM))
  )
  sng <- matrix(
    sngCPM[select.ind, ],
    ncol = ncol(sngCPM),
    dimnames = list(rownames(sngCPM)[select.ind], colnames(sngCPM))
  )
  
  #setup args for optimization
  control <- list(maxit = maxiter, s = swarmsize, vectorize = TRUE)
  control <- c(control, psoControl)
  if(report) {
    control <- c(control, list(
      trace = 1, REPORT = reportRate, trace.stats = TRUE
    ))
  }
  
  if(is.null(swarm.init)) {
    swarm.init <- analyticalSwarmInit(singlets, multiplets,
      swarmsize = swarmsize, local.prop = local.prop, sd.local = sd.local,
      sd.global = sd.global
    )
  }
  
  #setup singlets for synthetic multiplets synthesis
  set.seed(seed)
  if(is.null(singlet.idx)) {
    singlet.idx <- purrr::map(1:nSyntheticMultiplets, ~sampleSinglets(classes))
  }
  
  singletSubset <- appropriateSinglets(singlets, singlet.idx, select.ind)
  t.singletSubset <- t(singletSubset)
  rm(singletSubset)
  
  #run optimization
  to <- if(ncol(mul) == 1) {to <- 1} else {to <- dim(mul)[2]}
  
  #deconvolution
  opt.out <- future_lapply(
    X = 1:to, future.seed = seed, FUN = function(i) {
      init_i <- if (is.list(swarm.init)) swarm.init[[i]] else swarm.init
      .optim.fun(
        i, fractions = fractions, multiplets = mul,
        singletSubset = t.singletSubset, n = nSyntheticMultiplets,
        control = control, swarm.init = init_i, ...
      )
  })
  
  #process and return results
  cn <- sort(unique(classes))
  rn <- colnames(mul)
  
  new(
    "CIMseqSwarm",
    fractions = .processSwarm(opt.out, cn, rn, norm),
    costs = setNames(map_dbl(opt.out, 2), colnames(mul)),
    convergence = setNames(.processConvergence(opt.out), colnames(mul)),
    stats = if(report) {.processStats(opt.out, cn, rn)} else {tibble()},
    singlet.idx = map(singlet.idx, as.integer),
    arguments = tibble(
      maxiter = maxiter, swarmsize = swarmsize,
      nSyntheticMultiplets = nSyntheticMultiplets, seed = seed, norm = norm,
      report = report, reportRate = reportRate, features = list(select.ind),
      psoControl = list(psoControl)
    ),
    cells.per.multiplet = cells.per.multiplet
  )
})

.inputCheck1 <- function(swarm.init, mulCPM) {
  txt1 <- "Length of 'swarm.init' list ("
  txt2 <- ") must equal the number of multiplets ("
  txt3 <- "Names of 'swarm.init' list must match multiplet sample names."
  if (is.list(swarm.init)) {
    b1 <- length(swarm.init) != ncol(mulCPM)
    if (b1) {
      stop(paste0(txt1, length(swarm.init), txt2, ncol(mulCPM), ")."))
    }
    b1 <- !is.null(names(swarm.init))
    b2 <- !identical(names(swarm.init), colnames(mulCPM))
    if (b1 && b2) {stop(txt3)}
  }
}

.processSwarm <- function(opt.out, cn, rn, norm) {
  par <- map(opt.out, 1) %>%
    do.call("rbind", .)
  
  if(norm) {par <- par * 1 / rowSums(par)}
  colnames(par) <- sort(cn)
  rownames(par) <- rn
  par
}

.processConvergence <- function(opt.out) {
  convergence <- map_dbl(opt.out, 4)
  convergenceKey <- c(
  "Maximal number of function evaluations reached.",
  "Maximal number of iterations reached.",
  "Maximal number of restarts reached.",
  "Maximal number of iterations without improvement reached."
  )
  convergenceKey[convergence]
}

.processStats <- function(opt.out, cn, rn) {
  position <- NULL
  stats <- map(opt.out, 6)

  tibble(
    sample = rn,
    iteration = map(stats, function(x) x$it),
    error = map(stats, function(x) x$error),
    fitness = map(stats, function(x) x$f),
    position = map(stats, function(x) {
      map(x$x, function(y) t(y) * 1/colSums(y))
    })
  ) %>%
    unnest() %>%
    mutate(position = map(position, function(x) {
      x %>%
      as.data.frame() %>%
      setNames(cn) %>%
      as_tibble() %>%
      add_column(swarmMemberID = 1:nrow(.), .before = 1)
    }))
}

.optim.fun <- function(
  i, fractions, multiplets, singletSubset,
  n, control, swarm.init, ...
){
  oneMultiplet <- round(multiplets[, i])
  pso.2.0(
    par = fractions, fn = calculateCostBatch, oneMultiplet = oneMultiplet,
    singletSubset = singletSubset, n = n, lower = 0, upper = 1,
    control = control, swarmInit = swarm.init, ...
  )
}

.costCalculationR <- function(oneMultiplet, syntheticMultiplets) {
  dpois <- NULL
  dpois(round(oneMultiplet), lambda = syntheticMultiplets) %>%
  matrixStats::rowMeans2() %>%
  log10() %>%
  ifelse(is.infinite(.) & . < 0, -323.0052, .) %>%
  sum() %>%
  `-` (.)
}

#' appropriateSinglets
#'
#' Sets up the singlets in long form for C++ calculation.
#'
#'
#' @name appropriateSinglets
#' @rdname appropriateSinglets
#' @param singlets A CIMseqSinglets object.
#' @param idx numeric; Singlet indices to subset. Generated with the 
#' \code{\link{sampleSinglets}} function. THIS IS ZERO BASED since upstream 
#' calculations are done in C++.
#' @param features numeric; Indices of selected features used for deconvolution.
#'  If null, all genes are used.
#' @param ... additional arguments to pass on
#' @return Appropriated singlets.
#' @author Jason T. Serviss
#' @examples
#'
#' classes <- getData(CIMseqSinglets_test, "classification")
#' idx <- purrr::map(1:10, ~sampleSinglets(classes))
#' out <- singletSubset <- appropriateSinglets(CIMseqSinglets_test, idx, 1:20)
#'
NULL

#' @rdname appropriateSinglets
#' @importFrom purrr map
#' @importFrom dplyr "%>%"
#' @importFrom stringr str_replace
#' @importFrom readr parse_factor
#' @export

appropriateSinglets <- function(
  singlets, idx, features = NULL, ...
){
  classes <- getData(singlets, "classification")
  sngCPM <- getData(singlets, "counts.cpm")
  if(is.null(features)) features <- 1:nrow(sngCPM)
  singlets <- matrix(
    sngCPM[features, ],
    ncol = ncol(sngCPM),
    dimnames = list(rownames(sngCPM)[features], colnames(sngCPM))
  )
  
  sub <- idx %>%
    purrr::map(., ~subsetSinglets(singlets, .x)) %>%
    purrr::map(., function(x) {rownames(x) <- 1:nrow(x); x}) %>%
    do.call("rbind", .) %>%
    .[order(as.numeric(rownames(.))), ]
  
  rownames(sub) <- paste(
    rep(rownames(singlets), each = length(idx)), 
    1:length(idx), sep = "."
  )
  colnames(sub) <- sort(unique(classes))
  sub
}

.backTransform <- function(singletSubset, n) {
  cn <- paste(rep(colnames(singletSubset), each = n), 1:n, sep = "_")
  genes <- str_replace(rownames(singletSubset), "(.*)\\..*", "\\1")
  rn <- parse_factor(
    genes,
    levels = unique(genes)
  )
  
  out <- split(singletSubset, rn) %>%
    map(~matrix(.x, nrow = 1, dimnames = list(NULL, cn))) %>%
    do.call("rbind", .)
    
  rownames(out) <- unique(genes)
  out
}

#' adjustFractions
#'
#' Transforms continious fractions into a binary martix where 1 indicates a
#' connection between classes.
#'
#' @name adjustFractions
#' @rdname adjustFractions
#' @param singlets CIMseqSinglets; A CIMseqSinglets object.
#' @param multiplets CIMseqMultiplets; A CIMseqMultiplets object.
#' @param swarm CIMseqSwarm or matrix; A CIMseqSwarm object or a matrix of 
#' fractions.
#' @param binary logical; Indicates if adjusted fractions should be returned as
#' binary values.
#' @param theoretical.max integer; See \code{\link{estimateCells}}.
#' @param ... additional arguments to pass on
#' @return Adjusted fractions matrix.
#' @author Jason T. Serviss
#' @examples
#'
#' #use demo data
#'
#'
NULL

#' @rdname adjustFractions
#' @importFrom tibble tibble
#' @importFrom dplyr "%>%" filter full_join group_by summarize pull
#' @importFrom stats median setNames
#' @importFrom rlang .data
#' @export

adjustFractions <- function(
  singlets, multiplets, swarm, binary = TRUE, theoretical.max = Inf, ...
){
  medianCellNumber <- sampleType <- estimatedCellNumber <- NULL
  if(!is.matrix(swarm)) {
    fractions <- getData(swarm, "fractions")
    cellspm <- getData(swarm, "cells.per.multiplet")
  } else {
    fractions <- swarm
    cellspm <- NULL
  }
  
  #calculate median cell number per singlet class
  cnc <- cellNumberPerClass(singlets, multiplets) %>%
    {setNames(pull(., medianCellNumber), pull(., class))}
  
  cnc <- cnc[match(colnames(fractions), names(cnc))]
  if(!identical(names(cnc), colnames(fractions))) stop("cnc name mismatch")
  
  #calculate cell number per multiplet
  cnm <- estimateCells(
    singlets, multiplets, theoretical.max, cells.per.multiplet = cellspm
  ) %>%
    filter(sampleType == "Multiplet") %>%
    {setNames(pull(., estimatedCellNumber), pull(., sample))}
  
  cnm <- cnm[match(rownames(fractions), names(cnm))]
  if(!identical(names(cnm), rownames(fractions))) stop("cnm name mismatch")
  
  #adjust fractions
  frac.renorm <- t(t(fractions) / cnc)
  adjusted <- round(frac.renorm * cnm)
  if(binary) adjusted[adjusted > 0] <- 1
  return(adjusted)
}

#' calculateEdgeStats
#'
#' Calculates the score (obs / expected) and p-value for all possible 
#' connections.
#'
#' @name calculateEdgeStats
#' @rdname calculateEdgeStats
#' @param swarm A CIMseqSwarm object.
#' @param singlets A CIMseqSinglets object.
#' @param multiplets A CIMseqMultiplets object.
#' @param theoretical.max integer; See \code{\link{estimateCells}}.
#' @param ... additional arguments to pass on
#' @return CIMseqSwarm connection weights and p-values.
#' @author Jason T. Serviss
#' @examples
#'
#' output <- calculateEdgeStats(
#' CIMseqSwarm_test, CIMseqSinglets_test, CIMseqMultiplets_test
#' )
#'
NULL

#' @rdname calculateEdgeStats
#' @importFrom stats ppois
#' @importFrom dplyr filter mutate
#' @importFrom purrr map_int map2_dbl map2_int
#' @importFrom matrixStats rowSums2 colSums2
#' @importFrom rlang .data
#' @importFrom stats p.adjust
#' @export

calculateEdgeStats <- function(
  swarm, singlets, multiplets, theoretical.max = Inf, ...
){
  adj <- adjustFractions(
    singlets, multiplets, swarm, binary = TRUE, 
    theoretical.max = theoretical.max
  )

  #calcluate weight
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

.calculateP <- function(fractions, edges) {
  from <- to <- weight <- NULL
  # 1. Keep only unique undirected pairs (from < to) before testing & FDR
  weights_unique <- .calculateWeight(fractions) %>%
    dplyr::filter(.data$from < .data$to)
  
  total_connections <- sum(fractions)
  
  # 2. Compute symmetric hypergeometric p-values & FDR once per unique pair
  stats_unique <- weights_unique %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      m = sum(fractions[, .data$from]),
      n = total_connections - .data$m,
      k = sum(fractions[, .data$to]),
      pval = stats::phyper(
        q = .data$weight - 1,
        m = .data$m,
        n = .data$n,
        k = .data$k,
        lower.tail = FALSE
      ),
      # Handle 0-weight edges cleanly (phyper(-1, ...) == 1)
      pval = dplyr::if_else(.data$weight == 0, 1, .data$pval)
    ) %>%
    dplyr::ungroup() %>%
    dplyr::select(-"m", -"n", -"k") %>%
    dplyr::mutate(pval = stats::p.adjust(.data$pval, method = "fdr"))
    
  # 3. Mirror (to, from) rows so downstream joins expecting directed keys still work
  stats_mirrored <- stats_unique %>%
    dplyr::rename(from = "to", to = "from") %>%
    dplyr::select("from", "to", "weight", "pval")
  
  stats <- dplyr::bind_rows(stats_unique, stats_mirrored)
  
  # 4. Add back old columns to conform with plotting
  #calculate expected edges
  class.freq <- colSums2(fractions) #multiplet estimated cell type frequency
  names(class.freq) <- colnames(fractions)
  
  edges <- edges %>%
  nest(data = -from) %>%
  mutate(to.freq = map2(.data$from, .data$data, function(f, d) {
      freq <- class.freq[names(class.freq) != f]
      rel <- freq / sum(freq)
      rel[pull(d, to)]
  })) %>%
  mutate(expected.edges = map2(.data$to.freq, .data$data, ~sum(pull(.y, weight)) * .x)) %>%
  unnest(cols = c("data", "to.freq", "expected.edges"))
  
  #calculate score = observed / expected
  edges <- edges %>%
  mutate(score = .data$weight / .data$expected.edges) %>%
  select(!weight)
  
  full_join(stats, edges, by = c("from", "to"))
}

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

.calculateP.poisson <- function(
  edges, mat, ...
){
  from <- to <- jp <- weight <- expected.edges <- NULL
  #calculate total number of edges
  total.edges <- sum(edges[, "weight"])
  
  #calculate expected edges
  class.freq <- colSums2(mat) #multiplet estimated cell type frequency
  names(class.freq) <- colnames(mat)
  
  allProbs <- expand.grid(
    from = names(class.freq), to = names(class.freq), 
    stringsAsFactors = FALSE
  ) %>%
    filter(from != to) %>%
    mutate(edges = map2_dbl(from, to, function(f, t) {
      abs <- class.freq[names(class.freq) != t]
      rel <- abs / sum(abs)
      as.numeric(rel[f]) * class.freq[t]
    }))
  
  edges <- mutate(edges, expected.edges = map2_dbl(from, to, function(f, t){
    allProbs[allProbs$from == f & allProbs$to == t, "expected"]
  }))
  
  #calculate p-value based on observed (weight) vs. expected (expected.edges)
  edges <- mutate(edges, pval = ppois(
    q = weight, lambda = expected.edges, lower.tail = FALSE
  ))
  
  #calculate score = observed / expected
  edges <- mutate(edges, score = weight / expected.edges)
  edges
}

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
#'    names is returned. If several edges are interogated a list is returned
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

#' calculateCosts
#'
#' Calculates cost outside of pso using R instead of C++. Convience function.
#'
#' @name calculateCosts
#' @rdname calculateCosts
#' @aliases calculateCosts
#' @param singlets A CIMseqSinglets object.
#' @param multiplets A CIMseqMultiplets object.
#' @param swarm A CIMseqSwarm object.
#' @param fractions matrix; containing fractions
#' @param seed integer; seed to set
#' @param ... additional arguments to pass on
#' @return Costs
#' @author Jason T. Serviss
#' @keywords calculateCosts
#' @examples
#'
#' #
#'
NULL

#' @rdname calculateCosts
#' @export

setGeneric("calculateCosts", function(
  singlets, multiplets, swarm, ...
){
  standardGeneric("calculateCosts")
})

#' @rdname calculateCosts
#' @export

setMethod(
  "calculateCosts", c("CIMseqSinglets", "CIMseqMultiplets", "CIMseqSwarm"), 
  function(
    singlets, multiplets, swarm, fractions = NULL, seed = 11, ...
){
  if(is.null(fractions)) fractions <- getData(swarm, "fractions")
  if(is.null(dim(fractions))) fractions <- matrix(fractions, ncol = length(fractions))
  mulCPM <- getData(multiplets, "counts.cpm")
  selectInd <- getData(swarm, "arguments")$features[[1]]
  
  multiplets <- matrix(
    mulCPM[selectInd, ],
    ncol = ncol(mulCPM),
    dimnames = list(NULL, colnames(mulCPM))
  )
  
  #run optimization
  to <- ncol(multiplets)
  
  #setup synthetic multiplets
  sngIdx <- getData(swarm, "singlet.idx")
  sngSubset <- t(appropriateSinglets(singlets, sngIdx, selectInd))
  nSynthMul <- getData(swarm, "arguments")$nSyntheticMultiplets[[1]]
  
  #calculate costs
  opt.out <- future_lapply(
    X = 1:to, future.seed = seed, FUN = function(i) {
      oneMultiplet <- round(multiplets[, i])
      calculateCost(oneMultiplet, sngSubset, as.numeric(fractions[i, ]), nSynthMul)
  })
  names(opt.out) <- colnames(multiplets)
  opt.out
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
