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
#' @param swarmsize integer; The number of swarm particles.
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
#' \code{\link{.pso}}. One value per multiplet.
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
  control <- list(maxit = maxiter, s = swarmsize)
  control <- c(control, psoControl)
  if(report) {
    control <- c(control, list(
      trace = 1, REPORT = reportRate, trace.stats = TRUE
    ))
  }
  
  if(is.null(swarm.init)) {
    swarm.init <- analyticalSwarmInit(singlets, multiplets,
      swarmsize = swarmsize, local.prop = local.prop, sd.local = sd.local,
      sd.global = sd.global, features = select.ind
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
  .pso(
    par = fractions, fn = calculateCostBatch, oneMultiplet = oneMultiplet,
    singletSubset = singletSubset, n = n, lower = 0, upper = 1,
    control = control, swarmInit = swarm.init, ...
  )
}

# Reference R implementation mirroring calculateCost() and calculateCostBatch()
# in src/calculateCost.cpp.
#
# Purpose:
#   Evaluates how well a candidate set of cell-type fractions explains a real
#   multiplet's gene expression profile. It compares the observed counts in
#   `oneMultiplet` against `n` simulated `syntheticMultiplets` built from random
#   singlet draws weighted by those candidate fractions.
#
# Why log-sum-exp is used:
#   For outlier genes, the Poisson probability of observing a count given a
#   synthetic multiplet can be smaller than ~1e-308, causing standard linear
#   probabilities (`dpois(..., log = FALSE)`) to underflow to 0. Working in
#   natural log space and applying the log-sum-exp trick prevents underflow
#   while still computing the exact arithmetic mean probability across all
#   synthetic draws for each gene.
.costCalculationR <- function(
    oneMultiplet,
    syntheticMultiplets,
    roundLambda = FALSE
) {
  # Optionally round expected synthetic multiplet rates to match legacy behavior
  # (`roundLambda = TRUE` in calculateCost / calculateCostBatch).
  if (roundLambda) {
    syntheticMultiplets <- round(syntheticMultiplets)
  }
  
  # 1. Compute natural log Poisson probabilities: ln P(X = x_g | lambda_{g,k})
  #    `oneMultiplet` (length nGenes) is recycled down each column of
  #    `syntheticMultiplets` (nGenes x nSyntheticMultiplets).
  #    Result `log_p` is an (nGenes x nSyntheticMultiplets) matrix of ln(p).
  log_p <- dpois(round(oneMultiplet), lambda = syntheticMultiplets, log = TRUE)
  
  # 2. Find the largest (least negative) log-probability for each gene across
  #    all synthetic multiplets. Subtracting `max_lp` before exponentiating
  #    shifts the largest exponent to 0 (exp(0) = 1), preventing underflow.
  max_lp <- matrixStats::rowMaxs(log_p)
  
  # 3. Compute the natural log of the mean probability across synthetic draws:
  #      ln( (1/n) * sum_k(p_k) ) = max_lp + ln( (1/n) * sum_k(exp(log_p_k - max_lp)) )
  #    Note that `rowMeans2()` divides the sum by `n` inside the log, which is
  #    mathematically identical to `log(rowSums2(...)) - log(n)` in C++.
  ln_mean <- max_lp + log(matrixStats::rowMeans2(exp(log_p - max_lp)))
  
  # 4. Convert from natural log (base e) to common log (base 10) to match the
  #    log10 likelihood scale used throughout CIMseq.
  log10_mean <- ln_mean / log(10)
  
  # 5. Edge-case floor: if a gene has observed counts > 0 while ALL synthetic
  #    multiplets have expected rate lambda == 0, every entry in that row of
  #    `log_p` is -Inf (making `max_lp` non-finite and `log_p - max_lp` NaN).
  #    Replace those rows with -323.0052 (approx. log10(1e-323)), matching C++.
  log10_mean[!is.finite(max_lp)] <- -323.0052
  
  # 6. Sum log10 mean probabilities across all genes and negate so that higher
  #    likelihoods correspond to lower costs for PSO minimization.
  -sum(log10_mean)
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

#' Estimate Discrete Cell Counts and Presence/Absence from Deconvolution Fractions
#'
#' Rescales continuous deconvolution fractions by cell-type-specific RNA content
#' and total estimated cells per multiplet to infer integer cell counts or a
#' binary cell-type presence/absence matrix.
#'
#' @details
#' Because different cell types vary in total mRNA content, raw deconvolution
#' fractions reflect transcript proportions rather than cell proportions.
#' \code{adjustFractions} converts transcript fractions into cell counts in
#' three steps:
#' \enumerate{
#'   \item \strong{Cell-size normalization:} Each cell type's fraction is
#'     divided by its relative cellular RNA content (estimated from median ERCC
#'     spike-in fractions via \code{\link{cellNumberPerClass}}, or from median
#'     total UMI counts relative to the global singlet median when
#'     \code{counts.ercc} is empty) and renormalized to sum to 1 per multiplet.
#'   \item \strong{Multiplet scaling:} Renormalized cell fractions are
#'     multiplied by the estimated total number of cells in each multiplet
#'     obtained from \code{\link{estimateCells}}.
#'   \item \strong{Discretization:} When \code{binary = TRUE}, entries
#'     greater than or equal to \code{min.cells} are coded as \code{1L}
#'     (present) and \code{0L} otherwise. When \code{binary = FALSE},
#'     estimated cell counts are rounded to the nearest integer.
#' }
#'
#' @name adjustFractions
#' @rdname adjustFractions
#' @param singlets CIMseqSinglets; A \code{\link{CIMseqSinglets}} object.
#' @param multiplets CIMseqMultiplets; A \code{\link{CIMseqMultiplets}} object.
#' @param swarm CIMseqSwarm or matrix; A \code{\link{CIMseqSwarm}} object or a
#'   numeric matrix of deconvolution fractions (multiplets \eqn{\times} cell types).
#' @param binary logical; If \code{TRUE} (default), returns an integer binary
#'   incidence matrix (\code{0L}/\code{1L}) indicating cell-type presence above
#'   \code{min.cells}. If \code{FALSE}, returns rounded estimated cell counts per
#'   class.
#' @param theoretical.max numeric; Upper bound on estimated cells per multiplet
#'   passed to \code{\link{estimateCells}} (default \code{Inf}).
#' @param min.cells numeric; Threshold specifying the minimum estimated cell
#'   count required to call a cell type present when \code{binary = TRUE}
#'   (default \code{0.5}, equivalent to standard rounding). Lowering this
#'   value (e.g., \code{0.35}) can recover minor partner cell types in noisy
#'   or UMI-based datasets without ERCC spike-in controls.
#' @param ... Additional arguments (currently unused).
#' @return A numeric or integer matrix with dimensions matching the deconvolution
#'   fractions matrix (multiplets as rows, cell types as columns), containing
#'   either binary presence indicators (\code{binary = TRUE}) or rounded
#'   estimated cell counts (\code{binary = FALSE}).
#' @author Jason T. Serviss
#' @seealso \code{\link{estimateCells}}, \code{\link{cellNumberPerClass}},
#'   \code{\link{calculateEdgeStats}}
#' @examples
#' # Binary presence/absence matrix (default)
#' adj_bin <- adjustFractions(
#'   CIMseqSinglets_test, CIMseqMultiplets_test, CIMseqSwarm_test
#' )
#'
#' # Estimated integer cell counts per class
#' adj_counts <- adjustFractions(
#'   CIMseqSinglets_test, CIMseqMultiplets_test, CIMseqSwarm_test,
#'   binary = FALSE
#' )
NULL

#' @rdname adjustFractions
#' @export

adjustFractions <- function(
  singlets, multiplets, swarm, binary = TRUE, theoretical.max = Inf, 
  min.cells = 0.5, ...
){
  medianCellNumber <- sampleType <- estimatedCellNumber <- NULL
  if(!is.matrix(swarm)) {
    fractions <- getData(swarm, "fractions")
    cellspm <- getData(swarm, "cells.per.multiplet")
  } else {
    fractions <- swarm
    cellspm <- NULL
  }
  
  if(.is_empty_matrix(getData(multiplets, "counts.ercc"))) {
    classes <- getData(singlets, "classification")
    sng_umis <- Matrix::colSums(getData(singlets, "counts"))
    med_all <- stats::median(sng_umis)
    if (is.na(med_all) || med_all == 0) med_all <- 1
    cnc <- vapply(colnames(fractions), function(k) {
      m <- stats::median(sng_umis[classes == k], na.rm = TRUE)
      if (is.na(m) || m == 0) 1 else m / med_all
    }, numeric(1))
  } else {
    #calculate median cell number per singlet class
    cnc <- cellNumberPerClass(singlets, multiplets) %>%
      {setNames(pull(., medianCellNumber), pull(., class))}
    
    cnc <- cnc[match(colnames(fractions), names(cnc))]
    if(!identical(names(cnc), colnames(fractions))) stop("cnc name mismatch")
  }
  
  #calculate cell number per multiplet
  cnm <- estimateCells(
    singlets, multiplets, theoretical.max, cells.per.multiplet = cellspm
  ) %>%
    filter(sampleType == "Multiplet") %>%
    {setNames(pull(., estimatedCellNumber), pull(., sample))}
  
  cnm <- cnm[match(rownames(fractions), names(cnm))]
  if(!identical(names(cnm), rownames(fractions))) stop("cnm name mismatch")
  
  # adjust fractions
  frac.renorm <- t(t(fractions) / cnc)
  rs <- rowSums(frac.renorm)
  rs[rs == 0] <- 1
  frac.renorm <- frac.renorm / rs
  
  est_cells <- frac.renorm * cnm
  if (binary) {
    adjusted <- (est_cells >= min.cells) * 1L
  } else {
    adjusted <- round(est_cells)
  }
  return(adjusted)
}

#' calculateCosts
#'
#' Calculates cost outside of PSO using R instead of C++. Convenience function.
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

#' Fast Analytical Deconvolution Using Singlet Class Means
#'
#' Estimates cell-type fractions for each multiplet using class-wise mean
#' expression profiles via Poisson Maximum Likelihood (EM / multiplicative
#' updates) or Non-Negative Least Squares (NNLS), normalized to the simplex.
#'
#' The function models each gene count \eqn{y_g}{y_g} in
#' a multiplet as a Poisson random variable whose expected rate is a weighted
#' average of the singlet class means:
#' \eqn{y_g \sim \mathrm{Poisson}(\mu_g)}{y_g ~ Poisson(mu_g)}, where
#' \eqn{\mu_g = \sum_k M_{gk} w_k}{mu_g = sum_k M_{gk} w_k}. Maximizing this
#' Poisson log-likelihood is equivalent to minimizing the Kullback-Leibler (KL)
#' divergence between the observed multiplet profile \eqn{\mathbf{y}}{y} and
#' the predicted mixture \eqn{\mathbf{M}\mathbf{w}}{M w}. Because a sum of
#' independent Poisson variables is itself Poisson, we can treat each observed
#' transcript \eqn{y_g}{y_g} as the sum of unobserved, cell-type-specific
#' contributions
#' \eqn{Z_{gk} \sim \mathrm{Poisson}(M_{gk} w_k)}{Z_{gk} ~ Poisson(M_{gk} w_k)}
#' and solve for \eqn{\mathbf{w}}{w} via Expectation-Maximization (EM).
#'
#' In each iteration, the E-step (\code{ratio <- y / mu}) computes how much the
#' model under- or over-predicts each gene, attributing a fraction
#' \eqn{\frac{M_{gk} w_k}{\mu_g}}{(M_{gk} w_k) / mu_g} of gene \eqn{g}{g}'s
#' observed reads to cell type \eqn{k}{k}. The M-step
#' (\code{w <- w * crossprod(M_safe, ratio) / col_sums_M}) then updates each
#' cell-type weight in proportion to its total attributed reads across all genes,
#' followed by normalizing \eqn{\mathbf{w}}{w} to sum to 1. Because all terms
#' are non-negative and the EM update monotonically increases the log-likelihood
#' at every step, it converges reliably without needing a step-size parameter
#' while naturally weighting genes by their inverse Poisson variance
#' (\eqn{1/\mu_g}{1 / mu_g}).
#'
#'
#' @param singlets A \code{CIMseqSinglets} object.
#' @param multiplets A \code{CIMseqMultiplets} object.
#' @param features Optional character or integer vector of gene indices/names
#'   to use (defaults to \code{getData(multiplets, "features")}).
#' @param maxit Integer; maximum EM iterations for \code{"poisson"} (default 200).
#' @param tol Numeric; convergence tolerance on fraction changes (default 1e-6).
#'
#' @return A numeric matrix of estimated fractions (multiplets x cell classes),
#'   matching the structure of \code{getData(swarm, "fractions")}.
#' @export

.analyticalDeconv <- function(
  singlets,
  multiplets,
  features = NULL,
  maxit = 200L,
  tol = 1e-6
) {

  # 1. Extract expression matrices and class labels
  
  sng_cpm <- getData(singlets, "counts.cpm")
  mul_cpm <- getData(multiplets, "counts.cpm")
  classes <- getData(singlets, "classification")

  if (is.null(features)) {
    features <- getData(multiplets, "features")
  }
  if (!is.null(features) && length(features) > 0) {
    sng_cpm <- sng_cpm[features, , drop = FALSE]
    mul_cpm <- mul_cpm[features, , drop = FALSE]
  }

  class_levels <- sort(unique(classes))
  n_classes <- length(class_levels)
  n_genes <- nrow(sng_cpm)
  n_mul <- ncol(mul_cpm)

  # 2. Compute class-wise mean expression matrix: M (genes x classes)
  # Builds a genes × classes reference matrix where column k is the mean CPM
  # profile of cell type k. If a class has only 1 singlet (length(idx) == 1L),
  # it extracts that vector directly instead of calling rowMeans.
  
  M <- vapply(class_levels, function(cl) {
    idx <- which(classes == cl)
    if (length(idx) == 1L) {
      as.numeric(sng_cpm[, idx])
    } else {
      Matrix::rowMeans(sng_cpm[, idx, drop = FALSE])
    }
  }, numeric(n_genes))
  colnames(M) <- class_levels
  rownames(M) <- rownames(sng_cpm)

  # Add tiny floor to avoid 0 * Inf issues in Poisson log-likelihood
  M_safe <- pmax(M, 1e-8)

  # 3. Solve for fractions W (multiplets x classes)
  # Pre-allocates the output multiplets × classes fraction matrix, initialized
  # to uniform weights (1 / n_classes). Any empty/zero-count multiplet skipped
  # later automatically retains this uniform fallback.
  
  W <- matrix(1 / n_classes, nrow = n_mul, ncol = n_classes)
  rownames(W) <- colnames(mul_cpm)
  colnames(W) <- class_levels
  
  # Pre-allocate costs
  costs <- rep(NA_real_, n_mul)
  names(costs) <- colnames(mul_cpm)

  # Multiplicative EM updates for Poisson likelihood: Y_j ~ Poisson(M %*% w_j)
  # Equivalent to KL-divergence NMF with fixed basis M and sum(w_j) = 1
  
  # Precomputes total expression per class once outside the loop (used as the
  # normalizing denominator in multiplicative Poisson updates).
  col_sums_M <- colSums(M_safe)

  for (j in seq_len(n_mul)) {
    y <- as.numeric(mul_cpm[, j])
    
    # Extracts multiplet j's CPM vector and skips optimization (leaving
    # uniform 1 / n_classes weights) if all counts are zero (0/0 = NaN in
    # CPM) or sum(y) == 0.
    
    if (any(is.na(y)) || sum(y) == 0) next

    w <- rep(1 / n_classes, n_classes)
    for (iter in seq_len(maxit)) {
      w_old <- w
      # computes expected multiplet expression under current weights W.
      mu <- as.vector(M_safe %*% w)
      # measures observed-to-expected gene ratios
      ratio <- y / pmax(mu, 1e-12)
      # updates each class weight in proportion to how strongly its marker
      # genes explain the observed counts, guaranteed to stay non-negative
      # (w >= 0).
      w <- w * as.vector(crossprod(M_safe, ratio)) / col_sums_M
      # Normalizes w so ∑ₖwₖ = 1, halts early if the largest weight
      # change across classes drops below tol (1e-6), and stores the
      # converged row in W[j, ].
      w <- pmax(w, 0)
      s <- sum(w)
      if (s > 0) w <- w / s

      if (max(abs(w - w_old)) < tol) break
    }
    W[j, ] <- w
    
    #calculate cost
    mu <- pmax(as.vector(M_safe %*% w), 1e-12)
    costs[j] <- sum(mu - y * log(mu) + lgamma(y + 1))
  }
  return(list(fractions = W, costs = costs))
}

#' analyticalSwarmInit
#'
#' Generates per-multiplet initial particle positions for
#' \code{\link{CIMseqSwarm}} using fast analytical deconvolution of singlet
#' class means.
#'
#' @description
#' \code{analyticalSwarmInit} builds a seeded, hybrid initial particle swarm for
#' each multiplet by combining an exact analytical deconvolution estimate, local
#' Gaussian perturbations around it, and broad half-normal exploration particles
#' on the probability simplex.
#'
#' @details
#' First estimates cell-type fractions for each multiplet via
#' \code{\link{.analyticalDeconv}}. For each multiplet, particle 1 is set to the
#' exact analytical estimate, a proportion (\code{local.prop}) of particles are
#' perturbed locally around that estimate, and the remaining particles are
#' drawn globally across the simplex to preserve exploratory search.
#'
#' \strong{Parameter Guidance:}
#' \itemize{
#'   \item \code{local.prop}: Controls the exploration-exploitation balance.
#'     For simple datasets with 3--6 discrete, well-separated cell types, values
#'     of \code{0.50}--\code{0.70} yield rapid convergence. For complex tissues
#'     with 8 or more clusters, continuous trajectories, or closely related
#'     sub-clusters, lower values (\code{0.30}--\code{0.40}, default \code{0.35})
#'     prevent the swarm from getting trapped in suboptimal local minima when
#'     class means blur intra-cluster heterogeneity.
#'   \item \code{sd.local}: Controls the spread of Gaussian perturbations around
#'     the analytical estimate prior to simplex normalization. Use smaller values
#'     (\code{0.03}--\code{0.05}) when singlet clusters are homogeneous, and
#'     larger values (\code{0.08}--\code{0.12}, default \code{0.10}) when
#'     clusters exhibit substantial internal heterogeneity or higher-order
#'     multiplets are present.
#'   \item \code{sd.global}: Controls the scale of half-normal draws for
#'     exploratory particles prior to simplex normalization. Because columns are
#'     normalized to sum to 1, the default (\code{0.25}) is scale-invariant and
#'     rarely requires adjustment.
#' }
#'
#' If warm-started deconvolution yields higher final Poisson costs
#' (\code{getData(swarm, "costs")}) than cold-started runs, decrease
#' \code{local.prop} and increase \code{maxit.stagnate} in
#' \code{\link{CIMseqSwarm}}.
#'
#' @name analyticalSwarmInit
#' @rdname analyticalSwarmInit
#' @aliases analyticalSwarmInit
#' @param singlets CIMseqSinglets; A \code{CIMseqSinglets} object.
#' @param multiplets CIMseqMultiplets; A \code{CIMseqMultiplets} object.
#' @param swarmsize integer; Number of swarm particles per multiplet. Must
#'   match the \code{swarmsize} passed to \code{\link{CIMseqSwarm}}.
#' @param local.prop numeric; Proportion of particles in \code{[0, 1]} seeded
#'   locally around the analytical solution (default \code{0.35}).
#' @param sd.local numeric; Standard deviation of Gaussian jitter applied to
#'   locally seeded particles before simplex normalization (default \code{0.10}).
#' @param sd.global numeric; Standard deviation of half-normal draws for
#'   globally exploratory particles before simplex normalization
#'   (default \code{0.25}).
#' @param seed integer; Random seed set prior to generating jittered particles.
#' @param features Optional character or integer vector of feature indices/names
#'   used for analytical estimation (defaults to \code{getData(multiplets, "features")}).
#' @return A named list of numeric matrices (one per multiplet), each of
#'   dimension \code{n_classes x swarmsize} with columns summing to 1, suitable
#'   for passing to the \code{swarm.init} argument of \code{\link{CIMseqSwarm}}.
#' @seealso \code{\link{.analyticalDeconv}}, \code{\link{CIMseqSwarm}}
#' @examples
#' init_list <- analyticalSwarmInit(
#'   CIMseqSinglets_test, CIMseqMultiplets_test, swarmsize = 20
#' )
#' @export

analyticalSwarmInit <- function(
  singlets, multiplets, swarmsize = 150L, local.prop = 0.35,
  sd.local = 0.1, sd.global = 0.25, seed = 11L, features = NULL
) {
  set.seed(seed)
  if (is.null(features)) {
    features <- getData(multiplets, "features")
  }
  # Computes the closed-form / fast analytical cell-type fraction matrix W
  # (dimensions n_multiplets × n_classes) using the singlet class means.
  W <- .analyticalDeconv(singlets, multiplets, features = features)
  W <- W[[1]]
  
  # Extracts the number of multiplets and cell classes from W.
  n_mul <- nrow(W); n_cls <- ncol(W)
  
  # Calculates how many particles will be concentrated near the analytical
  # estimate (at least 1L so the exact analytical particle always fits).
  n_local <- max(1L, as.integer(round(swarmsize * local.prop)))
  
  #Assigns the remaining particles (swarmsize - n_local) to broad, exploratory
  # positions across the simplex.
  n_global <- swarmsize - n_local
  
  # Pre-allocates the output list (one element per multiplet) and names
  # each element after its multiplet sample ID.
  init_list <- vector("list", n_mul)
  names(init_list) <- rownames(W)
  
  # Loops over each multiplet j and extracts its analytical fraction
  # vector w0 (length n_cls).
  for (j in seq_len(n_mul)) {
    w0 <- W[j, ]
    # Generates n_local - 1 locally perturbed particles by adding
    # Gaussian noise (sd = sd.local) to w0, clamping negative values to 0
    # (pmax(0, ...)), and reshaping into an n_cls × (n_local - 1) matrix.
    local_mat <- matrix(pmax(0, w0 + rnorm(n_cls * (n_local - 1L), 0, sd.local)), n_cls)
    
    # Generates n_global exploratory particles using folded/half-normal
    # draws (abs(rnorm(...)) with sd = sd.global) so PSO still searches
    # distant regions of the simplex in case w0 missed a minor cell type.
    global_mat <- matrix(abs(rnorm(n_cls * n_global, 0, sd.global)), n_cls)
    
    # Combines the exact analytical vector w0 (as particle 1), the locally
    # jittered particles (local_mat), and the global exploratory particles
    # (global_mat) into a single n_cls × swarmsize matrix.
    mat <- cbind(w0, local_mat, global_mat)
    
    # Divides every column with positive sum (pos) by its column sum cs[pos]
    # so all particle weights sum to 1. If any column ever summed to 0 (!pos),
    # it falls back safely to uniform weights (1 / n_cls).
    cs <- colSums(mat); pos <- cs > 0
    mat[, pos] <- sweep(mat[, pos, drop = FALSE], 2, cs[pos], "/")
    if (any(!pos)) mat[, !pos] <- 1 / n_cls
    
    #  Labels the rows with the sorted cell-type names (colnames(W)),
    # stores mat in init_list[[j]], and returns the full list of initialization
    # matrices.
    rownames(mat) <- colnames(W); init_list[[j]] <- mat
  }
  init_list
}
