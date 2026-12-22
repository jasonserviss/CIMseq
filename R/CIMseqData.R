#' @include All-classes.R
NULL

#' CIMseqSinglets
#'
#' Subtitle
#'
#' Imports count, count.ercc, dimensionality reduction, and classification data
#' to a CIMseqSinglets object for sequenced singlets.
#'
#' @name CIMseqSinglets
#' @rdname CIMseqSinglets
#' @param counts matrix; Counts matrix with samples as columns and genes as rows.
#' @param counts.ercc matrix; A matrix containing ercc spike-in reads.
#' @param counts.cpm matrix; Normalized counts per million.
#' @param counts.log matrix; Log2 normalized counts per million.
#' @param dim.red matrix; Dimensionality reduced representation of the data.
#' @param classification character; Sample classes.
#' @param norm.to numeric; Total count scale factor used when computing
#'   normalized counts (\code{counts.cpm}) and log-normalized counts
#'   (\code{counts.log}) via \code{t(t(counts) / colSums(counts) * norm.to)}.
#'   Defaults to \code{1e6} (counts per million, recommended for full-length
#'   protocols such as Smart-seq2). For UMI-based droplet data (e.g., 10x
#'   Genomics), a smaller scale factor such as \code{1e4} is recommended so
#'   normalized counts reflect typical cellular UMI depths.
#' @param x CIMseqSinglets; CIMseqSinglets object.
#' @param object CIMseqSinglets; A CIMseqSinglets to show.
#' @param value Replacement value.
#' @param n Data to extract from CIMseqSinglets object.
#' @param .Object Internal object.
#' @param ... additional arguments to pass on
#' @return CIMseqSinglets object.
#' @author Jason T. Serviss
#' @examples
#'
#' #setup test data
#' s <- grepl("^s", colnames(testCounts))
#' ercc <- grepl("^ERCC\\-[0-9]*$", rownames(testCounts))
#' singlets <- testCounts[!ercc, s]
#' singletsERCC <- testCounts[ercc, s]
#' 
#' #dimensionality reduction
#' select <- selectTopMax(singlets, 100)
#' pdist <- pearsonsDist(singlets, select)
#' dim.red <- runTsne(pdist)
#' 
#' #classes
#' classes <- testMeta$cellTypes[match(colnames(singlets), testMeta$sample)]
#' #setup CIMseqSinglets object
#' cObj <- CIMseqSinglets(singlets, singletsERCC, dim.red, classes)
#'
NULL

#' @rdname CIMseqSinglets
#' @export

setGeneric("CIMseqSinglets", function(
  counts, ...
){
  standardGeneric("CIMseqSinglets")
})

#' @rdname CIMseqSinglets
#' @export

setMethod("CIMseqSinglets", "missing", function(
  ...
){
  new(
    "CIMseqSinglets",
    counts = matrix(nrow = 0, ncol = 0),
    counts.log = .norm.log.counts,
    counts.cpm = .norm.counts,
    counts.ercc = matrix(nrow = 0, ncol = 0),
    dim.red = matrix(nrow = 0, ncol = 0),
    classification = character(),
    norm.to = 1e6,
    ...
  )
})

#' @rdname CIMseqSinglets
#' @export

setMethod("CIMseqSinglets", "matrix", function(
  counts, counts.ercc, dim.red, classification, norm.to = 1e6, ...
){
  .inputCheckSinglets(counts, counts.ercc, dim.red, classification)
  new(
    "CIMseqSinglets",
    counts = counts,
    counts.log = .norm.log.counts,
    counts.cpm = .norm.counts,
    counts.ercc = counts.ercc,
    dim.red = dim.red,
    classification = classification,
    norm.to = norm.to,
    ...
  )
})

.inputCheckSinglets <- function(counts, counts.ercc, dim.red, classification) {
  if (!.is_empty_matrix(counts.ercc) && ncol(counts.ercc) != ncol(counts)) {
    message("ncol(counts) != ncol(counts.ercc).")
  }
  if(ncol(counts) != length(classification)) {
    message("length(classification) != ncol(counts)")
  }
  if(!length(unique(classification)) > 1) {
    message("length(unique(classification)) > 1 is not TRUE")
  }
  if(nrow(dim.red) != ncol(counts)) {
    message("nrow(dim.red) != ncol(counts)")
  }
}

.is_empty_matrix <- function(m) {
  length(m) == 0L || (nrow(m) == 1L && ncol(m) == 1L && is.na(m[1L, 1L]))
}

.norm.log.counts <- function(counts, norm.to = 1e6) {
  log2(.norm.counts(counts, norm.to) + 1)
}

.norm.counts <- function(counts, norm.to = 1e6) {
  t(t(counts) / colSums(counts) * norm.to)
}

#' CIMseqMultiplets
#'
#' Subtitle
#'
#' Imports count, count.ercc, and feature data to a CIMseqMultiplets object for 
#' sequenced multiplets.
#'
#' @name CIMseqMultiplets
#' @rdname CIMseqMultiplets
#' @param counts matrix; Counts matrix with samples as columns and genes as rows.
#' @param counts.ercc matrix; A matrix containing ercc spike-in reads.
#' @param counts.cpm matrix; Normalized counts per million.
#' @param counts.log matrix; Log2 normalized counts per million.
#' @param features integer or character; Row indices or gene names specifying
#'   the features/genes used during deconvolution. Character gene names are
#'   matched against \code{rownames(counts)}, and any unmatched names are
#'   dropped with an informational message.
#' @param norm.to numeric; Total count scale factor used when computing
#'   normalized counts (\code{counts.cpm}) and log-normalized counts
#'   (\code{counts.log}) via \code{t(t(counts) / colSums(counts) * norm.to)}.
#'   Defaults to \code{1e6} (counts per million, recommended for full-length
#'   protocols such as Smart-seq2). For UMI-based droplet data (e.g., 10x
#'   Genomics), a smaller scale factor such as \code{1e4} is recommended so
#'   normalized counts reflect typical cellular UMI depths.
#' @param x CIMseqMultiplets; CIMseqMultiplets object.
#' @param object CIMseqMultiplets; A CIMseqMultiplets to show.
#' @param value Replacment value.
#' @param n Data to extract from CIMseqMultiplets object.
#' @param .Object Internal object.
#' @param ... additional arguments to pass on
#' @return CIMseqMultiplets object.
#' @author Jason T. Serviss
#' @examples
#'
#' s <- grepl("^s", colnames(testCounts))
#' ercc <- grepl("^ERCC\\-[0-9]*$", rownames(testCounts))
#' features <- selectTopMax(testCounts[!ercc, s], 2000)
#' cObj <- CIMseqMultiplets(testCounts[!ercc, !s], testCounts[ercc, !s], features)
#'
NULL

#' @rdname CIMseqMultiplets
#' @export

setGeneric("CIMseqMultiplets", function(
  counts, ...
){
  standardGeneric("CIMseqMultiplets")
})

#' @rdname CIMseqMultiplets
#' @export

setMethod("CIMseqMultiplets", "missing", function(
  ...
){
  new(
    "CIMseqMultiplets",
    counts = matrix(nrow = 0, ncol = 0),
    counts.log = .norm.log.counts,
    counts.cpm = .norm.counts,
    counts.ercc = matrix(nrow=0, ncol = 0),
    features = numeric(),
    norm.to = 1e6,
    ...
  )
})

#' @rdname CIMseqMultiplets
#' @export

setMethod("CIMseqMultiplets", "matrix", function(
  counts, counts.ercc, features, norm.to = 1e6, ...
){
  feat_idx <- if(is.character(features)) {
    match(features, rownames(counts))
  } else {
    as.integer(features)
  }
  .inputCheckMultiplets(counts, counts.ercc, feat_idx)
  feat_idx <- feat_idx[!is.na(feat_idx)]

  
  new(
    "CIMseqMultiplets",
    counts = counts,
    counts.log = .norm.log.counts,
    counts.cpm = .norm.counts,
    counts.ercc = counts.ercc,
    features = feat_idx,
    norm.to = norm.to,
    ...
  )
})

.inputCheckMultiplets <- function(counts, counts.ercc, features) {
  if (!.is_empty_matrix(counts.ercc) && ncol(counts.ercc) != ncol(counts)) {
    message("ncol(counts) != ncol(counts.ercc).")
  }
  if (anyNA(features)) {
    message("Dropped ", sum(is.na(features)), " unmatched features.")
  }
}



#' estimateCells
#'
#' Subtitle
#'
#' Uses ERCC data to calculate the fraction of ERCC reads in the samples. In
#' addition, this function utilizes ERCC data to estimate the cell number
#' in each sample.
#'
#' @name estimateCells
#' @rdname estimateCells
#' @param singlets A CIMseqSinglets object.
#' @param multiplets A CIMseqMultiplets object.
#' @param theoretical.max integer; Cuts the estimated cell number at the 
#'  provided value such that all values > than the theoretical.max become equal
#'  to the theoretical.max.
#' @param warning logical; Indicates if a warning should be issued when all ERCC
#'  counts for a sample are equal to 0. If this warning is issued it can be
#'  resolved by setting the ERCC reads for these samples to NA.
#' @param cells.per.multiplet numeric; Expected average number of cells per
#'   multiplet, used to scale multiplet cell-number estimates when ERCC
#'   spike-in controls are absent (\code{counts.ercc} is empty). Typically
#'   determined from droplet loading concentration (e.g., \code{2} for
#'   standard 10x Genomics runs), cell hashing, or microscopy/FACS sorting.
#'   Ignored when ERCC spike-in counts are provided. If \code{NULL} or
#'   \code{NA}, defaults to \code{2}.
#' @param ... additional arguments to pass on
#' @return A data frame including the fraction of ercc reads and cell counts for
#'    each sample.
#' @author Jason T. Serviss
#' @examples
#'
#' output <- estimateCells(CIMseqSinglets_test, CIMseqMultiplets_test)
#'
NULL

#' @export

setGeneric("estimateCells", function(
  singlets, multiplets, ...
){
  standardGeneric("estimateCells")
})

#' @rdname estimateCells
#' @import tibble tibble
#' @importFrom stats median
#' @importFrom rlang .data
#' @export

setMethod("estimateCells", "CIMseqSinglets", function(
  singlets, multiplets, theoretical.max = Inf, warning = TRUE,
  cells.per.multiplet = NULL, ...
){
  frac.ercc <- NULL
  counts <- cbind(
    getData(singlets, "counts"), 
    getData(multiplets, "counts")
  )
  
  ercc_sng <- getData(singlets, "counts.ercc")
  ercc_mul <- getData(multiplets, "counts.ercc")
  
  if (!.is_empty_matrix(ercc_sng) && !.is_empty_matrix(ercc_mul)) {
    counts.ercc <- cbind(ercc_sng, ercc_mul)
    # ERCC provided
    n.sng <- ncol(getData(singlets, "counts"))
    n.mul <- ncol(getData(multiplets, "counts"))
    
    #check if any samples have ERCC that are all 0
    if(warning) .checkEstimateCellsInput(counts.ercc)
    fe <- colSums(counts.ercc) / (colSums(counts.ercc) + colSums(counts))
    ecn <- median(fe[1:n.sng]) / fe
    if(!is.null(theoretical.max)) ecn[ecn > theoretical.max] <- theoretical.max
    
    tibble(
      sample = colnames(counts),
      sampleType = c(rep("Singlet", n.sng), rep("Multiplet", n.mul)),
      frac.ercc = fe,
      estimatedCellNumber = ecn
    )
  } else {
    # No ERCCs — fall back to UMI / total count estimation
    if (is.null(theoretical.max)) theoretical.max <- Inf
    umi_sng <- colSums(getData(singlets, "counts"))
    umi_mul <- colSums(getData(multiplets, "counts"))
    if (is.null(cells.per.multiplet) || is.na(cells.per.multiplet)) {
      message("No ERCC controls found; defaulting cells.per.multiplet = 2.")
      cells.per.multiplet <- 2
    }

    ecn <- pmin(
      c(
        umi_sng / median(umi_sng),
        (umi_mul / median(umi_mul)) * cells.per.multiplet
      ),
      theoretical.max
    )

    tibble::tibble(
      sample = colnames(counts),
      sampleType = rep(c("Singlet", "Multiplet"), c(length(umi_sng), length(umi_mul))),
      frac.ercc = NA_real_,
      estimatedCellNumber = ecn
    )
  }
})

.checkEstimateCellsInput <- function(counts.ercc) {
  all0 <- apply(counts.ercc, 2, function(x) all(x == 0))
  if(any(all0, na.rm = TRUE)) {
    zeroIDs <- colnames(counts.ercc)[which(all0)]
    if(length(zeroIDs) > 5) {
      zeroIDs <- paste0(paste(zeroIDs[1:5], collapse = ", "), ", ...")
    } else {
      zeroIDs <- paste(zeroIDs, collapse = ", ")
    }
    warning(paste0(
      "Results will not be accurate. ", 
      "These samples ERCC reads are all 0's: ", zeroIDs
    ))
  }
}
