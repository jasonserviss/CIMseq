#'@include CIMseq-package.R
NULL

#' @rdname CIMseqSinglets
#' @export

setMethod("initialize","CIMseqSinglets", function(
  .Object, ..., counts, counts.log, counts.cpm, counts.ercc, 
  dim.red, classification, norm.to = 1e6
){
  callNextMethod(
    .Object, ..., counts = counts, counts.log = counts.log,
    counts.cpm = counts.cpm, counts.ercc = counts.ercc,
    dim.red = dim.red, classification = classification,
    norm.to = norm.to
  )
})

#' @rdname CIMseqMultiplets
#' @export

setMethod("initialize","CIMseqMultiplets", function(
  .Object, ..., counts, counts.log, counts.cpm, counts.ercc, features,
  norm.to = 1e6
){
  callNextMethod(
    .Object, ..., counts = counts, counts.log = counts.log,
    counts.cpm = counts.cpm, counts.ercc = counts.ercc, features = features,
    norm.to = norm.to
  )
})

#' @rdname CIMseqSwarm
#' @export

setMethod("initialize","CIMseqSwarm", function(
  .Object, ..., fractions, costs, convergence,
  stats, singlet.idx, arguments
){
  callNextMethod(
    .Object, ..., fractions = fractions, costs = costs, 
    convergence = convergence, stats = stats, singlet.idx = singlet.idx, 
    arguments = arguments
  )
})
