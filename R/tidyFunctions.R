#'@include All-classes.R
NULL

#' namedListToTibble
#'
#' Converts a named list to a long data frame.
#'
#' @name namedListToTibble
#' @rdname namedListToTibble
#' @author Jason T. Serviss
#' @param l List. The list to be converted.
#' @keywords namedListToTibble
#' @examples
#'
#' l <- list(a=LETTERS[1:10], b=letters[1:5])
#' output <- namedListToTibble(l)
#'
#' @export

namedListToTibble <- function(l) {
    if (length(names(l)) != length(l)) {
        stop("The list you submitted might not be named.")
    }
    if (!is.null(names(l[[1]]))) {
        ni <- gsub(".*\\.(.*)$", "\\1", names(unlist(l)))
        n <- rep(names(l), lengths(l))
        tibble::tibble(names = n, inner.names = ni, variables = unname(unlist(l)))
    } else {
        n <- rep(names(l), lengths(l))
        tibble::tibble(names = n, variables = unname(unlist(l)))
    }
}

#' matrix_to_tibble
#'
#' Converts a matrix to a tibble without removing rownames.
#'
#' @name matrix_to_tibble
#' @rdname matrix_to_tibble
#' @author Jason T. Serviss
#' @param data matrix; The matrix to be converted.
#' @param rowname character; Length 1 vector indicating the column name that
#'  row names should have upon tibble conversion.
#' @param drop logical; indicates if rownames should be dropped.
#'  Default = FALSE.
#' @keywords matrix_to_tibble
#' @examples
#'
#' m <- matrix(rnorm(20), ncol = 2, dimnames = list(letters[1:10], LETTERS[1:2]))
#' output <- matrix_to_tibble(m)
#'
#' @export

matrix_to_tibble <- function(data, rowname = "rowname", drop = FALSE) {
  if(!is.matrix(data)) stop("The 'data' argument is not a matrix")
  if(drop) return(tibble::as_tibble(data, .name_repair = "unique_quiet"))
  
  rn <- rownames(data)
  if (is.null(rn)) rn <- seq_len(nrow(data))
  rownames(data) <- NULL

  data |>
    as.data.frame(stringsAsFactors = FALSE) |>
    tibble::add_column({{ rowname }} := rn, .before = 1) |>
    tibble::as_tibble(.name_repair = "unique_quiet")
}

#' normalizeVec
#'
#' Normalizes a vector (x) using x - min(x) / max(x) - min(x).
#'
#' @name normalizeVec
#' @rdname normalizeVec
#' @author Jason T. Serviss
#' @param vec numeric; A numeric vector.
#' @keywords normalizeVec
#' @examples
#'
#' normalizeVec(rnorm(100))
#'
#' @export

normalizeVec <- function(vec) {
  rng <- max(vec) - min(vec)
  if (rng == 0) return(rep(0, length(vec)))
  (vec - min(vec)) / rng
}

#' tidySinglets
#'
#' Tidy CIMseqSinglets objects. Drops all associated counts data.
#'
#' @name tidySinglets
#' @rdname tidySinglets
#' @author Jason T. Serviss
#' @param singlets CIMseqSinglets; A CIMseqSinglets object.
#' @keywords tidySinglets
#' @examples
#'
#' tidySinglets(CIMseqSinglets_test)
#'
#' @export

tidySinglets <- function(singlets) {
  getData(singlets, "dim.red") |>
    matrix_to_tibble("sample") |>
    dplyr::mutate('classification' = getData(singlets, "classification")) |>
    dplyr::rename(
      dplyr::all_of(c(`dim.red dim 1` = "V1", `dim.red dim 2` = "V2"))
    )
}

#' tidySwarm
#'
#' Tidy CIMseqSwarm objects.
#'
#' @name tidySwarm
#' @rdname tidySwarm
#' @author Jason T. Serviss
#' @param swarm CIMseqSwarm; A CIMseqSwarm object.
#' @keywords tidySwarm
#' @examples
#'
#' tidySwarm(CIMseqSwarm_test)
#'
#' @export

tidySwarm <- function(swarm) {
  fractions <- getData(swarm, "fractions")
  names <- colnames(fractions)
  fractions |>
    matrix_to_tibble("sample") |>
    dplyr::mutate('costs' = getData(swarm, "costs")) |>
    dplyr::mutate('convergence' = getData(swarm, "convergence")) |>
    tidyr::nest(fractions = dplyr::all_of(names))
}
