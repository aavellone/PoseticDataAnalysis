#' @title
#' Computing join (least upper bound).
#'
#' @description
#' The function computes the join (if existing) of a set of elements, in the input poset.
#'
#' @param poset An object of S4 class `POSet`.
#' Argument `poset` must be created by using any function contained in the package
#' aimed at building object of S4 class `POSet`
#' (e.g. [POSet()], [LinearPOSet()], [ProductPOSet()], ...).
#'
#' @param elements A character vector (the names of some poset elements).
#'
#' @return
#' A character string (the name of the join).
#'
#' @examples
#' elems <- c("a", "b", "c", "d")
#'
#' doms <- matrix(c(
#'   "a", "b",
#'   "c", "b",
#'   "a", "d",
#'   "a", "a",
#'   "b", "b",
#'   "c", "c",
#'   "d", "d"
#' ), ncol = 2, byrow = TRUE)
#'
#' pos <- POSet(elements = elems, dom = doms)
#'
#' lub<-POSetJoin(pos, c("a", "c"))
#'
#'
#' @name POSetJoin
#' @export
POSetJoin <- function(poset, elements) {
  if (!methods::is(poset, "POSet")) {
    stop("'poset' must be of class POSet.", call. = FALSE)
  }
  if (!is.character(elements) || length(elements) == 0L) {
    stop("'elements' must be a non-empty character vector.", call. = FALSE)
  }
  if (anyDuplicated(elements)) {
    stop("'elements' contains duplicated values.", call. = FALSE)
  }
  tryCatch({
    return(.Call(C_Join, poset@ptr, elements))
  }, error = function(err) {
    stop(.clean_cpp_error(conditionMessage(err)), call. = FALSE)
  })
}
