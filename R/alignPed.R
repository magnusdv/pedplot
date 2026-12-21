#' Align a pedigree
#'
#' Build plot positions for a pedigree. Input data must use the pedsuite column names
#' `id`, `fid`, `mid` and `sex`.
#'
#' @param x A data frame with columns `id`, `fid`, `mid` and `sex`, a `pedtools::ped`
#'   object, or a list of either. Unknown parents are coded as 0, and sex as 1 (male), 2
#'   (female) or 0 (unknown).
#' @param hideFounders Founder IDs to hide from the plot. Both the founder and their
#'   spouse must be monogamous.
#' @param ... For lists of pedigrees, optional arguments `nrow` and `ncol` specify the
#'   grid dimensions, `widths` and `heights` the relative column widths and row heights,
#'   and `gap` the horizontal and vertical spacing between pedigrees.
#'
#' @return An object of class `pedalign`, a list containing the standardised pedigree
#'   (`input`), plotted individuals (`nodes`), parental unions (`matings`), connections
#'   (`edges`) and additional information (`meta`).
#'
#' @examples
#' x = data.frame(id = 1:4, fid = c(0, 0, 1, 1),
#'                mid = c(0, 0, 2, 2), sex = c(1, 2, 1, 2))
#' align = alignPed(x)
#' align$nodes
#'
#' @export
alignPed = function(x = NULL, hideFounders = NULL, ...) {

  if(is.list(x) && !is.data.frame(x) && !inherits(x, "ped"))
    return(.alignPedList(x, hideFounders, ...))

  input = x |> .getInput() |> .checkHidden(hideFounders)
  .alignBlocks(input)
}


# Check pedigree input and return standardised data frame
.getInput = function(x) {
  # Convert to data frame (e.g. from `ped`)
  if(inherits(x, "ped"))
    x = as.data.frame(x, markers = NULL)
  else if(!is.data.frame(x))
    x = as.data.frame(x)

  miss = .mysetdiff(c("id", "fid", "mid", "sex"), names(x))
  if(length(miss))
    stop2("Missing required column: ", miss)

  x$id = as.character(x$id)

  if(!nrow(x))
    stop2("No individuals")
  if(anyNA(x$id) || any(x$id %in% c("", "0")))
    stop2("IDs cannot be missing, empty or zero")
  if(anyNA(x$fid) || anyNA(x$mid))
    stop2("Use 0 for unknown parents")
  if(anyDuplicated.default(x$id))
    stop2("Duplicated ID: ", x$id[duplicated(x$id)])

  x$idx = seq_len(nrow(x))
  x$hidden = FALSE

  x[c("idx", "id", "fid", "mid", "sex", "hidden")]
}
