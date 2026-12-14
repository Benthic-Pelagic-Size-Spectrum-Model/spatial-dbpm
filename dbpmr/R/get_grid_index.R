#' Get the vector index of a position in a model grid
#'
#' Within the C SizeSpectrum model, the spatial grid is stored as a non-dimensional
#' array of values. These are setup with y values changing fastest. Grid inputs
#' to the model, such as the land_mask, must be in a flat vector form rather than
#' a gridded matrix.
#' This function helps to identify the particular position of a grid cell within
#' the flat array (e.g. land_mask). The formula to return the flat-index in R is
#' (ix - 1) * n_y + iy (or in C the formula is ix * n_y + iy).
#'
#' @param ix integer. Index along the X dimension of the grid. (Care to be taken
#'   if the xmin is 0 rather than 1).
#' @param iy  integer. Index along the Y dimension of the grid. (Care to be taken
#'   if the ymin of the grid is 0 rather than 1).
#' @param n_y  integer. Length of Y dimension.
#'
#' @return integer. Index of the target cell within the flattened grid (y-value fastest).
#' @examples
#'   \dontrun{
#'     # To find the flattened grid index (in R) of the cell (5, 3) in a 10x * 10y grid:
#'     get_grid_index(ix = 5, iy = 3, n_y = 10)
#'   }
#' @export

get_grid_index <- function(ix, iy, n_y) {
    return((ix - 1) * n_y + iy)
}
