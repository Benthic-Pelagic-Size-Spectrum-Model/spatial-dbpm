#' Run the dynamic size-spectrum simulation
#'
#' Validates the supplied parameter objects, assembles the transfer vectors and
#' calls the underlying C engine to integrate the dynamic benthic-pelagic size
#' spectrum. Output text files are written under the run directory.
#'
#' @param run.in A [run.params] object.
#' @param grid.in A [grid.params] object.
#' @param plankton.in A [plankton.params] object.
#' @param pelagic.in A [pelagic.params] object, or a list of them (one per
#'   pelagic species).
#' @param benthic.in A [benthic.params] object, or a list of them. Optional when
#'   `run.in@no_benthic == 0`.
#' @param detritus.in A [detritus.params] object. Optional when
#'   `run.in@no_benthic == 0`.
#' @param write.files Bool that controls whether output files are written.
#' @param memory.return Bool that controls whether outputs are returned in memory.
#'   Default = TRUE. For large runs, this can be memory intensive. If this is set
#'   to FALSE, then the filenames of outputs will be returned instead of outputs.
#' @param land_mask A vector of Bool values that express whether a cell is land (0)
#'   so no computation will be performed for that cell, or water (1).
#'   Default =1 (assumes a 0D grid with 1 cell), so a real value must be provided
#'   for spatial runs. // Setup cell land mask vector from R inputs. The order of
#'   cell indices matches the current order in C loops - Y changes fastest so
#'   cell indices are e.g (1,1), (1,2), (2,1), (2,2).  This index value is calculated
#'   two ways: In R this index would be calculated `(x_idx - 1) * n_y + y_idx`,
#'   but in C it is calculated `x_idx * n_y + y_idx`.
#' @param larval_conn_matrix A matrix (of size n_cell * n_cell) that contains valid
#'   larval transition probabilities between cells connecting them via reproductive
#'   output redistribution. The matrix should be in the format of rows = source-cells
#'   and columns = sink-cells. !Take care as there is no check of this row/col ordering!
#'   If reproductive output should not be redistributed from cells, just parse a
#'   NULL value (default).
#'
#' @section Larval matrix:
#' Larvae (or eggs; the reproductive output of each species) are produced in one cell
#' but can settle in another. \code{larval_matrix} says where they end up.
#' Redistribution happens each time step, after reproduction is calculated and
#' before adult passive / active movement. It moves newly produced larvae only
#' and does not move already counted biomass (u_values).
#'
#' \strong{Shape.} The matrix must be \eqn{n_{cell} \times n_{cell}}, where
#' \eqn{n_{cell} = n_x \times n_y} is the total number of grid cells, land
#' included. Land cells are removed automatically, so it doesn't matter whether
#' they are NA or 0 values. All other larval transition probabilities must be between
#' (0, 1).
#'
#' \strong{Reading the matrix.} Rows are where larvae are produced ("from" / 'source')
#' and columns are where they settle ("to"). The value in row \code{i}, column
#' \code{j} is the fraction of larvae produced in cell \code{i} that settle in
#' cell \code{j}. Each row must add up to 1 or less. A row total below 1 means
#' the remainder is lost (e.g. exported out of the domain or dying).
#'
#' \strong{Cell ordering (important).} Cells are ordered by working along
#' the y direction first, then moving to the next x (y-fastest). For a grid with
#' \code{n_y = 3}, the order of cells in larval_matrix are:
#' \preformatted{
#'            y = 1  y = 2  y = 3
#'   x = 1      1      2      3
#'   x = 2      4      5      6
#'   x = 3      7      8      9
#' }
#' or
#' \code{
#'   larval_matrix(x, y) = ((1, 1), (1, 2), (1, 3), (2, 1) . . . (3, 3))
#' }
#'
#' In general, the cell at position (\code{ix}, \code{iy}) has number
#' \code{(ix - 1) * n_y + iy}. This is the same order used for
#' \code{land_mask}. It is \emph{not} the order R uses when you flatten a
#' matrix with \code{as.vector()}, which runs down columns first. To get the
#' numbers for your own grid, use
#' \code{matrix(seq_len(n_x * n_y), n_x, n_y, byrow = TRUE)}.
#'
#' \strong{Application} The matrix is applied to the reproductive output of
#' every pelagic species whose reproduction is calculated by the
#' model at each time step. Species with fixed reproduction
#' (\code{rep_method = 0}) or time-series-driven species are not affected.
#'
#' @examples
#' n_x <- 3; n_y <- 2
#' ids <- matrix(seq_len(n_x * n_y), n_x, n_y, byrow = TRUE)  # cell numbers
#' ids
#'
#' # Send all larvae from cell (x = 1, y = 1) to the cell next to it in x,
#' # (x = 2, y = 1); every other cell keeps its larvae where they are.
#' P <- diag(n_x * n_y)
#' P[ids[1, 1], ] <- 0
#' P[ids[1, 1], ids[2, 1]] <- 1
#'
#' @return Depends on `memory.returns` if this argument is TRUE, then this function
#'   will return all run results to memory (the same outputs that are written to results.txt)
#'   files. If this argument is false then a character fector will be returned containing
#'   the filenames of outputs.
#' @seealso [Read.In()], [Setup.Run()]
#' @export
`SizeSpectrum` <-
    function(
        run.in,
        grid.in,
        plankton.in,
        pelagic.in,
        benthic.in,
        detritus.in,
        write.files = TRUE,
        memory.return = FALSE,
        land_mask = 1,
        larval_conn_matrix = NULL
    ) {
        #run.in is an object of class of run.params (2 strings and 6 integers relating to the entire run process)

        #grid.in is an object of class of grid.params (18 floats relating to the grid discretisation)

        #plankton.in is an object of class plankton.params (2 strings and 6 floats)

        #pelagic.in is a concatenated list of objects of class pelagic.params
        #pelagic.params (2 strings, 31 floats and 1 integer)

        #benthic.in is a concatenated list of objects of class benthic.params
        #benthic.params (2 strings, 15 floats and 1 integer)

        #detritus.in is an object of class detritus.params (2 strings and 1 float)

        if (!write.files & !memory.return) {
            stop(
                "Either `write.files` or `memory.return` must be true to enable model outputs."
            )
        }

        tiny <- 1e-7

        #------------------------------#
        # Check systems to be modelled #
        #------------------------------#

        #If benthic system is not to be modelled
        if (
            missing(benthic.in) &&
                missing(detritus.in) &&
                run.in@no_benthic == 0
        ) {
            benthic.in <- 0
            detritus.in <- 0
        } else {
            if (
                (missing(benthic.in) || missing(detritus.in)) &&
                    run.in@no_benthic != 0
            ) {
                stop("No benthic/detritus parameters entered")
            } else {
                if (
                    !(missing(benthic.in) && missing(detritus.in)) &&
                        run.in@no_benthic == 0
                ) {
                    benthic.in <- 0
                    detritus.in <- 0
                    warning(
                        "Benthic/detritus parameters entered. No Benthic or Detrital system will be simulated"
                    )
                }
            }
        }

        #Ensure pelagic and benthic parameter inputs are lists
        pelagic.in <- c(pelagic.in)
        benthic.in <- c(benthic.in)

        #-------------------------------------------#
        # Assign spatial null values if appropriate #
        #-------------------------------------------#

        if (run.in@spatial_dim == 0) {
            grid.in@xmin <- 0
            grid.in@xmax <- 0
            grid.in@xstep <- 1
            grid.in@xoutstep <- 1

            grid.in@ymin <- 0
            grid.in@ymax <- 0
            grid.in@ystep <- 1
            grid.in@youtstep <- 1
        }
        if (run.in@spatial_dim == 1) {
            grid.in@ymin <- 0
            grid.in@ymax <- 0
            grid.in@ystep <- 1
            grid.in@youtstep <- 1
        }

        #--------------------------------------------------------#
        #  Construct vectors and matrices to be passed to C code #
        #--------------------------------------------------------#

        #Run Parameters (Integer vector)

        #Setup run transfer vector
        run.params <- c(
            as.integer(run.in@no_pelagic),
            as.integer(run.in@no_benthic),
            as.integer(run.in@spatial_dim),
            as.integer(run.in@coupled_flag),
            as.integer(run.in@diff_method)
        )

        #Grid Parameters (Float vector)

        #Calculate maximum and minimum grid discretisation
        mmin <- min(plankton.in@mmin)
        mmax <- max(plankton.in@mmax)
        for (i in 1:length(pelagic.in)) {
            mmin <- min(mmin, pelagic.in[[i]]@mmin)
            mmax <- max(mmax, pelagic.in[[i]]@mmax)
        }
        if (run.in@no_benthic != 0) {
            for (i in 1:length(benthic.in)) {
                mmin <- min(mmin, benthic.in[[i]]@mmin)
                mmax <- max(mmax, benthic.in[[i]]@mmax)
            }
        }
        grid.in@mmin <- mmin
        grid.in@mmax <- mmax

        #Setup grid transfer vector
        grid.params <- c(
            grid.in@mmin,
            grid.in@mmax,
            grid.in@mstep,
            grid.in@moutstep,
            grid.in@t1,
            grid.in@tmax,
            grid.in@tstep,
            grid.in@toutmin,
            grid.in@toutmax,
            grid.in@toutstep,
            grid.in@xmin,
            grid.in@xmax,
            grid.in@xstep,
            grid.in@xoutstep,
            grid.in@ymin,
            grid.in@ymax,
            grid.in@ystep,
            grid.in@youtstep
        )

        #Plankton Parameters (Float vector)

        #Setup plankton transfer vector
        pla.params <- c(
            plankton.in@mmin,
            plankton.in@mmax,
            plankton.in@mu_0,
            plankton.in@beta,
            plankton.in@u_0,
            plankton.in@lambda
        )

        #Setup pelagic transfer vector
        pel.params <- NULL
        for (i in 1:length(pelagic.in)) {
            pel.params <- c(
                pel.params,
                pelagic.in[[i]]@mmin,
                pelagic.in[[i]]@mmat,
                pelagic.in[[i]]@mmax,
                pelagic.in[[i]]@A,
                pelagic.in[[i]]@alpha,
                pelagic.in[[i]]@mu_0,
                pelagic.in[[i]]@beta,
                pelagic.in[[i]]@mu_s,
                pelagic.in[[i]]@epsilon,
                pelagic.in[[i]]@u_0,
                pelagic.in[[i]]@lambda,
                pelagic.in[[i]]@K_pla,
                pelagic.in[[i]]@R_pla,
                pelagic.in[[i]]@Ex_pla,
                pelagic.in[[i]]@K_pel,
                pelagic.in[[i]]@R_pel,
                pelagic.in[[i]]@Ex_pel,
                pelagic.in[[i]]@K_ben,
                pelagic.in[[i]]@R_ben,
                pelagic.in[[i]]@Ex_ben,
                pelagic.in[[i]]@pref_pla,
                pelagic.in[[i]]@pref_pel,
                pelagic.in[[i]]@pref_ben,
                pelagic.in[[i]]@q_0,
                pelagic.in[[i]]@sig,
                pelagic.in[[i]]@trunc,
                pelagic.in[[i]]@prey,
                pelagic.in[[i]]@pred,
                pelagic.in[[i]]@comp,
                pelagic.in[[i]]@gamma_prey,
                pelagic.in[[i]]@gamma_pred,
                pelagic.in[[i]]@gamma_comp
            )
        }

        #Benthic & Detritus Parameters (Float vector)

        #Setup benthic transfer vector
        if (run.in@no_benthic != 0) {
            ben.params <- NULL
            for (i in 1:length(benthic.in)) {
                ben.params <- c(
                    ben.params,
                    benthic.in[[i]]@mmin,
                    benthic.in[[i]]@mmat,
                    benthic.in[[i]]@mmax,
                    benthic.in[[i]]@A,
                    benthic.in[[i]]@alpha,
                    benthic.in[[i]]@mu_0,
                    benthic.in[[i]]@beta,
                    benthic.in[[i]]@mu_s,
                    benthic.in[[i]]@epsilon,
                    benthic.in[[i]]@u_0,
                    benthic.in[[i]]@lambda,
                    benthic.in[[i]]@K_det,
                    benthic.in[[i]]@R_det,
                    benthic.in[[i]]@Ex_det,
                    benthic.in[[i]]@pref_det
                )
            }

            #Setup detritus transfer vector
            det.params <- c(detritus.in@w_0)
        }
        if (run.in@no_benthic == 0) {
            ben.params <- 0
            det.params <- 0
        }

        #Filenames (Character vector)

        pla.names <- c(plankton.in@filename)

        pel.names <- NULL
        for (i in 1:length(pelagic.in)) {
            pel.names <- c(pel.names, pelagic.in[[i]]@filename)
        }

        ben.names <- NULL
        det.names <- NULL
        if (run.in@no_benthic != 0) {
            for (i in 1:length(benthic.in)) {
                ben.names <- c(ben.names, benthic.in[[i]]@filename)
            }
            det.names <- c(detritus.in@filename)
        }

        #Setup filenames transfer vector
        names.params <- c(
            run.in@filename,
            pla.names,
            pel.names,
            ben.names,
            det.names
        )

        #Flag parameters (Integer vector)

        pla.flags <- c(
            as.integer(plankton.in@initial_flag),
            as.integer(plankton.in@ts_flag)
        )

        pel.flags <- NULL
        for (i in 1:length(pelagic.in)) {
            pel.flags <- c(
                pel.flags,
                as.integer(pelagic.in[[i]]@rep_method),
                as.integer(pelagic.in[[i]]@initial_flag),
                as.integer(pelagic.in[[i]]@ts_flag),
                as.integer(pelagic.in[[i]]@fishing_flag)
            )
        }

        ben.flags <- NULL
        det.flags <- NULL
        if (run.in@no_benthic != 0) {
            for (i in 1:length(benthic.in)) {
                ben.flags <- c(
                    ben.flags,
                    as.integer(benthic.in[[i]]@rep_method),
                    as.integer(benthic.in[[i]]@initial_flag),
                    as.integer(benthic.in[[i]]@ts_flag),
                    as.integer(benthic.in[[i]]@fishing_flag)
                )
            }
            det.flags <- c(
                as.integer(detritus.in@initial_flag),
                as.integer(detritus.in@ts_flag)
            )
        }

        #Setup flags transfer vector
        flags.params <- c(pla.flags, pel.flags, ben.flags, det.flags)

        #----------------------#
        # Error Checking Steps #
        #----------------------#

        # Check sufficient parameters have been inputed
        if (sum(is.infinite(grid.params)) != 0) {
            stop("Not enough Grid Values Inputed")
        }
        if (sum(is.infinite(pla.params)) != 0) {
            stop("Not enough Plankton Parameter Values Inputed")
        }
        if (sum(is.infinite(pel.params)) != 0) {
            stop("Not enough Pelagic Parameter Values Inputed")
        }
        if (run.in@no_benthic != 0) {
            if (sum(is.infinite(ben.params)) != 0) {
                stop("Not enough Benthic Parameter Values Inputed")
            }
            if (sum(is.infinite(det.params)) != 0) {
                stop("Not enough Detritus Parameter Values Inputed")
            }
        }

        if ((length(pelagic.in)) != run.in@no_pelagic) {
            stop("Incorrect number of Pelagic species Inputed")
        }
        if (run.in@no_benthic != 0) {
            if ((length(benthic.in)) != run.in@no_benthic) {
                stop("Incorrect number of Benthic species Inputed")
            }
        }

        #Check uniqueness of filenames
        if (run.in@no_benthic != 0) {
            if (
                length(unique(c(pla.names, pel.names, ben.names, det.names))) !=
                    (run.in@no_pelagic + run.in@no_benthic + 2)
            ) {
                stop("All Species must have different filenames")
            }
        }
        if (run.in@no_benthic == 0) {
            if (
                length(unique(c(pla.names, pel.names))) !=
                    (run.in@no_pelagic + 1)
            ) {
                stop("All Species must have different filenames")
            }
        }

        #Check initial input files exist
        if (
            (plankton.in@initial_flag == 1 || plankton.in@ts_flag == 1) &&
                !file.exists(paste(
                    run.in@filename,
                    "/Input/",
                    plankton.in@filename,
                    "_ts.txt",
                    sep = ""
                ))
        ) {
            stop("A required Plankton initial/ts file does not exist")
        }

        for (i in 1:length(pelagic.in)) {
            if (
                (pelagic.in[[i]]@initial_flag == 1 ||
                    pelagic.in[[i]]@ts_flag == 1) &&
                    !file.exists(paste(
                        run.in@filename,
                        "/Input/",
                        pelagic.in[[i]]@filename,
                        "_ts.txt",
                        sep = ""
                    ))
            ) {
                stop("A required Pelagic initial/ts file does not exist")
            }
            if (
                pelagic.in[[i]]@fishing_flag == 1 &&
                    !file.exists(paste(
                        run.in@filename,
                        "/Input/",
                        pelagic.in[[i]]@filename,
                        "_fishing_ts.txt",
                        sep = ""
                    ))
            ) {
                stop("A required Pelagic fishing file does not exist")
            }
            if (
                pelagic.in[[i]]@rep_method == 1 &&
                    !file.exists(paste(
                        run.in@filename,
                        "/Input/",
                        pelagic.in[[i]]@filename,
                        "_rep_ts.txt",
                        sep = ""
                    ))
            ) {
                stop("A required Pelagic reproduction file does not exist")
            }
        }
        if (run.in@no_benthic != 0) {
            for (i in 1:length(benthic.in)) {
                if (
                    (benthic.in[[i]]@initial_flag == 1 ||
                        benthic.in[[i]]@ts_flag == 1) &&
                        !file.exists(paste(
                            run.in@filename,
                            "/Input/",
                            benthic.in[[i]]@filename,
                            "_ts.txt",
                            sep = ""
                        ))
                ) {
                    stop("A required Benthic initial/ts file does not exist")
                }
                if (
                    benthic.in[[i]]@fishing_flag == 1 &&
                        !file.exists(paste(
                            run.in@filename,
                            "/Input/",
                            benthic.in[[i]]@filename,
                            "_fishing_ts.txt",
                            sep = ""
                        ))
                ) {
                    stop("A required Benthic fishing file does not exist")
                }
                if (
                    benthic.in[[i]]@rep_method == 1 &&
                        !file.exists(paste(
                            run.in@filename,
                            "/Input/",
                            benthic.in[[i]]@filename,
                            "_rep_ts.txt",
                            sep = ""
                        ))
                ) {
                    stop("A required Benthic reproduction file does not exist")
                }
            }
            if (
                (detritus.in@initial_flag == 1 || detritus.in@ts_flag == 1) &&
                    !file.exists(paste(
                        run.in@filename,
                        "/Input/",
                        detritus.in@filename,
                        "_ts.txt",
                        sep = ""
                    ))
            ) {
                stop("A required Detritus initial/ts file does not exist")
            }
        }

        #Check consistency in input files
        for (i in 1:length(pelagic.in)) {
            if (
                pelagic.in[[i]]@ts_flag == 1 && pelagic.in[[i]]@rep_method == 1
            ) {
                warning(
                    "Cannot specify both time series and reproduction values. Rep values will be ignored"
                )
            }
        }
        if (run.in@no_benthic != 0) {
            for (i in 1:length(benthic.in)) {
                if (
                    benthic.in[[i]]@ts_flag == 1 &&
                        benthic.in[[i]]@rep_method == 1
                ) {
                    warning(
                        "Cannot specify both time series and reproduction values. Rep values will be ignored"
                    )
                }
            }
        }

        #Check Grid Discretisation
        if (grid.in@toutstep < grid.in@tstep) {
            stop("Cannot output results. Time Print increments are too small")
        }
        if (
            grid.in@tmax < grid.in@tstep ||
                grid.in@tmax < grid.in@toutstep ||
                (grid.in@toutmax - grid.in@toutmin) < grid.in@toutstep
        ) {
            stop("Cannot output results. Time Range is too small")
        }
        if (
            abs(
                (grid.in@toutstep / grid.in@tstep) -
                    round(grid.in@toutstep / grid.in@tstep)
            ) >
                tiny
        ) {
            stop(
                "Cannot output results. Time Print increment is not a multiple of Time Step"
            )
        }

        if (grid.in@moutstep < grid.in@mstep) {
            stop("Cannot output results. Mass Print increments are too small")
        }
        if (
            (grid.in@mmax - grid.in@mmin) < grid.in@mstep ||
                (grid.in@mmax - grid.in@mmin) < grid.in@moutstep
        ) {
            stop("Cannot output results. Mass Range is too small")
        }
        if (
            abs(
                (grid.in@moutstep / grid.in@mstep) -
                    round(grid.in@moutstep / grid.in@mstep)
            ) >
                tiny
        ) {
            stop(
                "Cannot output results. Mass Print increment is not a multiple of Mass Step"
            )
        }

        if (run.in@spatial_dim == 1 || run.in@spatial_dim == 2) {
            if (grid.in@xoutstep < grid.in@xstep) {
                stop(
                    "Cannot output results. X-Space Print increments are too small"
                )
            }
            if (
                (grid.in@xmax - grid.in@xmin) < grid.in@xstep ||
                    (grid.in@xmax - grid.in@xmin) < grid.in@xoutstep
            ) {
                stop("Cannot output results. X-Space Range is too small")
            }
            if (
                abs(
                    (grid.in@xoutstep / grid.in@xstep) -
                        round(grid.in@xoutstep / grid.in@xstep)
                ) >
                    tiny
            ) {
                stop(
                    "Cannot output results. X-Space Print increment is not a multiple of X-Space Step"
                )
            }

            if (run.in@spatial_dim == 2) {
                if (grid.in@youtstep < grid.in@ystep) {
                    stop(
                        "Cannot output results. Y-Space Print increments are too small"
                    )
                }
                if (
                    (grid.in@ymax - grid.in@ymin) < grid.in@ystep ||
                        (grid.in@ymax - grid.in@ymin) < grid.in@youtstep
                ) {
                    stop("Cannot output results. Y-Space Range is too small")
                }
                if (
                    abs(
                        (grid.in@youtstep / grid.in@ystep) -
                            round(grid.in@youtstep / grid.in@ystep)
                    ) >
                        tiny
                ) {
                    stop(
                        "Cannot output results. Y-Space Print increment is not a multiple of X-Space Step"
                    )
                }
            }
        }

        # Setup output params (just flags for how outputs should be produced)
        # Currently output_flags is just a memory-return flag, but later can
        # include file writing
        output.params <- as.integer(c(write.files, memory.return))

        # Check that every value handed to the C code is finite. .C() used to reject NA/NaN/Inf
        # itself; .Call() does not, so a NaN parameter would otherwise run to completion and
        # fill the output files with NaN.
        check_finite <- function(v, what, nms = NULL) {
            bad <- which(!is.finite(v))
            if (length(bad) != 0) {
                where <- if (is.null(nms)) {
                    paste("position", paste(bad, collapse = ", "))
                } else {
                    paste(nms[bad], collapse = ", ")
                }
                stop(
                    "Non-finite value (NA, NaN or Inf) in the ",
                    what,
                    " parameters: ",
                    where
                )
            }
        }
        check_finite(grid.params, "grid")
        check_finite(
            pla.params,
            "plankton",
            c("mmin", "mmax", "mu_0", "beta", "u_0", "lambda")
        )
        check_finite(pel.params, "pelagic")
        if (run.in@no_benthic != 0) {
            check_finite(ben.params, "benthic")
            check_finite(det.params, "detritus")
        }
        if (anyNA(run.params)) {
            stop("Missing value (NA) in the run parameters")
        }
        if (anyNA(flags.params)) {
            stop("Missing value (NA) in the species flags")
        }

        mask_check <- all(land_mask %in% c(0, 1))
        if (!mask_check) {
            error("land_mask must only contain values of 0 and 1.")
        }
        land_mask <- as.integer(land_mask)

        if (!is.null(larval_conn_matrix)) {
            ocean_cells <- which(land_mask == 1) # Identify valid ocean cell indices
            stopifnot(
                nrow(larval_conn_matrix) == length(land_mask),
                ncol(larval_conn_matrix) == length(land_mask)
            ) # Ensure that there are the correct dimensions

            ocean_P <- larval_conn_matrix[ocean_cells, ocean_cells]
            stopifnot(
                is.numeric(ocean_P),
                !anyNA(ocean_P),
                all(ocean_P >= 0),
                all(rowSums(ocean_P) <= 1 + 1e-6) # Each source row should have transition probabilities not exceeding 1
            )
            storage.mode(ocean_P) <- "double"

            larval_conn_flat <- as.vector(t(ocean_P)) # convert this matrix into a vector in
            # row-major order so that y varies fastest and
            # to get a P value P[from, to] -> from * n_ocean + to
        } else {
            larval_conn_flat <- NULL
        }

        #-------------#
        # Call C code #
        #-------------#

        results <- .Call(
            dbpmr:::C_SizeSpectrum,
            as.integer(run.params),
            as.double(grid.params),
            as.double(pla.params),
            as.double(pel.params),
            as.double(ben.params),
            as.double(det.params),
            as.character(names.params),
            as.integer(flags.params),
            output.params,
            land_mask,
            larval_conn_flat
        )

        #-----------------------------------------------------------------#
        # Return filenames of files that have been produced by the C code #
        # ! Only performed if memory.return is FALSE                      #
        #-----------------------------------------------------------------#
        if (!memory.return) {
            if (run.in@no_benthic != 0) {
                filenames <- vector(
                    mode = 'character',
                    length = (run.in@no_pelagic + run.in@no_benthic + 3)
                )
            } else {
                filenames <- vector(
                    mode = 'character',
                    length = (run.in@no_pelagic + 2)
                )
            }

            filenames[1] <- paste(getwd(), "/", run.in@filename, sep = "")
            filenames[2] <- plankton.in@filename
            for (i in 1:run.in@no_pelagic) {
                filenames[i + 2] <- pel.names[i]
            }
            if (run.in@no_benthic != 0) {
                for (i in 1:run.in@no_benthic) {
                    filenames[2 + run.in@no_pelagic + i] <- ben.names[i]
                }
                filenames[
                    run.in@no_pelagic + run.in@no_benthic + 3
                ] <- detritus.in@filename
            }

            return(filenames)
        }

        dimnames(results$plankton_u) <- list(
            m = results$m,
            x = results$x,
            y = results$y,
            time = results$time
        )

        pelagic_dimensions <- list(
            m = results$m,
            x = results$x,
            y = results$y,
            species = results$pelagic_species,
            time = results$time
        )
        dimnames(results$pelagic_u) <- pelagic_dimensions
        dimnames(results$pelagic_mu_fish) <- pelagic_dimensions
        dimnames(results$pelagic_g) <- pelagic_dimensions
        dimnames(results$pelagic_mu_pred) <- list(
            m = results$m,
            x = results$x,
            y = results$y,
            prey = results$pelagic_species,
            pred = results$pelagic_species,
            time = results$time
        )
        dimnames(results$pelagic_rep) <- list(
            x = results$x,
            y = results$y,
            species = results$pelagic_species,
            time = results$time
        )

        benthic_dimensions <- list(
            m = results$m,
            x = results$x,
            y = results$y,
            species = results$benthic_species,
            time = results$time
        )
        dimnames(results$benthic_u) <- benthic_dimensions
        dimnames(results$benthic_mu_pred) <- benthic_dimensions
        dimnames(results$benthic_mu_fish) <- benthic_dimensions
        dimnames(results$benthic_g) <- benthic_dimensions
        dimnames(results$benthic_rep) <- list(
            x = results$x,
            y = results$y,
            species = results$benthic_species,
            time = results$time
        )

        detritus_dimensions <- list(
            x = results$x,
            y = results$y,
            time = results$time
        )
        dimnames(results$detritus_w) <- detritus_dimensions
        dimnames(results$detritus_g) <- detritus_dimensions
        dimnames(results$detritus_mu) <- detritus_dimensions

        # Attach fishing catch as additional output
        pelagic_catch <- results$pelagic_mu_fish *
            results$pelagic_u *
            array(exp(results$m), dim = dim(results$pelagic_mu_fish))
        results$pelagic_catch <- pelagic_catch

        benthic_catch <- results$benthic_mu_fish *
            results$benthic_u *
            array(exp(results$m), dim = dim(results$benthic_mu_fish))
        results$benthic_catch <- benthic_catch

        memory_outputs <- new("memory.outputs")
        for (name in names(results)) {
            slot(memory_outputs, name) <- results[[name]]
        }

        return(memory_outputs)
    }
