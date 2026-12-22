# Reorder NetCDF dimension list so that x and y come before size class
# (The order of following dimensions is not changed)
reorder_dims <- function(dims, xname, yname) {
    dim_names <- sapply(dims, '[[', "name")
    reordered_dims <- c(
        dims[which(dim_names == xname)],
        dims[which(dim_names == yname)],
        dims[which(!dim_names %in% c(xname, yname))]
    )

    return(reordered_dims)
}

add_variable <- function(
    name,
    dims,
    longname,
    units = "",
    xname,
    yname,
    compression
) {
    ncdf4::ncvar_def(
        name,
        units,
        reorder_dims(dims, xname, yname),
        missval = NA_real_,
        longname = longname,
        prec = "double",
        compression = compression
    )
}

#' Write model output arrays to a NetCDF file
#'
#' Saves the output returned by [SizeSpectrum()] with `memory.return = TRUE`
#' as a compressed NetCDF-4 file with one variable per group.
#'
#' @details
#' The file has the dimensions `x`, `y`, `size` (natural-log body mass in grams)
#' and `time` (model years), as well as the number of pelagic / benthic species.
#'
#' \strong{Note} To follow formatting of raster files, the output dimensions in
#' the NetCDF output file have been permuted from the order `[size, x, y, ..., time]`
#' to `[x, y, size, ..., time]` to place `x` and `y` first. For information on
#' the original order and dimensions of the outputs see `?dbpmr::memory_outputs`.
#'
#' By default `x` and `y` are the model grid coordinates. Supply `x` and `y`
#' (and `xname`, `yname`, `xunits`, `yunits`) to label the cells differently,
#' for example with longitude and latitude when the model grid is in metres.
#'
#' Requires the \pkg{ncdf4} package.
#'
#' @param output A `memory_outputs` object from [SizeSpectrum()].
#' @param file Path of the NetCDF file to create (overwritten if it exists).
#' @param x,y Coordinate values for the output cells; default to the model grid
#'   coordinates in `output`.
#' @param xname,yname Names of the two horizontal dimensions.
#' @param xunits,yunits Units of the two horizontal dimensions.
#' @param compression Integer. Compression level (1 - 9) or NA (none).
#'
#' @return Invisibly, `file`.
#' @seealso [SizeSpectrum()]
#' @examples
#' \dontrun{
#' out <- SizeSpectrum(run, grid, pl, pe, be, de, output = "arrays")
#' Write.NetCDF(out, "run.nc")
#' }
#' @export
`Write.NetCDF` <-
    function(
        output,
        file,
        x = output@x,
        y = output@y,
        xname = "x",
        yname = "y",
        xunits = "",
        yunits = "",
        compression = 4
    ) {
        if (!inherits(output, "memory_outputs")) {
            stop("output must come from SizeSpectrum(memory.return=TRUE)")
        }

        dx <- ncdf4::ncdim_def(xname, xunits, as.numeric(x))
        dy <- ncdf4::ncdim_def(yname, yunits, as.numeric(y))
        dm <- ncdf4::ncdim_def(
            "size",
            "ln(g)",
            output@m,
            longname = "natural-log body mass"
        )
        dt <- ncdf4::ncdim_def(
            "time",
            "years",
            output@time,
            longname = "model time"
        )

        d_pel <- ncdf4::ncdim_def("pelagic_species", "", output@pelagic_species)
        d_ben <- ncdf4::ncdim_def("benthic_species", "", output@benthic_species)
        # pelagic_mu_pred contains prey and predator dimensions that are just the pelagic species:
        d_pelprey <- ncdf4::ncdim_def(
            "pelagic_prey_species",
            "",
            output@pelagic_species
        )
        d_pelpred <- ncdf4::ncdim_def(
            "pelagic_pred_species",
            "",
            output@pelagic_species
        )

        # flatten to one named [x, y, size, time] array per NetCDF variable, with its units and description

        vars <- list(
            plankton_u = add_variable(
                "plankton_u",
                list(dm, dx, dy, dt),
                longname = "abundance density per unit natural-log body mass",
                xname = xname,
                yname = yname,
                compression = compression
            ),
            pelagic_u = add_variable(
                "pelagic_u",
                list(dm, dx, dy, d_pel, dt),
                longname = "abundance density per unit natural-log body mass",
                xname = xname,
                yname = yname,
                compression = compression
            ),
            pelagic_mu_values = add_variable(
                "pelagic_mu_values",
                list(dm, dx, dy, d_pel, dt),
                longname = "total mortality rate",
                units = "yr-1",
                xname = xname,
                yname = yname,
                compression = compression
            ),
            pelagic_mu_pred = add_variable(
                "pelagic_mu_pred",
                list(dm, dx, dy, d_pelprey, d_pelpred, dt),
                longname = "predation mortality rate",
                units = "yr-1",
                xname = xname,
                yname = yname,
                compression = compression
            ),
            pelagic_mu_fish = add_variable(
                "pelagic_mu_fish",
                list(dm, dx, dy, d_pel, dt),
                longname = "fishing mortality rate",
                units = "yr-1",
                xname = xname,
                yname = yname,
                compression = compression
            ),
            pelagic_g = add_variable(
                "pelagic_g",
                list(dm, dx, dy, d_pel, dt),
                longname = "growth rate (rate of change of natural-log body mass)",
                units = "yr-1",
                xname = xname,
                yname = yname,
                compression = compression
            ),
            benthic_u = add_variable(
                "benthic_u",
                list(dm, dx, dy, d_ben, dt),
                longname = "abundance density per unit natural-log body mass",
                xname = xname,
                yname = yname,
                compression = compression
            ),
            benthic_mu_values = add_variable(
                "benthic_mu_values",
                list(dm, dx, dy, d_ben, dt),
                longname = "total mortality rate",
                units = "yr-1",
                xname = xname,
                yname = yname,
                compression = compression
            ),
            benthic_mu_pred = add_variable(
                "benthic_mu_pred",
                list(dm, dx, dy, d_ben, dt),
                longname = "predation mortality rate",
                units = "yr-1",
                xname = xname,
                yname = yname,
                compression = compression
            ),
            benthic_mu_fish = add_variable(
                "benthic_mu_fish",
                list(dm, dx, dy, d_ben, dt),
                longname = "fishing mortality rate",
                units = "yr-1",
                xname = xname,
                yname = yname,
                compression = compression
            ),
            benthic_g = add_variable(
                "benthic_g",
                list(dm, dx, dy, d_ben, dt),
                longname = "growth rate (rate of change of natural-log body mass)",
                units = "yr-1",
                xname = xname,
                yname = yname,
                compression = compression
            ),
            detritus_w = add_variable(
                "detritus_w",
                list(dx, dy, dt),
                longname = "detritus_biomass",
                xname = xname,
                yname = yname,
                compression = compression
            ),
            detritus_g = add_variable(
                "detritus_g",
                list(dx, dy, dt),
                longname = "detritus increase rate",
                units = "yr-1",
                xname = xname,
                yname = yname,
                compression = compression
            ),
            detritus_mu = add_variable(
                "detritus_mu",
                list(dx, dy, dt),
                longname = "detritus_decrease_rate",
                units = "yr-1",
                xname = xname,
                yname = yname,
                compression = compression
            ),
            pelagic_catch = add_variable(
                "pelagic_catch",
                list(dm, dx, dy, d_pel, dt),
                longname = "catch rate density per year (fishing mortality x abundance x body mass) per unit natural-log body mass",
                xname = xname,
                yname = yname,
                compression = compression
            ),
            benthic_catch = add_variable(
                "benthic_catch",
                list(dm, dx, dy, d_ben, dt),
                longname = "catch rate density per year (fishing mortality x abundance x body mass) per unit natural-log body mass",
                xname = xname,
                yname = yname,
                compression = compression
            )
        )

        nc <- ncdf4::nc_create(file, vars, force_v4 = TRUE)
        for (nm in names(vars)) {
            dims <- names(dimnames(slot(output, nm)))
            permuted_dims <- c(
                dims[which(dims == "x")],
                dims[which(dims == "y")],
                dims[which(!dims %in% c("x", "y"))]
            )
            permuted_vals <- aperm(slot(output, nm), permuted_dims)
            ncdf4::ncvar_put(nc, vars[[nm]], permuted_vals)
        }

        ncdf4::ncatt_put(nc, 0, "title", "dbpmr model output")
        ncdf4::ncatt_put(
            nc,
            0,
            "source",
            paste("dbpmr", as.character(utils::packageVersion("dbpmr")))
        )

        ncdf4::nc_close(nc)

        return(invisible(file))
    }
