# remotes::install_github("Benthic-Pelagic-Size-Spectrum-Model/spatial-dbpm", subdir="dbpmr", ref="main")
setwd("sandbox")

library(dbpmr)
library(tidyverse)

run_configuration <- function(
    config_name,
    land_mask,
    larval_conn_matrix,
    xmax,
    ymax
) {
    # Setup the configuration run
    run <- Setup.Run(config_name, 1, 1, 2, TRUE, 1)
    # Setup the correct grid
    grid <- Setup.Grid(
        run,
        tmax = 1,
        tstep = 1 / 48,
        toutstep = 1 / 48,
        xmin = 1,
        xmax = xmax,
        xstep = 1,
        xoutstep = 1,
        ymin = 1,
        ymax = ymax,
        ystep = 1,
        youtstep = 1
    )
    # Setup the plankton field
    pl <- Setup.Plankton(
        run,
        filename = "plankton",
        initial_flag = TRUE
    )
    plflat <- function(m, t, x, y) 0.02 * exp(-m)
    Setup.ts(pl, run, grid, func = plflat)

    # Pelagic setup and timeseries creation
    pe <- Setup.Pelagic(
        run,
        filename = "fish",
        comp = 0,
        prey = 0,
        pred = 0,
        initial_flag = TRUE
    )
    bump <- function(m, t, x, y) {
        r2 <- (x - 4)^2 + (y - 4)^2
        (0.05 * (1 + 2 * exp(-r2 / 1.5))) * (1 / log(10)) * exp(-m)
    }
    Setup.ts(pe, run, grid, func = bump)

    # Benthos setup and timeseries creation
    be <- Setup.Benthic(run, filename = "benthos", initial_flag = TRUE)
    Setup.ts(be, run, grid, func = function(m, t, x, y) 0.01 * exp(-m))

    # Detritus setup and timeseries creation
    de <- Setup.Detritus(run, filename = "detritus")

    # Run the model. Output files are used here for legacy checks
    x <- SizeSpectrum(
        run,
        grid,
        pl,
        pe,
        be,
        de,
        write.files = TRUE,
        memory.return = FALSE,
        land_mask,
        larval_conn_matrix
    )
}
cid <- function(ix, iy) (ix - 1) * n_y + iy

#### Generate runs ----
# All run tests are performed with the same land_mask that includes land cells,
# to also test that the land_mask functioning is correct
xmax <- 10
ymax <- 7
n_cells <- xmax * ymax

land_mask <- rep(1, n_cells)
land_cells <- sample(1:n_cells, size = n_cells * 0.3, replace = FALSE)
land_mask[land_cells] <- 0

# 1) A run with a NULL larval connectivity matrix
nm <- "lv_null"
run_configuration(nm, land_mask, NULL, xmax, ymax)

# 2) A run with a self-flow only larval connectivity matrix
nm <- "lv_self"
self_conn_matrix <- matrix(0, nrow = n_cells, ncol = n_cells)
diag(self_conn_matrix) <- 1
run_configuration(nm, land_mask, larv_conn_matrix, xmax, ymax)

# 3) A run with a randomly generated larval connectivity matrix
# land cell values in the connectivity matrix are not replaced with 0 so as to
# test that the land cell removal is working correctly (however in real applications)
# land values would likely be 0s or NAs
nm <- "lv_rand"
rand_conn_matrix <- matrix(
    runif((n_cells * n_cells)),
    nrow = n_cells,
    ncol = n_cells
)
rand_conn_matrix <- rand_conn_matrix / rowSums(rand_conn_matrix)
run_configuration(nm, land_mask, rand_conn_matrix, xmax, ymax)

# 4) A run with all self connectivity, except all of cell (4, 3)'s reproductive output
# will be moved to cell (5, 3)
nm <- "lv_43_53"
custom_conn_matrix <- matrix(0, nrow = n_cells, ncol = n_cells)
diag(custom_conn_matrix) <- 1
custom_conn_matrix[cid(4, 3), cid(4, 3)] <- 0
custom_conn_matrix[cid(4, 3), cid(5, 3)] <- 1

run_configuration(nm, land_mask, custom_conn_matrix, xmax, ymax)

## Redistributed larvae (t=0) should equal the baseline larvae (t=0) multiplied by the transition values
baseline_rep <- base_pel_rep[base_pel_rep$t == 0, ]$reproduction
expected_rep <- as.vector(t(larval_conn_matrix) %*% baseline_rep)

obtained_rep <- lvon_pel_rep[lvon_pel_rep$t == 0, ]$reproduction

all.equal(expected_rep, obtained_rep, tolerance = 1e-6)

## TODO: Add tests that ensure the correct errors are created
