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

#### Generate runs ----
# All run tests are performed with the same land_mask that includes land cells,
# to also test that the land_mask functioning is correct
xmax <- 10
ymax <- 7
n_cells <- xmax * ymax
cid <- function(ix, iy, n_y = ymax) (ix - 1) * n_y + iy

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
run_configuration(nm, land_mask, self_conn_matrix, xmax, ymax)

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

## Testing the correct functioning of the larval connectivity matrix setup
test_that("Providing no matrix (NULL) is the same as a matrix that keeps reproduction within each cell.", {
    null_rep <- read.csv("lv_null/fish/summary.txt", skip = 4)
    self_rep <- read.csv("lv_self/fish/summary.txt", skip = 4)
    expect_identical(null_rep$reproduction, self_rep$reproduction)
})

test_that("larval_conn_matrix is doing something", {
    null_rep <- read.csv("lv_null/fish/summary.txt", skip = 4)
    rand_rep <- read.csv("lv_rand/fish/summary.txt", skip = 4)
    expect_false(identical(null_rep$reproduction, rand_rep$reproduction))
})

test_that("
        rand_conn_matrix is being correctly applied to ocean cells 
        (according to matrix algebra - testing indexing)
    ", {
    ocean_cells <- which(land_mask == 1)

    self_rep <- read.csv("lv_self/fish/summary.txt", skip = 4)
    self_initial <- self_rep[self_rep$t == 0, ]$reproduction
    expected_rep <- as.vector(
        t(rand_conn_matrix[ocean_cells, ocean_cells]) %*%
            self_initial[ocean_cells]
    )

    rand_rep <- read.csv("lv_rand/fish/summary.txt", skip = 4)
    rand_initial <- rand_rep[rand_rep$t == 0, ]$reproduction
    rand_ocean <- rand_initial[ocean_cells]
    expect_true(all.equal(expected_rep, rand_ocean, tolerance = 1e-6))
})

test_that("custom_conn_matrix is being correctly applied (full larval shift from (4, 3) to (5, 3)).", {
    self_rep <- read.csv("lv_self/fish/summary.txt", skip = 4)
    self_initial <- self_rep[self_rep$t == 0, ]
    moved_rep <- read.csv("lv_43_53/fish/summary.txt", skip = 4)
    moved_initial <- moved_rep[moved_rep$t == 0, ]

    expect_false(identical(
        self_initial[
            (self_initial$x == 4) & (self_initial$y == 3),
        ]$reproduction,
        moved_initial[
            (moved_initial$x == 4) & (moved_initial$y == 3),
        ]$reproduction
    ))
    expect_equal(
        (self_initial[
            (self_initial$x == 4) & (self_initial$y == 3),
        ]$reproduction +
            self_initial[
                (self_initial$x == 5) & (self_initial$y == 3),
            ]$reproduction),
        moved_initial[
            (moved_initial$x == 5) & (moved_initial$y == 3),
        ]$reproduction,
        tolerance = 1e-6
    )
})

# Testing correct error appearance
test_that("Testing error creation", {
    conn_matrix <- matrix(0, nrow = n_cells, ncol = n_cells)
    diag(conn_matrix) <- 1
    conn_matrix[10, 10] <- 1.5

    expect_error(run_configuration(
        "bound_error",
        land_mask,
        conn_matrix,
        xmax,
        ymax
    ))

    conn_matrix <- matrix(0, nrow = n_cells + 1, ncol = n_cells)
    diag(conn_matrix) <- 1
    expect_error(run_configuration(
        "bound_error",
        land_mask,
        conn_matrix,
        xmax,
        ymax
    ))
})
