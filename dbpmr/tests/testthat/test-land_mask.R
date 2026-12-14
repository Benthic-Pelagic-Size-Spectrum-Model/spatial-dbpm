setwd(tempdir())

run_configuration <- function(
    config_name,
    land_mask,
    xmax,
    ymax,
    ...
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
        land_mask = land_mask,
        ...
    )
    return(x)
}

test_that("A default land_mask works for 0D runs (1 integer)", {
    # Setup the configuration run
    run <- Setup.Run("test_0D", 1, 1, 0, TRUE, 1)
    # Setup the correct grid
    grid <- Setup.Grid(
        run,
        tmax = 1,
        tstep = 1 / 48,
        toutstep = 1 / 48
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
    peflat <- function(m, t, x, y) 0.02 * exp(-m)
    Setup.ts(pe, run, grid, func = peflat)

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
        write.files = FALSE,
        memory.return = TRUE
    )

    expect_false(
        identical(
            0,
            x@pelagic_u[100, 1, 1, 1, 10]
        )
    )
})

# Test the generation of errors for land_mask inputting
test_that("land_mask handling errors", {
    # Setup the configuration run
    run <- Setup.Run("test_2D", 1, 1, 2, TRUE, 1)
    # Setup the correct grid
    n_x <- 10
    n_y <- 7
    grid <- Setup.Grid(
        run,
        tmax = 1,
        tstep = 1 / 48,
        toutstep = 1 / 48,
        xmin = 1,
        xmax = n_x,
        xstep = 1,
        xoutstep = 1,
        ymin = 1,
        ymax = n_y,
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
    peflat <- function(m, t, x, y) 0.02 * exp(-m)
    Setup.ts(pe, run, grid, func = peflat)

    # Benthos setup and timeseries creation
    be <- Setup.Benthic(run, filename = "benthos", initial_flag = TRUE)
    Setup.ts(be, run, grid, func = function(m, t, x, y) 0.01 * exp(-m))

    # Detritus setup and timeseries creation
    de <- Setup.Detritus(run, filename = "detritus")

    # Test incorred land_mask length
    land_mask <- rep(1, n_x * n_y + 1)
    expect_error(invisible(
        SizeSpectrum(
            run,
            grid,
            pl,
            pe,
            be,
            de,
            write.files = FALSE,
            memory.return = TRUE,
            land_mask = land_mask
        )
    ))

    # Test that the default land_mask generates an error if the run is not 0D
    expect_error(invisible(
        SizeSpectrum(
            run,
            grid,
            pl,
            pe,
            be,
            de,
            write.files = FALSE,
            memory.return = TRUE
        )
    ))

    # Test that an error occurs if the land_mask has values other than 0 and 1
    land_mask <- rep(1, n_x * n_y)
    land_mask[20] <- NA
    expect_error(invisible(
        SizeSpectrum(
            run,
            grid,
            pl,
            pe,
            be,
            de,
            write.files = FALSE,
            memory.return = TRUE,
            land_mask = land_mask
        )
    ))

    land_mask <- rep(0.5, n_x * n_y)
    expect_error(invisible(
        SizeSpectrum(
            run,
            grid,
            pl,
            pe,
            be,
            de,
            write.files = FALSE,
            memory.return = TRUE,
            land_mask = land_mask
        )
    ))

    land_mask <- rep(TRUE, n_x * n_y)
    expect_no_error(invisible(
        SizeSpectrum(
            run,
            grid,
            pl,
            pe,
            be,
            de,
            write.files = FALSE,
            memory.return = TRUE,
            land_mask = land_mask
        )
    ))
})

test_that("Land_mask results in NA values in the correct place", {
    # Setup the configuration run
    run <- Setup.Run("test_placement", 1, 1, 2, TRUE, 1)
    # Setup the correct grid
    n_x <- 10
    n_y <- 7
    grid <- Setup.Grid(
        run,
        tmax = 1,
        tstep = 1 / 48,
        toutstep = 1 / 48,
        xmin = 1,
        xmax = n_x,
        xstep = 1,
        xoutstep = 1,
        ymin = 1,
        ymax = n_y,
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
    peflat <- function(m, t, x, y) 0.02 * exp(-m)
    Setup.ts(pe, run, grid, func = peflat)

    # Benthos setup and timeseries creation
    be <- Setup.Benthic(run, filename = "benthos", initial_flag = TRUE)
    Setup.ts(be, run, grid, func = function(m, t, x, y) 0.01 * exp(-m))

    # Detritus setup and timeseries creation
    de <- Setup.Detritus(run, filename = "detritus")

    land_cells <- list(
        ix = c(1, 1, 10, 10, 7), # Land cells on the corners and a middle cell
        iy = c(1, 7, 1, 7, 4)
    )
    land_cells_idx <- mapply(
        function(ix, iy) get_grid_index(ix, iy, n_y = 7),
        ix = land_cells[["ix"]],
        iy = land_cells[["iy"]]
    )
    land_mask <- rep(1, n_x * n_y)
    land_mask[land_cells_idx] <- 0

    mem_results <- invisible(SizeSpectrum(
        run,
        grid,
        pl,
        pe,
        be,
        de,
        write.files = TRUE,
        memory.return = TRUE,
        land_mask = land_mask
    ))
    file_results <- read.csv(
        "test_placement/fish/summary.txt",
        skip = 4
    )

    for (i in 1:5) {
        expect_equal(
            as.numeric(NA),
            mem_results@plankton_u[1, , , 1][
                land_cells[["ix"]][i],
                land_cells[["iy"]][i]
            ]
        )
        expect_equal(
            as.numeric(NA),
            file_results[
                (file_results$t == 1) &
                    (file_results$x == land_cells[["ix"]][i]) &
                    (file_results$y == land_cells[["iy"]][i]),
            ]$plankton
        )
    }
})

test_that("A land_mask does not affect cell values if movement is off", {
    # Setup the correct grid
    n_x <- 10
    n_y <- 7

    land_cells <- list(
        ix = c(5, 5, 5, 5, 5, 5, 5), # A land-wall at x = 5
        iy = c(1, 2, 3, 4, 5, 6, 7)
    )
    land_cells_idx <- mapply(
        function(ix, iy) get_grid_index(ix, iy, n_y = n_y),
        ix = land_cells[["ix"]],
        iy = land_cells[["iy"]]
    )
    land_mask <- rep(1, n_x * n_y)
    land_mask[land_cells_idx] <- 0

    wall_results <- run_configuration(
        "wall",
        land_mask,
        n_x,
        n_y,
        write.files = FALSE,
        memory.return = TRUE
    )
    open_results <- run_configuration(
        "open",
        rep(1, n_x * n_y),
        n_x,
        n_y,
        write.files = FALSE,
        memory.return = TRUE
    )

    cells <- list(
        x = sample(1:n_x, 5, replace = FALSE),
        y = sample(1:n_y, 5, replace = FALSE)
    )
    for (i in 1:5) {
        if (cells$x[i] == 5) {
            # A cell in the wall
            expect_equal(
                as.numeric(NA),
                wall_results@plankton_u[1, , , 1][cells$x[i], cells$y[i]]
            )
            expect_false(identical(
                wall_results@plankton_u[1, , , 1][cells$x[i], cells$y[i]],
                open_results@plankton_u[1, , , 1][cells$x[i], cells$y[i]]
            ))
            next
        }
        expect_identical(
            wall_results@plankton_u[1, , , 1][cells$x[i], cells$y[i]],
            open_results@plankton_u[1, , , 1][cells$x[i], cells$y[i]]
        )
    }
})

test_that("A land_mask wall will block movement", {
    run <- Setup.Run("test_wall_move", 1, 1, 2, TRUE, 1)
    # Setup the correct grid
    n_x <- 10
    n_y <- 7
    grid <- Setup.Grid(
        run,
        tmax = 1,
        tstep = 1 / 48,
        toutstep = 1 / 48,
        xmin = 1,
        xmax = n_x,
        xstep = 1,
        xoutstep = 1,
        ymin = 1,
        ymax = n_y,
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
        comp = 0.2,
        prey = 0.2,
        pred = 0.2,
        initial_flag = TRUE
    )
    peflat <- function(m, t, x, y) {
        if (x < 5) {
            return(0)
        }
        return(0.02 * exp(-m))
    }
    Setup.ts(pe, run, grid, func = peflat)

    # Benthos setup and timeseries creation
    be <- Setup.Benthic(run, filename = "benthos", initial_flag = TRUE)
    Setup.ts(be, run, grid, func = function(m, t, x, y) 0.01 * exp(-m))

    # Detritus setup and timeseries creation
    de <- Setup.Detritus(run, filename = "detritus")

    land_cells <- list(
        ix = c(5, 5, 5, 5, 5, 5, 5), # Land cells in a wall at x=5
        iy = c(1, 2, 3, 4, 5, 6, 7)
    )
    land_cells_idx <- mapply(
        function(ix, iy) get_grid_index(ix, iy, n_y = 7),
        ix = land_cells[["ix"]],
        iy = land_cells[["iy"]]
    )
    land_mask <- rep(1, n_x * n_y)
    land_mask[land_cells_idx] <- 0

    results <- invisible(SizeSpectrum(
        run,
        grid,
        pl,
        pe,
        be,
        de,
        write.files = FALSE,
        memory.return = TRUE,
        land_mask = land_mask
    ))
    wall_left_side <- results@pelagic_u[130, , , 1, 1][1:4, ]
    wall_right_side <- results@pelagic_u[130, , , 1, 1][6:10, ]
    expect_true(
        all(wall_left_side == 0)
    )
    expect_false(
        any(wall_right_side == 0)
    )
})

# Test that if a corner cell is isolated and set to 0 initially, then it will
# be modelled independently of other surrounding cells
test_that("A corner cell surrounded by land is not affected by movement", {
    run <- Setup.Run("test_corner_move", 1, 1, 2, TRUE, 1)
    # Setup the correct grid
    n_x <- 10
    n_y <- 7
    grid <- Setup.Grid(
        run,
        tmax = 1,
        tstep = 1 / 48,
        toutstep = 1 / 48,
        xmin = 1,
        xmax = n_x,
        xstep = 1,
        xoutstep = 1,
        ymin = 1,
        ymax = n_y,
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
        comp = 0.2,
        prey = 0.2,
        pred = 0.2,
        initial_flag = TRUE
    )
    peflat <- function(m, t, x, y) {
        if ((x == 1) & (y == 1)) {
            return(0)
        }
        return(0.02 * exp(-m))
    }
    Setup.ts(pe, run, grid, func = peflat)

    # Benthos setup and timeseries creation
    be <- Setup.Benthic(run, filename = "benthos", initial_flag = TRUE)
    Setup.ts(be, run, grid, func = function(m, t, x, y) 0.01 * exp(-m))

    # Detritus setup and timeseries creation
    de <- Setup.Detritus(run, filename = "detritus")

    land_cells <- list(
        ix = c(2, 2, 1), # Land cells in a wall at x=5
        iy = c(1, 2, 2)
    )
    land_cells_idx <- mapply(
        function(ix, iy) get_grid_index(ix, iy, n_y = 7),
        ix = land_cells[["ix"]],
        iy = land_cells[["iy"]]
    )
    land_mask <- rep(1, n_x * n_y)
    land_mask[land_cells_idx] <- 0

    mask_results <- invisible(SizeSpectrum(
        run,
        grid,
        pl,
        pe,
        be,
        de,
        write.files = FALSE,
        memory.return = TRUE,
        land_mask = land_mask
    ))
    open_results <- invisible(SizeSpectrum(
        run,
        grid,
        pl,
        pe,
        be,
        de,
        write.files = FALSE,
        memory.return = TRUE,
        land_mask = rep(1, n_x * n_y)
    ))
    corner_masked <- mask_results@pelagic_u[130, , , 1, 10][1, 1]
    corner_open <- open_results@pelagic_u[130, , , 1, 10][1, 1]

    expect_false(identical(corner_masked, corner_open))
})
