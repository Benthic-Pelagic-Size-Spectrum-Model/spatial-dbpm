.onAttach <- function(libname, pkgname) {
    packageStartupMessage("dbpmr loaded")
}

# Declare the class structures to be used #

#' Run-level parameters
#'
#' An S4 object holding settings that apply to an entire DBPM run, such as the
#' number of pelagic and benthic species, the spatial dimension and the
#' integration method. Usually created with [Setup.Run()].
#'
#' @aliases run.params
#' @export
setClass(
    "run.params",
    representation(
        filename = "character",
        no_pelagic = "integer",
        no_benthic = "integer",
        spatial_dim = "integer",
        coupled_flag = "logical",
        diff_method = "integer"
    ),
    prototype(
        filename = "SizeSpectrum",
        no_pelagic = as.integer(1),
        no_benthic = as.integer(0),
        spatial_dim = as.integer(0),
        coupled_flag = TRUE,
        diff_method = as.integer(1)
    )
)

#' Grid discretisation parameters
#'
#' An S4 object describing the mass, time and (optional) spatial discretisation
#' of a run. Usually created with [Setup.Grid()].
#'
#' @aliases grid.params
#' @export
setClass(
    "grid.params",
    representation(
        mmin = "numeric",
        mmax = "numeric",
        mstep = "numeric",
        moutstep = "numeric",
        t1 = "numeric",
        tmax = "numeric",
        tstep = "numeric",
        toutmin = "numeric",
        toutmax = "numeric",
        toutstep = "numeric",
        xmin = "numeric",
        xmax = "numeric",
        xstep = "numeric",
        xoutstep = "numeric",
        ymin = "numeric",
        ymax = "numeric",
        ystep = "numeric",
        youtstep = "numeric"
    ),
    prototype(
        mmin = -12 * log(10),
        mmax = 6 * log(10),
        mstep = 0.1 * log(10),
        moutstep = 0.1 * log(10),
        t1 = 0,
        tmax = 1,
        tstep = (1 / 365),
        toutmin = 0,
        toutmax = 1,
        toutstep = (5 / 365),
        xmin = 0,
        xmax = 1000,
        xstep = 50,
        xoutstep = 50,
        ymin = 0,
        ymax = 1000,
        ystep = 50,
        youtstep = 50
    )
)

#' Plankton parameters
#'
#' An S4 object holding the size range and spectrum parameters for the plankton
#' resource. Usually created with [Setup.Plankton()].
#'
#' @aliases plankton.params
#' @export
setClass(
    "plankton.params",
    representation(
        filename = "character",
        speciestype = "character",
        mmin = "numeric",
        mmax = "numeric",
        u_0 = "numeric",
        lambda = "numeric",
        mu_0 = "numeric",
        beta = "numeric",
        initial_flag = "logical",
        ts_flag = "logical"
    ),
    prototype(
        filename = "plankton",
        speciestype = "plankton",
        mmin = -12 * log(10),
        mmax = -3 * log(10),
        u_0 = 0.01,
        lambda = -1,
        mu_0 = 0.2,
        beta = -0.25,
        initial_flag = FALSE,
        ts_flag = FALSE
    )
)

#' Pelagic species parameters
#'
#' An S4 object holding the physiological, feeding-preference, reproduction and
#' fishing parameters for a pelagic predator species. Usually created with
#' [Setup.Pelagic()].
#'
#' @aliases pelagic.params
#' @export
setClass(
    "pelagic.params",
    representation(
        filename = "character",
        speciestype = "character",
        mmin = "numeric",
        mmat = "numeric",
        mmax = "numeric",
        A = "numeric",
        alpha = "numeric",
        mu_0 = "numeric",
        beta = "numeric",
        mu_s = "numeric",
        epsilon = "numeric",
        u_0 = "numeric",
        lambda = "numeric",
        K_pla = "numeric",
        R_pla = "numeric",
        Ex_pla = "numeric",
        K_pel = "numeric",
        R_pel = "numeric",
        Ex_pel = "numeric",
        K_ben = "numeric",
        R_ben = "numeric",
        Ex_ben = "numeric",
        pref_pla = "numeric",
        pref_pel = "numeric",
        pref_ben = "numeric",
        q_0 = "numeric",
        sig = "numeric",
        trunc = "numeric",
        prey = "numeric",
        pred = "numeric",
        comp = "numeric",
        gamma_prey = "numeric",
        gamma_pred = "numeric",
        gamma_comp = "numeric",
        rep_method = "integer",
        initial_flag = "logical",
        ts_flag = "logical",
        fishing_flag = "logical"
    ),
    prototype(
        filename = "pelagic",
        speciestype = "pelagic",
        mmin = -3 * log(10),
        mmat = 2 * log(10),
        mmax = 6 * log(10),
        A = 640,
        alpha = 0.82,
        mu_0 = 0.2,
        beta = -0.25,
        mu_s = 0.1,
        epsilon = 0.1,
        u_0 = 0.01,
        lambda = -1,
        K_pla = 0.2,
        R_pla = 0.2,
        Ex_pla = 0.3,
        K_pel = 0.2,
        R_pel = 0.2,
        Ex_pel = 0.3,
        K_ben = 0.1,
        R_ben = 0.2,
        Ex_ben = 0.4,
        pref_pla = 1,
        pref_pel = 1,
        pref_ben = 1,
        q_0 = 2 * log(10),
        sig = 1 * log(10),
        prey = 0,
        pred = 0,
        comp = 0.1,
        gamma_prey = 0.33,
        gamma_pred = 0.33,
        gamma_comp = 0.75,
        rep_method = as.integer(2),
        initial_flag = FALSE,
        ts_flag = FALSE,
        fishing_flag = FALSE
    )
)

#' Benthic species parameters
#'
#' An S4 object holding the physiological, detritus-feeding, reproduction and
#' fishing parameters for a benthic species. Usually created with
#' [Setup.Benthic()].
#'
#' @aliases benthic.params
#' @export
setClass(
    "benthic.params",
    representation(
        filename = "character",
        speciestype = "character",
        mmin = "numeric",
        mmat = "numeric",
        mmax = "numeric",
        A = "numeric",
        alpha = "numeric",
        mu_0 = "numeric",
        beta = "numeric",
        mu_s = "numeric",
        epsilon = "numeric",
        u_0 = "numeric",
        lambda = "numeric",
        K_det = "numeric",
        R_det = "numeric",
        Ex_det = "numeric",
        pref_det = "numeric",
        rep_method = "integer",
        initial_flag = "logical",
        ts_flag = "logical",
        fishing_flag = "logical"
    ),
    prototype(
        filename = "benthic",
        speciestype = "benthic",
        mmin = -3 * log(10),
        mmat = 0,
        mmax = 4 * log(10),
        A = 64,
        alpha = 0.75,
        mu_0 = 0.2,
        beta = -0.25,
        mu_s = 0.1,
        epsilon = 0.1,
        u_0 = 0.01,
        lambda = -0.75,
        K_det = 0.2,
        R_det = 0.2,
        Ex_det = 0.2,
        pref_det = 1,
        rep_method = as.integer(2),
        initial_flag = FALSE,
        ts_flag = FALSE,
        fishing_flag = FALSE
    )
)

#' Detritus parameters
#'
#' An S4 object holding the parameters of the detritus pool. Usually created
#' with [Setup.Detritus()].
#'
#' @aliases detritus.params
#' @export
setClass(
    "detritus.params",
    representation(
        filename = "character",
        speciestype = "character",
        w_0 = "numeric",
        initial_flag = "logical",
        ts_flag = "logical"
    ),
    prototype(
        filename = "detritus",
        speciestype = "detritus",
        w_0 = 0.6,
        initial_flag = FALSE,
        ts_flag = FALSE
    )
)

#' Plankton results
#'
#' An S4 object holding the plankton size-spectrum output read back from a run.
#' Usually created by [Read.In()].
#'
#' @aliases plankton.results
#' @export
setClass(
    "plankton.results",
    representation(
        uvals = "data.frame",
        finaluvals = "data.frame",
        biomass = "numeric",
        run = "run.params",
        grid = "grid.params",
        species = "plankton.params",
        trange = "numeric",
        mrange = "numeric",
        xrange = "numeric",
        yrange = "numeric"
    )
)

#' Pelagic results
#'
#' An S4 object holding the pelagic species output (densities, growth,
#' mortality, predation, fishing and biomass budgets) read back from a run.
#' Usually created by [Read.In()].
#'
#' @aliases pelagic.results
#' @export
setClass(
    "pelagic.results",
    representation(
        uvals = "data.frame",
        finaluvals = "data.frame",
        growth = "data.frame",
        mortality = "data.frame",
        predation = "data.frame",
        fishing = "data.frame",
        biomass = "numeric",
        plabio = "numeric",
        pelbio = "numeric",
        benbio = "numeric",
        fishbio = "numeric",
        predbio = "numeric",
        eggs = "numeric",
        run = "run.params",
        grid = "grid.params",
        species = "pelagic.params",
        trange = "numeric",
        mrange = "numeric",
        xrange = "numeric",
        yrange = "numeric"
    )
)
#' Benthic results
#'
#' An S4 object holding the benthic species output (densities, growth,
#' mortality, predation, fishing and biomass budgets) read back from a run.
#' Usually created by [Read.In()].
#'
#' @aliases benthic.results
#' @export
setClass(
    "benthic.results",
    representation(
        uvals = "data.frame",
        finaluvals = "data.frame",
        growth = "data.frame",
        mortality = "data.frame",
        predation = "data.frame",
        fishing = "data.frame",
        biomass = "numeric",
        detbio = "numeric",
        fishbio = "numeric",
        predbio = "numeric",
        eggs = "numeric",
        run = "run.params",
        grid = "grid.params",
        species = "benthic.params",
        trange = "numeric",
        mrange = "numeric",
        xrange = "numeric",
        yrange = "numeric"
    )
)
#' Detritus results
#'
#' An S4 object holding the detritus pool output (biomass and detrital
#' in/out fluxes) read back from a run. Usually created by [Read.In()].
#'
#' @aliases detritus.results
#' @export
setClass(
    "detritus.results",
    representation(
        biomass = "numeric",
        detin = "numeric",
        detout = "numeric",
        run = "run.params",
        grid = "grid.params",
        species = "detritus.params",
        trange = "numeric",
        mrange = "numeric",
        xrange = "numeric",
        yrange = "numeric"
    )
)

#' Single-file results
#'
#' An S4 object holding the contents of a single named output file read back
#' from a run. Created by [Read.In()] when a `filename` is supplied.
#'
#' @aliases singlefile.results
#' @export
setClass(
    "singlefile.results",
    representation(
        data = "data.frame",
        filetype = "character",
        speciestype = "character",
        run = "run.params",
        grid = "grid.params",
        trange = "numeric",
        mrange = "numeric",
        xrange = "numeric",
        yrange = "numeric"
    )
)

#' Memory-output results
#'
#' An S4 object holding the contents of memory-returned outputs from a run.
#' Created by [SizeSpectrum()] when memory.return = TRUE.
#' This object holds dimension values such as time, size class (m values), x, y,
#' and the number of benthic and pelagic species.
#' Arrays within the object hold model outputs returned from C.
#' These outputs are stored in the dimension order `[m (size-classes), x, y, ... time]`,
#' where `...` represents extra dimensions such as the number of species for the
#' group.
#'
#' @slot time Model times (years).
#' @slot m Size classes (natural-log body mass in grams).
#' @slot x Spatial grid coordinates.
#' @slot y Spatial grid coordinates.
#' @slot pelagic_species Species indices for each group.
#' @slot benthic_species Species indices for each group.
#'
#' @section Output arrays:
#' \describe{
#'   \item{`plankton_u`}{Plankton abundance density per unit natural-log body
#'     mass. Units: not specified. Dimensions: `[size, x, y, time]`.}
#'   \item{`pelagic_u`}{Pelagic abundance density per unit natural-log body
#'     mass. Units: not specified.
#'     Dimensions: `[size, x, y, pelagic_species, time]`.}
#'   \item{`pelagic_mu_values`}{Pelagic total mortality rate. Units: yr-1.
#'     Dimensions: `[size, x, y, pelagic_species, time]`.}
#'   \item{`pelagic_mu_pred`}{
#'     Pelagic predation mortality rate (Note that `prey` and `predator` dimensions
#'     reflect species in the pelagic group).
#'     Units: yr-1.
#'     Dimensions: `[size, x, y, prey, predator, time]`.}
#'   \item{`pelagic_mu_fish`}{Pelagic fishing mortality rate. Units: yr-1.
#'     Dimensions: `[size, x, y, pelagic_species, time]`.}
#'   \item{`pelagic_g`}{Pelagic growth rate (rate of change of natural-log body
#'     mass). Units: yr-1.
#'     Dimensions: `[size, x, y, pelagic_species, time]`.}
#'   \item{`benthic_u`}{Benthic abundance density per unit natural-log body
#'     mass. Units: not specified.
#'     Dimensions: `[size, x, y, benthic_species, time]`.}
#'   \item{`benthic_mu_values`}{Benthic total mortality rate. Units: yr-1.
#'     Dimensions: `[size, x, y, benthic_species, time]`.}
#'   \item{`benthic_mu_pred`}{Benthic predation mortality rate. Units: yr-1.
#'     Dimensions: `[size, x, y, benthic_species, time]`.}
#'   \item{`benthic_mu_fish`}{Benthic fishing mortality rate. Units: yr-1.
#'     Dimensions: `[size, x, y, benthic_species, time]`.}
#'   \item{`benthic_g`}{Benthic growth rate (rate of change of natural-log body
#'     mass). Units: yr-1.
#'     Dimensions: `[size, x, y, benthic_species, time]`.}
#'   \item{`detritus_w`}{Detritus biomass. Units: not specified.
#'     Dimensions: `[x, y, time]`.}
#'   \item{`detritus_g`}{Detritus increase rate. Units: yr-1.
#'     Dimensions: `[x, y, time]`.}
#'   \item{`detritus_mu`}{Detritus decrease rate. Units: yr-1.
#'     Dimensions: `[x, y, time]`.}
#'   \item{`pelagic_catch`}{Pelagic catch rate density per year (fishing
#'     mortality x abundance x body mass) per unit natural-log body mass.
#'     Units: not specified.
#'     Dimensions: `[size, x, y, pelagic_species, time]`.}
#'   \item{`benthic_catch`}{Benthic catch rate density per year (fishing
#'     mortality x abundance x body mass) per unit natural-log body mass.
#'     Units: not specified.
#'     Dimensions: `[size, x, y, benthic_species, time]`.}
#' }
#'
#' @aliases memory_outputs
#' @export
setClass(
    "memory_outputs",
    representation(
        time = "numeric",
        m = "numeric",
        x = "numeric",
        y = "numeric",
        pelagic_species = "numeric",
        benthic_species = "numeric",
        plankton_u = "array",
        pelagic_u = "array",
        pelagic_mu_values = "array",
        pelagic_mu_pred = "array",
        pelagic_mu_fish = "array",
        pelagic_g = "array",
        benthic_u = "array",
        benthic_mu_values = "array",
        benthic_mu_pred = "array",
        benthic_mu_fish = "array",
        benthic_g = "array",
        detritus_w = "array",
        detritus_g = "array",
        detritus_mu = "array",
        pelagic_catch = "array",
        benthic_catch = "array"
    )
)

#' Single time-step data
#'
#' An S4 object holding the size spectrum at a single time step (or averaged
#' over a time window). Created by [Extract.Time()] and [Average.Time()] and
#' consumed by [Plot.Spectrum()] and [Points.Spectrum()].
#'
#' @aliases timestep.data
#' @export
setClass(
    "timestep.data",
    representation(
        data = "data.frame",
        spatial_dim = "integer",
        trange = "numeric",
        mrange = "numeric",
        yrange = "numeric",
        xrange = "numeric"
    )
)

#Define the method to be used to show these class structure"
setMethod("show", "run.params", function(object) {
    print(
        t(format(data.frame(
            filename = object@filename,
            no_pelagic = object@no_pelagic,
            no_benthic = object@no_benthic,
            spatial_dim = object@spatial_dim,
            coupled_flag = object@coupled_flag,
            diff_method = object@diff_method,
            row.names = "Value"
        ))),
        quote = FALSE,
        print.gap = 4
    )
})

setMethod("show", "grid.params", function(object) {
    print(
        t(format(data.frame(
            mmin = object@mmin,
            mmax = object@mmax,
            mstep = object@mstep,
            moutstep = object@moutstep,
            t1 = object@t1,
            tmax = object@tmax,
            tstep = object@tstep,
            toutmin = object@toutmin,
            toutmax = object@toutmax,
            toutstep = object@toutstep,
            xmin = object@xmin,
            xmax = object@xmax,
            xstep = object@xstep,
            xout = object@xoutstep,
            ymin = object@ymin,
            ymax = object@ymax,
            ystep = object@ystep,
            yout = object@youtstep,
            row.names = "Value"
        ))),
        quote = FALSE,
        print.gap = 4
    )
})

setMethod("show", "plankton.params", function(object) {
    print(
        t(format(data.frame(
            filename = object@filename,
            speciestype = object@speciestype,
            mmin = object@mmin,
            mmax = object@mmax,
            mu_0 = object@mu_0,
            beta = object@beta,
            u_0 = object@u_0,
            lambda = object@lambda,
            initial_flag = object@initial_flag,
            ts_flag = object@ts_flag,
            row.names = "Value"
        ))),
        quote = FALSE,
        print.gap = 4
    )
})

setMethod("show", "pelagic.params", function(object) {
    print(
        t(format(data.frame(
            filename = object@filename,
            speciestype = object@speciestype,
            mmin = object@mmin,
            mmat = object@mmat,
            mmax = object@mmax,
            A = object@A,
            alpha = object@alpha,
            mu_0 = object@mu_0,
            beta = object@beta,
            mu_s = object@mu_s,
            epsilon = object@epsilon,
            u_0 = object@u_0,
            lambda = object@lambda,
            K_pla = object@K_pla,
            R_pla = object@R_pla,
            Ex_pla = object@Ex_pla,
            K_pel = object@K_pel,
            R_pel = object@R_pel,
            Ex_pel = object@Ex_pel,
            K_ben = object@K_ben,
            R_ben = object@R_ben,
            Ex_ben = object@Ex_ben,
            pref_pla = object@pref_pla,
            pref_pel = object@pref_pel,
            pref_ben = object@pref_ben,
            q_0 = object@q_0,
            sig = object@sig,
            trunc = object@trunc,
            prey = object@prey,
            pred = object@pred,
            comp = object@comp,
            gamma_prey = object@gamma_prey,
            gamma_pred = object@gamma_pred,
            gamma_comp = object@gamma_comp,
            rep_method = object@rep_method,
            initial_flag = object@initial_flag,
            ts_flag = object@ts_flag,
            fishing_flag = object@fishing_flag,
            row.names = "Value"
        ))),
        quote = FALSE,
        print.gap = 4
    )
})

setMethod("show", "benthic.params", function(object) {
    print(
        t(format(data.frame(
            filename = object@filename,
            speciestype = object@speciestype,
            mmin = object@mmin,
            mmat = object@mmat,
            mmax = object@mmax,
            A = object@A,
            alpha = object@alpha,
            mu_0 = object@mu_0,
            beta = object@beta,
            mu_s = object@mu_s,
            epsilon = object@epsilon,
            u_0 = object@u_0,
            lambda = object@lambda,
            K_det = object@K_det,
            R_det = object@R_det,
            Ex_det = object@Ex_det,
            pref_det = object@pref_det,
            rep_method = object@rep_method,
            initial_flag = object@initial_flag,
            ts_flag = object@ts_flag,
            fishing_flag = object@fishing_flag,
            row.names = "Value"
        ))),
        quote = FALSE,
        print.gap = 4
    )
})


setMethod("show", "detritus.params", function(object) {
    print(
        t(format(data.frame(
            filename = object@filename,
            speciestype = object@speciestype,
            w_0 = object@w_0,
            initial_flag = object@initial_flag,
            ts_flag = object@ts_flag,
            row.names = "Value"
        ))),
        quote = FALSE,
        print.gap = 4
    )
})
