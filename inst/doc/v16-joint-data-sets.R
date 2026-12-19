## ----cran-check, include = FALSE----------------------------------------------
# CRAN limits the whole package check to about 10 minutes, so R CMD check
# stops this vignette here, before the package loads, instead of running its
# code. R CMD build, pkgdown, r-universe, and CI checks with NOT_CRAN=true run
# the full vignette, and the installed vignette always shows the full results.
if (nzchar(Sys.getenv("_R_CHECK_PACKAGE_NAME_")) &&
    !identical(Sys.getenv("NOT_CRAN"), "true")) {
  knitr::knit_exit()
}

## ----setup, include = FALSE---------------------------------------------------
library(multiScaleR)
library(terra)

knitr::opts_chunk$set(
  collapse = TRUE,
  comment  = "#>",
  fig.width  = 6.5,
  fig.height = 4.25,
  warning  = FALSE,
  message  = FALSE
)

## ----simulate-----------------------------------------------------------------
# A continuous habitat layer: 200 x 200 cells of 20 m
rs <- sim_rast(dim = 200, resolution = 20, user_seed = 2024)
habitat <- rs[["cont1"]]
names(habitat) <- "habitat"
# sim_rast() returns no coordinate reference system. A projected CRS makes
# the map units meters and lets kernel_scale.raster() match buffers later.
crs(habitat) <- "EPSG:32617"

max_D <- 800        # buffer radius, in meters, for every survey
sigma_true <- 150   # ecological scale of effect, in meters

# The recorders detect calls within 300 m. footprint_sd() turns that disk
# into a standard deviation, and the landscape a recorder sees is smoothed
# at the larger apparent scale sqrt(sigma^2 + footprint^2).
tau_acoustic <- footprint_sd("disk", 300)
sigma_acoustic <- sqrt(sigma_true^2 + tau_acoustic^2)
c(footprint = tau_acoustic, apparent = sigma_acoustic)

# Survey locations at least max_D + 50 m from the raster edge
random_points <- function(n) {
  xy <- data.frame(x = runif(n, 850, 3150), y = runif(n, 850, 3150))
  vect(xy, geom = c("x", "y"), crs = "EPSG:32617")
}

# Habitat smoothed at scale `sigma` around each point, standardized across
# points. kernel_prep() returns it in kernel_dat when given `sigma`.
smoothed_at <- function(pts, sigma) {
  kernel_prep(pts, habitat, max_D = max_D, kernel = "gaussian", sigma = sigma,
              verbose = FALSE)$kernel_dat$habitat
}

set.seed(4)
count_pts    <- random_points(60)
presence_pts <- rbind(count_pts[1:40], random_points(40))  # 40 revisited sites
acoustic_pts <- random_points(40)
count_pts$site    <- paste0("site", 1:60)
presence_pts$site <- c(count_pts$site[1:40], paste0("site", 61:100))

# Unmeasured site effects, shared by both surveys at a revisited site
site_effect <- setNames(rnorm(100, mean = 0, sd = 0.4), paste0("site", 1:100))

# Log expected abundance rises by 0.6 per standard deviation of habitat
count_pts$count <- rpois(60, exp(0.5 + 0.6 * smoothed_at(count_pts, sigma_true) +
                                   site_effect[count_pts$site]))
# Present when at least one individual is there
presence_pts$present <- as.integer(
  rpois(80, exp(-0.3 + 0.6 * smoothed_at(presence_pts, sigma_true) +
                  site_effect[presence_pts$site])) > 0)
# Calls respond to habitat at the recorders' apparent scale
acoustic_pts$calls <- rpois(40, exp(1.5 + 0.6 * smoothed_at(acoustic_pts, sigma_acoustic)))

## ----separate-fits------------------------------------------------------------
prep <- function(pts) {
  kernel_prep(pts, habitat, max_D = max_D, kernel = "gaussian", verbose = FALSE)
}
in_count    <- prep(count_pts)
in_presence <- prep(presence_pts)
in_acoustic <- prep(acoustic_pts)

dat_count    <- data.frame(count = count_pts$count, site = count_pts$site,
                           in_count$kernel_dat)
dat_presence <- data.frame(present = presence_pts$present, site = presence_pts$site,
                           in_presence$kernel_dat)
dat_acoustic <- data.frame(calls = acoustic_pts$calls, in_acoustic$kernel_dat)

fit_count <- multiScale_optim(
  glm(count ~ habitat, family = poisson, data = dat_count),
  in_count, verbose = FALSE)
fit_presence <- multiScale_optim(
  glm(present ~ habitat, family = binomial(link = "cloglog"), data = dat_presence),
  in_presence, verbose = FALSE)
fit_acoustic <- multiScale_optim(
  glm(calls ~ habitat, family = poisson, data = dat_acoustic),
  in_acoustic, verbose = FALSE)

# Sigma and its standard error from each survey, in meters
alone <- list(counts = fit_count, presence = fit_presence, acoustic = fit_acoustic)
data.frame(sigma = sapply(alone, function(f) f$scale_est$Mean),
           SE    = sapply(alone, function(f) f$scale_est$SE),
           n     = sapply(alone, function(f) nobs(f$opt_mod)))

## ----common-------------------------------------------------------------------
common <- multiScale_joint(list(counts = fit_count, presence = fit_presence),
                           scales = "common", verbose = FALSE)
common

## ----common-distance----------------------------------------------------------
kernel_dist(common$fits$counts)   # radius holding 90% of the kernel weight

## ----compare-common-----------------------------------------------------------
separate <- multiScale_joint(list(counts = fit_count, presence = fit_presence),
                             scales = "separate", profile = FALSE, verbose = FALSE)
anova(common, separate)
AIC(common, separate)

## ----cluster------------------------------------------------------------------
common_sites <- multiScale_joint(list(counts = fit_count, presence = fit_presence),
                                 scales = "common", cluster = "site",
                                 profile = FALSE, verbose = FALSE)
common_sites$residual_correlation

## ----jackknife----------------------------------------------------------------
common_jack <- multiScale_joint(list(counts = fit_count, presence = fit_presence),
                                scales = "common", cluster = "site",
                                uncertainty = "jackknife", groups = 10, seed = 1,
                                profile = FALSE, verbose = FALSE)
rbind(hessian   = common_sites$parameters[, c("estimate", "SE", "wald_lower", "wald_upper")],
      jackknife = common_jack$parameters[, c("estimate", "SE", "wald_lower", "wald_upper")])

## ----shared-------------------------------------------------------------------
shared <- multiScale_joint(list(counts = fit_count, presence = fit_presence),
                           scales = "common", share = "habitat", verbose = FALSE)
shared$parameters[, c("parameter", "estimate", "SE", "profile_lower", "profile_upper")]
AIC(common, shared)

## ----common-three-------------------------------------------------------------
three <- list(counts = fit_count, presence = fit_presence, acoustic = fit_acoustic)
common3 <- multiScale_joint(three, scales = "common", profile = FALSE, verbose = FALSE)
coef(common3)    # one scale for all three surveys, in meters

## ----footprint----------------------------------------------------------------
tau <- c(counts = 0, presence = 0, acoustic = footprint_sd("disk", 300))
footprint3 <- multiScale_joint(three, scales = "footprint", footprint = tau,
                               verbose = FALSE)
footprint3$parameters[, c("parameter", "estimate", "SE", "profile_lower", "profile_upper")]
footprint3$scales[, c("data_set", "sigma", "footprint", "profile_lower", "profile_upper")]

## ----footprint-aic------------------------------------------------------------
separate3 <- multiScale_joint(three, scales = "separate", profile = FALSE, verbose = FALSE)
AIC(common3, footprint3, separate3)

## ----footprint-scaled---------------------------------------------------------
scaled3 <- multiScale_joint(three, scales = "footprint_scaled", footprint = tau,
                            verbose = FALSE)
scaled3$parameters[, c("parameter", "estimate", "profile_lower", "profile_upper",
                       "disconnected")]
anova(common3, scaled3)    # tests kappa = 0, the common scale

## ----components---------------------------------------------------------------
counts_joint <- footprint3$fits$counts
counts_joint$scale_est              # the ecological scale and its joint SE
plot_marginal_effects(counts_joint) # expected count across smoothed habitat

## ----map, fig.height = 5------------------------------------------------------
habitat_smooth <- kernel_scale.raster(habitat, multiScaleR = counts_joint,
                                      scale_center = TRUE, match_buffer = TRUE,
                                      verbose = FALSE)
count_map <- predict(counts_joint, newdata = habitat_smooth, type = "response")
plot(count_map, main = "Expected point count")

## ----quick-reference, eval = FALSE--------------------------------------------
# # 1. Fit each data set alone, with the same raster and layer names
# in_a  <- kernel_prep(pts_a, landscape, max_D = 800, kernel = "gaussian")
# in_b  <- kernel_prep(pts_b, landscape, max_D = 800, kernel = "gaussian")
# fit_a <- multiScale_optim(glm(count ~ habitat, family = poisson,
#                               data = data.frame(dat_a, in_a$kernel_dat)), in_a)
# fit_b <- multiScale_optim(glm(present ~ habitat, family = binomial(link = "cloglog"),
#                               data = data.frame(dat_b, in_b$kernel_dat)), in_b)
# fits <- list(counts = fit_a, presence = fit_b)
# 
# # 2. One scale for both, and the comparison with separate scales
# common   <- multiScale_joint(fits, scales = "common")
# separate <- multiScale_joint(fits, scales = "separate", profile = FALSE)
# common                       # joint scale, profile interval, test against separate
# anova(common, separate)      # likelihood-ratio test (little power with 2-3 data sets)
# AIC(common, separate)        # within 2 units: comparable support
# 
# # 3. Surveys that share sites
# common_sites <- multiScale_joint(fits, cluster = "site")
# common_sites$residual_correlation          # clearly positive: use the jackknife
# multiScale_joint(fits, cluster = "site", uncertainty = "jackknife", groups = 10)
# 
# # 4. One habitat coefficient for both (log and cloglog links)
# shared <- multiScale_joint(fits, share = "habitat")
# exp(coef(shared)["beta:habitat"])          # change in abundance per SD of habitat
# 
# # 5. A survey measured over an area
# tau <- c(counts = 0, presence = 0, acoustic = footprint_sd("disk", 300))
# fp  <- multiScale_joint(c(fits, acoustic = list(fit_c)), scales = "footprint",
#                         footprint = tau)
# fp$parameters                 # ecological scale
# fp$scales                     # apparent scale in each data set
# 
# # 6. Plots and maps from a component fit
# plot_marginal_effects(fp$fits$counts)
# smooth <- kernel_scale.raster(landscape, multiScaleR = fp$fits$counts,
#                               scale_center = TRUE, match_buffer = TRUE)
# plot(predict(fp$fits$counts, newdata = smooth, type = "response"))

