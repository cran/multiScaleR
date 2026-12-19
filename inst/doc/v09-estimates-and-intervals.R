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
library(ggplot2)

knitr::opts_chunk$set(
  collapse = TRUE,
  comment  = "#>",
  fig.width  = 6.5,
  fig.height = 4.25,
  warning  = FALSE,
  message  = FALSE
)

## ----fit-profile--------------------------------------------------------------
data("landscape_counts")
data("surv_pts")
pts <- vect(surv_pts)
land_rast <- rast(system.file("extdata", "landscape.tif",
                              package = "multiScaleR"))

# bin = TRUE stores the distance-binned summaries the analytic backend needs
inputs <- kernel_prep(pts = pts, raster_stack = land_rast, max_D = 1700,
                      kernel = "gaussian", bin = TRUE, verbose = FALSE)

df    <- data.frame(landscape_counts, inputs$kernel_dat)
start <- glm(counts ~ site + land1 + land2, family = poisson(), data = df)

# Estimate scales and coefficients in one likelihood
fit <- multiScale_optim(start, inputs, backend = "profile_glm",
                        n_cores = 1, verbose = FALSE)

fit$scale_est                                         # sigma and SE, in meters
diagnostics(fit)$profile_glm$uncertainty_available    # TRUE: joint intervals exist

## ----two-intervals------------------------------------------------------------
# Holds the estimated scales fixed
cond  <- predict(fit, interval = "confidence", uncertainty = "conditional")

# Lets scales and coefficients vary together
joint <- predict(fit, interval = "confidence", uncertainty = "joint")

compare <- data.frame(
  expected    = cond$fit,
  cond_lower  = cond$lower,  cond_upper  = cond$upper,
  joint_lower = joint$lower, joint_upper = joint$upper
)
round(head(compare, 5), 2)

## ----two-intervals-plot, fig.cap = "***Expected counts at ten survey points with conditional (black) and joint (blue) 95% confidence intervals.***"----
# Ten survey points spread across the range of expected counts
keep <- order(compare$expected)[seq(5, 95, by = 10)]
long <- data.frame(
  point    = factor(rep(seq_along(keep), 2)),
  expected = rep(compare$expected[keep], 2),
  lower    = c(compare$cond_lower[keep], compare$joint_lower[keep]),
  upper    = c(compare$cond_upper[keep], compare$joint_upper[keep]),
  interval = rep(c("Conditional", "Joint"), each = length(keep))
)

ggplot(long, aes(x = point, y = expected, ymin = lower, ymax = upper,
                 color = interval)) +
  geom_pointrange(position = position_dodge(width = 0.5)) +
  scale_color_manual(values = c(Conditional = "black", Joint = "#2166AC")) +
  labs(x = "Survey point (ordered by expected count)",
       y = "Expected count", color = "Interval") +
  theme_classic()

## ----width-ratio--------------------------------------------------------------
# How much wider is the joint interval at each of the 100 survey points?
ratio <- (joint$upper - joint$lower) / (cond$upper - cond$lower)
round(quantile(ratio, c(0, 0.5, 1)), 2)

## ----scale-inference, eval = requireNamespace("MASS", quietly = TRUE)---------
# One landscape layer, so the model has a single scale of effect
inputs2 <- kernel_prep(pts = pts, raster_stack = land_rast["land2"],
                       max_D = 1700, kernel = "gaussian", bin = TRUE,
                       verbose = FALSE)
df2    <- data.frame(landscape_counts, inputs2$kernel_dat)
start2 <- MASS::glm.nb(counts ~ site + land2, data = df2)

# Estimate sigma, the coefficients, and the negative binomial theta together
fit_nb <- multiScale_optim(start2, inputs2, backend = "joint_nb2",
                           n_cores = 1, verbose = FALSE)

# Refit the model at 21 sigma values between the search limits
scan <- scale_inference(fit_nb, grid_points = 21)
scan$diagnostics$profile_status     # how many regions, and do they touch a limit
round(scan$profile_set[, c("lower", "upper")])   # supported sigma, in meters

## ----correlated-fit-----------------------------------------------------------
rs  <- sim_rast(dim = 120, resolution = 10, user_seed = 11)  # 1.2 km square, 10 m cells
mix <- 0.6 * rs[["cont2"]] + 0.4 * rs[["cont1"]]            # habB shares habA's broad pattern
mm  <- minmax(mix)
layers <- c(rs[["cont2"]], (mix - mm[1]) / (mm[2] - mm[1]))  # rescale habB to 0-1
names(layers) <- c("habA", "habB")

sim_c <- sim_dat(alpha = 0.5, beta = c(0.5, 0.4), kernel = "gaussian",
                 sigma = c(60, 150), type = "count", n_points = 120,
                 raster_stack = layers, max_D = 500, user_seed = 11)
cor(sim_c$df$habA, sim_c$df$habB)   # correlation of the kernel means at the true scales

inputs_c <- kernel_prep(pts = sim_c$pts, raster_stack = layers, max_D = 500,
                        kernel = "gaussian", bin = TRUE, verbose = FALSE)
df_c    <- data.frame(y = sim_c$df$y, inputs_c$kernel_dat)
start_c <- glm(y ~ habA + habB, family = poisson(), data = df_c)
fit_c   <- multiScale_optim(start_c, inputs_c, backend = "profile_glm",
                            n_cores = 1, verbose = FALSE)
fit_c$scale_est   # sigma and SE, in meters

## ----correlated-profiles------------------------------------------------------
slice_c <- profile_sigma(fit_c, metric = "LL", verbose = FALSE)  # other scale held fixed
prof_c  <- profile_sigma(fit_c, metric = "LL", verbose = FALSE,
                         method = "profile", refine = TRUE)      # other scale refit
prof_c$cutoff        # log-likelihood above which a sigma is supported (95%)
prof_c$zero_effect   # log-likelihood of the model without each layer

## ----correlated-plot, fig.cap = "***Log-likelihood across sigma for each layer. The slice (dashed) holds the other scale at its estimate; the profile (solid) refits it. Values above the dotted line are supported at 95%.***"----
curves <- rbind(
  data.frame(slice_c$profiles[, c("variable", "sigma", "LL")], curve = "Slice"),
  data.frame(prof_c$profiles[, c("variable", "sigma", "LL")], curve = "Profile"))
ggplot(curves, aes(sigma, LL, linetype = curve)) +
  geom_line() +
  geom_point(size = 1) +
  geom_hline(yintercept = prof_c$cutoff, linetype = "dotted") +  # 95% cutoff
  facet_wrap(~ variable) +
  scale_x_log10() +
  labs(x = "Sigma (m)", y = "Log-likelihood", linetype = NULL) +
  theme_bw()

## ----correlated-ranges, include = FALSE---------------------------------------
# Supported values of habB on each curve, for the text below
ok_slice <- with(slice_c$profiles, sigma[variable == "habB" & LL > prof_c$cutoff])
ok_prof  <- with(prof_c$profiles, sigma[variable == "habB" & supported])
drop_A   <- -fit_c$optim_results$value - prof_c$zero_effect[["habA"]]

## ----correlated-summary-------------------------------------------------------
sm_c <- summary(fit_c, profile = TRUE)$opt_scale
sm_c[, c("Mean", "2.5%", "97.5%")]   # profile-likelihood limits, in meters
attr(sm_c, "interval_method")        # how each row's limits were found

## ----two-scales-fit-----------------------------------------------------------
two <- c(layers[["habB"]], layers[["habB"]])   # the same layer twice
names(two) <- c("hab_near", "hab_far")          # one name for each scale

sim_2 <- sim_dat(alpha = 0.5, beta = c(0.6, -0.5), kernel = "gaussian",
                 sigma = c(25, 120), type = "count", n_points = 150,
                 raster_stack = two, max_D = 500, user_seed = 7)

# Start the copies at different scales. With one shared start, the two
# kernel means are identical and the model cannot tell the copies apart.
inputs_2 <- kernel_prep(pts = sim_2$pts, raster_stack = two, max_D = 500,
                        kernel = "gaussian", sigma = c(50, 200), bin = TRUE,
                        verbose = FALSE)
df_2    <- data.frame(y = sim_2$df$y, inputs_2$kernel_dat)
start_2 <- glm(y ~ hab_near + hab_far, family = poisson(), data = df_2)
fit_2   <- multiScale_optim(start_2, inputs_2, backend = "profile_glm",
                            par = c(50, 200) / 500,   # starting sigma / max_D
                            n_cores = 1, verbose = FALSE)
fit_2$scale_est   # sigma and SE, in meters

## ----two-scales-compare-------------------------------------------------------
inputs_1 <- kernel_prep(pts = sim_2$pts, raster_stack = two[["hab_near"]],
                        max_D = 500, kernel = "gaussian", bin = TRUE,
                        verbose = FALSE)
df_1    <- data.frame(y = sim_2$df$y, inputs_1$kernel_dat)
start_1 <- glm(y ~ hab_near, family = poisson(), data = df_1)
fit_1   <- multiScale_optim(start_1, inputs_1, backend = "profile_glm",
                            n_cores = 1, verbose = FALSE)
tab_2 <- aic_tab(list(fit_2, fit_1), mod_names = c("Two scales", "One scale"))
tab_2

## ----two-scales-numbers, include = FALSE--------------------------------------
# Values quoted in the text below
delta_1 <- tab_2$Delta_AICc[tab_2$Modnames == "One scale"]
cor_2   <- cor(sim_2$df$hab_near, sim_2$df$hab_far)

## ----two-scales-pair, fig.cap = "***Joint likelihood of two scales for one layer. The surface is a mirror image across the diagonal, because swapping the two copies gives the same fit.***"----
pair_2 <- profile_sigma_pair(fit_2, n_pts = 10, verbose = FALSE)  # 11 x 11 grid
plot(pair_2)
pair_2$cutoff                   # joint 95% cutoff, in log-likelihood units
-fit_1$optim_results$value      # best log-likelihood with one scale
side <- subset(pair_2$surface, supported & hab_near < hab_far)
range(side$hab_far)             # supported broad scales on one side, in meters

## ----two-scales-summary-------------------------------------------------------
sm_2 <- summary(fit_2, profile = TRUE)$opt_scale
sm_2[, c("Mean", "2.5%", "97.5%")]   # profile-likelihood limits, in meters

## ----expected-versus-observed-------------------------------------------------
annual <- readRDS(system.file("extdata", "bayesian-annual-example.rds",
                              package = "multiScaleR"))
bfit <- annual$fits$pooled          # negative binomial fit, sampled earlier

# Three site-years to predict. Remove the response, which is not an input.
surveys <- annual$data[1:3, ]
surveys$count <- NULL

# Expected count: uncertainty about the mean only
expected <- predict(bfit, surveys, kernel_inputs = annual$inputs,
                    row_id = "site_year", draws = 400)

# Replicated counts: adds observation noise to every posterior draw
replicated <- simulate(bfit, nsim = 400, seed = 11, newdata = surveys,
                       kernel_inputs = annual$inputs, row_id = "site_year")
observed <- t(apply(as.matrix(replicated), 1, quantile,
                    probs = c(0.025, 0.5, 0.975)))

both <- data.frame(
  site_year       = expected$point_id,
  expected_median = expected$median,
  expected_lower  = expected$lower,  expected_upper = expected$upper,
  observed_median = observed[, 2],
  observed_lower  = observed[, 1],   observed_upper = observed[, 3]
)
knitr::kable(both, digits = 1, row.names = FALSE,
             col.names = c("Site and year", "Expected count", "Lower", "Upper",
                           "Recorded count", "Lower", "Upper"))

## ----prediction-record--------------------------------------------------------
record <- attr(expected, "prediction_contract")
record$quantity                         # what the numbers describe
record$uncertainty$observation_noise    # FALSE: observation noise is left out

## ----quick-reference, eval = FALSE--------------------------------------------
# # 1. Fit with a backend that estimates scales and coefficients together
# inputs <- kernel_prep(pts, land_rast, max_D = 1700, kernel = "gaussian",
#                       bin = TRUE)
# start  <- glm(counts ~ site + land1 + land2, family = poisson(),
#               data = data.frame(landscape_counts, inputs$kernel_dat))
# fit    <- multiScale_optim(start, inputs, backend = "profile_glm", n_cores = 1)
# diagnostics(fit)$profile_glm$uncertainty_available   # TRUE: joint intervals exist
# 
# # 2. Scale of effect and its interval
# summary(fit)                   # sigma and effective distance, in map units
# summary(fit, profile = TRUE)   # profile-likelihood limits for sigma
# 
# # Several scales: refit the other scales at each sigma (a profile, not a slice)
# prof <- profile_sigma(fit, method = "profile", refine = TRUE)
# plot(prof)                      # dotted line: the 95% cutoff
# 
# # One layer at two scales: enter it twice and start the copies apart
# two    <- c(hab, hab)
# names(two) <- c("hab_near", "hab_far")
# inputs_2 <- kernel_prep(pts, two, max_D = 500, sigma = c(50, 200), bin = TRUE)
# fit_2  <- multiScale_optim(start_2, inputs_2, backend = "profile_glm",
#                            par = c(50, 200) / 500)   # starting sigma / max_D
# plot(profile_sigma_pair(fit_2))  # a mirror image: read one side of the diagonal
# 
# # One-scale negative binomial fit: every supported region of sigma
# scan <- scale_inference(fit_nb, grid_points = 21)
# scan$diagnostics$profile_status   # "localized", "disconnected", "bound_limited", "unresolved"
# scan$profile_set                  # supported regions, in map units
# 
# # 3. Expected response with two kinds of interval
# predict(fit, interval = "confidence", uncertainty = "conditional")  # scales fixed
# predict(fit, interval = "confidence", uncertainty = "joint")        # scales uncertain
# 
# # 4. Bayesian fit: expected response versus a count you might record
# predict(bfit, newdata, kernel_inputs = new_inputs, row_id = "site_year")
# simulate(bfit, nsim = 400, newdata = newdata, kernel_inputs = new_inputs,
#          row_id = "site_year")                     # adds observation noise
# attr(predict(bfit, newdata, kernel_inputs = new_inputs, row_id = "site_year"),
#      "prediction_contract")$quantity               # what the numbers describe

