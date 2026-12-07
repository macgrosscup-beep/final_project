# Final Project, Part 1: How do plant traits change across a salinity gradient?
#
# Plant height and leaf thickness vs. soil salinity in my coastal plant data.
# The main thing I want to separate: do plants change within a species as
# salt goes up, or do different species just live at different salinities?
#
# Data: masters_data.xlsx, in the same folder as this script and the .Rproj.
# One row = one plant (9 plants per species per plot). Soil salinity (mS) was
# measured once per plot.
#
# Figures get saved to the figures/ folder.

# install once by hand if any are missing (not on every run):
# install.packages(c("readxl", "lme4", "bbmle", "emmeans", "ggplot2"))

library(readxl)    # read the Excel file
library(lme4)      # glmer()
library(bbmle)     # AICtab()
library(emmeans)   # slopes for each species, with CIs
library(ggplot2)   # figures

dir.create("figures", showWarnings = FALSE)   # AI helped me with this part bc I was getting an error about saving the figures.


# 1: Load and clean the data --------------------------------------------------

plants <- read_excel("masters_data.xlsx")

# Fixed some typos and stray spaces in species names so one species doesn't
# get counted as two
plants$species <- trimws(plants$species)   # AI helped me with this one again, as it did in assignment 4
plants$species[plants$species == "Sporobulus_virginicus"] <- "Sporobolus_virginicus"
plants$species[plants$species == "Langularia_racemosa"]   <- "Laguncularia_racemosa"

# Only keep the columns I use, then drop rows with anything missing (one blank
# row). SLA, leaf area, leaf salinity, soil temp and pH are empty, so height
# and leaf thickness are the traits I can use. Skipping wet and dry mass since
# mass mostly just follows plant size, and height already covers that.
plants <- plants[, c("site", "plot", "species", "plant_height_cm",
                     "leaf_thickness_mm", "soil_salinity_ms")]
plants <- na.omit(plants)

# just incase there was a zero for some reason
plants <- plants[plants$plant_height_cm > 0, ]

# shorter name, sal = soil salinity in mS
plants$sal <- plants$soil_salinity_ms

# plot number alone isn't unique ("plot 1" is at every site), so combine with site
plants$plot_id <- factor(paste(plants$site, plants$plot, sep = "_"))


# 2: Pick the species to use --------------------------------------------------

# To get a slope for a species, it has to show up at a few different
# salinities. Some species were at 3 levels that were all within 0.04 mS (only
# the freshest plots), which can't tell us anything about a slope per mS. So I
# keep species at 3+ salinity levels that cover at least 1 mS.
# from feedback from assignment 4
# AI helped me apply this idea into workable code. I had the idea and the basic code but was making some mistakes.
n_levels  <- rowSums(table(plants$species, plants$sal) > 0)
sal_max   <- tapply(plants$sal, plants$species, max)
sal_min   <- tapply(plants$sal, plants$species, min)
kept_species <- names(n_levels)[n_levels >= 3 & (sal_max - sal_min) >= 1]

# every model below uses these same rows so the AIC comparison is fair
fit_data <- plants[plants$species %in% kept_species, ]
fit_data$species <- factor(fit_data$species)
fit_data$plot_id <- factor(fit_data$plot_id)
nrow(fit_data); nlevels(fit_data$species); nlevels(fit_data$plot_id)

# one data frame per trait, with the response called y
height_data <- fit_data
height_data$y <- height_data$plant_height_cm
thick_data <- fit_data
thick_data$y <- thick_data$leaf_thickness_mm


# 3: Models -------------------------------------------------------------------

# Both traits are positive, continuous and right-skewed (spread grows with the
# mean), so Gamma with a log link, same as Assignment 4. The log link also lets me
# report effects as multipliers.
#
# New this time, from the Assignment 4 feedback (I treated every plant as
# independent):
#   (1 | plot_id)         salinity was measured once per plot, so all the plants
#                         in a plot share it. Without this the model acts like it
#                         has ~1,000 independent plants when there are 34 plots.
#   (1 | species:plot_id) the 9 plants of one species in one plot are almost
#                         copies of each other, so they get their own effect
#                         too. The models were unstable with only the plot one.
# Species is a random intercept in the shared-slope model since I care about the
# average response, not each species' baseline.

# --- Plant height ---

# M1: no salinity effect (species differ in size, that's it)
height.null <- glmer(y ~ 1 + (1 | species) + (1 | plot_id) + (1 | species:plot_id),
                     family = Gamma(link = "log"), data = height_data)

# M2: salinity with no species term (like my M1 in Assignment 4). Mixes up
# which species live where with how plants respond
height.turnover <- glmer(y ~ sal + (1 | plot_id) + (1 | species:plot_id),
                         family = Gamma(link = "log"), data = height_data)

# M3: one shared slope within species (species only differ in baseline)
height.within <- glmer(y ~ sal + (1 | species) + (1 | plot_id) + (1 | species:plot_id),
                       family = Gamma(link = "log"), data = height_data)

# M4: each species gets its own slope
height.species <- glmer(y ~ species * sal + (1 | plot_id) + (1 | species:plot_id),
                        family = Gamma(link = "log"), data = height_data)

# --- Leaf thickness (same four models) ---
thick.null <- glmer(y ~ 1 + (1 | species) + (1 | plot_id) + (1 | species:plot_id),
                    family = Gamma(link = "log"), data = thick_data)
thick.turnover <- glmer(y ~ sal + (1 | plot_id) + (1 | species:plot_id),
                        family = Gamma(link = "log"), data = thick_data)
thick.within <- glmer(y ~ sal + (1 | species) + (1 | plot_id) + (1 | species:plot_id),
                      family = Gamma(link = "log"), data = thick_data)
thick.species <- glmer(y ~ species * sal + (1 | plot_id) + (1 | species:plot_id),
                       family = Gamma(link = "log"), data = thick_data)


# 4: Model comparison with AIC ------------------------------------------------

# Same response, same scale, same rows within each trait. (Can't compare AIC
# between height and thickness, only among models of the same trait.)
AICtab(height.null, height.turnover, height.within, height.species,
       base = TRUE, weights = TRUE)
AICtab(thick.null, thick.turnover, thick.within, thick.species,
       base = TRUE, weights = TRUE)

# Conclusion:
#   - Species-specific slopes (M4) win for both traits, by ~44 AIC units
#     (height) and ~91 (thickness) over the next best model. Species respond
#     differently, so one shared slope doesn't fit well.
#   - The shared within-species slope (M3) is no better than the null for
#     height and only ~2 units better for thickness. Species going up and
#     species going down cancel out.
#   - Leaving species out (M2) is 130+ units worse than the null. It mostly
#     picks up which species live where, same problem as my M1 in Assignment 4.



# Log link, so exp(slope) = multiplier per +1 mS. emtrends() gives the slope
# with a 95% CI (on the log scale), and exp() puts it back on the original scale.
# Columns: estimate, lower CI, upper CI.
# AI helped me understand this a bit and fix some code issues

# Height, per +1 mS, no species term (mostly species turnover)
height.turn.trend <- as.data.frame(confint(emtrends(height.turnover, ~ 1, var = "sal")))
exp(height.turn.trend[, c("sal.trend", "asymp.LCL", "asymp.UCL")])
# Height, per +1 mS, shared slope within species
height.within.trend <- as.data.frame(confint(emtrends(height.within, ~ 1, var = "sal")))
exp(height.within.trend[, c("sal.trend", "asymp.LCL", "asymp.UCL")])

# Thickness, per +1 mS, no species term
thick.turn.trend <- as.data.frame(confint(emtrends(thick.turnover, ~ 1, var = "sal")))
exp(thick.turn.trend[, c("sal.trend", "asymp.LCL", "asymp.UCL")])
# Thickness, per +1 mS, shared slope within species
thick.within.trend <- as.data.frame(confint(emtrends(thick.within, ~ 1, var = "sal")))
exp(thick.within.trend[, c("sal.trend", "asymp.LCL", "asymp.UCL")])

# Species-specific slopes (the model I keep), as a multiplier per +1 mS with
# 95% CIs. emtrends() gives each species' own slope, instead of the
# differences from a reference species that summary() shows.
height.slopes <- as.data.frame(confint(emtrends(height.species, ~ species, var = "sal")))
thick.slopes  <- as.data.frame(confint(emtrends(thick.species,  ~ species, var = "sal")))

slopes <- rbind(
  data.frame(trait = "Plant height", species = height.slopes$species,
             multiplier = exp(height.slopes$sal.trend),
             lower = exp(height.slopes[, 5]), upper = exp(height.slopes[, 6])),
  data.frame(trait = "Leaf thickness", species = thick.slopes$species,
             multiplier = exp(thick.slopes$sal.trend),
             lower = exp(thick.slopes[, 5]), upper = exp(thick.slopes[, 6])))

# a slope is clearly not "no change" if its CI leaves out 1
slopes$clear <- slopes$lower > 1 | slopes$upper < 1
slopes[slopes$clear, ]
table(slopes$trait, slopes$clear)

# Conclusion:
#   - Height: with no species term it drops ~12% per mS (CI 0.85 to 0.92), but
#     within species it's flat (0.99, CI 0.96 to 1.03). So the drop is species
#     turnover, not plants getting shorter. Only 2 of 16 species have a clear
#     height slope, and both go UP with salt (Uniola paniculata, ~50% per mS,
#     and Sporobolus virginicus, ~13%).
#   - Thickness: the shared within-species slope is a small increase, ~4% per
#     mS (CI 1.02 to 1.07). 9 of 16 species have a clear slope. Seven get
#     thicker by ~10-22% per mS, and Fimbristylis castanea and Sporobolus
#     virginicus get thinner.
#   - CIs are wider than in Assignment 4 since plants aren't treated as
#     independent anymore.


# 6: Figures and model check --------------------------------------------------

# Figure 1: each species' multiplier per +1 mS with 95% CI. Dashed line at 1 =
# no change. Log axis so x2 and /2 are the same distance from 1.
fig_slopes <- ggplot(slopes, aes(multiplier, reorder(species, multiplier),
                                 colour = clear)) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  geom_pointrange(aes(xmin = lower, xmax = upper), size = 0.3) +
  scale_x_log10() +
  scale_colour_manual(values = c("grey50", "firebrick"),
                      labels = c("CI includes 1", "CI excludes 1"),
                      name = NULL) +
  facet_wrap(~ trait, scales = "free_x") +
  labs(x = "Change in trait per +1 mS soil salinity (multiplier, log scale)",
       y = NULL) +
  theme_bw() +
  theme(legend.position = "bottom")
fig_slopes
ggsave("figures/fig1_species_slopes.png", fig_slopes, width = 9, height = 6, dpi = 300)

# Figure 2 (model check): residuals vs. fitted values. If Gamma is a good fit,
# the residuals should be spread evenly around 0 with no trend or funnel shape.
resid_all <- rbind(
  data.frame(trait = "Plant height", fitted = fitted(height.species),
             resid = residuals(height.species, type = "pearson")),
  data.frame(trait = "Leaf thickness", fitted = fitted(thick.species),
             resid = residuals(thick.species, type = "pearson")))

fig_resid <- ggplot(resid_all, aes(fitted, resid)) +
  geom_point(alpha = 0.25, size = 0.8) +
  geom_hline(yintercept = 0, colour = "red", linetype = "dashed") +
  scale_x_log10() +
  facet_wrap(~ trait, scales = "free_x") +
  labs(x = "Fitted value (cm for height, mm for thickness; log scale)",
       y = "Pearson residual") +
  theme_bw()
fig_resid
ggsave("figures/fig2_residuals.png", fig_resid, width = 7, height = 3.5, dpi = 300)

# Conclusion: see the figure. No funnel or obvious trend in either trait, so
# Gamma with a log link looks fine.


# 7: Non-independence and caveats ---------------------------------------------

# - Plants in the same plot are handled with the plot random effect. Salinity
#   only has 34 plot-level values, so the real sample size for a slope is the
#   number of plots a species is in, not the number of plants. Plants of one
#   species in one plot are still more alike than the model assumes, so the
#   species slope CIs are probably a bit too narrow.
# - Plots at the same site are close together, so they're probably spatially
#   autocorrelated. I didn't model that. It makes plots look more independent
#   than they are, so CIs are likely too narrow here too.


# Citations for Part 2
citation()
citation("lme4")
citation("bbmle")
citation("emmeans")
citation("ggplot2")
citation("readxl")
sessionInfo()