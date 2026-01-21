# R scripts for the course "Species distribution and ecological niche modelling in R"
# A. Marcia Barbosa (https://modtools.wordpress.com)


# SETUP ----

# load required packages:

library(terra)  # spatial data handling
library(modEvA)  # density of predictor values at presences vs. absences
library(fuzzySim)  # variable selection; probability to favourability
library(collinear)  # select among correlated variables
library(predicts)  # Bioclim envelope model
library(maxnet)  # Maxent model
library(gam)  # GAM model
library(gbm3)  # GBM model
library(randomForest)  # random forest model
library(corrplot)  # correlation plot of model predictions


# set working directory to the folder containing this script:

setwd(dirname(rstudioapi::getSourceEditorContext()$path))

getwd()


# IMPORT DATA AND DEFINE SOME SETTINGS ----

my_species <- "Pleurodeles waltl"  # or another species for which you ran the previous script

# if you ran the example marine species:
# my_species <- "Phocoena sinus"


# import data saved in the previous practical:

dat <- read.csv(paste0("../outputs/species/", my_species, "/data/occs_gridded.csv"))

head(dat)


dat_sel <- subset(dat, selected == TRUE)


pres_centroids <- terra::vect(dat[dat$presence == 1, ], geom = c("x", "y"), crs = "EPSG:4326")

plot(pres_centroids)


layers_cut <- terra::rast(paste0("../outputs/species/", my_species, "/data/layers_cut.tif"))

plot(layers_cut)


plot(layers_cut[[2]])

points(pres_centroids, cex = 0.2, col = "turquoise")


# SELECT VARIABLES ----

names(dat)

vars <- names(layers_cut)

vars


# visually check for variables with abrupt discontinuities (see https://onlinelibrary.wiley.com/doi/10.1111/aec.13234?af=R for a more elaborate procedure):

terra::animate(layers_cut, range = NA, pause = 0.8)
# press the 'back' arrow in the Plots pane to re-visit previous plots
# variables bio_8 and bio_9 have discontinuities in the terrestrial example


# run the following IF YOU DECIDE to remove these from your 'vars':

# vars <- setdiff(vars, c("bio_8", "bio_9"))

vars


# check for (and remove) variables with no variation in the study region:

constants <- vars[sapply(dat[ , vars], function(x) all(x == x[1]))]

constants

vars <- setdiff(vars, constants)

vars


# explore differences in the distribution of each variable at presences and absences:

for (v in vars) {
  modEvA::predDensity(obs = dat$presence, pred = dat[ , v], main = v)
  Sys.sleep(time = 1.2)
}  # press the 'back' arrow in the Plots pane to see each plot


# many SDM methods are affected by having too many variables and/or high correlations among them
# so, let's select a subset of not highly correlated variables to use with all models (so that they are comparable)
# (note this is just ONE POSSIBLE WAY of selecting variables!)

vars_pref <- collinear::preference_order(df = dat, response = "presence", predictors = vars, f = f_auto)  # optional

vars_sel <- collinear::collinear_select(df = dat, response = "presence", predictors = vars, max_cor = 0.75, max_vif = 5)  # consider adding preference_order = vars_pref

vars_sel

# vars_sel <- vars  # for the MARINE EXAMPLE DATA this is recommended, as otherwise the number of variables may become too small

# save names of selected variables to disk (we'll need them later):
write.csv(vars_sel, paste0("../outputs/species/", my_species, "/data/vars_sel.csv"), row.names = FALSE)


# PRESENCE-ONLY MODELLING: ENVELOPE MODEL (BIOCLIM) ----

bc_mod <- predicts::envelope(x = subset(dat_sel, presence == 1, select = vars_sel))  # 'x' can also be provided as raster maps, e.g. layers_cut[[vars_sel]], if you add argument p = pres_centroids

par(mar = c(4, 4, 2, 1))

plot(bc_mod)  # the plot axes represent only (by default) the first 2 variables in the model, but you can choose other variables (if the model has more than 2) and modify other parameters (such as 'p'):

plot(bc_mod, a = 1, b = 2, p = 0.8)

# compute and map envelope model predictions across the study region
# and overlay the modelled presences:

bc_pred <- predict(layers_cut, bc_mod)

plot(bc_pred, range = c(0, 1), main = "Bioclim")

plot(pres_centroids, pch = ".", col = "red", add = TRUE)


# try the reclassification proposed by Formoso-Freire et al. (2023):

plot(modEvA::quantReclass(bc_pred), main = "Bioclim reclass")

plot(pres_centroids, pch = ".", col = "red", add = TRUE)


# PRESENCE/BACKGROUND MODELLING: MAXENT ----

dat_noNAs <- na.omit(subset(dat_sel, select = c("presence", vars_sel)))

mxt_mod <- maxnet::maxnet(p = dat_noNAs$presence, data = dat_noNAs[ , vars_sel], maxnet::maxnet.formula(p = dat_noNAs$presence, data = dat_noNAs[ , vars_sel], classes = "lqh"))  # using only linear ('l'), quadratic ('q') and hinge ('h') features

# read the help file and https://doi.org/10.1111/j.1600-0587.2013.07872.x for how to choose data-appropriate parameters if you use Maxent for serious work!

# you can also try the 'ENMeval' package for automated parameter selection (mind that this is quite computationally intensive and still implies arbitrary choices on how to choose the best model):

# mxt_enmeval <- ENMeval::ENMevaluate(occs = dat[dat$presence == 1, c("x", "y", vars_sel)],
#                bg = dat[ , c("x", "y", vars_sel)],
#                algorithm = 'maxnet',
#                partitions = 'block',  # check also other options!
#                tune.args = list(fc = c("L","LQ","LQH"),
#                rm = 1:5))

# eval.results.partitions(mxt_enmeval)

# see https://jamiemkass.github.io/ENMeval/articles/ENMeval-2.0-vignette.html for ways to proceed


# compute and map Maxent predictions:

mxt_pred <- predict(layers_cut, mxt_mod, type = "cloglog", na.rm = TRUE)

plot(mxt_pred, range = c(0, 1), main = "Maxent")

plot(pres_centroids, pch = ".", col = "red", add = TRUE)


# PRESENCE/ABSENCE MODELLING: GLM ----

# let's first make the formula required by the 'glm' function:

glm_form <- reformulate(termlabels = vars_sel, response = "presence")

glm_form


glm_mod <- glm(formula = glm_form, family = binomial, data = dat_sel)

summary(glm_mod)


glm_pred <- predict(layers_cut, glm_mod, type = "response")  # "response" transforms the linear predictor with the appropriate link function, yielding results as probability values

plot(glm_pred, range = c(0, 1), main = "GLM")

plot(pres_centroids, pch = ".", col = "red", add = TRUE)

# note that the predictions of GLM and other presence-absence models are of presence PROBABILITY, which incorporates the effects of the predictor variables AND the baseline prevalence (proportion of presences) of the species in the model training data
# probabilities are naturally lower for relatively rare species, and higher for widespread species

# convert probability to prevalence-independent favourability (see https://modtools.wordpress.com/2023/07/11/weighted-probability-vs-favourability/):

glm_fav <- fuzzySim::Fav(pred = glm_pred, sample.preval = prevalence(model = glm_mod))

plot(glm_fav, range = c(0, 1), main = "GLM favourability")

plot(pres_centroids, pch = ".", col = "red", add = TRUE)

# notice that favourability is more comparable than probability to Maxent suitability predictions


# PRESENCE/ABSENCE MODELLING: GAM ----

gam_form <- reformulate(termlabels = paste0("s(", vars_sel, ")"), response = "presence")  # GAM with smoothing splines ('s')

gam_form


gam_mod <- gam::gam(formula = gam_form, family = binomial, data = dat_sel)

summary(gam_mod)


gam_pred <- predict(layers_cut, gam_mod, type = "response")


plot(gam_pred, range = c(0, 1), main = "GAM")

plot(pres_centroids, pch = ".", col = "red", add = TRUE)


# convert presence probability to prevalence-independent favourability:

gam_fav <- fuzzySim::Fav(pred = gam_pred, sample.preval = prevalence(model = gam_mod))

plot(gam_fav, range = c(0, 1), main = "GAM favourability")

plot(pres_centroids, pch = ".", col = "red", add = TRUE)


# PRESENCE/ABSENCE MODELLING: GBM ----

gbm_form <- reformulate(termlabels = vars_sel, response = "presence")  # same type of formula as GLM

gbm_form


gbm_mod <- gbm3::gbm(formula = gbm_form, data = dat_sel, n.trees = 100, shrinkage = 0.1)  # read the help file to explore important parameters like 'n.trees', 'shrinkage' (learning rate) and 'interaction.depth' (tree complexity) if you use GBM for serious work! Consider using smaller 'shrinkage' with larger 'n.trees', within reasonable computing times. See also dismo::gbm.step() and/or the 'caret' package for parameter tuning

gbm_pred <- predict(layers_cut, gbm_mod, type = "response", n.trees = 100)  # note that the value of n.trees should ideally come from cross-validation

plot(gbm_pred, range = c(0, 1), main = "GBM")  # there are predictions outside the region with variables values -- remove them:


gbm_pred <- terra::mask(gbm_pred, layers_cut[[1]])

plot(gbm_pred, range = c(0, 1), main = "GBM")

plot(pres_centroids, pch = ".", col = "red", add = TRUE)


# convert probability to prevalence-independent favourability:

gbm_fav <- fuzzySim::Fav(pred = gbm_pred, sample.preval = prevalence(model = gbm_mod))  # prevalence(obs = gbm_mod$gbm_data_obj$y)

plot(gbm_fav, range = c(0, 1), main = "GBM favourability")

plot(pres_centroids, pch = ".", col = "red", add = TRUE)


# PRESENCE/ABSENCE MODELLING: RANDOM FOREST (RF) ----

dat_sel$presence_fact <- as.factor(dat_sel[ , "presence"])  # we need to convert the "presence" column from integer to factor (categorical variable), otherwise 'randomForest' will do regression as if for a continuous response variable (rather than binary presence/absence)

rf_form <- reformulate(termlabels = vars_sel, response = "presence_fact")

rf_form


rf_mod <- randomForest::randomForest(formula = rf_form, data = dat_sel, na.action = na.exclude, keep.forest = TRUE)  # I've used the defaults, but you should read the help file to explore important parameters if you're interested in using RF!

rf_mod


rf_pred <- predict(layers_cut, rf_mod, type = "prob")

plot(rf_pred, range = c(0, 1), nc = 1)  # it contains two layers, one with the prediction for each class of the response variable (0 and 1)


# we want only the prediction of presence (which is named "X1", as seen in the figure):

rf_pred <- rf_pred[["X1"]]


plot(rf_pred, range = c(0, 1), main = "RF")

plot(pres_centroids, pch = ".", col = "red", add = TRUE)  # note that random forests (with the default options and when using the entire dataset for prediction!) are designed to overfit the training data, which can be good as an illustrative example of what overfitting is


# convert probability to prevalence-independent favourability:

rf_fav <- fuzzySim::Fav(pred = rf_pred, sample.preval = prevalence(model = rf_mod))

plot(rf_fav, range = c(0, 1), main = "RF favourability")

plot(pres_centroids, pch = ".", col = "red", add = TRUE)


# map on a smaller extent (within your map coordinates) and notice how RF (full model, not tuned, predicting on the entire dataset) overfits to stripes of presences missing from the main data source, because the species survey grid did not match the raster variables grid:

plot(rf_fav, range = c(0, 1), main = "RF favourability", ext = c(-7, -4, 36, 39))  # xmin, xmax, ymin, ymax - adapt to your study region!

# plot(rf_fav, range = c(0, 1), main = "RF favourability", ext = c(-115, -114, 31, 32))  # for the MARINE example species

plot(pres_centroids, pch = 20, cex = 0.5, col = "magenta", add = TRUE)


# you can also try the 'caret' package for selecting parameters for complex models like RF, GBM, GAM, etc. (mind that this is quite computationally intensive): see https://topepo.github.io/caret/model-training-and-tuning.html
#
# rf_mod_caret <- caret::train(rf_form,
#                              data = dat_sel,
#                              method = "rf",
#                              trControl = caret::trainControl(
#                                method = "cv",
#                                number = 5))


# SAVE MODEL OBJECTS TO DISK ----

models_folder <- paste0("../outputs/species/", my_species, "/models")

dir.create(models_folder, recursive = TRUE, showWarnings = FALSE)

saveRDS(bc_mod, paste0(models_folder, "/bc_mod.rds"))
saveRDS(mxt_mod, paste0(models_folder, "/mxt_mod.rds"))
saveRDS(glm_mod, paste0(models_folder, "/glm_mod.rds"))
saveRDS(gam_mod, paste0(models_folder, "/gam_mod.rds"))
saveRDS(gbm_mod, paste0(models_folder, "/gbm_mod.rds"))
saveRDS(rf_mod, paste0(models_folder, "/rf_mod.rds"))


# PLOT RASTER MAP PREDICTIONS TOGETHER ----

preds <- terra::rast(list(bc_pred = bc_pred, mxt_pred = mxt_pred, glm_fav = glm_fav, gam_fav = gam_fav, rf_fav = rf_fav, gbm_fav = gbm_fav))

terra::animate(preds)


plot(preds, nc = 2)  # maps have different colour scale ranges

plot(preds, nc = 2, range = c(0, 1))  # now directly comparable

title(my_species, outer = TRUE, line = -0.8)


# ASSIGNMENT 3: if you used different data than the example, post the figure generated by the previous commands


# save prediction raster maps to a folder on disk:

preds_all <- terra::rast(list(bc_pred = bc_pred, mxt_pred = mxt_pred, glm_pred = glm_pred, glm_fav = glm_fav, gam_pred = gam_pred, gam_fav = gam_fav, rf_pred = rf_pred, rf_fav = rf_fav, gbm_pred = gbm_pred, gbm_fav = gbm_fav))

preds_folder <- paste0("../outputs/species/", my_species, "/predictions")

dir.create(preds_folder, recursive = TRUE, showWarnings = FALSE)

terra::writeRaster(preds_all, filename = paste0(preds_folder, "/pred_maps.tif"), gdal = c("COMPRESS=DEFLATE"), overwrite = TRUE)


# GET PREDICTIONS ON THE DATA TABLE ----
# (alternatively or in addition to predicting on the raster maps)

dat$bc_pred <- predict(bc_mod, dat)

dat$mxt_pred <- as.vector(predict(mxt_mod, dat, type = "cloglog"))

dat$glm_pred <- predict(glm_mod, newdata = dat, type = "response")

dat$gam_pred <- predict(gam_mod, newdata = dat, type = "response")

dat$gbm_pred <- predict(gbm_mod, newdata = dat, type = "response", n.trees = 100)

dat$rf_pred <- predict(rf_mod, newdata = dat, type = "prob")[ , "1"]  # RF prediction includes probabilities for each observed class; we want the probability of the presence class ("1")


# convert probability (produced by presence-absence models) to favourability:

dat$glm_fav <- Fav(pred = dat$glm_pred, sample.preval = prevalence(model = glm_mod))

dat$gam_fav <- Fav(pred = dat$gam_pred, sample.preval = prevalence(model = gam_mod))

dat$gbm_fav <- Fav(pred = dat$gbm_pred, sample.preval = prevalence(model = gbm_mod))

dat$rf_fav <- Fav(pred = dat$rf_pred, sample.preval = prevalence(model = rf_mod))


head(dat)


# save predictions from 'dat' table to disk:

dat_preds <- subset(dat, select = c("presence", "x", "y", "cells", "selected", grep("_pred|_fav", names(dat), value = TRUE)))

head(dat_preds)

write.csv(dat_preds, paste0("../outputs/species/", my_species, "/predictions/dat_preds.csv"), row.names = FALSE)


# map predictions from the data table (as you may not always have raster maps of your variables):

# first we need to convert 'dat' to a vector map of points, specifying which columns contain the geometry or spatial coordinates:

dat_points <- vect(dat, geom = c("x", "y"))


# map all prediction columns in one window:

pred_cols <- c("bc_pred", "mxt_pred", "glm_fav", "gam_fav", "gbm_fav", "rf_fav")

plot(dat_points, pred_cols, cex = 0.3, type = "continuous", range = c(0, 1), axes = FALSE, nc = 2, mar = c(0, 0, 2, 3))

title(my_species, outer = TRUE, cex.main = 0.9, line = -0.7)


# COMPARE PREDICTIONS OF DIFFERENT MODELS ----

# using correlations:

pred_corrs <- cor(dat[ , pred_cols])

pred_corrs

min(pred_corrs, na.rm = TRUE)


# visual correlation matrix:

par(mfrow = c(1, 1))

corrplot::corrplot(pred_corrs, method = "ellipse", type = "upper", addCoef.col = "wheat3", addCoefasPercent = TRUE, tl.col = "black", diag = FALSE)


# using Principal Components Analysis:

pred_pca <- prcomp(dat[ , pred_cols])

pred_pca

summary(pred_pca)

plot(pred_pca)

biplot(pred_pca, xlabs = rep("", nrow(pred_pca$x)))
