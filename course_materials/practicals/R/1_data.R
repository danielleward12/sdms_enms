# R scripts for the course "Species distribution and ecological niche modelling in R"
# A. Marcia Barbosa (https://modtools.wordpress.com)


# check-mark RStudio menu "Code - Soft Wrap Long Lines"!
# READ THE COMMENTS along the scripts!


# SETUP ----

# you should have recently (re)installed these R packages: https://raw.githubusercontent.com/AMBarbosa/course_handouts/main/pkg_install/SDM_pkg_install.R

# load required packages:

library(terra)  # spatial data handling
library(geodata)  # spatial data download
library(fuzzySim)  # occurrence data cleaning and gridding
library(tidyterra)  # optional, if you want to use tidyverse functions on terra maps


# the following command sets the working directory to the folder that contains this script (like RStudio menu "Session - Set Working Directory - To Source File Location")

setwd(dirname(rstudioapi::getSourceEditorContext()$path))

getwd()


# the next command creates a folder for the output files of this course (if it doesn't already exist)

dir.create("../outputs", showWarnings = FALSE)  # '../' goes up one level from the current working directory, so this creates the 'outputs' folder just outside the 'scripts' folder


# (down)load a map of world countries for geographical context:

countries <- geodata::world(path = "../outputs")

plot(countries)


# DOWNLOAD SPECIES OCCURRENCE DATA ----

# here we'll download GBIF occurrence data for an example species; after running the script and understanding how everything works, you can replace this with another species of your choice (as long as it exists on GBIF) and run it again; but note things can be quite slow if there are many occurrence points!

# example terrestrial species:
my_species <- "Fellhanera bouteillei"

read.csv("")
# example marine species:
# my_species <- "Phocoena sinus"


# create a folder for the outputs related to this species:

dir.create(paste0("../outputs/species/", my_species), showWarnings = FALSE, recursive=TRUE)


# mind that data download takes a long time when there are many occurrences! 
#first, check how many occurrences there are for this species, without downloading them:

geodata::sp_occurrence(genus = "", species = my_species, download = FALSE)


# if it's not (much) more than 30,000 records (just to keep computing times reasonable DURING THE COURSE), you can download them all:

occs <- geodata::sp_occurrence(genus = "", species = my_species, download = TRUE, fixnames = FALSE)

# if your species spreads over a very large area or has >>30,000 occurrence records, 
#you can download points only within a specified window of longitude and latitude coordinates, 
#shown on the axes of the map plot (otherwise, scripts may take too long to run DURING THE COURSE):

download_window <- terra::ext(-125, -50, 20, 50)  # xmin, xmax, ymin, ymax coordinates -- change as appropriate for your case!
plot(countries, ext = download_window, col = "tan", background = "lightblue")

occs <- geodata::sp_occurrence(genus = "", species = my_species, ext = download_window, fixnames = FALSE)


# save the downloaded data:

data_folder <- paste0("../outputs/species/", my_species, "/data")

dir.create(data_folder, showWarnings = FALSE)

if (!is.null(occs)) write.csv(occs, paste0(data_folder, "/occs_raw.csv"), row.names = FALSE)


# from now on, you don't need to download these data again - you can just import them from the .csv:

occs <- read.csv(paste0(data_folder, "/occs_raw.csv"))


nrow(occs)

head(occs)

names(occs)


# NOTE: If you plan to use GBIF data in any report or publication, you can download the data directly from www.gbif.org (then import the .csv to R) and note down the DOI and citation for the entire download. See also the "derived datasets" tool (https://www.gbif.org/citation-guidelines#derivedDatasets) for obtaining a DOI based on the 'datasetKey' column above. It is very important to properly cite the data sources, and GBIF is not a source, just a repository for many people who put in very hard work to collect these data and make them available to us!

# in addition to (or instead of) GBIF occurrence data, you can use presence (and optionally absence) points for any species and source you may have, as long as they are all in the same coordinate reference system (CRS) and they cover enough of the species' distribution to enable an informative model

# in that case, to keep things organized and follow good coding practice, create an "inputs" folder just outside the "R" folder, place your occurrence dataset in there and import it with something like:

# my_presences <- read.csv("../inputs/my_presences.csv")

# you can then use data management functions to append different datasets, e.g. fuzzySim::appendData() or others mentioned in the "See also" section of its help file
# during the course, ask me for help if you're not sure how to do this!


# plot the occurrence records to see how they look:

plot(occs[ , c("decimalLongitude", "decimalLatitude")], pch = 20, col = "blue")

plot(countries, col = "tan", alpha = 0.5, add = TRUE)  # map may look deformed - ignore that, we'll make proper maps later; this is just an informal plot for quick viz

# compare e.g. with the range map of this species at https://www.iucnredlist.org to assess if the distribution is well represented


# CLEAN SPECIES OCCURRENCE DATA ----

# biodiversity data often contain errors; careful mapping, inspection and cleaning are necessary!
# here we'll just apply some quick automatic data cleaning procedures

# automatically remove records with duplicate, impossible, unlikely (equal or zero), imprecise, or overly uncertain coordinates (potentially over 10 km away from the actual observation site), and also records of absence:

occs <- fuzzySim::cleanCoords(occs, coord.cols = c("decimalLongitude", "decimalLatitude"), uncert.col = "coordinateUncertaintyInMeters", uncert.limit = 10000, year.col = "year", year.min = 1970, abs.col = "occurrenceStatus", plot = TRUE)  # but consider not using year.min - see e.g. https://www.nature.com/articles/s41558-018-0089-x

# but note that this will only discard records where coordinate uncertainty and observation year are adequately reported in the dataset, which may not always be the case! Careful mapping and visual inspection are necessary


# save the cleaned data to disk as a .csv file:

write.csv(occs, paste0(data_folder, "/occs_clean.csv"), row.names = FALSE)


# see the data you have on disk so far:

list.files(data_folder, full.names = TRUE)


# from now on, you don't need to download and clean the data again - you can just import them from the .csv:

occs <- read.csv(paste0(data_folder, "/occs_clean.csv"))

head(occs)

nrow(occs)


# (DOWN)LOAD ENVIRONMENTAL VARIABLES ----

# get some TERRESTRIAL layers:

layers <- geodata::worldclim_global(var = "bio", res = 5, path = "../outputs/variables")

# for the meanings of the bioclimatic variables, see https://www.worldclim.org/data/bioclim.html
# see also geodata::worldclim_country() if you want to download higher-resolution variables for smaller parts of the world


# or instead get some MARINE layers:

# marine_layer_names <- c("Chlorophyll", "Current.Velocity", "Ice.thickness", "Salinity", "Temperature")  # using only those with future projections available at https://bio-oracle.org/data/2.0, because we intend to project models to the future later on

# layers <- terra::rast(lapply(marine_layer_names, function(v) geodata::bio_oracle(path = "../outputs/variables", var = v, stat = "Mean", benthic = FALSE)))  # check help("bio_oracle") for other options in 'stat', 'benthic' and 'depth'


plot(layers)

names(layers)


# simplify variable names by replacing the prefix with nothing:

names(layers) <- gsub("wc2.1_5m_", "", names(layers))  # for the terrestrial example data

names(layers) <- gsub("Present.", "", names(layers))  # for the marine example data

names(layers)


# check number of layers:

terra::nlyr(layers)


# check spatial resolution and coordinate reference system:

terra::res(layers)

terra::crs(layers, proj = TRUE)


# notice how actual cell size varies across latitudes:

plot(terra::cellSize(layers, unit = "km"), main = "Pixel area (km2)")

plot(countries, add = TRUE)


# plot a couple of layers to see how they look:

names(layers)

plot(layers[[2]])

plot(layers[[4]])


# DELIMIT THE MODELLING REGION ----

# convert species occurrence coordinates table to a spatial object 
#(like when you import a delimited text file into a GIS, you need to specify the names of the columns that contain the spatial coordinates [point geometry] and the geographic projection / coordinate reference system):

names(occs)

occ_points <- terra::vect(occs, geom = c("decimalLongitude", "decimalLatitude"), keepgeom = TRUE, crs = "EPSG:4326")  # because this is the CRS of the example coordinates, as per the GBIF website - change as appropriate!

plot(occ_points, background = "lightblue")

plot(countries, col = "tan", alpha = 0.5, add = TRUE)

text(terra::crop(countries, occ_points), labels = "NAME_0", inside = TRUE, col = "brown")


# define a modelling region, FOR EXAMPLE:

mod_region <- fuzzySim::getRegion(occ_points, type = "clust_width", background = "lightblue", main = my_species)  # see help(getRegion) and check out other options, which may be more appropriate for your data!

plot(countries, col = "tan", lwd = 0.2, alpha = 0.5, add = TRUE)


# IF YOU USED A LIMITED WINDOW OF COORDINATES to download the occurrence data, you must limit the modelling region also to that window:

mod_region <- crop(mod_region, download_window)


plot(mod_region, border = "orange", lwd = 4, add = TRUE)


# ASSIGNMENT 1: if you used different data than the example, post the map generated by the previous commands


# WHEN YOU HAVE TIME, you can also limit the modelling region to user-defined polygons within this
# e.g., for terrestrial or freshwater species, you can terra::crop() with apparently well-surveyed countries, or terra::erase() insufficiently surveyed countries
# for marine species, you can terra::buffer() well-surveyed coastal waters of countries, continents or islands (see e.g. https://modtools.wordpress.com/2023/03/08/getting-continent-mainland-and-island-maps-in-r)


# for the TERRESTRIAL EXAMPLE SPECIES, the region in northern Africa is visibly under-surveyed, so let's exclude those countries from the modelling region:

text(terra::crop(countries, occ_points), labels = "NAME_0", inside = TRUE, col = "brown")

exclude <- subset(countries, countries$NAME_0 %in% c("Canada"))

mod_region <- terra::crop(mod_region, countries)  # DONT' DO THIS FOR MARINE SPECIES!!!

mod_region <- terra::erase(mod_region, exclude)

plot(mod_region, col = "tan")


# now import and cut (crop + mask) the variable maps to the extent of the modelling region:

plot(layers[[1:4]])

layers_cut <- terra::crop(layers, mod_region, mask = TRUE)

plot(layers_cut[[1:4]])


plot(layers_cut[[2]], background = "lightblue")

plot(countries, col = "tan", alpha = 0.3, add = TRUE)

plot(mod_region, border = "orange", lwd = 4, add = TRUE)

plot(occ_points, col = "cyan3", pch = 20, cex = 0.3, add = TRUE)

# check that everything overlaps correctly!


# you can add other variables that you may have as raster maps -- e.g., assuming you have a layer named elevation:

# elevation <- terra::project(elevation, layers_cut)

# layers_cut <- c(layers_cut, elevation)

# names(layers_cut)

# note, however, that this may make it harder for you to project your models to future climates (which we will do on day 4)


# SET SPATIAL RESOLUTION ----

# closely inspect your species occurrence data vs. the size of the variables' pixels:

plot(terra::cellSize(layers_cut, unit = "km", mask = TRUE), main = "Pixel area (km2)")

plot(layers_cut[[1]], ext = c(-125, -50, 20, 50))  # xmin, xmax, ymin, ymax - change as appropriate within the axes of your previous figure!

# plot(layers_cut[[1]], ext = c(-115, -113, 30.5, 32))  # for the MARINE example species

points(occ_points, col = "cyan2", cex = 0.4)

# plot within different x/y limits if necessary to check that your presence point resolution isn't coarser than pixel resolution (i.e., if you don't have many evenly spaced points with pixels in between -- see lecture "04_predictor_variables.pdf")

# if necessary (which is not the case for the example data), you can aggregate the layers, to e.g. a 3-times coarser resolution (choose the 'fact' value that best matches your presence data resolution to your variables' resolution):

layers_aggr <- terra::aggregate(layers_cut, fact = 3, fun = "mean", na.rm = TRUE)

terra::res(layers_aggr)

plot(layers_aggr[[1]])

points(occ_points, col = "cyan2", cex = 0.2)


# run the command below ONLY if you did need to aggregate the layers (ask me if in doubt!):

#layers_cut <- layers_aggr


# save the cut layers to a folder on disk (we'll need them later!):

terra::writeRaster(layers_cut, filename = paste0(data_folder, "/layers_cut.tif"), gdal = c("COMPRESS=DEFLATE", "PREDICTOR=3"), overwrite = TRUE)


# get a dataframe of the species occurrence data gridded to the resolution of the raster variables (i.e., one row per pixel with the values of the variables and the presence/absence of species records):

head(occs)

gridded_data <- fuzzySim::gridRecords(rst = layers_cut, pres.coords = occ_points, plot = TRUE)

# if you have (sufficient) absences, you can provide them as 'abs.coords' to this function, instead of using all pixels without presence

plot(countries, lwd = 0.5, add = TRUE)

head(gridded_data)

nrow(gridded_data)  # should be the same number as:

sum(terra::values(terra::noNA(layers_cut)))


names(gridded_data)


# plot the gridded records:

plot(layers_cut[[2]])


# plot the absences (pixels without presence records):

points(subset(gridded_data, gridded_data$presence == 0, select = c("x", "y")), col = "red", cex = 0.15)


# plot the presences (pixels with presence records):

points(subset(gridded_data, gridded_data$presence == 1, select = c("x", "y")), col = "cyan2", cex = 0.4)


# (OPTIONALLY) SELECT ABSENCES ----

# you can randomly select among the absences, optionally biasing this selection towards areas more likely to be visited by humans (to address survey bias):

nrow(gridded_data)

table(gridded_data$presence)  # number of presences and absences


bias_layer <- geodata::footprint(path = "../outputs/variables")  # TERRESTRIAL ONLY!

bias_layer <- terra::project(bias_layer, layers_cut)  # makes them match


plot(bias_layer, main = "Human footprint")

plot(occ_points, col = "cyan", cex = 0.2, add = TRUE)


# for freshwater species, IF YOU HAVE a fairly complete layer of the rivers network in your mod_region, you can delete pixels that don't overlap any rivers:

# rivers <- terra::vect("../inputs/rivers.gpkg")  # use your own file name

# rivers <- terra::project(rivers, bias_layer)

# bias_layer <- terra::mask(bias_layer, rivers)

# if your rivers layer is not that complete, instead of deleting all the non-river pixels (which will probably leave an insufficient sample size), you can explore ?terra::cover or other ways to combine the human and river layers, FOR EXAMPLE:

# rivers_rast <- terra::rasterize(rivers, layers_cut, background = 0)

# bias_layer <- bias_layer * (rivers_rast + 1)

# plot(bias_layer)


# for marine environments, try e.g. shipping density - but see more maps at https://oceanhealthindex.org/resources/data/cumulative-human-impacts, or https://knb.ecoinformatics.org/view/resource_map_doi:10.5063/F1NZ85ZN:

# download.file("https://datacatalogfiles.worldbank.org/ddh-published/0037580/5/DR0045406/shipdensity_global.zip", destfile = "../outputs/shipdensity_global.zip")

# bias_layer <- terra::rast("/vsizip/../outputs/shipping.zip/shipdensity_global.tif", win = terra::ext(layers_cut))

# plot(bias_layer)


# you can also create your own bias layer e.g. with the fuzzySim::biasLayer() function


# select among the absences to get a total of e.g. up to 8,000 data points:

gridded_data$selected <- fuzzySim::selectAbsences(gridded_data, sp.cols = "presence", coord.cols = c("x", "y"), n = 8000 - sum(gridded_data$presence, na.rm = TRUE), seed = 1234, df = FALSE, bias = bias_layer)

# if you don't have or don't want to use a bias layer, run the above command without the 'bias' argument, or with bias=TRUE (see help file!)

sum(gridded_data$selected)


plot(bias_layer)

plot(subset(gridded_data, gridded_data$selected == TRUE), col = "magenta", cex = 0.2, add = TRUE)


# plot within a limited coordinate range to see closer:

plot(occ_points)  # see coordinates on the plot axes, and pick a small region with presences within which to look closer:

plot(layers_cut[[1]], ext = c(-125, -50, 20, 50), background = "lightblue", main = my_species)  # for the example species! change as appropriate for your data

# plot(layers_cut[[1]], ext = c(-125, -50, 20, 50), background = "lightblue", main = my_species)  # for the MARINE example species

plot(countries, col = "tan", alpha = 0.5, add = TRUE)

points(occ_points, cex = 0.3)

points(subset(gridded_data, gridded_data$presence == 0 & gridded_data$selected == 1, select = c("x", "y")), col = "red", pch = 1, cex = 0.8)

points(subset(gridded_data, gridded_data$presence == 1, select = c("x", "y")), col = "cyan2", pch = 20, cex = 1, alpha = 0.6)

legend("bottom", bg = "white", cex = 0.8, horiz = TRUE, y.intersp = 0.01,
       legend = c(paste("N pres =", sum(gridded_data$presence, na.rm = TRUE)),
                  paste("N total =", sum(gridded_data$selected))), xpd = NA)

# use a smaller 'cex' value if the legend doesn't fit in your figure


# ASSIGNMENT 2: if you used different data than the example, post the map generated by the previous commands


# save the modelling dataframe to a .csv file on disk:

write.csv(gridded_data, paste0(data_folder, "/occs_gridded.csv"), row.names = FALSE)
