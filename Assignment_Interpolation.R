# Interpolation project

# Load packages

library(tidyverse)
library(sf)
library(viridis)
library(terra)
library(ggplot2)
library(stars)
library(tidyterra)
library(plot3D)
library(rgl)
library(gstat)
library(plotly)
library(akima)
library(rnaturalearth)
library(janitor)

# Explore the data (PM 2.5 levels in California 13/08/2025)

pm_all <-read.csv("data/pm2.5_alldata.csv")

# Inspect the data

dim(pm_all) # Observations = 31560, Variables = 22

head(pm_all, 10)
tail(pm_all, 10)

# Clean names (replace spaces in variable names with _ )

pm_all <- pm_all %>%
  janitor::clean_names()

names(pm_all)

# Create a new dataset with only the necessary variables

# Select data for date 08/13/2025

pm_1 <- pm_all %>%
  filter(date == "08/13/2025")

dim(pm_1)

# Check number of stations

names(pm_1)
str(pm_1$site_id) # numerical
pm_1$site_id <- as.factor(pm_1$site_id ) # convert to categorical
str(pm_1$site_id) # check
n_distinct(pm_1$site_id) # total = 71 distinct stations

summary(pm_1$site_id) # four stations have more than 1 observations (two)

head(pm_1, 10)
tail(pm_1, 10)

# Select only the necessary variables

pm <- pm_1 %>%
  select("daily_mean_pm2_5_concentration", "site_latitude", "site_longitude") %>%
  rename(pm = daily_mean_pm2_5_concentration,
         lat = site_latitude,
         long = site_longitude)


dim(pm) # Observations = 75, Variables = 3

head(pm, 10)
tail(pm, 10) 

# Check NA values

sum(is.na(pm)) # 0

# Save R objects to a file
saveRDS(pm, "Data/pm.rds")

# Save workspace
save.image(file = "Data/pm.rdata")

# Visualize the data

plot(pm)

# Summarise the data (pm 2.5)

summary(pm$pm) # mean slightly higher than median, max = 17.5

ggplot(pm, aes(y=pm))+
  geom_boxplot(outlier.colour = "red")

hist(pm$pm,
     main = NULL,
     xlab = "PM2.5 Concentration",
     ylab = "Frequency",
     xlim = c(0,20))

png("Figures/pm_histogram.png", width = 700, height = 500)

hist(pm$pm,
     main = NULL,
     xlab = "PM2.5 Concentration",
     ylab = "Frequency",
     xlim = c(0,20))

dev.off()

qqnorm(pm$pm)
qqline(pm$pm, col = "red") # mostly normal, but there are some outliers/deviations from the straight line, especially at the tails

# convert the dataframe into an sf (simple feature)* object, 
# and specify a Coordinate Reference System (CRS).

# *sf objects are specialised data frames used for spatial analysis - 
# they combine attribute data with geometry in a single row
# (meaning that lat&long are combined together in a single column)

pm_sf <- st_as_sf(pm, coords=c("long", "lat"), crs = 4326) 

  # double check CRS

  st_crs(pm_sf)

# plot the spatial component:

ggplot() + 
  geom_sf(data = pm_sf)+
  theme_classic()

# Transform the coordinates to a local projection
# Here, we are using the Universal Transverse Mercator projection zones 10N and 11N (EPSG=EPSG:3310), which is a projection that can be used for California.

pm_sf_tr<-st_transform(pm_sf, 3310)

# Create a grid to interpolate into (empty raster)

# Download the administrative boundary for California 

states <- ne_states(country = "united states of america", returnclass = "sf")

head(states)

cal <- states %>% 
  filter(name == "California")

ggplot() +
  geom_sf(data = cal) +
  theme_minimal() 

# check the CRS 

st_crs(cal) # WGS 84

# transform to projection identified above

cal_tr <- st_transform(cal, 3310)

# plot to check boundaries

ggplot() + 
  geom_sf(data = cal_tr)+
  theme_classic()

# Plot PM2.5 concentrations on Cal map

ggplot() + 
  geom_sf(data = cal_tr) + 
  geom_sf(data = pm_sf_tr, mapping = aes(col = pm))+
  labs(col = "PM2.5")+
theme_minimal()
  
# assign plot to an object

pm_points <-   ggplot() + 
  geom_sf(data = cal_tr) + 
  geom_sf(data = pm_sf_tr, mapping = aes(col = pm))+
  labs(col = "PM2.5")+
  theme_minimal()

# save plot

ggsave(plot = pm_points,
       file = "Figures/pm_points.png",
       width = 5,
       height = 5,
       dpi = 300)

# Create a grid inside the boundary polygon

grd <- cal_tr %>% 
  st_make_grid(cellsize = 10000) %>% # specify resolution (10 km in this case)
  st_intersection(cal_tr) # only within the polygon

# Visualize it!

ggplot() + 
  geom_sf(data = cal_tr) + 
  geom_sf(data = grd)+
  geom_sf(data = pm_sf_tr)+
  theme_classic()

# Deterministic methods of interpolation

#  Inverse Distance Weighting

# idp = inverse distance weighting power (default = 2)

idw_interp = idw(pm ~ 1, locations = pm_sf_tr,
                 newdata = grd, idp = 2)

# visualize it!

ggplot()+
  geom_sf(data=idw_interp, aes(fill=var1.pred))+
  theme_minimal()+ 
  scale_fill_viridis_c(name = "PM2.5")

pm_idw <- ggplot()+
  geom_sf(data=idw_interp, aes(fill=var1.pred))+
  theme_minimal()+ 
  scale_fill_viridis_c(name = "PM2.5")

ggsave(filename = "Figures/pm_idw.png",
       plot = pm_idw,
       width = 5,
       height = 5,
       dpi = 300)

# Add station location points

ggplot()+
  geom_sf(data=idw_interp, aes(fill=var1.pred, x=x, y=y))+
  xlab(NULL) + ylab(NULL) +
  geom_sf(data = st_cast(cal_tr, "MULTILINESTRING"))+
  geom_sf(data = pm_sf_tr)+
  theme_minimal()+ 
  scale_fill_viridis_c(name = "PM2.5")

pm_idw_points <- ggplot()+
  geom_sf(data=idw_interp, aes(fill=var1.pred, x=x, y=y))+
  xlab(NULL) + ylab(NULL) +
  geom_sf(data = st_cast(cal_tr, "MULTILINESTRING"))+
  geom_sf(data = pm_sf_tr)+
  theme_minimal()+ 
  scale_fill_viridis_c(name = "PM2.5")

ggsave(filename = "Figures/pm_idw_points.png",
       plot = pm_idw_points,
       width = 5,
       height = 5,
       dpi = 300)

# look at this in 3D

# select variables of interest and convert to data frame

idw_interp_pl<-idw_interp%>%
  select(x,y,var1.pred)%>%
  rename(z=var1.pred)%>%
  as.data.frame()

# create a grid from x and y and z will be the matrix over that grid:

idw_interp_pl <- with(idw_interp_pl, interp(x, y, z,
                                            duplicate = "mean"))

# plot using plotly

plot_ly(x = idw_interp_pl$x, y = idw_interp_pl$y, z = idw_interp_pl$z,
        type = "surface")

# Exercise: 
# Run an inverse distance weighting interpolation. 
# Increase the relative effect of distant points to produce a smoother map. 
# Call the new object idw_interp2
# Visualize your results using ggplot.


idw_interp2 = idw(pm ~ 1, locations = pm_sf_tr,
                  newdata = grd, idp = 1)

# idp = inverse distance weighting power (idp = 1, to increase the relative effect of distance points)

# visualize it!

ggplot()+
  geom_sf(data=idw_interp2, aes(fill=var1.pred))+
  theme_classic()+ 
  scale_fill_viridis_c()

# Geostatistical methods of interpolation

# Kriging (ordinary Kriging)

# 1. Describe the spatial variation in the sampled data

# Create variogram

# A semivariogram describes the relationship between distance and semivariance

vario = variogram(pm~ 1, locations = pm_sf_tr)

# Visualize

plot(vario)

plot(vario, plot.numbers = TRUE, xlab = "distance h [m]",
     ylab = expression (gamma(h)),
     xlim = c(0, 1.055*max(vario$dist)),
     cex = 1.5)

# where gamma(h) = semivariance

png("Figures/pm_semivariogram.png", width = 800, height = 600)

plot(vario, plot.numbers = TRUE, xlab = "distance h [m]",
     ylab = expression (gamma(h)),
     xlim = c(0, 1.055*max(vario$dist)),
     cex = 1.5)

dev.off()


# A note on anisotropy

# Sometimes the similarity in the sampled values depends not only on the distance between points but also on the direction.
# Construct a semivariogram MAP to determine whether there are differences in the spatial structure based on direction

#   Specify a cutoff value (= max. distance used to generate semivariances).
#     Use 400 km as the cutoff based on the semivariogram constructed above
#   Specify also the width (= width of distance intervals into which semivariance estimates are grouped)

vario_map = variogram(pm ~ 1, locations = pm_sf_tr, cutoff = 400000,  width = 100000, map=TRUE)

plot(vario_map, 
     col.regions = hcl.colors(40, palette = "ag_GrnYl", rev = TRUE)) 

# The semivariogram map shows spatial correlation

png("Figures/pm_semivariogram_map.png", width = 600, height = 600)

plot(vario_map, 
     col.regions = hcl.colors(40, palette = "ag_GrnYl", rev = TRUE)) 

dev.off()


# 2. Summarise the spatial variation

show.vgms(models = c("Sph", "Gau", "Pow", "Exp"), 
          range = 1.4, max = 2.5, as.groups = TRUE)

# Looking at the variogram, which model would you guess fits the data best?

model <- vgm(nugget = 1, psill = 20, model = "Gau", range = 400000)
plot(vario, model = model)

# save plot

png("Figures/pm__model_plot_Gau.png", width = 600, height = 600)

plot(vario, model = model)

dev.off()

# Adjust the model

fitted = fit.variogram(vario, model)
fitted

# plot semivariogram with model results
plot(vario, model = fitted)

# save plot

png("Figures/pm_fitted_model_Gau.png", width = 600, height = 600)

plot(vario, model = fitted)

dev.off()

# 3. Use the model to determimne weights

ok = krige(pm ~ 1,
           locations = pm_sf_tr,
           newdata = grd, 
           model = fitted,
           maxdist= 100000)


ok


# Visualize predictions

ggplot()+
  geom_sf(data=ok, aes(fill=var1.pred))+
  theme_classic()+ 
  scale_fill_viridis_c(na.value="white", name = "PM2.5")+
  theme_minimal()


pm_ok_pred <- ggplot()+
  geom_sf(data=ok, aes(fill=var1.pred))+
  theme_classic()+ 
  scale_fill_viridis_c(na.value="white", name = "PM2.5")+
  theme_minimal()

ggsave(filename = "Figures/pm_ok_gau_pred.png",
       plot = pm_ok_pred,
       width = 5,
       height = 5,
       dpi = 300)

# Visualise predictions together with station location points
  
ggplot()+
  geom_sf(data=ok, aes(fill=var1.pred))+
  theme_classic()+ 
  scale_fill_viridis_c(na.value="white", name = "PM2.5")+
  geom_sf(data = st_cast(cal_tr, "MULTILINESTRING"))+
  geom_sf(data = pm_sf_tr)


pm_ok_pred_points <- ggplot()+
  geom_sf(data=ok, aes(fill=var1.pred))+
  theme_classic()+ 
  scale_fill_viridis_c(na.value="white", name = "PM2.5")+
  geom_sf(data = st_cast(cal_tr, "MULTILINESTRING"))+
  geom_sf(data = pm_sf_tr)


ggsave(filename = "Figures/pm_ok_gau_pred_points.png",
       plot = pm_ok_pred_points,
       width = 5,
       height = 5,
       dpi = 300)

# Visualise the variance of the predictions

ggplot()+
  geom_sf(data=ok, aes(fill=var1.var))+
  theme_classic()+ 
  scale_fill_viridis_c(na.value="white", name = "variance")

pm_ok_pred_var <- ggplot()+
  geom_sf(data=ok, aes(fill=var1.var))+
  theme_classic()+ 
  scale_fill_viridis_c(na.value="white", name="variance")

ggsave(filename = "Figures/pm_ok_gau_pred_var.png",
       plot = pm_ok_pred_var,
       width = 5,
       height = 5,
       dpi = 300)

# Visualise the variance of the predictions together with the station locations

ggplot()+
  geom_sf(data=ok, aes(fill=var1.var))+
  theme_classic()+ 
  scale_fill_viridis_c(na.value="white", name = "variance")+
  geom_sf(data = st_cast(cal_tr, "MULTILINESTRING"))+
  geom_sf(data = pm_sf_tr)

pm_ok_pred_var_points <- ggplot()+
  geom_sf(data=ok, aes(fill=var1.var))+
  theme_classic()+ 
  scale_fill_viridis_c(na.value="white", name="variance")+
  geom_sf(data = st_cast(cal_tr, "MULTILINESTRING"))+
  geom_sf(data = pm_sf_tr)

ggsave(filename = "Figures/pm_ok_gau_pred_var_points.png",
       plot = pm_ok_pred_var_points,
       width = 5,
       height = 5,
       dpi = 300)

# Get citation for packages

citation("gstat")
