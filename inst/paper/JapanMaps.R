### Japan heatmap
### Use for creating Figure 3,4,5 in main article and Figure 8, 9, 12, 13 and 14 in Supplementary file

##### packages #####
pkgs <- c("deldir", "sf", "leaflet", "RColorBrewer","viridis")

for (pkg in pkgs) {
  if (!require(pkg, character.only = TRUE)) {
    message(paste0("Installing package: ", pkg))
    install.packages(pkg, dependencies = TRUE)
    library(pkg, character.only = TRUE)
  }
}
####################

## "MapSpecified" creates Figure 3 in main article
#area <- c(12,121,209,247,342,450,688,944)
MapSpecified <- function(lon,lat,area,area_name)
{
while(dev.cur() > 1) dev.off()
poly0 <- st_read("JPN_adm0.shp", quiet = TRUE)

xmin <- min(lon)-0.01
xmax <- max(lon)+0.01
ymin <- min(lat)-0.01
ymax <- max(lat)+0.01


bbox_mainland <- st_bbox(c(xmin = xmin, ymin = ymin,
                           xmax = xmax, ymax = ymax))
st_crs(bbox_mainland) <- st_crs(poly0)

poly0 <- st_crop(poly0, bbox_mainland)

poly0 <- st_simplify(poly0, dTolerance = 0.005)

pdf("Figure3.pdf", width = 5, height = 5)
par(mar = c(0, 0, 0, 0)) 

plot(st_geometry(poly0),border = "black")
points(lon,lat,cex=0.2,pch=16,col="gray")


lon_ad <- 3*c(-0.5,0,-0.1,0,0.2,0.6,1,-1.2)  
lat_ad <- 3*c(-0.2,1.2,0.5,-0.7,-0.6,-0.6,0,0)   

text(lon[area]+lon_ad,lat[area]+lat_ad,area_name,xpd = TRUE)

points(lon[area],lat[area],cex=1,pch=16)
arrow_lon_ad <- c(-0.2,-0.2,0,0,0,0,0,0)
arrow_lat_ad <- c(0.2,-0.2,-0.2,0.2,0.2,0.2,-0.5,-0.5)
arrows(lon[area]+lon_ad+arrow_lon_ad,lat[area]+lat_ad+arrow_lat_ad,lon[area],lat[area],lwd=2, length=0.1)
dev.off()

return("Figure 3 has been created and saved as 'Figure3.pdf'")


}#End




###"Heatmap" creates Figure 4 in main article  
### and Figure 8, 9 and 12 in Supplementary file 
Heatmap <- function(output,lon,lat,output_domain,name="parameter",Legend=FALSE,
                    breaks=NULL,digits=2,open_top=FALSE){
## breaks: the boundaries of the colour bands, shared by every panel of a
## figure so that a colour means the same thing in each. NULL keeps the old
## behaviour, twenty bands of equal width over range(output_domain), which is
## unusable for a quantity as skewed as the return level: one site is four
## times the 99th percentile, so 87% of the country lands in three bands.

poly0 <- st_read("JPN_adm0.shp", quiet = TRUE)
xmin <- min(lon)-0.01
xmax <- max(lon)+0.01
ymin <- min(lat)-0.01
ymax <- max(lat)+0.01

bbox_mainland <- st_bbox(c(xmin = xmin, ymin = ymin,
                           xmax = xmax, ymax = ymax))
st_crs(bbox_mainland) <- st_crs(poly0)
poly0 <- st_crop(poly0, bbox_mainland)
poly0 <- st_simplify(poly0, dTolerance = 0.005)

bbox <- st_bbox(poly0)
  #tiles <- deldir(lon, lat, rw = as.numeric(bbox)[c(1,3,2,4)])
  tiles <- deldir(lon, lat)
  tile.list <- tile.list(tiles)

tile_sf <- st_sf(id = 1:length(tile.list),
                 geometry = st_sfc(lapply(tile.list, function(tile){
                   coords <- cbind(tile$x, tile$y)
                   coords <- rbind(coords, coords[1,])
                   st_polygon(list(coords))
                 }), crs = st_crs(poly0)))

poly3 <- st_intersection(tile_sf, poly0)

all_ids <- tile_sf$id 
present_ids <- poly3$id 
missing_ids <- setdiff(all_ids, present_ids)

bbox <- st_bbox(poly0)

empty_geom <- st_sfc(lapply(missing_ids, function(x) {
  st_polygon(list(matrix(
    c(
      bbox["xmin"], bbox["ymin"],
      bbox["xmin"]+1e-4, bbox["ymin"],
      bbox["xmin"], bbox["ymin"]+1e-4,
      bbox["xmin"], bbox["ymin"]
    ), ncol=2, byrow=TRUE)))
}), crs = st_crs(poly0))

empty_attr <- as.data.frame(matrix(NA, nrow=length(missing_ids), ncol=ncol(poly3)-1))
colnames(empty_attr) <- colnames(poly3)[colnames(poly3) != attr(poly3, "sf_column")]

empty_sf <- st_sf(empty_attr, geometry = empty_geom)
poly3_full <- rbind(poly3, empty_sf)
poly3_full <- poly3_full[order(poly3_full$id), ]

poly3 <- poly3_full


domain <- range(output_domain, na.rm = TRUE)

pal_func <- colorRampPalette(brewer.pal(9, "YlOrRd"))

if (is.null(breaks)) breaks <- seq(domain[1], domain[2], length.out = 21)
breaks <- unique(sort(breaks))
stopifnot(length(breaks) >= 3)
ncol_use <- length(breaks) - 1
cols_use <- pal_func(ncol_use)

output_cut <- cut(output, breaks = breaks, include.lowest = TRUE)
color <- cols_use[as.numeric(output_cut)]
poly3$color <- color

## every band is listed, so a quantile scale can be read off the map
fmt <- paste0("%.", digits, "f ~ %.", digits, "f")
leg_labels <- sprintf(fmt, breaks[-length(breaks)], breaks[-1])
## open_top: the highest band of a skewed quantity is wide and its upper end is
## one site, so naming that end misleads. It is written as an open range.
if (open_top)
  leg_labels[length(leg_labels)] <-
    sprintf(paste0("> %.", digits, "f"), breaks[length(breaks) - 1])
leg_colors <- cols_use
if (ncol_use > 12) {           # keep the key readable when there are many bands
  keep <- unique(round(seq(1, ncol_use, length.out = 10)))
  leg_labels <- leg_labels[keep]; leg_colors <- leg_colors[keep]
}


 
 
par(mar = c(0, 0, 0, 0)) 
plot(st_geometry(poly3), col =  poly3$color, border = NA)
plot(st_geometry(poly0), add = TRUE, border = "black")

if(Legend==TRUE)
{
legend("topleft", 
       legend = leg_labels, 
       fill = leg_colors, 
       title = paste(name), 
       cex = 1.2, bty = "n")
}

}#End

###HeatmapCluster creates Figure 5 in main article
###

HeatmapCluster <- function(output,lon,lat,name="parameter",sites,Legend=FALSE){

K <- length(sites)

##### パッケージ #####
library(deldir)
library(sf)
library(leaflet)
library(RColorBrewer)
library(viridis)
my_cols <- c(brewer.pal(K, "Set1"), "white")
## Restore the palette on exit. Leaving it set changes the default colour index 1
## for everything drawn afterwards in the same session, which is how the tile
## boundaries of HeatmapMark came out red instead of black.
old_palette <- palette(my_cols)
on.exit(palette(old_palette), add = TRUE)

poly0 <- st_read("JPN_adm0.shp", quiet = TRUE)

xmin <- min(lon)-0.01
xmax <- max(lon)+0.01
ymin <- min(lat)-0.01
ymax <- max(lat)+0.01

bbox_mainland <- st_bbox(c(xmin = xmin, ymin = ymin,
                           xmax = xmax, ymax = ymax))
st_crs(bbox_mainland) <- st_crs(poly0)

poly0 <- st_crop(poly0, bbox_mainland)

poly0 <- st_simplify(poly0, dTolerance = 0.005)

bbox <- st_bbox(poly0)
  #tiles <- deldir(lon, lat, rw = as.numeric(bbox)[c(1,3,2,4)])
  tiles <- deldir(lon, lat)
  tile.list <- tile.list(tiles)

tile_sf <- st_sf(id = 1:length(tile.list),
                 geometry = st_sfc(lapply(tile.list, function(tile){
                   coords <- cbind(tile$x, tile$y)
                   coords <- rbind(coords, coords[1,])
                   st_polygon(list(coords))
                 }), crs = st_crs(poly0)))

poly3 <- st_intersection(tile_sf, poly0)

all_ids <- tile_sf$id 

present_ids <- poly3$id 

missing_ids <- setdiff(all_ids, present_ids)

bbox <- st_bbox(poly0)


empty_geom <- st_sfc(lapply(missing_ids, function(x) {
  st_polygon(list(matrix(
    c(
      bbox["xmin"], bbox["ymin"],
      bbox["xmin"]+1e-4, bbox["ymin"],
      bbox["xmin"], bbox["ymin"]+1e-4,
      bbox["xmin"], bbox["ymin"]
    ), ncol=2, byrow=TRUE)))
}), crs = st_crs(poly0))


empty_attr <- as.data.frame(matrix(NA, nrow=length(missing_ids), ncol=ncol(poly3)-1))
colnames(empty_attr) <- colnames(poly3)[colnames(poly3) != attr(poly3, "sf_column")]

empty_sf <- st_sf(empty_attr, geometry = empty_geom)
poly3_full <- rbind(poly3, empty_sf)
poly3_full <- poly3_full[order(poly3_full$id), ]

poly3 <- poly3_full




poly3$color <- 0
for(j in 1:K)
{
poly3$color[poly3$id %in% which(output==j)]  <- j
}


  
par(mar = c(0, 0, 0, 0)) 
plot(st_geometry(poly3), col =  poly3$color, border = NA)
  plot(st_geometry(poly0), add = TRUE,border="black")
plot(st_geometry(poly3), add = TRUE,border="black", lwd = 0.3)

if (Legend) {
  legend("topleft",
         legend = c(sites,"Other"),
         fill   = c(1:8, "#F0F0F0"),
         title  = name,
         bty = "n", cex = 1.2)
}
}#End




##
##Heatmap_diff creates Figure 13 in Supplementary file
Heatmap_diff <- function(output1,output2,lon,lat,name="parameter"){
poly0 <- st_read("JPN_adm0.shp", quiet = TRUE)

xmin <- min(lon)-0.01
xmax <- max(lon)+0.01
ymin <- min(lat)-0.01
ymax <- max(lat)+0.01


bbox_mainland <- st_bbox(c(xmin = xmin, ymin = ymin,
                           xmax = xmax, ymax = ymax))
st_crs(bbox_mainland) <- st_crs(poly0)

poly0 <- st_crop(poly0, bbox_mainland)
poly0 <- st_simplify(poly0, dTolerance = 0.005)

bbox <- st_bbox(poly0)
  #tiles <- deldir(lon, lat, rw = as.numeric(bbox)[c(1,3,2,4)])
  tiles <- deldir(lon, lat)
  tile.list <- tile.list(tiles)

tile_sf <- st_sf(id = 1:length(tile.list),
                 geometry = st_sfc(lapply(tile.list, function(tile){
                   coords <- cbind(tile$x, tile$y)
                   coords <- rbind(coords, coords[1,])
                   st_polygon(list(coords))
                 }), crs = st_crs(poly0)))

poly3 <- st_intersection(tile_sf, poly0)


all_ids <- tile_sf$id 
present_ids <- poly3$id 
missing_ids <- setdiff(all_ids, present_ids)


bbox <- st_bbox(poly0)


empty_geom <- st_sfc(lapply(missing_ids, function(x) {
  st_polygon(list(matrix(
    c(
      bbox["xmin"], bbox["ymin"],
      bbox["xmin"]+1e-4, bbox["ymin"],
      bbox["xmin"], bbox["ymin"]+1e-4,
      bbox["xmin"], bbox["ymin"]
    ), ncol=2, byrow=TRUE)))
}), crs = st_crs(poly0))


empty_attr <- as.data.frame(matrix(NA, nrow=length(missing_ids), ncol=ncol(poly3)-1))
colnames(empty_attr) <- colnames(poly3)[colnames(poly3) != attr(poly3, "sf_column")]

empty_sf <- st_sf(empty_attr, geometry = empty_geom)
poly3_full <- rbind(poly3, empty_sf)
poly3_full <- poly3_full[order(poly3_full$id), ]

poly3 <- poly3_full

output <- output2-output1
n_colors <- 9
pal_func <- colorRampPalette(brewer.pal(9, "RdBu"))
cols <- pal_func(n_colors)

probs <- seq(0, 1, length.out = n_colors + 1)
breaks <- quantile(output, probs = probs, na.rm = TRUE)
breaks[1] <- -1
output_cut <- cut(output, breaks = breaks, include.lowest = TRUE)

color <- cols[as.numeric(output_cut)]
poly3$color <- color

leg_labels <- sprintf("%.2f ~ %.2f", breaks[-length(breaks)], breaks[-1])
leg_labels[1] <- sprintf("< %.2f", breaks[2])
leg_labels[length(leg_labels)] <- 
  sprintf("> %.2f", breaks[length(breaks)-1])
leg_colors <- cols

 
  
par(mar = c(0, 0, 0, 0)) 
 # plot(st_geometry(poly3), col = poly3$color, border = NA)
plot(st_geometry(poly3), col =  poly3$color, border = NA)
plot(st_geometry(poly0), add = TRUE, border = "black", lwd = 0.8)
#plot(st_geometry(poly3), add = TRUE, lwd = 0.3)

legend("topleft", 
       legend = leg_labels, 
       fill = leg_colors, 
       title = paste(name), 
       cex = 1.2, bty = "n")

}



############################
############################
##HeatmapMark creates Figure 14 in Supplementary file

HeatmapMark <- function(output,lon,lat,name="parameter",Legend=FALSE,
                        mesh="grey70"){
## mesh: colour of the boundaries between the Voronoi cells of the sites. It used
## to be left to the default colour index, which the palette set by
## HeatmapCluster turned red. Pass NA to leave the mesh out; with 996 cells a
## black mesh is legible but busy, and the figure is about the extent of the two
## groups rather than about the individual cells.

poly0 <- st_read("JPN_adm0.shp", quiet = TRUE)

xmin <- min(lon)-0.01
xmax <- max(lon)+0.01
ymin <- min(lat)-0.01
ymax <- max(lat)+0.01


bbox_mainland <- st_bbox(c(xmin = xmin, ymin = ymin,
                           xmax = xmax, ymax = ymax))
st_crs(bbox_mainland) <- st_crs(poly0)

poly0 <- st_crop(poly0, bbox_mainland)

poly0 <- st_simplify(poly0, dTolerance = 0.005)

bbox <- st_bbox(poly0)
  #tiles <- deldir(lon, lat, rw = as.numeric(bbox)[c(1,3,2,4)])
  tiles <- deldir(lon, lat)
  tile.list <- tile.list(tiles)

tile_sf <- st_sf(id = 1:length(tile.list),
                 geometry = st_sfc(lapply(tile.list, function(tile){
                   coords <- cbind(tile$x, tile$y)
                   coords <- rbind(coords, coords[1,])
                   st_polygon(list(coords))
                 }), crs = st_crs(poly0)))

poly3 <- st_intersection(tile_sf, poly0)

all_ids <- tile_sf$id 

present_ids <- poly3$id 

missing_ids <- setdiff(all_ids, present_ids)

bbox <- st_bbox(poly0)


empty_geom <- st_sfc(lapply(missing_ids, function(x) {
  st_polygon(list(matrix(
    c(
      bbox["xmin"], bbox["ymin"],
      bbox["xmin"]+1e-4, bbox["ymin"],
      bbox["xmin"], bbox["ymin"]+1e-4,
      bbox["xmin"], bbox["ymin"]
    ), ncol=2, byrow=TRUE)))
}), crs = st_crs(poly0))


empty_attr <- as.data.frame(matrix(NA, nrow=length(missing_ids), ncol=ncol(poly3)-1))
colnames(empty_attr) <- colnames(poly3)[colnames(poly3) != attr(poly3, "sf_column")]

empty_sf <- st_sf(empty_attr, geometry = empty_geom)
poly3_full <- rbind(poly3, empty_sf)
poly3_full <- poly3_full[order(poly3_full$id), ]

poly3 <- poly3_full


poly3$color <- "#F0F0F0"
poly3$color[poly3$id %in% which(output==1)]  <- "red"
poly3$color[poly3$id %in% which(output==2)] <- "blue"


 
par(mar = c(0, 0, 0, 0)) 
plot(st_geometry(poly3), col =  poly3$color, border = NA)
if (!is.na(mesh)) plot(st_geometry(poly3), add = TRUE, lwd = 0.3, border = mesh)
plot(st_geometry(poly0), add = TRUE, border = "black")

if (Legend) {
  legend("topleft",
         legend = c("Largest group", "2nd largest group", "Other"),
         fill   = c("red", "blue", "#F0F0F0"),
         title  = name,
         bty = "n", cex = 1.2)
}
}





 