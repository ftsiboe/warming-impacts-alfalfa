#-------------------------------
# Preliminaries              ####
rm(list=ls(all=TRUE))
library(ggplot2);library(terra);library(ggridges);library(gridExtra);library(gtable);library(data.table)
if(Sys.info()['sysname'] =="Windows"){library(gganimate);library(magick)}
study_environment <- readRDS("data/study_environment.rds")
invisible(lapply(list.files("scripts/helpers", pattern = "[.]R$", full.names = TRUE), source))
sysname <- tolower(as.character(Sys.info()[["sysname"]]))
if(grepl("windows", sysname)){
  devtools::load_all("C:/Users/ftsib/Dropbox (Personal)/GitHub/packages/gwkit")
  devtools::load_all("C:/Users/ftsib/Dropbox (Personal)/GitHub/packages/rAgroClimate", quiet = TRUE)
}else{
  devtools::load_all(file.path(dirname(getwd()),"packages/gwkit"))
  devtools::load_all(file.path(dirname(getwd()),"rAgroClimate"), quiet = TRUE)
}
myTheme <-   ers_theme() +
  theme(plot.title= element_text(size=10.5),
        axis.title= element_text(size=9,color="black"),
        axis.text = element_text(size=10,color="black"),
        axis.title.y= element_text(size=9,color="black"),
        legend.title=element_blank(),
        legend.text=element_text(size=9),
        plot.caption = element_text(size=8),
        strip.text = element_text(size = 10),
        strip.background = element_rect(fill = "white", colour = "black", size = 1))

USMUR  <- rast(file.path(study_environment$gssurgo_archive,"MURASTER_30m.tif"))
States <- vect(file.path(study_environment$usaPolygons_archive,"USA_States.shp"))
States <- terra::project(States, terra::crs(USMUR))
States <- terra::crop(States, terra::ext(USMUR))

Counties <- vect(file.path(study_environment$usaPolygons_archive,"USA_Counties.shp"))
Counties <- terra::project(Counties, terra::crs(USMUR))
Counties <- terra::crop(Counties, terra::ext(USMUR))
Counties$fip<-as.character(paste0(stringr::str_pad(as.numeric(as.character(Counties$STATEFP)), 2, pad = "0"),
                                  stringr::str_pad(as.numeric(as.character(Counties$COUNTYFP)), 3, pad = "0")))

stnames <- as.data.frame(vect(file.path(study_environment$usaPolygons_archive,"USA_States.shp")))
stnames$state_code <- as.numeric(as.character(stnames$STATEFP))
stnames$State.Name <- stnames$NAME
stnames$State.Abbreviation <- stnames$STUSPS

#-------------------------------
# Preferred window           ####
# Highest in-sample R-squared among the candidate windows (5-10 months) that
# appear in optimal_knots.rds (004) for hay_alfalfa.
# Every "preferred spec" exhibit below filters to `preferred_period` rather than a
# hard-coded window, so the figures track this determination automatically.
.knots_all      <- as.data.frame(readRDS("output/optimal_knots.rds"))
.valid_periods  <- unique(.knots_all$target_periods[.knots_all$crop %in% "hay_alfalfa"])
.r2             <- as.data.frame(readRDS("output/summary/summary_piecewise.rds"))
.r2 <- .r2
.r2             <- .r2[.r2$crop %in% "hay_alfalfa" & .r2$climate_base %in% "1991_2020" &
                         .r2$name %in% "r.squared", ]
preferred_period <- select_preferred_period(.r2$period, .r2$Estimate_0000, .valid_periods, 105:110)
preferred_months <- preferred_period - 100
preferred_lab    <- paste0(preferred_months, " months**")
rm(.knots_all, .valid_periods, .r2)

Keep.List<-c("Keep.List",ls())
#-------------------------------
# Spatial Rep                ####
rm(list= ls()[!(ls() %in% c(Keep.List))])

Plot.data <- readRDS("data/spatial_representation.rds")
spa_rep <- Plot.data
spa_rep <- dplyr::inner_join(spa_rep,stnames[c("state_code","State.Name","STUSPS" )],by="state_code")

spa_rep$region <- ifelse(
  spa_rep$STUSPS %in% c("CT", "DE", "ME", "MD", "MA", "NH", "NJ", "NY", "PA", "RI", "VT"),"Northeast",
  NA)
spa_rep$region <- ifelse(
  spa_rep$STUSPS %in% c("IL", "IN", "IA", "KS", "MI", "MN", "MO", "NE", "ND", "OH", "SD", "WI"),"Midwest",
  spa_rep$region)
spa_rep$region <- ifelse(
  spa_rep$STUSPS %in% c("AL", "AR", "FL", "GA", "KY", "LA", "MS", "NC", "OK", "SC", "TN", "TX", "VA", "WV"),"South",
  spa_rep$region)
spa_rep$region <- ifelse(
  spa_rep$STUSPS %in% c("AZ", "CA", "CO", "HI", "ID", "MT", "NV", "NM", "OR", "UT", "WA", "WY"),"West",
  spa_rep$region)


rnk_reg <- doBy::summaryBy(area+inventory+production+yield~region,FUN=mean,data=spa_rep,na.rm=T,keep.names = T)
rnk_reg <- rnk_reg[complete.cases(rnk_reg),]
tops <- list()
for(xx in c("inventory","production","area","yield")){
  rnk_reg <- rnk_reg[order(-rnk_reg[,xx]),]
  tops[[xx]] <- paste0(paste0(rnk_reg$region," (",round(rnk_reg[,xx],2),")"),collapse = ", ")
}
tops

cor(spa_rep[c("inventory","production","area","yield")],use = "pairwise.complete.obs")

datax <- spa_rep[spa_rep$region %in% "South",]

cor(datax[c("inventory","production","area","yield")],use = "pairwise.complete.obs")
state_data <- doBy::summaryBy(area+inventory+production+yield~State.Name,FUN=mean,data=datax,na.rm=T,keep.names = T)
tops <- list()
for(xx in c("inventory","yield","area","production")){
  state_data <- state_data[order(-state_data[,xx]),]
  tops[[xx]]   <- paste0(paste0(state_data$State.Name[1:5]," (",round(state_data[,xx][1:5],2),")"),collapse = ", ")
}
tops
state_data <- state_data[order(state_data[,xx]),]
paste0(paste0(state_data$State.Name[1:5]," (",
              round(state_data[,"area"][1:5],2),", ",
              round(state_data[,"production"][1:5],2),", ",
              round(state_data[,"yield"][1:5],2),")"),collapse = ", ")

state_data <- doBy::summaryBy(area+inventory+production+yield~state_code,FUN=c(mean,sd),data=Plot.data,na.rm=T)
state_data <- dplyr::inner_join(state_data,stnames[c("state_code","State.Name","STUSPS" )],by="state_code")
write.csv(state_data,"output/exhibits/figure_data/spatial_Rep.csv")

Plot.data <- Plot.data |>  tidyr::gather(Type, Value, c("area","production","yield","inventory"))

USMUR  <- rast(file.path(study_environment$gssurgo_archive,"MURASTER_30m.tif"))
States <- vect(file.path(study_environment$usaPolygons_archive,"USA_States.shp"))
States <- terra::project(States, terra::crs(USMUR))
States <- terra::crop(States, terra::ext(USMUR))

Counties <- vect(file.path(study_environment$usaPolygons_archive,"USA_Counties.shp"))
Counties <- terra::project(Counties, terra::crs(USMUR))
Counties <- terra::crop(Counties, terra::ext(USMUR))
Counties$fip<-as.character(paste0(stringr::str_pad(as.numeric(as.character(Counties$STATEFP)), 2, pad = "0"),
                                  stringr::str_pad(as.numeric(as.character(Counties$COUNTYFP)), 3, pad = "0")))

# NDSU-branded single-hue sequential ramps (light -> dark), one per panel
plotlist <- list("area"=list("(a) Alfalfa Acres Harvested",c("#D7E5C8","#00583D"),"thousand acres"),
                 "production"=list("(b) Alfalfa Production Output",c("#BED73B","#003524"),"thousand tons"),
                 "yield"=list("(c) Alfalfa Yield",c("#9DD9F7","#0F374B"),"tons/acre"),
                 "inventory"=list("(d) Cattle inventory (including calves) as of January 1",c("#FEF389","#B83E27"),"thousand head"))

fig_fxn <- function(varp){
  # varp <- "inventory"
  merged_spat_vector <- terra::merge(Counties, Plot.data[Plot.data$Type %in% varp,], by="fip")
  sf_object <- sf::st_as_sf(merged_spat_vector)
  sf_object$Value <- cut(sf_object$Value,c(0,max(sf_object$Value,na.rm=T),quantile(sf_object$Value[! sf_object$Value %in% c(NA,Inf,-Inf,NaN)], probs = seq(0.1,1,0.2))))
  sf_object <- sf_object[!is.na(sf_object$Value), ]
  ggplot() +
    geom_sf(data = sf_object,aes(fill = Value), colour = NA,size = 0.2) +
    geom_sf(data = sf::st_as_sf(States), colour = "black", fill = NA,size = 0.2) +
    scale_fill_manual(drop=FALSE, values=colorRampPalette(plotlist[[varp]][[2]])(length(unique(as.character(sf_object$Value)))), na.value="#EEEEEE", name=plotlist[[varp]][[3]]) +
    labs(title= plotlist[[varp]][[1]], x = "", y = "",fill ="", fill='',caption = "") +
    guides(fill = guide_legend(nrow=6,override.aes = list(size=1))) +
    ers_theme() +
    theme_bw() +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.ticks.x = element_blank(),
          axis.ticks.y = element_blank(),
          plot.title=element_text(size=10),
          #legend.position="right",
          legend.background = element_blank(),
          legend.position=c(0.17,0.18),
          legend.key.size = unit(0.2,"cm"),
          legend.text=element_text(size=7),
          legend.title=element_text(size=7),
          axis.title.y = element_blank(),
          axis.text.x  = element_blank(), #
          axis.text.y  = element_blank())+coord_sf()
}

marg <- c(0.05,0.05,-0.01,0.05)

Fig1 <- cowplot::plot_grid(
  fig_fxn("area") + theme(plot.margin=unit(marg, "cm")) ,
  fig_fxn("production") + theme(plot.margin=unit(marg, "cm")) ,
  fig_fxn("yield") + theme(plot.margin=unit(marg, "cm")) ,
  fig_fxn("inventory")+ theme(plot.margin=unit(marg, "cm")) ,
  ncol=2, align="v",rel_heights=c(1,1,1,1),
  greedy=F)

save_exhibit("output/exhibits/spatial_Rep.png", Fig1, dpi = 600,width = 10, height = 7)

#-------------------------------
# Regression variables       ####
rm(list= ls()[!(ls() %in% c(Keep.List))])
knots <- as.data.frame(readRDS("output/optimal_knots.rds"))
knots <- knots[knots$crop %in% "hay_alfalfa" & knots$target_periods %in% preferred_period, ]
stopifnot(nrow(knots) == 1, knots$main)
Tmin <- knots$Tmin
Tmax <- knots$Tmax

data <- build_hay_weather_panel(
  crop = "hay_alfalfa", target_periods = preferred_period,   # data-driven preferred window (Table 1 & Figure 1)
  prism_weather_directory = "data/prism_weather")
data <- as.data.frame(data)
data[c("DD1", "DD2", "DD3")] <- build_piecewise_degree_days(data, Tmin, Tmax)

# Degree Days 1
DD1 <- ggplot(data=data, aes(x=commodity_year, y=DD1,group = commodity_year)) +
  geom_boxplot(color="#00583D",outlier.size=0.5) +
  labs(title=paste0("(b) Degree-day (below ",Tmin,"°C)"),
       x="\nYear",
       y = NULL,
       caption = "") +
  ers_theme() +
  theme_bw() +
  theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank(), axis.ticks.x = element_blank()) +
  theme(legend.position="none")+
  theme(legend.text= element_text(size=11),
        legend.title= element_blank(),
        axis.title.y= element_text(size=11),
        axis.title.x= element_text(size = 8, colour="black"),
        axis.text.x = element_text(size = 6,colour="black"), #
        axis.text.y = element_text(size = 8, colour="black"),
        plot.caption = element_text(size=11,hjust = 0 ,vjust = 0, face = "italic"),
        strip.text = element_text(size = 12),
        strip.background = element_rect(fill = "white", colour = "black", size = 1))
save_exhibit("output/exhibits/DD1.png", DD1, dpi = 600,width = 9, height = 6)

# Degree Days 2
DD2 <- ggplot(data=data, aes(x=commodity_year, y=DD2,group = commodity_year)) +
  geom_boxplot(color="#00583D",outlier.size=0.5) +
  labs(title=paste0("(c) Degree-day (",Tmin,"°C to ",round(Tmax,1),"°C)"),
       x="\nYear",
       y = NULL,
       caption = "") +
  ers_theme() +
  theme_bw() +
  theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank(), axis.ticks.x = element_blank()) +
  theme(legend.position="none")+
  theme(legend.text= element_text(size=11),
        legend.title= element_blank(),
        axis.title.y= element_text(size=11),
        axis.title.x= element_text(size = 8, colour="black"),
        axis.text.x = element_text(size = 6,colour="black"), #
        axis.text.y = element_text(size = 8, colour="black"),
        plot.caption = element_text(size=11,hjust = 0 ,vjust = 0, face = "italic"),
        strip.text = element_text(size = 12),
        strip.background = element_rect(fill = "white", colour = "black", size = 1))
save_exhibit("output/exhibits/DD2.png", DD2, dpi = 600,width = 9, height = 6)

# Degree Days 3
DD3 <- ggplot(data=data, aes(x=commodity_year, y=DD3,group = commodity_year)) +
  geom_boxplot(color="#00583D",outlier.size=0.5) +
  labs(title=paste0("(d) Degree-day (above ",round(Tmax,1),"°C)"),
       x="\nYear",
       y = NULL,
       caption = "") +
  ers_theme() +
  theme_bw() +
  theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank(), axis.ticks.x = element_blank()) +
  theme(legend.position="none")+
  theme(legend.text= element_text(size=11),
        legend.title= element_blank(),
        axis.title.y= element_text(size=11),
        axis.title.x= element_text(size = 8, colour="black"),
        axis.text.x = element_text(size = 6,colour="black"), #
        axis.text.y = element_text(size = 8, colour="black"),
        plot.caption = element_text(size=11,hjust = 0 ,vjust = 0, face = "italic"),
        strip.text = element_text(size = 12),
        strip.background = element_rect(fill = "white", colour = "black", size = 1))
save_exhibit("output/exhibits/DD3.png", DD3, dpi = 600,width = 9, height = 6)

# Precipitation
ppt <- ggplot(data=data, aes(x=commodity_year, y=ppt,group = commodity_year)) +
  geom_boxplot(color="#00583D",outlier.size=0.5) +
  labs(title="(e) Precipitation (inches)",
       x="\nYear",
       y = NULL,
       caption = "") +
  ers_theme() +
  theme_bw() +
  theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank(), axis.ticks.x = element_blank()) +
  theme(legend.position="none")+
  theme(legend.text= element_text(size=11),
        legend.title= element_blank(),
        axis.title.y= element_text(size=11),
        axis.title.x= element_text(size = 8, colour="black"),
        axis.text.x = element_text(size = 6,colour="black"), #
        axis.text.y = element_text(size = 8, colour="black"),
        plot.caption = element_text(size=11,hjust = 0 ,vjust = 0, face = "italic"),
        strip.text = element_text(size = 12),
        strip.background = element_rect(fill = "white", colour = "black", size = 1))
save_exhibit("output/exhibits/ppt.png", ppt, dpi = 600,width = 9, height = 6)


# Yield
yield <- ggplot(data=data[data$yield<15,], aes(x=commodity_year, y=yield,group = commodity_year)) +
  geom_boxplot(color="#00583D",outlier.size=0.5) +
  labs(title="(a) Yield (tons/acre)",
       x="\nYear", y = NULL,
       caption = "") +
  ers_theme() +
  theme_bw() +
  theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank(), axis.ticks.x = element_blank()) +
  theme(legend.position="none")+
  theme(legend.text= element_text(size=11),
        legend.title= element_blank(),
        axis.title.y= element_text(size=11),
        axis.title.x= element_text(size = 8, colour="black"),
        axis.text.x = element_text(size = 6,colour="black"), #
        axis.text.y = element_text(size = 8, colour="black"),
        plot.caption = element_text(size=11,hjust = 0 ,vjust = 0, face = "italic"),
        strip.text = element_text(size = 12),
        strip.background = element_rect(fill = "white", colour = "black", size = 1))
save_exhibit("output/exhibits/yield.png", yield, dpi = 600,width = 9, height = 6)

fig <- cowplot::plot_grid(DD1 , DD2 , DD3,ppt,ncol=2, align="v",greedy=F)
fig <- cowplot::plot_grid(yield,fig,ncol=1, align="h",rel_heights=c(0.5,1),greedy=F)
save_exhibit("output/exhibits/regression_variables.png", fig, dpi = 600,width = 8, height = 11)


nass_county <- as.data.frame(readRDS("data/nass_hay_production.rds"))

table1 <- dplyr::full_join(
  nass_county[nass_county$commodity_name %in% "hay_alfalfa",
              c("commodity_year","state_code","asd_code","county_code","area","production")],
  data)

Cattle <- as.data.frame(readRDS("data/nass_animal_inventory.rds"))
table1 <- dplyr::full_join(table1,Cattle[c("commodity_year","state_code","county_code","cattle")])
table1 <- table1[!table1$yield %in% NA,]

# Sample span of the Table 1 estimation panel (min/max commodity year), written out so
# the article layer (301) can wire the abstract/intro/conclusion/Table 1 note to the
# actual panel.
sample_years <- data.frame(year_min = min(table1$commodity_year, na.rm = TRUE),
                           year_max = max(table1$commodity_year, na.rm = TRUE))
write.csv(sample_years, "output/exhibits/figure_data/sample_years.csv", row.names = FALSE)

table1$area <- table1$area/1000
table1$cattle <- table1$cattle/1000
table1$production <- table1$production/1000
table1$x<-1
table1 <- doBy::summaryBy(area+cattle+production+yield+DD1+DD2+DD3+ppt~x,FUN=c(mean,sd),data=table1,na.rm=T)
table1 <- table1 |> tidyr::gather(variable, value, 2:ncol(table1))
table1 <- tidyr::separate(table1,"variable",into = c("variable","stat"),sep="[.]")
table1 <- table1 |> tidyr::spread(stat, value)
table1
write.csv(table1,"output/exhibits/figure_data/table1.csv")


#-------------------------------
# Regression coefficients    ####
rm(list= ls()[!(ls() %in% c(Keep.List))])
res <- as.data.frame(readRDS("output/summary/summary_piecewise.rds"))
res <- res[res$crop %in% "hay_alfalfa",]
res <- res[res$climate_base %in% "1991_2020",]
# 008/boot_summary emits suffixed columns: point estimate = *_0000, bootstrap SE = *_sd.
# t_value / p_value are computed here from the bootstrap SE.
res$Estimate <- res$Estimate_0000
res$StdError <- res$Estimate_sd
res$t_value  <- res$Estimate / res$StdError
res$p_value  <- 2 * stats::pnorm(-abs(res$t_value))
# degree-day slopes whose bootstrap interval reaches zero (their sign limit) get no star
res$p_value  <- ifelse(is.finite(res$Estimate_lo) & res$Estimate_lo * res$Estimate_hi <= 0, 1, res$p_value)
res <- res[res$period %in% c(0,104:112),c("name","period","Estimate","StdError","t_value","p_value")]
res <- res[!grepl("trend",res$name),]
write.csv(res,"output/exhibits/figure_data/regression_coefficients.csv")

#-------------------------------
# Cluster knot outcomes      ####
# Agro-climatic cluster partition (005_..._knots_cluster.R) shown as a labeled
# county map framed by per-cluster GROSS-MEAN outcome panels. Each panel has one
# bar per cluster plus a full-sample reference bar. 5 columns x 4 rows, map centered.
#
# Layout (clockwise from top-left):
#   row1:  Equation | Area   | Yield  | Cattle | DD1
#   row2:  R^2      |  <----   MAP   ---->      | DD2
#   row3:  counties |  <----   MAP   ---->      | DD3
#   row4:  b3       | b2     | b1     | Tmax (two columns)
# Cluster identity comes from a series-key inset in the map's left margin (colours,
# incl. the Full-sample grey); every framing panel carries a small coloured symbol
# chip [DD1]/[b2]/[Tmin]/... tying it to the equation.
rm(list= ls()[!(ls() %in% c(Keep.List))])
if (!requireNamespace("ggtext", quietly = TRUE)) install.packages("ggtext", repos = "https://cloud.r-project.org")
library(ggplot2); library(patchwork); library(ggtext)

byz <- as.data.frame(readRDS("output/optimal_knots_cluster_byzone.rds"))
byz <- byz[order(byz$cluster), ]
if (is.null(byz$cluster_label)) byz$cluster_label <- paste("Cluster", byz$cluster)
clw <- as.data.frame(readRDS("output/knot_clusters.rds")$clusters)[, c("county_fips","cluster")]
ckc <- as.data.frame(readRDS("output/optimal_knots_cluster.rds"))
main_period <- as.integer(unique(ckc$period))[1]
Tmin_star   <- unique(ckc$Tmin_national)[1]
Tmax_star   <- unique(ckc$Tmax_national)[1]
.sk <- as.data.frame(readRDS("output/summary/summary_knots.rds"))
.sk <- .sk[.sk$crop %in% "hay_alfalfa" & .sk$period %in% main_period & .sk$name %in% "upper", ]
.ki <- function(g, v) .sk[[v]][match(as.character(g), .sk$group)]

# national slope / R reference: the preferred-window regression reported in Table 2
.pw <- as.data.frame(readRDS("output/summary/summary_piecewise.rds"))
.pw <- .pw[.pw$crop %in% "hay_alfalfa" & .pw$period %in% main_period & .pw$climate_base %in% "1991_2020", ]
.g  <- function(v) .pw$Estimate_0000[.pw$name %in% v][1]
nk <- data.frame(DD1 = .g("DD1"), DD2 = .g("DD2"), DD3 = .g("DD3"), R = .g("r.squared"))
stopifnot(all(is.finite(unlist(nk))))

# per-county production & cattle joined to cluster
sp <- as.data.frame(readRDS("data/spatial_representation.rds"))
sp$county_fips <- stringr::str_pad(as.character(sp$fip), 5, pad = "0")
sp <- merge(sp[, c("county_fips","yield","inventory","area")], clw, by = "county_fips")

# degree-day EXPOSURE means: each cluster at its own knot, full sample at national knot
pan <- build_hay_weather_panel(crop = "hay_alfalfa", target_periods = main_period,
                               prism_weather_directory = "data/prism_weather")
data.table::setDT(pan); pan[, county_fips := stringr::str_pad(as.character(county_fips), 5, pad = "0")]
pan <- merge(pan, data.table::as.data.table(clw), by = "county_fips")
dd_means <- function(dt, tmin, tmax) colMeans(build_piecewise_degree_days(dt, tmin, tmax), na.rm = TRUE)
ddm      <- t(sapply(byz$cluster, function(cc){
  kt <- byz[byz$cluster == cc, ]; dd_means(pan[cluster == cc], kt$Tmin, kt$Tmax) }))
ddm_full <- dd_means(pan, Tmin_star, Tmax_star)
ym <- tapply(sp$yield, sp$cluster, mean, na.rm = TRUE)
cm <- tapply(sp$inventory, sp$cluster, mean, na.rm = TRUE)
am <- tapply(sp$area, sp$cluster, sum, na.rm = TRUE)   # total alfalfa acres (1,000 acres) per cluster

# one row per series (clusters + full sample); slopes scaled x1000 for legible labels
co <- data.frame(
  series   = byz$cluster_label,
  Tmin = byz$Tmin, Tmax = byz$Tmax,
  Tmax_lo = .ki(byz$cluster, "Estimate_lo"), Tmax_hi = .ki(byz$cluster, "Estimate_hi"),
  DD1_mean = ddm[, "DD1"], DD2_mean = ddm[, "DD2"], DD3_mean = ddm[, "DD3"],
  DD1_slope = byz$DD1 * 1000, DD2_slope = byz$DD2 * 1000, DD3_slope = byz$DD3 * 1000,
  yield = as.numeric(ym[as.character(byz$cluster)]),
  cattle = as.numeric(cm[as.character(byz$cluster)]),
  acres = as.numeric(am[as.character(byz$cluster)]),
  n_county = byz$n_county, R = byz$R, stringsAsFactors = FALSE)
co <- rbind(co, data.frame(
  series = "Full sample", Tmin = Tmin_star, Tmax = Tmax_star,
  Tmax_lo = .ki("all", "Estimate_lo"), Tmax_hi = .ki("all", "Estimate_hi"),
  DD1_mean = ddm_full["DD1"], DD2_mean = ddm_full["DD2"], DD3_mean = ddm_full["DD3"],
  DD1_slope = nk$DD1 * 1000, DD2_slope = nk$DD2 * 1000, DD3_slope = nk$DD3 * 1000,
  yield = mean(sp$yield, na.rm = TRUE), cattle = mean(sp$inventory, na.rm = TRUE),
  acres = sum(sp$area, na.rm = TRUE),
  n_county = sum(byz$n_county), R = nk$R, stringsAsFactors = FALSE))
co$series <- factor(co$series, levels = c(byz$cluster_label, "Full sample"))
write.csv(co, "output/exhibits/figure_data/cluster_knot_outcomes.csv", row.names = FALSE)

# consistent palette: clusters + a neutral grey full sample (shared by map and bars)
base_cols <- c("#00583D","#FFC425","#B83E27","#51ABA0","#BE5E27","#BED73B","#9DD9F7","#A0BD78")  # NDSU categorical
pal     <- setNames(c(base_cols[seq_len(nrow(byz))], "#8a8a86"), levels(co$series))
map_pal <- setNames(base_cols[seq_len(nrow(byz))], as.character(byz$cluster))

# coloured symbol chips (ggtext markdown) that tie each panel to the equation:
# blue for model variables / knots, rust for the estimated coefficients (betas).
chipv <- function(s) paste0("<span style='color:#00583D'>**[", s, "]**</span> ")
chipb <- function(s) paste0("<span style='color:#B83E27'>**[", s, "]**</span> ")

mk <- function(col, title, dp, chip = ""){
  d <- co; d$val <- d[[col]]; d$vj <- ifelse(d$val >= 0, -0.35, 1.25)
  ggplot(d, aes(stats::reorder(series, -val), val, fill = series)) +   # bars sorted within panel
    geom_col(width = 0.78) +
    geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey55") +
    geom_text(aes(label = formatC(val, format = "f", digits = dp), vjust = vj),
              size = 2.3, colour = "grey25") +
    scale_fill_manual(values = pal, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0.16, 0.20))) +
    labs(title = paste0(chip, title), x = NULL, y = NULL) +
    theme_bw(base_size = 8) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          panel.grid = element_blank(),
          plot.title = ggtext::element_markdown(size = 7.6),
          plot.margin = margin(2, 2, 2, 2))
}
# upper knot with its 95 percent bootstrap interval
p_tmax  <- mk("Tmax",     "Upper knot: Tmax (°C), 95 percent interval", 1, chipv("Tmax"))
p_tmax$layers[[3]] <- NULL                         # value labels sit at the foot of the bars
p_tmax  <- p_tmax +
  geom_errorbar(aes(ymin = Tmax_lo, ymax = Tmax_hi), width = 0.25, linewidth = 0.3, colour = "grey25") +
  geom_label(aes(y = 0, label = formatC(Tmax, format = "f", digits = 1)), vjust = -0.25, size = 2.3,
             colour = "grey15", fill = "white", label.size = 0, label.padding = unit(0.1, "lines"))
# county counts take the fourth panel; the lower knot is fixed, so it has none
p_ncty  <- mk("n_county", "Counties in cluster", 0)
p_dd1v  <- mk("DD1_mean", "Degree-day (below Tmin): mean", 0, chipv("DD1"))
p_dd2v  <- mk("DD2_mean", "Degree-day (Tmin to Tmax): mean", 0, chipv("DD2"))
p_dd3v  <- mk("DD3_mean", "Degree-day (above Tmax): mean", 0, chipv("DD3"))
p_dd1s  <- mk("DD1_slope","Degree-day (below Tmin): slope (x10^-3)", 2, chipb("&beta;<sub>1</sub>"))
p_dd2s  <- mk("DD2_slope","Degree-day (Tmin to Tmax): slope (x10^-3)", 2, chipb("&beta;<sub>2</sub>"))
p_dd3s  <- mk("DD3_slope","Degree-day (above Tmax): slope (x10^-3)", 2, chipb("&beta;<sub>3</sub>"))
p_yield <- mk("yield",    "Yield (tons/acre)", 1, chipv("&#563;"))
p_catt  <- mk("cattle",   "Cattle inventory (1,000 head)", 0)
p_acres <- mk("acres",    "Alfalfa acres in cluster (1,000 acres)", 0)
p_r2    <- mk("R",        "Within-county fit (R^2)", 2, chipv("R<sup>2</sup>"))

# equation panel occupies the top-left corner (the sequence starts to its right)
eq_md <- paste0(
  "<span style='color:#00583D;font-size:8pt'>**Estimated model &#183; county FE (within)**</span><br><br>",
  "<span style='font-size:8pt'>ln&#8202;y<sub>it</sub> = &beta;<sub>1</sub>DD1 + &beta;<sub>2</sub>DD2 + &beta;<sub>3</sub>DD3 + ",
  "&gamma;<sub>1</sub>ppt + &gamma;<sub>2</sub>ppt<sup>2</sup> + state trends + &alpha;<sub>i</sub> + &epsilon;<sub>it</sub></span><br><br>",
  "<span style='font-size:7.5pt;color:#5a5a5a'>DD1 = max(0, D<sub>0</sub> &#8722; D<sub>Tmin</sub>)<br>",
  "DD2 = max(0, D<sub>Tmin</sub> &#8722; D<sub>Tmax</sub>)<br>",
  "DD3 = max(0, D<sub>Tmax</sub>)<br>",
  "Tmin fixed at ", Tmin_star, "°C; Tmax estimated per cluster</span>")
p_eqn <- ggplot(data.frame(x = 0, y = 0.5, label = eq_md)) +
  ggtext::geom_textbox(aes(x, y, label = label),
                       width = unit(0.98, "npc"), height = unit(0.96, "npc"),
                       hjust = 0, vjust = 0.5, halign = 0, valign = 0.5, size = 2.8,
                       box.colour = "#00583D", fill = "#D7E5C8", box.r = unit(2, "pt"),
                       box.padding = unit(c(4, 5, 4, 5), "pt")) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
  theme_void()

# centered county cluster map (county fill, STATE boundaries overlaid)
cnt_sf <- sf::st_as_sf(Counties)
cnt_sf$county_fips <- stringr::str_pad(as.character(cnt_sf$fip), 5, pad = "0")
cnt_sf <- merge(cnt_sf, clw, by = "county_fips", all.x = TRUE)
st_sf  <- sf::st_as_sf(States)

# cluster identity comes from the series-key inset (below), not in-region labels.
# Extend the x-range to the LEFT so an empty band opens up for that key inset.
.bb <- sf::st_bbox(cnt_sf); .dx <- .bb[["xmax"]] - .bb[["xmin"]]; .dy <- .bb[["ymax"]] - .bb[["ymin"]]
gmap <- ggplot() +
  geom_sf(data = cnt_sf, aes(fill = factor(cluster)), colour = NA) +
  geom_sf(data = st_sf, fill = NA, colour = "grey30", linewidth = 0.18) +
  scale_fill_manual(values = map_pal, na.value = "grey85", guide = "none") +
  coord_sf(xlim = c(.bb[["xmin"]] - 0.42 * .dx, .bb[["xmax"]] + 0.02 * .dx),
           ylim = c(.bb[["ymin"]] - 0.04 * .dy, .bb[["ymax"]] + 0.04 * .dy), expand = FALSE) +
  theme_void()

# series key inset (INSIDE the map) — cluster colours + the Full-sample grey, so the
# grey reference bar that appears in every framing panel has a legend.
key_df <- data.frame(y = rev(seq_along(levels(co$series))), lab = levels(co$series))
key_df$lab <- factor(key_df$lab, levels = levels(co$series))
gkey <- ggplot(key_df, aes(0, y, fill = lab)) +
  geom_point(shape = 22, size = 4.4, colour = "grey30", stroke = 0.3) +
  geom_text(aes(x = 0.30, label = lab), hjust = 0, size = 2.7, colour = "grey15") +
  scale_fill_manual(values = pal, guide = "none") +
  scale_x_continuous(limits = c(-0.3, 3.4), expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0.10, 0.24))) +
  labs(title = "Series key") +
  theme_void(base_size = 9) +
  theme(plot.title = element_text(size = 8.5, hjust = 0, colour = "grey30", face = "bold"),
        plot.background = element_rect(fill = grDevices::adjustcolor("white", 0.92),
                                       colour = "grey70", linewidth = 0.25),
        plot.margin = margin(3, 4, 3, 4))
# key inset lives in the empty band opened on the map's LEFT by the coord_sf xlim
# extension above; nudge these four fractions if it overlaps the map on your CRS.
gmap <- gmap + patchwork::inset_element(gkey, left = 0.0, bottom = 0.0,
                                        right = 0.29, top = 0.40, align_to = "panel")

# 5 columns x 4 rows; map spans the centre (rows 2-3, cols 2-4).
# Clockwise from the top-left equation (see the layout comment at the top of this
# block). Plots are added in the alphabetical order of the design letters, so each
# letter's cell = the panel in that add-position:
#   A eqn  | B area | C yield | D cattle | E DD1
#   F R^2  |   N  (map + key inset)      | G DD2
#   H n    |   N                         | I DD3
#   J b3   | K b2   | L b1    | M Tmax (two columns, with intervals)
design <- "ABCDE
FNNNG
HNNNI
JKLMM"
fig <- p_eqn + p_acres + p_yield + p_catt + p_dd1v +
       p_r2  + p_dd2v  + p_ncty  + p_dd3v +
       p_dd3s + p_dd2s + p_dd1s  + p_tmax +
       patchwork::wrap_elements(gmap) +
       plot_layout(design = design)
save_exhibit("output/exhibits/cluster_knot_outcomes.png", fig, width = 13, height = 8, dpi = 300)

#-------------------------------
# Nonlinear Relation         ####
rm(list= ls()[!(ls() %in% c(Keep.List))])
relation <- as.data.frame(readRDS("output/summary/summary_relation.rds"))
relation <- relation
relation <- relation[relation$crop %in% "hay_alfalfa",]
relation <- relation[relation$climate_base %in% "1991_2020",]
# boot_summary suffixes: point estimate = Piece_0000, 95 percent percentile interval = Piece_lo, Piece_hi
relation$Piece   <- relation$Piece_0000
relation <- relation[relation$period %in% c(105:110),c("crop","period","Temp","Piece","Piece_lo","Piece_hi")]

exposure <- as.data.frame(readRDS("output/summary/summary_exposure.rds"))
exposure <- exposure
exposure <- exposure[exposure$crop %in% "hay_alfalfa",]
exposure <- exposure[exposure$climate_base %in% "1991_2020",]
# boot_summary suffixes: point estimate = exp_0000 (exp_sd already carries the bootstrap SE)
exposure$exp <- exposure$exp_0000
exposure <- exposure[exposure$period %in% c(105:110),c("crop","period","Temp","exp","exp_sd")]

Result <- dplyr::inner_join(exposure,relation,by=c("Temp","crop","period"))

Result$x <- Result$Temp
#Result <- Result[Result$Temp <= 35,]
#plot(Result$Temp,Result$Piece)

Xlab <- unique(Result[c("x","Temp")])
Xlab <- Xlab[Xlab$Temp %in% seq(1,45,5),]

colors <- c("Step Function" = "#B83E27", "95 percent confidence interval for **" = "#D7E5C8")
colors[preferred_lab] <- "#00583D"


# Label each window; the preferred window carries the "**" emphasis, the rest are plain.
Result$months <- ifelse(Result$period %in% 0, "all months",
                 ifelse(Result$period %in% preferred_period, preferred_lab,
                        paste0(Result$period - 100, " months")))
.oth <- sort(unique(Result$period[!Result$period %in% c(0, preferred_period)]))
Result$months <- factor(Result$months,
                        levels = c(preferred_lab, paste0(.oth - 100, " months"), "all months"))
Result <- Result[!Result$months %in% NA,]
write.csv(Result,"output/exhibits/figure_data/Nonlinear_Relation.csv")

# Response curves on a fine temperature grid, so the kink sits at the estimated threshold
# (Result has whole degrees only). Same draws and intervals as summary_relation.
.bk <- as.data.frame(readRDS("output/boot_knots.rds"))
.bk <- .bk[.bk$crop %in% "hay_alfalfa" & .bk$model %in% "national" & .bk$period %in% Result$period, ]
Curve <- do.call(rbind, lapply(seq(1, 45, 0.1), function(t) {
  v <- .bk$b_low * pmin(t, .bk$lower) + .bk$b_mid * pmax(pmin(t, .bk$upper) - .bk$lower, 0) +
    .bk$b_high * pmax(t - .bk$upper, 0)
  do.call(rbind, lapply(split(seq_along(v), .bk$period), function(i) {
    b <- .bk$draw[i] %in% "0000"; q <- stats::quantile(v[i][!b], c(0.025, 0.975), names = FALSE)
    data.frame(period = .bk$period[i][1], x = t, Piece = v[i][b], Piece_lo = q[1], Piece_hi = q[2])
  }))
}))
Curve$months <- Result$months[match(Curve$period, Result$period)]

fig.a <- ggplot(data=Curve,aes(x=x, y=Piece,group=period)) +
  geom_hline(yintercept = 0,size = 0.2,color = "black") +
  geom_ribbon(data=Curve[Curve$period %in% preferred_period,], aes(x=x, ymin = Piece_lo, ymax = Piece_hi,
                               fill="95 percent confidence interval for **"),color="white") +
  geom_line(data=Curve[Curve$period %in% preferred_period,],aes(x=x,y=Piece,color=preferred_lab),size = 0.8,linetype="solid")  +
  geom_line(data=Curve[!Curve$period %in% preferred_period,],aes(x=x,y=Piece,color=months),size = 0.8,linetype="aa",alpha=0.5)  +
  labs(title="",x = "", y = "log yield (tons/acre)\n",fill ="",color ="growing season weather\naggregation window", caption = "") +
  scale_color_manual(values = c(colorRampPalette(c("#FEF389","#003524"))(length(unique(Curve[!Curve$period %in% preferred_period,"months"]))),"#00583D")) +
  scale_fill_manual(values = colors) +
  scale_x_continuous(breaks=Xlab$x, labels=Xlab$Temp) +
  scale_y_continuous(breaks=seq(-0.20,0.20,0.005), labels=sprintf(seq(-0.20,0.20,0.005),fmt="%#.3f")) +
  ers_theme() +
  theme_bw() +
  theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank(), axis.ticks.x = element_blank()) +
  theme(legend.position=c(0.35,0.40),legend.key.size = unit(0.43,"cm"))+
  theme(legend.text=element_text(size=11),
        legend.title=element_text(size=11),
        axis.title.y=element_text(size=11),
        axis.title.x=element_blank(),
        #axis.text.x = element_blank(), #
        axis.text.y = element_text(size = 8, colour="black"),
        plot.caption = element_text(size=11,hjust = 0 ,vjust = 0, face = "italic"),
        strip.text = element_text(size = 12),
        strip.background = element_rect(fill = "white", colour = "black", size = 1))

fig.b <- ggplot(Result[Result$period %in% preferred_period,]) +
  geom_bar(aes(x=x, y=exp),stat="identity", color = "black", fill = "#51ABA0") +
  #geom_errorbar(aes(x=x,ymin = exp - exp_sd*1.96, ymax = exp + exp_sd*1.96),color = "red") +
  labs(title="",x = "\nTemperature (°C)", y = "",fill ="",color ="", caption = "") +
  scale_x_continuous(breaks=Xlab$x, labels=Xlab$Temp) +
  scale_y_continuous(breaks=0, labels="",
                     sec.axis = sec_axis(~., name = "Exposure (Days)\n",breaks=seq(0,40,2))) +
  ers_theme() +
  theme_bw() +
  theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank()) +
  theme(legend.position="none")+
  theme(legend.text=element_text(size=11),
        legend.title=element_blank(),
        axis.title.y=element_text(size=11),
        axis.title.x=element_text(size=11),
        axis.text.x = element_text(size = 8),
        axis.text.y = element_text(size = 8),
        plot.caption = element_text(size=11,hjust = 0 ,vjust = 0, face = "italic"),
        strip.text = element_text(size = 12),
        strip.background = element_rect(fill = "white", colour = "black", size = 1))

fig <- cowplot::plot_grid(fig.a + theme(plot.margin=unit(c(0.05,0.5,-1,0.5), "cm")),
                          fig.b + theme(plot.margin=unit(c(-1,0.5,1,0.5), "cm")),
                          ncol=1, align="v",rel_heights=c(1, 0.60),
                          greedy=F)

save_exhibit("output/exhibits/Nonlinear_Relation.png", fig, dpi = 600,width = 6.7, height = 7.5)
#-------------------------------
# Impacts mean               ####
rm(list= ls()[!(ls() %in% c(Keep.List))])
data <- as.data.frame(readRDS("output/summary/summary_impact_yield.rds"))
data$est <- data$Estimate_0000   # boot_summary point estimate
data$lo  <- data$Estimate_lo      # 95 percent bootstrap percentile interval
data$hi  <- data$Estimate_hi
data <- data[data$county_code %in% 0,]
data <- data[data$state_code %in% 0,]
data <- data[data$region %in% "",]

data_main <- data[(data$crop %in% "hay_alfalfa" & data$period %in% preferred_period & data$climate_base %in% "1991_2020"),]
data_main <- data_main

data_crop <- data[(data$warming_scenario %in% 1.0 & data$crop %in% c("hay_other","hay_alfalfa") & data$period %in% preferred_period & data$climate_base %in% "1991_2020"),]
data_crop <- data_crop

data_year <- data[(data$warming_scenario %in% 1.0 &data$crop %in% "hay_alfalfa" & data$period %in% preferred_period & data$climate_base %in% c("1991_2020","1981_2010","1971_2000","1961_1990")),]
data_year <- data_year

data_wind <- data[(data$warming_scenario %in% 1.0 &data$crop %in% "hay_alfalfa" & data$period %in% c(105:110) & data$climate_base %in% "1991_2020"),]
data_wind <- data_wind

data_main$type <- "Impact by warming scenario"
data_year$type <- "+1°C warming by climate baseline"
data_wind$type <- "+1°C warming by season window"
data_crop$type <- "+1°C warming by hay type"

data_main <- data_main[order(data_main$warming_scenario),]
data_crop <- data_crop[order(data_crop$est),]
data_year <- data_year[order(data_year$est),]
data_main <- data_main[order(data_main$est),]

data_wind$period <- ifelse(data_wind$period %in% 0,113,data_wind$period)
data_wind <- data_wind[order(-data_wind$period),]

data_wind$x_name <- paste0(data_wind$period-100," months")
data_wind$x_name <- ifelse(data_wind$x_name %in% "13 months","All months",data_wind$x_name)
data_year$x_name <- gsub("_", "\u2013", data_year$climate_base)
data_crop$x_name <- factor(data_crop$crop,levels = c("hay_other","hay_all","hay_alfalfa"),
                           labels = c("Non-alfalfa","Combined","Alfalfa"))
data_main$x_name <- paste0("+", format(as.numeric(as.character(data_main$warming_scenario)), nsmall = 1), "°C")

data_cropy <- data_crop
data_windy <- data_wind
data_yeary <- data_year
data_mainy <- data_main

data_cropy$x <- c(1:nrow(data_cropy)) + 2
data_windy$x <- max(data_cropy$x) + c(1:nrow(data_windy)) + 2
data_yeary$x <- max(data_windy$x) + c(1:nrow(data_yeary)) + 2
data_mainy$x <- max(data_yeary$x) + c(1:nrow(data_mainy)) + 2

datay <- rbind(data_cropy,data_mainy,data_yeary,data_windy)
# consensus schema has one national row per cell/scenario, so the position map has no
# per-spec keys.
datay <- unique(datay[c("crop","period","climate_base","warming_scenario","x_name","x")])
data <- rbind(data_crop,data_main,data_year,data_wind)
data <- dplyr::inner_join(data,datay)

data_text <- doBy::summaryBy(x~type,data=data,FUN=max,keep.names = T,na.rm=T)

Fig04 <- ggplot(data,aes(x=x,y=est,group=1)) +
  geom_hline(yintercept = 0,size = 0.2,color = "#0F374B") +
  geom_errorbar(aes(ymin = lo, ymax = hi),color="#00583D") +
  geom_point(color="#00583D") +
  geom_text(data=data_text,aes(x=x+1.5,y=-13,label=type, hjust = 0), size = 2.5, col = "black",
            stat = "identity",check_overlap = TRUE) +
  scale_y_continuous(breaks=seq(-60,0,2.5),labels=format(round(seq(-60,0,2.5),2), nsmall = 2)) +
  scale_x_continuous(breaks=data$x,labels=data$x_name) +
  labs(title="", x="", y ="\nYield impact (percent)",caption = "") +
  myTheme +
  theme(axis.text.x = element_text(size=6,color="black"),
        axis.text.y = element_text(size=7,color="black"),
        strip.text = element_text(size = 9),
        legend.position="none")+ coord_flip()

write.csv(data,"output/exhibits/figure_data/impacts_mean.csv")
save_exhibit("output/exhibits/impacts_mean.png", Fig04, dpi = 600,width = 6.7, height = 7.5)
#ggsave("output/exhibits/impacts_mean.png", Fig04, dpi = 600,width = 7, height = 6)
# stash the national mean-impacts ggplot so the "County-level impacts" section (which
# rm()s the workspace) can combine it with the yield county map.
saveRDS(Fig04, "output/exhibits/figure_data/impacts_mean_ggobj.rds")

#-------------------------------
# Regional estimates         ####
rm(list= ls()[!(ls() %in% c(Keep.List))]);gc()

yield <- as.data.frame(readRDS("output/summary/summary_impact_yield.rds"))
yield$impact_yield <- yield$Estimate_0000   # boot_summary point estimate
yield$fip<-as.character(paste0(stringr::str_pad(as.numeric(as.character(yield$state_code)), 2, pad = "0"),
                               stringr::str_pad(as.numeric(as.character(yield$county_code)), 3, pad = "0")))
yield <- yield[!yield$state_code %in% 0,]
yield <- yield[yield$warming_scenario %in% 1.0,]
yield <- yield[(yield$crop %in% "hay_alfalfa" & yield$period %in% preferred_period & yield$climate_base %in% "1991_2020"),]
yield <- yield
yield <- yield[c("state_code","county_code","fip","impact_yield")]
data <- yield

# Baseline availability LEVEL. summary_availability (009) holds % change for scenarios
# 0.5-3.0 only, so the baseline level (avail00) comes from 007's
# availability_associations payload.
avail <- as.data.frame(readRDS("output/availability_associations.rds")$availability)
avail$level_avail <- avail$avail00
avail$fip <- stringr::str_pad(as.character(avail$fip), 5, pad = "0")
avail <- avail[!avail$fip %in% c("0","0000","00000"),]
avail <- avail[is.finite(avail$level_avail),]
avail <- avail[c("fip","level_avail")]
data <- dplyr::inner_join(data,avail,by="fip")

res <- as.data.frame(readRDS("output/availability_associations.rds")$associations)
res <- res[!res$fip %in% "00000", c("fip","name","est")]
res <- res |> tidyr::spread(name, est)
res <- res[c("fip","avail00","prod00","prod00_LM")]
names(res) <- c("fip","b_avail00","b_prod00","b_prod00_LM")
data <- dplyr::inner_join(data,res,by="fip")

avail <- as.data.frame(readRDS("output/summary/summary_availability.rds"))
avail$impact_avail <- avail$Estimate_0000   # % change under +1C (boot_summary point estimate)
avail <- avail[!avail$fip %in% "0000",]
avail <- avail[avail$warming_scenario %in% 1.0,]
avail <- avail[(avail$crop %in% "hay_alfalfa" & avail$period %in% preferred_period & avail$climate_base %in% "1991_2020"),]
avail <- avail
avail <- avail[c("fip","impact_avail")]
data <- dplyr::inner_join(data,avail,by="fip")

catle <- as.data.frame(readRDS("output/summary/summary_cattle.rds"))
catle <- catle[!catle$fip %in% "0000",]
catle <- catle[catle$warming_scenario %in% 1.0,]
catle <- catle[(catle$crop %in% "hay_alfalfa" & catle$period %in% preferred_period & catle$climate_base %in% "1991_2020"),]
# boot_summary suffixes each cattle channel: cattleA_0000 / cattleB_0000 / cattleC_0000
catle <- catle[c("fip","cattleA_0000","cattleB_0000","cattleC_0000")]
names(catle) <- c("fip","cattleA","cattleB","cattleC")
data <- dplyr::inner_join(data,catle,by="fip")

data <- dplyr::inner_join(data,stnames[c("state_code","State.Name","State.Abbreviation" )],by="state_code")

data$region <- ifelse(
  data$State.Abbreviation %in% c("CT", "DE", "ME", "MD", "MA", "NH", "NJ", "NY", "PA", "RI", "VT"),"Northeast",
  NA)
data$region <- ifelse(
  data$State.Abbreviation %in% c("IL", "IN", "IA", "KS", "MI", "MN", "MO", "NE", "ND", "OH", "SD", "WI"),"Midwest",
  data$region)
data$region <- ifelse(
  data$State.Abbreviation %in% c("AL", "AR", "FL", "GA", "KY", "LA", "MS", "NC", "OK", "SC", "TN", "TX", "VA", "WV"),"South",
  data$region)
data$region <- ifelse(
  data$State.Abbreviation %in% c("AZ", "CA", "CO", "HI", "ID", "MT", "NV", "NM", "OR", "UT", "WA", "WY"),"West",
  data$region)
saveRDS(data,"output/regional_estimates.rds")

#-------------------------------
# Associations               ####
rm(list= ls()[!(ls() %in% c(Keep.List))])
# 50-spec consensus per county for each association coefficient, from 007
# (availability_associations -> summary_associations$est). Boot-invariant.

assoc <- as.data.frame(readRDS("output/availability_associations.rds")$associations)
assoc <- assoc[!assoc$fip %in% c("0","00000"), ]         # 007: cross-sectional, no cell keys
assoc <- assoc[is.finite(assoc$est), ]

# one consensus surface per coefficient (avail00 / prod00 / prod00_LM), then stack
cons <- do.call(rbind, lapply(c("avail00", "prod00", "prod00_LM"), function(nm) {
  cn <- as.data.frame(gw_consensus_scalar(
    value_dt = assoc[assoc$name %in% nm, ], unit_col = "fip",
    geometry = Counties, value_col = "est", agg_fun = stats::median,
    queen_smooth = FALSE))
  cn$name <- nm
  cn
}))

sf_object <- sf::st_as_sf(terra::merge(Counties, cons, by = "fip"))   # one-to-many by name
sf_object <- sf_object[is.finite(sf_object$consensus), ]

# Per-coefficient equal-count quantile classes. The three facets (avail00, prod00,
# prod00_LM) differ by orders of magnitude, so a single absolute scale collapses the
# within-facet variation; binning WITHIN each name makes every facet span all colours.
nbin  <- 6L
qlabs <- c("Lowest","Low","Mid-low","Mid-high","High","Highest")
sf_object$Value <- factor(
  qlabs[ave(sf_object$consensus, sf_object$name, FUN = function(x) dplyr::ntile(x, nbin))],
  levels = qlabs)
sf_object <- sf_object[!is.na(sf_object$Value), ]

# Descriptive panel labels. Availability decomposes as own-county production plus the
# neighbouring (spatially-lagged) production: avail00 = prod00 + prod00_LM.
sf_object$panel <- factor(sf_object$name,
  levels = c("avail00", "prod00", "prod00_LM"),
  labels = c("(a) Total availability (own + neighboring)",
             "(b) Own-county production",
             "(c) Neighboring (spatial-lag) production"))

Fig06 <- ggplot() +
  geom_sf(data = sf::st_as_sf(States), colour = "black", fill = "grey85",size = 0.2) +
  geom_sf(data = sf_object,aes(fill = Value), colour = NA,size = 0.2) +
  geom_sf(data = sf::st_as_sf(States), colour = "black", fill = NA,size = 0.2) +
  scale_fill_manual(drop=FALSE, values=colorRampPalette(c("#FEF389","#003524"))(nlevels(sf_object$Value)), na.value="#EEEEEE",
                    name="Elasticity\n(within-panel\nsextile, low -> high)") +
  labs(title = "Responsiveness of cattle inventory to alfalfa supply",
       x = "", y = "",
       caption = "Per-county elasticity of log cattle inventory to each log supply component; classes are within-panel sextiles.") +
  guides(fill = guide_legend(ncol = 2, override.aes = list(size = 1))) +
  facet_wrap(~panel, ncol = 2) +                       # 2x2: three maps + empty 4th quadrant
  ers_theme() +
  theme_bw() +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.ticks = element_blank(),
        plot.title = element_text(size = 10),
        legend.position = c(0.75, 0.25),               # legend in the empty bottom-right quadrant
        legend.justification = c(0.5, 0.5),
        legend.background = element_blank(),
        legend.key.size = unit(0.35, "cm"),
        legend.text = element_text(size = 9),
        legend.title = element_text(size = 10),
        axis.title = element_blank(),
        axis.text = element_blank(),
        strip.text = element_text(size = 10),
        strip.background = element_blank()) + coord_sf()

save_exhibit("output/exhibits/associations.png", Fig06, dpi = 600, width = 9, height = 6)

#-------------------------------
# Alfalfa Availability       ####
rm(list= ls()[!(ls() %in% c(Keep.List))])
# 50-spec consensus of baseline alfalfa availability (avail00) from 007.
avail <- as.data.frame(readRDS("output/availability_associations.rds")$availability)
avail <- avail[!avail$fip %in% c("0","00000"), ]
avail$est <- avail$avail00                               # 007: baseline availability
avail <- avail[is.finite(avail$est), ]

avail_cons <- as.data.frame(gw_consensus_scalar(
  value_dt = avail, unit_col = "fip", geometry = Counties,
  value_col = "est", agg_fun = stats::median, queen_smooth = FALSE))

sf_object <- sf::st_as_sf(terra::merge(Counties, avail_cons, by = "fip"))
sf_object <- sf_object[is.finite(sf_object$consensus), ]

# equal-count quantile bins (6 classes, ~equal county counts) for max spatial variation
brks <- unique(stats::quantile(sf_object$consensus, probs = seq(0, 1, length.out = 7), na.rm = TRUE))
sf_object$Value <- cut(sf_object$consensus, breaks = brks, include.lowest = TRUE, dig.lab = 4)
sf_object <- sf_object[!is.na(sf_object$Value), ]

Fig_avail <- ggplot() +
  geom_sf(data = sf_object,aes(fill = Value), colour = NA,size = 0.2) +
  geom_sf(data = sf::st_as_sf(States), colour = "black", fill = NA,size = 0.2) +
  scale_fill_manual(drop=FALSE, values=c(colorRampPalette(c("#FEF389","#003524"))(length(unique(as.character(sf_object$Value))))), na.value="#EEEEEE",
                    name="thousand tons") +
  labs(title= "(a) Alfalfa availability", x = "", y = "",fill ="", fill='',caption = "") +
  guides(fill = guide_legend(ncol=2,override.aes = list(size=1))) +
  ers_theme() +
  theme_bw() +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_blank(),
        plot.title=element_text(size=10),
        legend.background = element_blank(),
        legend.position=c(0.17,0.18),
        legend.key.size = unit(0.2,"cm"),
        legend.text = element_text(size=7),
        legend.title = element_text(size=7),
        axis.title.y = element_text(size=8),
        axis.title.x = element_text(size=8),
        axis.text.x  = element_blank(),
        axis.text.y  = element_blank(),
        strip.text = element_text(size = 8),
        strip.background = element_blank())+coord_sf()

#-------------------------------
# cattle                     ####
# "Responsiveness of cattle inventory to alfalfa availability" is the GWR coefficient
# b_avail00, which lives in summary_associations (est where name == "avail00").
corr_cat <- as.data.frame(readRDS("output/availability_associations.rds")$associations)
corr_cat <- corr_cat[corr_cat$name %in% "avail00" & !corr_cat$fip %in% c("0","00000"), ]
corr_cat <- corr_cat[is.finite(corr_cat$est), ]

# 50-spec consensus of the responsiveness coefficient via gwkit.
corr_cons <- as.data.frame(gw_consensus_scalar(
  value_dt = corr_cat, unit_col = "fip", geometry = Counties,
  value_col = "est", agg_fun = stats::median, queen_smooth = FALSE))

# --- continuous diverging map + consensus CSV + sign-agreement diagnostic ---
# Same per-county consensus as Fig_corr below, rendered on a continuous diverging scale
# (symmetric 98% clip) and written with its spread / sign-agreement columns.
write.csv(corr_cons, "output/exhibits/figure_data/consensus_avail00_responsiveness.csv",
          row.names = FALSE)
sf_div  <- sf::st_as_sf(terra::merge(Counties, corr_cons, by = "fip"))
sf_div  <- sf_div[is.finite(sf_div$consensus), ]
lim_div <- stats::quantile(abs(sf_div$consensus), 0.98, na.rm = TRUE)   # symmetric clip
Fig_div <- ggplot() +
  geom_sf(data = sf::st_as_sf(States), colour = "black", fill = "grey95", size = 0.2) +
  geom_sf(data = sf_div, aes(fill = consensus), colour = NA, size = 0.2) +
  geom_sf(data = sf::st_as_sf(States), colour = "black", fill = NA, size = 0.2) +
  scale_fill_gradient2(low = "#B83E27", mid = "#F4F4EF", high = "#00583D",
                       midpoint = 0, limits = c(-lim_div, lim_div), oob = scales::squish,
                       name = "Consensus\ncoefficient") +
  labs(title = "Responsiveness of cattle inventory to alfalfa availability",
       x = "", y = "", caption = "") +
  ers_theme() + theme_bw() +
  theme(panel.grid = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(),
        legend.position = "right", plot.title = element_text(size = 11),
        plot.subtitle = element_text(size = 9)) + coord_sf()
save_exhibit("output/exhibits/consensus_avail00_responsiveness.png", Fig_div, dpi = 600,
       width = 7.5, height = 5)
message("consensus_avail00: ", nrow(sf_div), " counties; median sign-agreement = ",
        round(stats::median(corr_cons$sign_agreement, na.rm = TRUE), 3))

#-------------------------------
# Sign-agreement diagnostic (Figure S2)  ####
.sa <- as.data.frame(readRDS("output/availability_associations.rds")$associations)
.sa <- .sa[!.sa$fip %in% c("0","00000") & .sa$name %in% "avail00" & is.finite(.sa$sign_agreement), ]
FigSA <- ggplot(.sa, aes(x = 100 * sign_agreement)) +
  geom_histogram(binwidth = 5, boundary = 100, fill = "#00583D", color = "white") +
  labs(x = "Specifications agreeing in sign with the consensus (percent)",
       y = "Number of counties",
       title = "Cross-specification sign agreement of the cattle-inventory responsiveness estimate") +
  ers_theme() + theme_bw() +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 11))
save_exhibit("output/exhibits/sign_agreement.png", FigSA, dpi = 600, width = 7.5, height = 4.5)

sf_object <- sf::st_as_sf(terra::merge(Counties, corr_cons, by = "fip"))
sf_object <- sf_object[is.finite(sf_object$consensus), ]

# negative responsiveness ("< 0") is its own class; quantile-bin only the non-negative values
pos_vals <- sf_object$consensus[sf_object$consensus >= 0]
qb       <- unique(stats::quantile(pos_vals, probs = seq(0, 1, length.out = 6), na.rm = TRUE))
pos_lab  <- levels(cut(pos_vals, breaks = qb, include.lowest = TRUE, dig.lab = 4))
sf_object$Value <- factor(
  ifelse(sf_object$consensus < 0, "< 0",
         as.character(cut(sf_object$consensus, breaks = qb, include.lowest = TRUE, dig.lab = 4))),
  levels = c("< 0", pos_lab))
sf_object <- sf_object[!is.na(sf_object$Value), ]
corr_pal <- stats::setNames(c("#B83E27", colorRampPalette(c("#D7E5C8","#003524"))(length(pos_lab))),
                            c("< 0", pos_lab))

Fig_corr <- ggplot() +
  geom_sf(data = sf_object,aes(fill = Value), colour = NA,size = 0.2) +
  geom_sf(data = sf::st_as_sf(States), colour = "black", fill = NA,size = 0.2) +
  scale_fill_manual(drop=FALSE, values=corr_pal, na.value="#EEEEEE",
                    name="Elasticity") +
  labs(title= "(b) Responsiveness of cattle inventory to alfalfa availability", x = "", y = "",fill ="", fill='',caption = "") +
  guides(fill = guide_legend(ncol=2,override.aes = list(size=1))) +
  ers_theme() +
  theme_bw() +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.ticks.x = element_blank(),
        axis.ticks.y = element_blank(),
        plot.title=element_text(size=10),
        legend.background = element_blank(),
        legend.position=c(0.17,0.18),
        legend.key.size = unit(0.2,"cm"),
        legend.text = element_text(size=7),
        legend.title = element_text(size=7),
        axis.title.y = element_text(size=8),
        axis.title.x = element_text(size=8),
        axis.text.x  = element_blank(),
        axis.text.y  = element_blank(),
        strip.text = element_text(size = 8),
        strip.background = element_blank())+coord_sf()

marg <- c(-0.01,0.05,-0.01,0.05)

Fig <- cowplot::plot_grid(
  Fig_avail + theme(plot.margin=unit(marg, "cm")) ,
  Fig_corr + theme(plot.margin=unit(marg, "cm")) ,
  ncol=1, align="v",rel_heights=c(1,1),
  greedy=F)

save_exhibit("output/exhibits/availability_cattle.png", Fig, dpi = 600,width = 6.5, height = 9)

#-------------------------------
# County-level impacts       ####
# Yield + availability + cattle % impact by warming scenario, per county. Availability
# and cattle are GW outcomes -> per-county 50-spec consensus per scenario via gwkit;
# yield is spec-invariant, so its consensus equals its value.
rm(list = ls()[!(ls() %in% c(Keep.List))])

.scen <- c(0.5, 1.0, 1.5, 2.0, 2.5, 3.0)

.impact_consensus <- function(path, value_col, outcome) {
  d <- as.data.frame(readRDS(path))
  d$warming_scenario <- suppressWarnings(as.numeric(as.character(d$warming_scenario)))
  d <- d[d$crop %in% "hay_alfalfa" & d$period %in% preferred_period &
           d$climate_base %in% "1991_2020" & d$warming_scenario %in% .scen &
           !d$fip %in% c("0", "00000"), ]
  d$est <- suppressWarnings(as.numeric(d[[value_col]]))
  d <- d[is.finite(d$est), ]
  do.call(rbind, lapply(.scen, function(sc) {
    ds <- d[d$warming_scenario %in% sc, ]
    if (nrow(ds) == 0) return(NULL)
    cn <- as.data.frame(gw_consensus_scalar(
      ds, unit_col = "fip", geometry = Counties, value_col = "est",
      agg_fun = stats::median, queen_smooth = FALSE))
    data.frame(fip = cn$fip, warming_scenario = sc, est = cn$consensus,
               outcome = outcome, stringsAsFactors = FALSE)
  }))
}

impacts <- rbind(
  .impact_consensus("output/summary/summary_impact_yield.rds", "Estimate_0000", "(a) Alfalfa yield"),
  .impact_consensus("output/summary/summary_availability.rds", "Estimate_0000", "(b) Alfalfa availability"),
  .impact_consensus("output/summary/summary_cattle.rds",       "cattleA_0000",  "(c) Cattle inventory"))
impacts$SimCat <- factor(impacts$warming_scenario, levels = .scen,
                         labels = paste0("+", format(.scen, nsmall = 1), " °C"))
write.csv(impacts, "output/exhibits/figure_data/predicted_impacts_consensus.csv", row.names = FALSE)

# Build a THREE-ROW (ncol = 2, six warming scenarios) county map object per outcome, on a
# continuous diverging scale centred at 0 with its OWN symmetric 98%-clip limit.
#   - availability & cattle: saved as standalone three-row maps.
#   - yield: combined side-by-side with the national mean-impacts panel (from the
#     "Impacts mean" section) into predicted_mean_and_county_impacts_yield.png.
outcome_map <- function(outcome_key, title, legend_pos = "right"){
  d   <- impacts[impacts$outcome %in% outcome_key & is.finite(impacts$est), ]
  lim <- stats::quantile(abs(d$est), 0.98, na.rm = TRUE)
  sfo <- sf::st_as_sf(terra::merge(Counties, d, by = "fip"))
  sfo <- sfo[is.finite(sfo$est), ]
  # horizontal colourbar when the legend sits on top; slim vertical bar otherwise
  cbar <- if (identical(legend_pos, "top"))
    guide_colourbar(direction = "horizontal", title.position = "left", title.vjust = 0.85,
                    barwidth = grid::unit(5, "cm"), barheight = grid::unit(0.3, "cm"))
  else guide_colourbar(barwidth = grid::unit(0.35, "cm"))
  ggplot() +
    geom_sf(data = sf::st_as_sf(States), colour = "black", fill = "grey85", size = 0.1) +
    geom_sf(data = sfo, aes(fill = est), colour = NA, size = 0.2) +
    geom_sf(data = sf::st_as_sf(States), colour = "black", fill = NA, size = 0.1) +
    scale_fill_gradient2(low = "#B83E27", mid = "#F4F4EF", high = "#00583D", midpoint = 0,
                         limits = c(-lim, lim), oob = scales::squish, name = "percent impact",
                         guide = cbar) +
    labs(title = title, x = "", y = "", caption = "") +
    facet_wrap(vars(SimCat), ncol = 2) +                       # six scenarios -> THREE ROWS
    ers_theme() + theme_bw() +
    theme(panel.grid = element_blank(), axis.ticks = element_blank(),
          plot.title = element_text(size = 11),
          legend.position = legend_pos, legend.text = element_text(size = 7),
          legend.title = element_text(size = 8),
          axis.text = element_blank(), strip.text = element_text(size = 9),
          strip.background = element_blank()) + coord_sf()
}

# availability + cattle: standalone three-row maps (legend on TOP)
save_exhibit("output/exhibits/predicted_county_impacts_availability.png",
       outcome_map("(b) Alfalfa availability", "Alfalfa availability", legend_pos = "top"), dpi = 600, width = 8, height = 10)
save_exhibit("output/exhibits/predicted_county_impacts_cattle.png",
       outcome_map("(c) Cattle inventory", "Cattle inventory", legend_pos = "top"),        dpi = 600, width = 8, height = 10)

# yield: national mean-impacts panel (a, titled) + three-row county map (b); the map's legend
# sits on TOP, so the map gets the wider share.
mean_panel  <- readRDS("output/exhibits/figure_data/impacts_mean_ggobj.rds") +
  labs(title = "(a) National mean yield impact") +
  theme(plot.title = element_text(size = 11, hjust = 0))
yield_combo <- cowplot::plot_grid(
  mean_panel,
  outcome_map("(a) Alfalfa yield", "(b) County-level yield impact", legend_pos = "top"),
  ncol = 2, rel_widths = c(0.82, 1.18))
save_exhibit("output/exhibits/predicted_mean_and_county_impacts_yield.png",
       yield_combo, dpi = 600, width = 13, height = 8.5)

#-------------------------------
# Predicted impacts          ####
# National impact by hay type, season window, climate baseline, and warming scenario,
# faceted by outcome (yield / availability / cattle). The 50 GW specs are reduced to one
# per-county consensus, so there is no per-spec dimension to display.
rm(list = ls()[!(ls() %in% c(Keep.List))])

.common <- c("crop","period","climate_base","warming_scenario","est","lo","hi","outcome")

yield <- data.table::as.data.table(readRDS("output/summary/summary_impact_yield.rds"))
yield$est <- yield$Estimate_0000; yield$lo <- yield$Estimate_lo; yield$hi <- yield$Estimate_hi
yield <- yield[county_code %in% 0 & state_code %in% 0 & region %in% "", ]
yield$outcome <- "(a) Alfalfa yield"
yield <- as.data.frame(yield)[, .common]

# summary_availability / summary_cattle are per-county with no national aggregate row, so
# build the national series by averaging the per-county impact within each cell/scenario
# (bars = mean +/- 1.96 across-county sd). Yield keeps its bootstrap percentile interval.
.national <- function(path, val, outcome_label) {
  d <- data.table::as.data.table(readRDS(path))
  d <- d[!fip %in% c("0", "00000")]
  d[, est := suppressWarnings(as.numeric(get(val)))]
  d[, warming_scenario := suppressWarnings(as.numeric(as.character(warming_scenario)))]
  d <- d[is.finite(est)]
  keys <- intersect(c("crop","period","climate_base","warming_scenario"), names(d))
  ag <- d[, .(est = mean(est, na.rm = TRUE), se = stats::sd(est, na.rm = TRUE)), by = keys]
  ag[, `:=`(lo = est - 1.96 * se, hi = est + 1.96 * se, outcome = outcome_label)]
  as.data.frame(ag)[, .common]
}
avail  <- .national("output/summary/summary_availability.rds", "Estimate_0000", "(b) Alfalfa availability")
cattle <- .national("output/summary/summary_cattle.rds",       "cattleA_0000",  "(c) Cattle inventory")

data <- rbind(yield, avail, cattle)
data$warming_scenario <- suppressWarnings(as.numeric(as.character(data$warming_scenario)))

data_main <- data[(data$crop %in% "hay_alfalfa" & data$period %in% preferred_period & data$climate_base %in% "1991_2020"),]
data_crop <- data[(data$warming_scenario %in% 1.0 & data$crop %in% c("hay_other","hay_alfalfa") & data$period %in% preferred_period & data$climate_base %in% "1991_2020"),]
data_year <- data[(data$warming_scenario %in% 1.0 & data$crop %in% "hay_alfalfa" & data$period %in% preferred_period & data$climate_base %in% c("1991_2020","1981_2010","1971_2000","1961_1990")),]
data_wind <- data[(data$warming_scenario %in% 1.0 & data$crop %in% "hay_alfalfa" & data$period %in% c(105:110) & data$climate_base %in% "1991_2020"),]

data_main$type <- "Impact by warming scenario"
data_year$type <- "1+°C warming by climate baseline"
data_wind$type <- "1+°C warming by season window"
data_crop$type <- "1+°C warming by hay type"

data_wind$period <- ifelse(data_wind$period %in% 0,113,data_wind$period)
data_wind <- data_wind[order(-data_wind$period),]

data_wind$x_name <- paste0(data_wind$period-100," months")
data_wind$x_name <- ifelse(data_wind$x_name %in% "13 months","All months",data_wind$x_name)
data_year$x_name <- data_year$climate_base
data_crop$x_name <- as.character(factor(data_crop$crop,levels = c("hay_other","hay_all","hay_alfalfa"),
                           labels = c("Non-alfalfa","Combined","Alfalfa")))
data_main$x_name <- paste0(format(as.numeric(as.character(data_main$warming_scenario)), nsmall = 1) ,"+°C")

# x positions taken from the yield column, then shared across all three facets.
data_cropy <- data_crop[data_crop$outcome %in% "(a) Alfalfa yield",]
data_windy <- data_wind[data_wind$outcome %in% "(a) Alfalfa yield",]
data_yeary <- data_year[data_year$outcome %in% "(a) Alfalfa yield",]
data_mainy <- data_main[data_main$outcome %in% "(a) Alfalfa yield",]

data_cropy$x <- 1:nrow(data_cropy) + 2
data_windy$x <- max(data_cropy$x) + c(1:nrow(data_windy)) + 2
data_yeary$x <- max(data_windy$x) + c(1:nrow(data_yeary)) + 2
data_mainy$x <- max(data_yeary$x) + c(1:nrow(data_mainy)) + 2

datay <- rbind(data_cropy,data_mainy,data_yeary,data_windy)
datay <- unique(datay[c("crop","period","climate_base","warming_scenario","x_name","x")])
data <- rbind(data_crop,data_main,data_year,data_wind)
data <- dplyr::inner_join(data,datay)

data_text <- doBy::summaryBy(x~type,data=data[data$outcome %in% "(a) Alfalfa yield",],FUN=max,keep.names = T,na.rm=T)
data_text$outcome <- "(a) Alfalfa yield"
.ylab <- min(data$est[data$outcome %in% "(a) Alfalfa yield"], na.rm = TRUE)

Fig04 <- ggplot(data,aes(x=x,y=est,group=1)) +
  geom_hline(yintercept = 0,size = 0.2,color = "black") +
  geom_errorbar(aes(ymin = lo, ymax = hi),color="#00583D") +
  geom_point(color="#00583D") +
  geom_text(data=data_text,aes(x=x+1.5,y=.ylab,label=type, hjust = 0), size = 2.5, col = "black",
            stat = "identity",check_overlap = TRUE) +
  facet_wrap(~outcome, nrow = 1, scales = "free") +
  scale_x_continuous(breaks=datay$x,labels=datay$x_name) +
  labs(title="", x="", y ="\nImpact (%)",caption = "") +
  myTheme +
  theme(axis.text.x = element_text(size=7,color="black"),
        axis.text.y = element_text(size=7,color="black"),
        strip.text = element_text(size = 9),
        legend.position="none")+ coord_flip()

write.csv(data, "output/exhibits/figure_data/predicted_impacts_mean.csv", row.names = FALSE)
save_exhibit("output/exhibits/predicted_impacts_mean.png", Fig04, dpi = 600, width = 10, height = 7.5)
#-------------------------------

