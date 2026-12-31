#-----------------------------------------------
# Preliminaries                              ####
# How much do the constraints of Equation (4) drive the results? Alfalfa, main season length,
# 1991-2020 baseline. Six cases: the preferred model, each constraint removed in turn, all removed.
# Same steps as 006: national and cluster models, 100 year-block draws, county warming impacts.
# Only national results are kept.
# Outputs: output/summary/summary_constraint_checks.rds  (Table S1, read by 301)
#          output/exhibits/constraint_checks.png         (Figure S3)
rm(list=ls(all=TRUE));gc();library(data.table);library(ggplot2)
study_environment <- readRDS("data/study_environment.rds")
invisible(lapply(list.files("scripts/helpers", pattern = "[.]R$", full.names = TRUE), source))
if(grepl("windows", tolower(Sys.info()[["sysname"]]))){
  devtools::load_all("C:/Users/ftsib/Dropbox (Personal)/GitHub/packages/rAgroClimate", quiet = TRUE)
}else{
  devtools::load_all(file.path(dirname(getwd()),"rAgroClimate"), quiet = TRUE)
}

boot_list  <- readRDS("output/boot_list.rds")
knots      <- readRDS("output/optimal_knots.rds")
main       <- unique(knots$target_periods[knots$main])
clusters   <- unique(readRDS("output/optimal_knots_cluster.rds")[c("county_fips","cluster")])
base_years <- 1991:2020
scenarios  <- c(1,3)

# signs: low, middle, high slope (0 = no restriction). lower: fixed value, or NULL to estimate it
# in lower_range. With everything removed, the thresholds only have to stay in order (1 degree
# apart) and inside the temperatures in the data.
cases <- list(
  preferred = list(signs=c(1,1,-1), lower=10,   lower_range=NULL,    upper_range=c(13,40), gap=3),
  low       = list(signs=c(0,1,-1), lower=10,   lower_range=NULL,    upper_range=c(13,40), gap=3),
  middle    = list(signs=c(1,0,-1), lower=10,   lower_range=NULL,    upper_range=c(13,40), gap=3),
  high      = list(signs=c(1,1,0),  lower=10,   lower_range=NULL,    upper_range=c(13,40), gap=3),
  lower     = list(signs=c(1,1,-1), lower=NULL, lower_range=c(3,26), upper_range=c(13,40), gap=3),
  all       = list(signs=c(0,0,0),  lower=NULL, lower_range=c(1,35), upper_range=c(3,44),  gap=1))

#-----------------------------------------------
# Data                                       ####
data <- as.data.frame(build_hay_weather_panel(crop = "hay_alfalfa", target_periods = main,
                                              prism_weather_directory = "data/prism_weather"))
controls <- ~ ppt + ppt2 + factor(state_code):Trend + factor(state_code):Trend2

climate <- rbindlist(lapply(base_years,function(year){
  df <- as.data.table(readRDS(file.path("data/prism_climate",paste0("period",main),paste0("prism_climate_",year,".rds"))))
  df[, warming_scenario := as.numeric(as.character(warming_scenario))]
  df[!is.na(county_fips) & warming_scenario %in% c(0,scenarios),]
}), fill = TRUE)
setorder(climate, commodity_year, county_fips, warming_scenario)
dd_cols <- names(climate)[grepl("dday",names(climate))]
county  <- as.data.frame(climate[commodity_year %in% base_years[1], c("county_fips","warming_scenario")])
if(nrow(climate) != nrow(county)*length(base_years)) stop("climate files do not cover the same counties every year")
climate <- sapply(base_years,function(year) c(as.matrix(climate[commodity_year %in% year, dd_cols, with = FALSE])))

acres <- as.data.table(readRDS("data/nass_hay_production.rds"))
acres <- acres[commodity_name %in% "hay_alfalfa" & commodity_year %in% base_years & !area %in% NA,]
acres[, county_fips := paste0(stringr::str_pad(state_code,2,pad="0"),stringr::str_pad(county_code,3,pad="0"))]

cattle <- as.data.frame(readRDS("data/spatial_representation.rds"))
cattle$county_fips <- stringr::str_pad(as.character(cattle$fip),5,pad="0")

#-----------------------------------------------
# Estimates and national impacts by case     ####
res <- lapply(
  names(cases),
  function(cc){
    # cc <- "all"
    cat(crayon::green(cc,format(Sys.time())),fill=T)
    s <- cases[[cc]]
    estimate <- function(df,by=NULL){
      estimate_piecewise_degree_days(df, outcome="lny", unit="fip", time="commodity_year", controls=controls, by=by,
                                     lower_threshold=s$lower, lower_threshold_range=s$lower_range, upper_threshold_range=s$upper_range,
                                     min_gap=s$gap, slope_signs=s$signs, se="bootstrap", boot_draws=boot_list[-1])
    }
    fit <- estimate(data)
    nat <- rbind(fit$estimates,fit$boot)
    ctl <- rbind(fit$controls,fit$boot_controls)
    fit <- estimate(merge(data,clusters,by="county_fips"),by="cluster")
    cls <- rbind(fit$estimates,fit$boot)

    impact <- rbindlist(lapply(
      names(boot_list),
      function(b){
        # b <- "0000"
        draw_years <- table(factor(boot_list[[b]],levels=1900:2100))
        w  <- as.numeric(draw_years[as.character(base_years)])
        df <- cbind(county,matrix(climate %*% (w/sum(w)),nrow=nrow(county),dimnames=list(NULL,dd_cols)))

        # each county takes its cluster's estimates; counties with no cluster take the national ones
        e     <- nat[nat$draw %in% b,]
        coefs <- merge(clusters,cls[cls$draw %in% b,],by.x="cluster",by.y="group")
        coefs <- coefs[match(df$county_fips,coefs$county_fips),c("lower","upper","b_low","b_mid","b_high")]
        for(v in names(coefs)) coefs[,v] <- ifelse(coefs[,v] %in% NA,e[,v],coefs[,v])
        DD <- build_piecewise_degree_days(df,coefs$lower,coefs$upper)
        df <- data.table(df[c("county_fips","warming_scenario")],xb=DD$DD1*coefs$b_low + DD$DD2*coefs$b_mid + DD$DD3*coefs$b_high)
        base <- df[warming_scenario %in% 0,]
        df[, impact := (exp(xb - base$xb[match(county_fips,base$county_fips)]) - 1)*100]

        acre <- acres[, .(county_fips,area,w=as.numeric(draw_years[as.character(commodity_year)]))]
        acre <- acre[w > 0, .(acre = weighted.mean(area,w)), by = "county_fips"]
        df[, acre   := acre$acre[match(county_fips,acre$county_fips)]]
        df[, cattle := cattle$inventory[match(county_fips,cattle$county_fips)]]
        df <- df[!warming_scenario %in% 0,]
        rbind(df[!acre %in% NA,   .(name="acres",  Estimate=weighted.mean(impact,acre)),   by="warming_scenario"],
              df[!cattle %in% NA, .(name="cattle", Estimate=weighted.mean(impact,cattle)), by="warming_scenario"])[, draw := b]
      }))

    # one row per draw and quantity
    long <- rbind(
      data.frame(draw=nat$draw,name=rep(c("lower","upper","b_low","b_mid","b_high","r2","n","n_unit"),each=nrow(nat)),
                 Estimate=unlist(nat[c("lower","upper","b_low","b_mid","b_high","r2","n","n_unit")])),
      with(ctl[ctl$term %in% c("ppt","ppt2"),],data.frame(draw=draw,name=term,Estimate=estimate)),
      with(impact,data.frame(draw=draw,name=paste0(name,warming_scenario),Estimate=Estimate)))
    data.frame(case=cc,long,row.names=NULL)
  })
res <- as.data.table(rbindlist(res))
res[, case := factor(case,levels=names(cases))]

summary_checks <- res[, .(Estimate = Estimate[draw %in% "0000"], sd = sd(Estimate[!draw %in% "0000"]),
                          lo = quantile(Estimate[!draw %in% "0000"],0.025,na.rm=T),
                          hi = quantile(Estimate[!draw %in% "0000"],0.975,na.rm=T)), by=c("case","name")]
saveRDS(list(summary=as.data.frame(summary_checks),draws=as.data.frame(res)),file="output/summary/summary_constraint_checks.rds")

#-----------------------------------------------
# Figure S3                                  ####
res <- readRDS("output/summary/summary_constraint_checks.rds")$draws
wide <- dcast(as.data.table(res)[name %in% c("lower","upper","b_low","b_mid","b_high"),], case + draw ~ name, value.var = "Estimate")
Curve <- rbindlist(lapply(seq(1,45,0.1),function(t){
  wide[, .(case,draw,x=t,Piece=b_low*pmin(t,lower) + b_mid*pmax(pmin(t,upper)-lower,0) + b_high*pmax(t-upper,0))]
}))
band  <- Curve[case %in% "preferred" & !draw %in% "0000", .(lo=quantile(Piece,0.025),hi=quantile(Piece,0.975)), by="x"]
Curve <- Curve[draw %in% "0000",]

# removing one slope sign leaves the national curve unchanged, so those three cases share a line
gap <- merge(Curve[case %in% c("low","middle","high"),],Curve[case %in% "preferred", .(x,main=Piece)],by="x")[, max(abs(Piece-main))]
if(gap > 1e-5) stop("a slope-sign case no longer matches the preferred curve; draw the three lines separately")
labels <- c(preferred="Preferred model",low="Any one slope sign removed (same curve)",
            lower="Lower threshold estimated, not fixed at 10°C",all="All constraints removed")
Curve <- Curve[case %in% names(labels),]
Curve[, line := factor(labels[as.character(case)],levels=labels)]

theme_s6 <- ers_theme() + theme_bw() +
  theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank(),
        axis.title = element_text(size=11), axis.text = element_text(size=8,colour="black"),
        legend.text = element_text(size=10), legend.title = element_blank(), legend.background = element_blank())
band_lab <- "95 percent confidence interval, preferred model"

fig.a <- ggplot(Curve,aes(x=x,y=Piece)) +
  geom_ribbon(data=band,aes(x=x,ymin=lo,ymax=hi,fill=band_lab),inherit.aes=FALSE) +
  geom_hline(yintercept=0,linewidth=0.2,color="black") +
  geom_line(aes(color=line,linetype=line,linewidth=line)) +
  scale_color_manual(values=setNames(c("#00583D","#FEF389","#B83E27","#333333"),labels)) +
  scale_linetype_manual(values=setNames(c("solid","42","solid","22"),labels)) +
  scale_linewidth_manual(values=setNames(c(2,0.8,0.9,0.9),labels)) +
  scale_fill_manual(values=setNames("#D7E5C8",band_lab)) +
  scale_x_continuous(breaks=seq(1,45,5)) +
  scale_y_continuous(breaks=seq(-0.05,0.05,0.005),labels=function(v) sprintf("%.3f",v)) +
  labs(x="",y="log yield (tons/acre)\n") +
  guides(color=guide_legend(order=1),linetype=guide_legend(order=1),linewidth=guide_legend(order=1),fill=guide_legend(order=2)) +
  theme_s6 + theme(legend.position=c(0.36,0.27),legend.key.width=unit(1.2,"cm"),legend.spacing.y=unit(0,"cm"),
                   axis.title.x=element_blank(),axis.text.x=element_blank(),axis.ticks.x=element_blank())

exposure <- as.data.frame(readRDS("output/summary/summary_exposure.rds"))
exposure <- exposure[exposure$crop %in% "hay_alfalfa" & exposure$climate_base %in% "1991_2020" &
                       exposure$period %in% main & exposure$Temp %in% 1:45,]
fig.b <- ggplot(exposure,aes(x=Temp,y=exp_0000)) +
  geom_bar(stat="identity",color="black",fill="#51ABA0") +
  scale_x_continuous(breaks=seq(1,45,5)) +
  scale_y_continuous(breaks=0,labels="",sec.axis=sec_axis(~.,name="Exposure (Days)\n",breaks=seq(0,40,2))) +
  labs(x="\nTemperature (°C)",y="") + theme_s6

fig <- cowplot::plot_grid(fig.a + theme(plot.margin=unit(c(0.2,0.5,-0.1,0.5),"cm")),
                          fig.b + theme(plot.margin=unit(c(-0.1,0.5,0.2,0.5),"cm")),
                          ncol=1,align="v",axis="lr",rel_heights=c(1,0.55))
save_exhibit("output/exhibits/constraint_checks.png", fig, dpi = 600, width = 6.7, height = 7.5)
#-----------------------------------------------
