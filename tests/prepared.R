library(faststackedR)
eq <- function(x,y) stopifnot(isTRUE(all.equal(x,y,tolerance=2e-10,check.attributes=FALSE)))
d <- expand.grid(state=1:8,time=1:8,person=1:6)
d$g <- c(4,6,0,0,0,0,0,0)[d$state]
d$x <- sin(d$person*.71+d$time*.31+d$state*.19)
d$y <- .2*d$state+.1*d$time+.3*d$x+sin(d$person*.17+d$state*d$time*.23)
d$id <- paste(d$state,d$person,sep="_")

d$g[d$g==0] <- NA_real_;d$w <- 1+(d$person%%3)/4
for(change in c("ordinary","weighted","large_level","collinear","missing")) {
  dd <- d;xs <- "x";weights <- NULL
  if(change=="weighted")weights <- "w"
  if(change=="large_level")dd$y <- dd$y+1e9
  if(change=="collinear"){dd$x2 <- dd$x+1e-10*sin(dd$person);xs<-c("x","x2")}
  if(change=="missing")dd <- dd[!(dd$state==3 & dd$time==2),]
  p <- prepare_stacked(dd,"y","time",cluster="state",gvar="g",covariates=xs,
    weights=weights,event_window=c(-1,2),data_mode="rcs")
  for(a in list(p$data$g[match(sort(unique(p$data$c)),p$data$c)],
    rev(p$data$g[match(sort(unique(p$data$c)),p$data$c)])))for(omit in c(NA,1:8)) {
    omitted <- if(is.na(omit))NULL else omit
    fast <- tryCatch(evaluate_stacked(p,a,omitted,native=TRUE,details=FALSE),error=function(e)e)
    raw <- tryCatch(evaluate_stacked(p,a,omitted,native=TRUE,details=TRUE),error=function(e)e)
    point <- tryCatch(evaluate_stacked(p,a,omitted,native=FALSE,details=FALSE),error=function(e)e)
    if(inherits(raw,"error"))stopifnot(inherits(fast,"error")) else {
      fields <- c("estimate","native_se","df","cohorts","cohort_weights","dropped_cohorts","n_obs","n_used","n_stacked","n_clusters","event_study","event_covariance")
      eq(fast[fields],raw[fields]);eq(point$estimate,fast$estimate)
      stopifnot(is.na(point$native_se))
    }
  }
}
cat("PASS stacked weighted moments, all deletions, reassignment and stability fallbacks\n")
