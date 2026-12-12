fit <- function(data,y,time,unit=NULL,gvar=NULL,treatment=NULL,cluster=NULL,
                covariates=NULL,event_window=NULL,data_mode="auto",...) {
  .stacked_fit_impl(data,y,time,unit,gvar,treatment,cluster,covariates,event_window,data_mode,...)
}
prepare_stacked <- function(data,y,time,unit=NULL,gvar=NULL,treatment=NULL,cluster=NULL,
                            covariates=NULL,event_window=NULL,data_mode="auto",...) {
  .stacked_fit_impl(data,y,time,unit,gvar,treatment,cluster,covariates,event_window,data_mode,.prepare_only=TRUE,...)
}
.stacked_compile <- function(d,xs) {
  if(any(vapply(split(d$g,d$c),function(g)length(unique(g))!=1L,logical(1))))return(NULL)
  rows <- split(seq_len(nrow(d)),interaction(d$c,d$t,drop=TRUE))
  cells <- lapply(rows,function(ix) {
    b <- cbind(1,as.matrix(d[ix,xs,drop=FALSE]));w <- d$w[ix]
    list(c=d$c[ix[1]],t=d$t[ix[1]],n=length(ix),mass=sum(w),
      xx=crossprod(b,b*w),xy=as.vector(crossprod(b,w*d$y[ix])))
  })
  list(cells=cells,frame=data.frame(cell=seq_along(cells),
    c=vapply(cells,function(x)as.character(x$c),character(1)),
    t=vapply(cells,`[[`,numeric(1),"t"),n=vapply(cells,`[[`,integer(1),"n"),
    w=vapply(cells,`[[`,numeric(1),"mass"),stringsAsFactors=FALSE))
}
.stacked_moment_point <- function(p,d,native) {
  # Raw QR preserves subtraction accuracy when a very large outcome level
  # dwarfs its variation. Apply the same guard to point and native statistics.
  spread <- stats::sd(d$y)
  if(!is.finite(spread)||spread==0||max(abs(d$y))/spread>1e6)
    return(.point(d,p$lo,p$hi,p$mode,p$control,p$xs,native))
  cells <- p$moments$cells;frame <- p$moments$frame
  active <- as.character(unique(d$c));frame <- frame[frame$c %in% active,,drop=FALSE]
  frame$g <- d$g[match(frame$c,as.character(d$c))]
  events <- seq.int(p$lo,p$hi);cohorts <- sort(unique(frame$g[is.finite(frame$g)]))
  stacks <- list();dropped <- numeric()
  for(a in cohorts) {
    if(a+p$lo<min(frame$t)||a+p$hi>max(frame$t)){dropped<-c(dropped,a);next}
    clean <- frame$g>a+p$hi
    if(p$control=="never_treated")clean <- is.infinite(frame$g)
    if(p$control=="not_yet_treated")clean <- clean & is.finite(frame$g)
    s <- frame[(frame$g==a|clean)&frame$t>=a+p$lo&frame$t<=a+p$hi,,drop=FALSE]
    s$a <- rep(a,nrow(s));s$e <- s$t-a;s$z <- as.numeric(s$g==a)
    if(length(unique(s$z))<2L || !all(vapply(events,function(e)all(c(0,1)%in%s$z[s$e==e]),logical(1)))) {
      dropped <- c(dropped,a);next
    }
    stacks[[length(stacks)+1L]] <- s
  }
  .check(length(stacks)>0L,"IDENTIFICATION_FAILURE: no identified cohorts in window")
  s <- do.call(rbind,stacks)
  ta <- tapply(s$w*s$z,s$a,sum);shares <- ta/sum(ta)
  cell <- interaction(s$a,s$e,s$z,drop=TRUE);total <- interaction(s$e,s$z,drop=TRUE)
  factor <- as.numeric(shares[as.character(s$a)]*ave(s$w,total,FUN=sum)/ave(s$w,cell,FUN=sum))
  nonref <- events[events!=-1];q <- length(p$xs)+1L;k <- 2L+2L*length(nonref)+length(p$xs)
  xx <- matrix(0,k,k);xy <- numeric(k);maps <- vector("list",nrow(s))
  for(i in seq_len(nrow(s))) {
    event <- as.numeric(s$e[i]==nonref)
    h <- matrix(0,q,k);h[1,] <- c(1,s$z[i],event,event*s$z[i],rep(0,length(p$xs)))
    if(q>1L)h[cbind(2:q,k-length(p$xs)+seq_along(p$xs))] <- 1
    primitive <- cells[[s$cell[i]]];maps[[i]] <- h
    xx <- xx+factor[i]*crossprod(h,primitive$xx%*%h)
    xy <- xy+factor[i]*as.vector(crossprod(h,primitive$xy))
  }
  scale <- sqrt(diag(xx))
  # Preserve the raw QR route near a rank boundary rather than changing its
  # numerical identification decision through new normal-equation arithmetic.
  if(any(!is.finite(scale))||any(scale<=0)||rcond(xx/outer(scale,scale))<1e-6)
    return(.point(d,p$lo,p$hi,p$mode,p$control,p$xs,native))
  beta <- tryCatch(as.vector(solve(xx,xy)),error=function(e)NULL)
  if(is.null(beta))return(.point(d,p$lo,p$hi,p$mode,p$control,p$xs,native))
  G <- length(unique(s$c));n <- sum(s$n);V <- matrix(NA_real_,k,k)
  if(native) {
    .check(n>k,"IDENTIFICATION_FAILURE: no residual degrees of freedom")
    .check(G>=2L,"IDENTIFICATION_FAILURE: at least two original clusters required")
    contribution <- matrix(0,nrow(s),k)
    for(i in seq_len(nrow(s))) {
      primitive <- cells[[s$cell[i]]];h <- maps[[i]]
      contribution[i,] <- factor[i]*as.vector(crossprod(h,primitive$xy-primitive$xx%*%(h%*%beta)))
    }
    scores <- rowsum(contribution,s$c,reorder=FALSE);bread <- solve(xx)
    V <- bread%*%crossprod(scores)%*%bread*G/(G-1)*(n-1)/(n-k);V <- (V+t(V))/2
  }
  ix <- 2+length(nonref)+seq_along(nonref)
  L <- rep(0,k);L[ix[nonref>=0]] <- 1/(p$hi+1)
  estimate <- sum(L*beta);se <- sqrt(max(0,as.numeric(t(L)%*%V%*%L)))
  event <- data.frame(event_time=nonref,estimate=beta[ix],native_se=sqrt(pmax(0,diag(V)[ix])))
  event <- rbind(event,data.frame(event_time=-1,estimate=0,native_se=0))
  list(estimate=estimate,target_label=if(length(p$xs))"regression-adjusted Q-weighted post-event contrast"else
    "trimmed aggregate ATT: equal mean over post event times",native_se=se,
    native_p=if(native&&se>0)2*stats::pt(-abs(estimate/se),G-1)else NA_real_,
    df=if(native)G-1 else NA_real_,native_df=if(native)G-1 else NA_real_,status="PASS",
    event_study=event[order(event$event_time),],event_covariance=V[ix,ix,drop=FALSE],event_covariance_times=nonref,
    n_obs=nrow(d),n_used=sum(frame$n[match(unique(s$cell),frame$cell)]),n_stacked=n,n_clusters=G,
    cohorts=as.numeric(names(shares)),cohort_weights=shares,dropped_cohorts=dropped,
    metadata=list(event_window=c(p$lo,p$hi),baseline=-1,data_mode=p$mode,control_group=p$control,
      covariates_used=p$xs,covariate_timing="contemporaneous additive; no transformation",
      native_vce="CR1: G/(G-1)*(Nstack-1)/(Nstack-K)",
      native_reference="Student t, G-1: author Stata lincom / underlying fixest; R scalar helper CI uses normal",
      oracle_commit="3116918a5773c6415acc9bce6699c5c15b3a1792"),
    stack=data.frame(row=s$cell,a=s$a,e=s$e,z=s$z,q=s$w*factor,c=s$c))
}
evaluate_stacked <- function(prepared,assignment=NULL,omit=NULL,native=TRUE,details=TRUE) {
  .check(inherits(prepared,"prepared_stacked"),"INVALID_INPUT: prepared stacked input required")
  d <- prepared$data;ids <- sort(unique(d$c))
  if(!is.null(assignment)) {
    .check(all(vapply(split(d$g,d$c),function(g)length(unique(g))==1L,logical(1))),"UNSUPPORTED: one cohort per cluster required")
    a <- as.numeric(assignment);a[is.na(a)] <- Inf
    .check(length(a)==length(ids)&&identical(sort(a),sort(d$g[match(ids,d$c)])),"INVALID_INPUT: assignment cohort counts changed")
    d$g <- a[match(d$c,ids)]
  }
  if(!is.null(omit)) {
    .check(all(as.character(omit)%in%as.character(ids)),"INVALID_INPUT: unknown omitted cluster")
    d <- d[!as.character(d$c)%in%as.character(omit),,drop=FALSE]
  }
  result <- if(details||is.null(prepared$moments)).point(d,prepared$lo,prepared$hi,prepared$mode,prepared$control,prepared$xs,native)else
    .stacked_moment_point(prepared,d,native)
  result$events <- result$event_study
  result$metadata$covariates_requested <- result$metadata$covariates_used <- prepared$covariates
  result
}
