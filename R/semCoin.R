## semCoin
# Elaborate a netCoin object from a lavaan object, drawing the measurement and the structural model.
## semCoin ----
semCoin<-function(model, data=NULL, estimates=c("beta","b","se","z","pvalue"), fitMeasures=c("chisq", "cfi", "rmsea"), layout=NULL, ...){
  estimates<-match.arg(estimates,several.ok=TRUE)
  fitted <- lavaanModel(model,data,list(...))
  model <- fitted$model
  arguments <- fitted$arguments
  if(!("language" %in% names(arguments))) arguments$language <- "en"
  if(!("showArrows" %in% names(arguments))) arguments$showArrows <- TRUE
  if(!("cex" %in% names(arguments))) arguments$cex <- 1.4
  arguments$name <- nameByLanguage(arguments$name,arguments$language,arguments$nodes)
  M<-semParameter(model,estimates=estimates)
  names(M$nodes)[1]<-arguments$name

  note<-paste0(catFit(model,fitMeasures),arguments$note)
  if(length(note)) arguments$note<-note

  if("nodes" %in% names(arguments)) {
    # as in pathCoin, nodes adds attributes and filters the variables to be drawn
    user<-arguments$nodes
    pos<-match(M$nodes[[arguments$name]],as.character(user[[arguments$name]]))
    extra<-setdiff(names(user),names(M$nodes))
    M$nodes<-cbind(M$nodes[!is.na(pos),,drop=FALSE],user[pos[!is.na(pos)],extra,drop=FALSE])
    row.names(M$nodes)<-M$nodes[[arguments$name]]
    M$links<-M$links[M$links$Source %in% M$nodes[[arguments$name]] & M$links$Target %in% M$nodes[[arguments$name]],]
    if(!nrow(M$links)) stop("No link is left among the variables in 'nodes'.")
  }
  arguments$nodes<-M$nodes
  arguments$links<-M$links

  if(!("shape" %in% names(arguments))) arguments$shape <- list(Type=c(Latent="Circle",Observed="Square"))
  if(!("color" %in% names(arguments))) arguments$color <- list(Type=c(Latent="#1f77b4",Observed="#ff7f0e"))
  if(!("lcolor" %in% names(arguments))) arguments$lcolor <- list(Relation=c(Loading="#1f77b4",Regression="#ff7f0e",Covariance="#2ca02c"))
  if(!("lwidth" %in% names(arguments))) arguments$lwidth <- "width"
  if(!("ltext" %in% names(arguments))) arguments$ltext <- "label"

  vars<-as.character(M$nodes[[arguments$name]])
  if(is.null(layout)){
    text<-vars
    if(!is.null(arguments$label) && arguments$label %in% colnames(M$nodes)) text<-as.character(M$nodes[[arguments$label]])
    L<-semLayout(vars,as.character(M$nodes$Type),M$links,text,arguments$cex)
    arguments$layout<-unname(L$layout)
    if(!("limits" %in% names(arguments))){
      arguments$limits<-L$limits
      if(!("zoom" %in% names(arguments))) arguments$zoom<-L$zoom
    }
  }
  else{
    if(is.matrix(layout) && all(vars %in% rownames(layout))) layout<-unname(layout[vars,,drop=FALSE])
    arguments$layout<-layout
  }

  do.call(netCoin,arguments)
}

#subFunctions ----
# model is either a lavaan object or a model syntax, which is fitted by lavaan::sem with
# data and the lavaan arguments found among the others; the rest are left for netCoin
lavaanModel<-function(model,data,arguments){
  lavArgs<-unique(c(names(formals(lavaan::sem)),names(formals(lavaan::lavaan)),names(lavaan::lavOptions())))
  lavArgs<-setdiff(lavArgs,c(names(formals(netCoin)),"model","data","..."))
  pass<-names(arguments) %in% lavArgs
  if(is.character(model)){
    if(is.null(data) && !("sample.cov" %in% names(arguments)))
      stop("A model syntax needs 'data', or 'sample.cov' and 'sample.nobs'.")
    # called through a function, to keep the data out of the call recorded by lavaan
    model<-do.call(function(...) lavaan::sem(model=model,data=data,...),arguments[pass])
  }
  else if(!is.null(data) || any(pass))
    stop("'data' and the arguments of lavaan are only used when 'model' is a model syntax.")
  list(model=model,arguments=arguments[!pass])
}

semParameter<-function(model,estimates){
  if(!inherits(model,"lavaan")) stop("'model' has to be a lavaan object or a lavaan model syntax.")
  if(lavaan::lavInspect(model,"ngroups")>1) stop("semCoin does not handle multigroup models. Fit the model to each group separately.")
  if(lavaan::lavInspect(model,"nlevels")>1) stop("semCoin does not handle multilevel models.")

  est<-lavaan::parameterEstimates(model,standardized=TRUE)
  names(est)<-gsub("^est$","b",names(est))
  names(est)<-gsub("^std.all$","beta",names(est))
  # covariances among fixed exogenous variables, and those fixed to zero, are not parameters of the model
  pt<-lavaan::parTable(model)
  pos<-match(paste(est$lhs,est$op,est$rhs),paste(pt$lhs,pt$op,pt$rhs))
  drawn<-pt$exo[pos]==0 & (pt$free[pos]>0 | est$b!=0)

  loadings<-est[est$op=="=~",]
  regressions<-est[est$op %in% c("~","<~"),]
  covariances<-est[est$op=="~~" & est$lhs!=est$rhs & drawn %in% TRUE,]

  part<-function(x,source,target,relation){
    data.frame(Source=x[[source]],Target=x[[target]],Relation=rep(relation,nrow(x)),
               x[,unique(c(estimates,"beta")),drop=FALSE],stringsAsFactors=FALSE)
  }
  links<-rbind(part(loadings,"lhs","rhs","Loading"),
               part(regressions,"rhs","lhs","Regression"),
               part(covariances,"lhs","rhs","Covariance"))
  if(!nrow(links)) stop("semCoin: 'model' has no loadings, regressions or covariances to draw.")
  value<-links[[estimates[1]]]
  links$label<-ifelse(is.na(value),"",sprintf(if(estimates[1]=="pvalue") "%.3f" else "%.2f",value))
  links$width<-abs(links$beta)
  # a covariance is drawn as two opposite links, to have an arrow at both ends
  mirror<-links[links$Relation=="Covariance",]
  if(nrow(mirror)){
    mirror[,c("Source","Target")]<-mirror[,c("Target","Source")]
    mirror$label<-""
    links<-rbind(links,mirror)
  }
  links<-links[,c("Source","Target","Relation",estimates,"width","label")]
  links$Source<-iconv(links$Source,"","UTF-8")
  links$Target<-iconv(links$Target,"","UTF-8")
  row.names(links)<-NULL

  vars<-unique(c(loadings$lhs,loadings$rhs,regressions$rhs,regressions$lhs,covariances$lhs,covariances$rhs))
  latent<-lavaan::lavNames(model,"lv")
  nodes<-data.frame(name=vars,Type=ifelse(vars %in% latent,"Latent","Observed"),stringsAsFactors=FALSE)
  # standardized residual variance of indicators and endogenous variables
  variances<-est[est$op=="~~" & est$lhs==est$rhs,]
  nodes$residual<-ifelse(vars %in% c(loadings$rhs,regressions$lhs),round(variances$beta[match(vars,variances$lhs)],3),NA)
  # statistics are only available for observed variables (and raw data)
  vt<-lavaan::varTable(model)
  pos<-match(nodes$name,vt$name)
  if(any(!is.na(pos))) {
    for(v in intersect(c("mean","var"),names(vt))) nodes[[v]]<-vt[[v]][pos]
    if(!is.null(nodes$var)) nodes$stdev<-sqrt(nodes$var)
  }
  nodes$name<-iconv(nodes$name,"","UTF-8")
  row.names(nodes)<-nodes$name
  list(links=links,nodes=nodes)
}

# Positions of the nodes, in pixels of a drawing area of side 'side'. Factors and the
# variables of the structural part go on a convex curve, from left to right according to
# their causal order, so that no straight line between two of them crosses a third one.
# Indicators go below their factor, at as many heights as needed to keep apart the names
# and the estimates, which the graph writes in the middle of each link.
semLayout<-function(vars,type,links,text=vars,cex=1.4,side=450){
  loadings<-links[links$Relation=="Loading",]
  regressions<-links[links$Relation=="Regression",]
  covariances<-links[links$Relation=="Covariance",]
  indicators<-vars[type=="Observed" & vars %in% loadings$Target]
  # higher-order factors: latent variables measured only by latent variables
  higher<-vars[type=="Latent" & vars %in% loadings$Source]
  higher<-higher[vapply(higher,function(f) all(type[match(loadings$Target[loadings$Source==f],vars)]=="Latent"),logical(1))]
  structural<-setdiff(vars,c(indicators,higher))

  # causal order; the number of passes is bounded for the sake of non-recursive models
  depth<-setNames(numeric(length(structural)),structural)
  edges<-rbind(regressions,loadings)
  edges<-edges[edges$Source %in% structural & edges$Target %in% structural,]
  for(i in seq_along(structural))
    for(j in seq_len(nrow(edges)))
      depth[edges$Target[j]]<-max(depth[edges$Target[j]],depth[edges$Source[j]]+1)
  structural<-structural[order(depth)]

  factorOf<-loadings$Source[match(indicators,loadings$Target)]
  blocks<-lapply(structural,function(s) indicators[factorOf==s])
  slots<-pmax(lengths(blocks),2)

  x<-y<-setNames(rep(NA_real_,length(vars)),vars)
  width<-function(s) if(length(s)) max(nchar(s))*6*cex else 0
  need<-max(width(text[vars %in% indicators])+8, 2*(width(loadings$label)+6))
  # never closer than what four heights can solve; a drawing too large for the window is zoomed out
  pitch<-max(need/4,min(90,side/max(sum(slots),1)))
  levels<-min(4,max(1,ceiling(need/pitch)))
  step<-2*(10*cex+4)

  start<-cumsum(c(0,slots))
  for(i in seq_along(structural)){
    x[structural[i]]<-(start[i]+slots[i]/2)*pitch
    n<-length(blocks[[i]])
    if(n) x[blocks[[i]]]<-(start[i]+(slots[i]-n)/2+seq_len(n)-0.5)*pitch
  }
  ordered<-unlist(blocks)
  if(length(ordered)) y[ordered]<- -((seq_along(ordered)-1) %% levels)*step

  m<-length(structural)
  sag<-if(m>2) min(130,25*(m-1)) else 0
  top<-max(130,80+sag)
  if(m){
    u<-x[structural]
    u<-if(diff(range(u))>0) (u-mean(range(u)))/(diff(range(u))/2) else 0
    y[structural]<-top-sag*(1-u^2)
  }
  # higher-order factors go above the factors which measure them
  pending<-higher
  while(length(pending)){
    ready<-pending[vapply(pending,function(f) !anyNA(x[loadings$Target[loadings$Source==f]]),logical(1))]
    if(!length(ready)) ready<-pending
    for(f in ready){
      children<-loadings$Target[loadings$Source==f]
      x[f]<-mean(x[children],na.rm=TRUE)
      y[f]<-max(y[children],na.rm=TRUE)+110
    }
    pending<-setdiff(pending,ready)
  }

  # lower indicators while some text overlaps another one or a covariance crosses a node
  pairs<-covariances[covariances$Source %in% indicators & covariances$Target %in% indicators & covariances$label!="",]
  for(pass in seq_len(3*length(indicators))){
    current<-semConflicts(x,y,links,pairs,text,cex)
    if(!length(current)) break
    best<-length(current)
    move<-NULL
    for(v in intersect(indicators,unlist(current))){
      for(shift in c(-step/2,-step,step/2)){
        trial<-y
        trial[v]<-min(0,trial[v]+shift)
        n<-length(semConflicts(x,trial,links,pairs,text,cex))
        if(n<best){ best<-n; move<-trial }
      }
    }
    if(is.null(move)) break
    y<-move
  }

  # coordinates are pixels as long as the limits are a square of side 'side', which also
  # keeps the proportions whatever the size of the window
  center<-c(mean(range(x)),mean(range(y)))
  list(layout=cbind(x,y), limits=unname(c(center-side/2,center+side/2)),
       zoom=min(1,side/(1.1*max(diff(range(x)),diff(range(y))))))
}

# Each conflict of a layout, given as the nodes involved: two texts which overlap, or a
# covariance between indicators passing over a node. Texts are placed as the graph does:
# estimates in the middle of their link and names to the right of their node.
semConflicts<-function(x,y,links,pairs,text,cex){
  box<-function(left,bottom,s) cbind(left-3,left+nchar(s)*5.8*cex+3,bottom-8*cex,bottom)
  # links joining the same two nodes are curved and their estimates set apart
  key<-ifelse(links$Source<links$Target,paste(links$Source,links$Target,sep="\r"),paste(links$Target,links$Source,sep="\r"))
  number<-ave(seq_along(key),key,FUN=function(i) if(length(i)>1) seq_along(i) else 0)
  written<-links$label!=""
  source<-links$Source[written]
  target<-links$Target[written]
  number<-number[written]
  # screen coordinates grow downwards
  middlex<-(x[source]+x[target])/2+ifelse(number==0,0,ifelse(number%%2==0,-6,6))
  middley<- -(y[source]+y[target])/2-ifelse(number==0,0,3)
  estimate<-box(middlex,middley,links$label[written])
  right<-number==2
  estimate[right,1:2]<-estimate[right,1:2]-(estimate[right,2]-estimate[right,1])
  boxes<-rbind(estimate,box(x+5,-y-3,text))
  nodes<-c(Map(c,source,target),as.list(names(x)))

  over<-outer(boxes[,1],boxes[,2],"<")
  over<-over & t(over)
  below<-outer(boxes[,3],boxes[,4],"<")
  found<-which(over & below & t(below) & upper.tri(over),arr.ind=TRUE)
  conflicts<-lapply(seq_len(nrow(found)),function(i) unname(unlist(nodes[found[i,]])))

  for(j in seq_len(nrow(pairs))){
    a<-pairs$Source[j]
    b<-pairs$Target[j]
    others<-setdiff(names(x),c(a,b))
    d<-c(x[b]-x[a],y[b]-y[a])
    t<-pmin(1,pmax(0,((x[others]-x[a])*d[1]+(y[others]-y[a])*d[2])/sum(d^2)))
    hit<-others[sqrt((x[a]+t*d[1]-x[others])^2+(y[a]+t*d[2]-y[others])^2)<14]
    for(h in hit) conflicts<-c(conflicts,list(c(a,b,h)))
  }
  conflicts
}
