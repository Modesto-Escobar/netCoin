## Path and cobCoin
# Elaborate a netCoin object from a lavaan object.
## pathCoin ----
pathCoin<-function(model, estimates=c("beta","b","se","z","pvalue"), fitMeasures=c("chisq", "cfi", "rmsea"), data=NULL, ...){
  estimates <- match.arg(estimates,several.ok=TRUE)
  fitted <- lavaanModel(model,data,list(...))
  model <- fitted$model
  arguments <- fitted$arguments
  if(!("language" %in% names(arguments))) arguments$language <- "en"
  if(!("linkBipolar" %in% names(arguments))) arguments$linkBipolar <- TRUE
  if(!("showArrows" %in% names(arguments))) arguments$showArrows <- TRUE
  if(!("cex" %in% names(arguments))) arguments$cex <- 1.4
  arguments$name <- nameByLanguage(arguments$name,arguments$language,arguments$nodes)
  M<-pathParameter(model,estimates=estimates)
  names(M$nodes)[1]<-arguments$name
  
  
  note<-paste0(catFit(model,fitMeasures),arguments$note)
  if(length(note)) arguments$note<-note

  if("nodes" %in% names(arguments)) {
    vvnodes<-setdiff(names(arguments$nodes),arguments$name)
    arguments$nodes<-merge(arguments$nodes,M$nodes,by.x=arguments$name,by.y=arguments$name,sort=F)
    arguments$nodes<-arguments$nodes[,c(names(M$nodes),vvnodes)]
  }
  else arguments$nodes<-M$nodes
  vars<-as.character(arguments$nodes[[arguments$name]])
  arguments$links<-M$links[M$links$Source %in% vars & M$links$Target %in% vars,]

  if(!("shape" %in% names(arguments))) arguments$shape <- list(Type=c(Latent="Circle",Observed="Square"))
  if(!("color" %in% names(arguments))) arguments$color <- list(Type=c(Latent="#1f77b4",Observed="#ff7f0e"))
  # there may be no link left if 'nodes' hides most variables
  if(nrow(arguments$links)){
    if(!("lcolor" %in% names(arguments))) arguments$lcolor <- list(Sign=c(Positive="#1f77b4",Negative="#d62728"))
    if(!("lwidth" %in% names(arguments))) arguments$lwidth <- "width"
    if(!("ltext" %in% names(arguments))) arguments$ltext <- "label"
  }

  if(!("layout" %in% names(arguments))){
    text<-vars
    if(!is.null(arguments$label) && arguments$label %in% colnames(arguments$nodes)) text<-as.character(arguments$nodes[[arguments$label]])
    L<-pathLayout(vars,arguments$links,text,arguments$cex)
    arguments$layout<-unname(L$layout)
    if(!("limits" %in% names(arguments))){
      arguments$limits<-L$limits
      if(!("zoom" %in% names(arguments))) arguments$zoom<-L$zoom
    }
  }

  do.call(netCoin,arguments)
}

# produces a netCoin object to graph a CoWeb graphic (Upton 2000).
## cobCoin ----
cobCoin<- function(data, variables=names(data), degree=0, significance=.05, ...) {
  arguments <- list(...)
  if(!exists("color", arguments)) arguments$color<-"variable"
  if(!exists("group", arguments)) arguments$group<-"variable"
  if(!exists("lwidth", arguments)) arguments$lwidth<-"Haberman"
  if(!exists("lcolor", arguments)) arguments$lcolor<-"Haberman"
  if(!exists("linkBipolar", arguments)) arguments$linkBipolar <- TRUE
  arguments$groupText<-TRUE
  arguments$data <- data[,variables]
  arguments$maxL <- 1
  arguments$commonlabel <- ""
  N <- do.call(surCoin, arguments)
  control <- N$links[,1:2]
  control[[1]] <- gsub(":.*","",control[[1]])
  control[[2]] <- gsub(":.*","",control[[2]])
  N$links <- N$links[control[[1]]!=control[[2]],]
  N$links <- N$links[N$links$`p(Z)` < significance/2 | N$links$`p(Z)` > (1-significance/2),]
  N <- addNetCoin(N, layout=layoutCircle(N$nodes, deg=degree, name=N$options$nodeName))
  return(N)
}

#subFunctions ----
pathParameter<-function(model,estimates=c("b","se","z","pvalue","beta")){
  if(inherits(model,"lavaan")){
    if(lavaan::lavInspect(model,"ngroups")>1) stop("pathCoin does not handle multigroup models. Fit the model to each group separately.")
    links<-lavaan::parameterEstimates(model,standardized = T)
    names(links)<-gsub("^est$","b",names(links))
    names(links)<-gsub("^std.all$","beta",names(links))
    links<-links[links$op=="~",c("rhs","lhs",unique(c(estimates,"beta")))]
    names(links)[1:2]<-c("Source","Target")
    if(!nrow(links)) stop("pathCoin draws path models, but 'model' has no regressions (~). See semCoin for measurement models.")
    # Nodes are the variables in the regressions, either observed or latent.
    # Statistics are only available for observed variables (and raw data).
    vt<-lavaan::varTable(model)
    nodes<-data.frame(name=union(links$Source,links$Target),stringsAsFactors=F)
    pos<-match(nodes$name,vt$name)
    if(any(!is.na(pos))) {
      for(v in intersect(c("mean","var"),names(vt))) nodes[[v]]<-vt[[v]][pos]
      if(!is.null(nodes$var)) nodes$stdev<-sqrt(nodes$var)
    }
    row.names(nodes)<-nodes$name
    nodes$name<-iconv(nodes$name,"","UTF-8")
    # the sign gives the color of a link, its size the width and the first estimate the text
    value<-links[[estimates[1]]]
    links$Sign<-ifelse(links$beta<0,"Negative","Positive")
    links$width<-abs(links$beta)
    links$label<-ifelse(is.na(value),"",sprintf(if(estimates[1]=="pvalue") "%.3f" else "%.2f",value))
    links<-links[,c("Source","Target",estimates,"Sign","width","label")]
    nodes<-cbind(nodes["name"],Type=ifelse(nodes$name %in% lavaan::lavNames(model,"lv"),"Latent","Observed"),nodes[-1])
    links$Source<-iconv(links$Source,"","UTF-8")
    links$Target<-iconv(links$Target,"","UTF-8")  
    structure(list(links = links, nodes = nodes))
  }
  else stop("'model' has to be a lavaan object or a lavaan model syntax.")
}

# Positions of the variables of a path model, in pixels of a drawing area of side 'side':
# one column for each step of the causal order, from causes on the left to effects on the
# right. Variables are then moved up or down while some link passes over one of them or
# some text overlaps another one.
pathLayout<-function(vars,links,text=vars,cex=1.4,side=450){
  # the number of passes is bounded for the sake of non-recursive models
  depth<-setNames(numeric(length(vars)),vars)
  for(i in seq_along(vars))
    for(j in seq_len(nrow(links)))
      depth[links$Target[j]]<-max(depth[links$Target[j]],depth[links$Source[j]]+1)
  column<-match(depth,sort(unique(depth)))

  gap<-min(220,max(110,side/max(max(column)-1,1)))
  x<-setNames((column-1)*gap,vars)
  y<-setNames(-(ave(column,column,FUN=seq_along)-(ave(column,column,FUN=length)+1)/2)*110,vars)

  if(nrow(links)){
    for(pass in seq_len(3*length(vars))){
      current<-semConflicts(x,y,links,links,text,cex)
      if(!length(current)) break
      best<-length(current)
      move<-NULL
      # the crossed node, the last one of a conflict, is tried first
      for(v in unique(unlist(lapply(current,rev)))){
        for(shift in c(-70,70,-40,40,-110,110)){
          trial<-y
          trial[v]<-trial[v]+shift
          n<-length(semConflicts(x,trial,links,links,text,cex))
          if(n<best){ best<-n; move<-trial }
        }
      }
      if(is.null(move)) break
      y<-move
    }
  }

  center<-c(mean(range(x)),mean(range(y)))
  list(layout=cbind(x,y), limits=unname(c(center-side/2,center+side/2)),
       zoom=min(1,side/(1.1*max(diff(range(x)),diff(range(y))))))
}

catFit<-function(model,fitMeasures){
  # lavaan returns every measure when none is named
  if(!length(fitMeasures)) return(NULL)
  if("chisq" %in% fitMeasures) fitMeasures<-union(fitMeasures,c("df","pvalue"))
  fit<-lavaan::fitMeasures(model,fitMeasures)
  fit<-setNames(as.numeric(fit),names(fit))
  text<-NULL
  done<-c("cfi","rmsea")
  if("chisq" %in% names(fit)){
    text<-paste0("Chi2=",format(fit[["chisq"]],digits=4)," (",fit[["df"]]," df)",", pvalue=", format(fit[["pvalue"]],digits=2))
    done<-c(done,"chisq","df","pvalue")
  }
  if("cfi" %in% names(fit)) text<-c(text, paste0("CFI= ",format(fit[["cfi"]],digits=3)))
  if("rmsea" %in% names(fit)) text<-c(text, paste0("RMSEA= ",format(fit[["rmsea"]],digits=3)))
  for(m in setdiff(names(fit),done)) text<-c(text, paste0(toupper(m),"= ",format(fit[[m]],digits=3)))
  if(is.null(text)) return(NULL)
  paste0("<p>",paste(text,collapse=". "),".</p>")
}

