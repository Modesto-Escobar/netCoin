# surCoin is a wrapper to build a netCoin object from an original non-dichotomized data.frame. See below dichotomize()
## surCoin ----
surCoin<-function(data,variables=names(data), commonlabel=NULL, 
                  dichotomies=NULL, valueDicho=1, metric=NULL, exogenous=NULL,
                  weight=NULL, subsample=FALSE, pairwise=FALSE,
                  minimum=1, maximum=nrow(data), sort=FALSE, decreasing=TRUE,
                  frequency=FALSE, percentages=TRUE,
                  procedures="Haberman", criteria="Z", Bonferroni=FALSE,
                  support=-Inf, minL=-Inf, maxL=Inf,
                  directed=FALSE, diagonal=FALSE, sortL=NULL, decreasingL=TRUE,
                  igraph=FALSE, coin=FALSE, dir=NULL, hideIsolated=FALSE, ...)
{
  arguments <- list(...)
  if((criteria=="Z" | criteria=="hyp") & maxL==Inf) maxL=.5
  varOrder  <- variables # To order variables later before coin
  #Check methods. No necessary because edgeList call these routines.
  #procedures<-i.method(c_method(procedures))
  #criteria<-i.method(c_method(criteria))
  procedures<-union(procedures,unlist(arguments[c("lwidth","lweight","lcolor","ltext")]))
  
  #Metrics 
  if(!is.null(metric)) {
    variables<-setdiff(variables,metric)
    procedures<-intersect(union(procedures,"Z"),c("Pearson","Haberman","Z"))
    criteria<-intersect(union(criteria,"Z"),c("Pearson","Haberman","Z"))[1]
  }
  
  #Names  
  if(!("language" %in% names(arguments))) arguments$language <- "en"
  nodes <- arguments$nodes
  if (inherits(nodes,"tbl_df")) nodes<-as.data.frame(nodes)
  name <- arguments$name <- nameByLanguage(arguments$name,arguments$language,arguments$nodes)
  if (!("level" %in% names(arguments))) level<-.95 else level <-arguments$level
  
  #Data.frame  
  if (all(inherits(data,c("tbl_df","tbl","data.frame"),TRUE))) data<-as.data.frame(data) # convert haven objects
  if (inherits(weight,"character")) variables <- setdiff(variables,weight)
  
  #ignore constant dichotomies
  if(!is.null(dichotomies)){
    cons <- character()
    for(i in dichotomies){
      if(length(unique(data[,i]))==1){
        cons <- c(cons,i)
      }
    }
    dichotomies <- setdiff(dichotomies,cons)
    if(!length(dichotomies)){
      dichotomies <- NULL
    }
  }
  
  allvar<-union(union(metric,dichotomies),variables)
  
  if (!pairwise & inherits(weight,"character")) {
    if (!is.null(weight)) weight <- data[rowSums(is.na(data[,allvar]))<1,weight]
    data <- data[complete.cases(data[,allvar]),]
  }
  
  if(!is.null(weight)) {
    if(inherits(weight,"character")){
      weight<-data[,weight]
      data<-data[,allvar]
    }
    else{
      if(length(weight)!=dim(data)[1]) stop("Weights have not the correct dimensions")
      if (pairwise) data <- cbind(data[,allvar],weight)[,1:length(data[,allvar])]
      else data <- na.omit(cbind(data[,allvar],weight))[,1:length(data[,allvar])]
    }
  }
  else data<-data[,allvar]
  
  data[,variables]<-as_factor(data[,variables])
  arguments$scenarios <- sum(rowSums(!is.na(data))>0) # Number of scenarios
  
  #Size 
  if(!("size" %in% names(arguments)))
    if(percentages)
      arguments$size <- "%"
  
  #Dichotomies    
  if(!is.null(dichotomies)){
    dichos<-dicho(data, dichotomies, valueDicho, newlabel = FALSE)
    variables<-setdiff(variables,dichotomies)
  }
  
  #Dichotomize
  if (length(variables)>0){
    incidences<-dichotomize(data, variables, "", min=minimum, length=0, values=NULL, sparse=FALSE, add=FALSE, sort=sort, nas=NULL)
    if(!is.null(dichotomies)) incidences<-cbind(dichos,incidences)
  } 
  else if(exists("dichos")) incidences<-dichos
  
  #Nodes filter  
  if (!is.null(nodes)) {
    nonAmong  <-setdiff(as.character(nodes[[name]]),names(incidences))
    nodeList  <-setdiff(as.character(nodes[[name]]),nonAmong)
    incidences<-incidences[,nodeList, drop=FALSE]
    nonAmongM <- setdiff(metric, as.character(nodes[[name]]))
    metric    <- setdiff(metric,nonAmongM)
    if (length(metric)==0) metric <-NULL
    if (length(nonAmong)>0)
      warning(paste0(toString(nonAmong)," is/are not present in the data frame."))
    # nodes <- nodes[as.character(nodes[[name]]) %in% union(names(incidences),metric),]
  }
  
  #Nodes elaboration
  if (!exists("incidences") | ncol(incidences)<2) stop("There are no more than 1 qualitative category. Try netCorr.")
  if (all(is.na(incidences) | incidences==0 | incidences==1)) {
    incidences <- incidences[,names(incidences)[order(match(sub(":.*","",names(incidences)),varOrder))], drop=FALSE]
    C<-coin(incidences, minimum, maximum, sort, decreasing, weight=weight, subsample=subsample, pairwise = pairwise)
    if(coin) return(C)
    O<-asNodes(C,frequency,percentages,arguments$language)
    names(O)[1]<-name
    O$variable <- sub(":.*","",O[,name])
    if(!is.null(nodes)) {
      O<-merge(O,nodes[,setdiff(names(nodes),frequencyList),drop=FALSE],by.x=name,by.y=name,all.x=TRUE)
    }else {
      if (!is.null(commonlabel)) { # Preserve the prename (variable) of a node if specified in commonlabel
        arguments$label<-getByLanguage(labelList,arguments$language)
        provlabels<-as.character(O[[name]])
        O[[arguments$label]]<-ifelse(substr(O[[name]],1,regexpr('\\:',O[[name]])-1) %in% commonlabel,provlabels,substr(O[[name]],regexpr('\\:',O[[name]])+1,1000000L))
      }
    }
    
    #Links elaboration
    E<-edgeList(C, procedures, criteria, level, Bonferroni, minL, maxL, support, 
                directed, diagonal, sortL, decreasingL, pairwise)
    for(lattr in c("lwidth","lweight","lcolor","ltext"))
      if(!is.null(arguments[[lattr]])) arguments[[lattr]]<-i.method(c_method(arguments[[lattr]]))
    
    if(!is.null(arguments$layout)) {
      layout2 <- layout <- arguments$layout
      if (inherits(layout,"matrix") && is.null(metric)){
        if (!is.null(nodes)){
          if(nrow(layout)==nrow(nodes)){
            Oxy <- matrix(NA,nrow(O),2)
            rownames(Oxy) <- as.character(O[,name])
            rownames(layout) <- as.character(nodes[,name])
            layoutnames <- intersect(rownames(Oxy),rownames(layout))
            Oxy[layoutnames,] <- layout[layoutnames,]
            arguments$layout <- Oxy
          } else warning("layout must have a coordinate per node")
        } else warning("layout must be applied to the nodes variable")
      } else {
        if(is.character(layout) || is.list(layout)){
          arguments$layout <- layoutSpecial(layout, list(mc=function() layoutMCA(incidences),
                                                         pc=function() layoutPCA(C)))
        }
        else if(!is.null(metric)) arguments$layout<-NULL # There is metric information and not MCA or PCA
      }
    }
    
    if(!is.null(metric)) {
      #Metric nodes elaboration
      if(percentages) O$mean<-O$`%`/100
      O$min<-0
      O$max<-1
      means<-sapply(na.omit(data[,metric, drop=F]),mean)
      mins<-sapply(na.omit(data[,metric, drop=F]),min)
      maxs<-sapply(na.omit(data[,metric, drop=F]),max)
      P<-(means-mins)/(maxs-mins)*100
      O2<-data.frame(name=names(means),mean=means,min=mins,max=maxs,P=P,variable=names(means))
      colnames(O2)[1] <- name
      colnames(O2)[5] <- "%"
      if(!is.null(nodes)){
        O2 <- O2[as.character(O2[[name]]) %in% as.character(nodes[[name]]),] #nodes filter 
        for(col in as.character(O2[[name]]))
          O2[as.character(O2[[name]])==col,colnames(nodes)] <- nodes[as.character(nodes[[name]])==col,]
      }
      O<-rbind_all_columns(O,O2)
      
      #Metric links elaboration
      methods<-union(procedures,criteria)
      if (pairwise) R <- corrp(data[,metric, drop=F], cbind(incidences, data[,metric, drop=F]), weight=weight)
      else R <- corr(data[,metric, drop=F], cbind(incidences,data[,metric, drop=F]), weight=weight)      
      if (nrow(R)==1) row.names(R)<-metric
      allvar<-union(as.character(nodes[[name]]),c(names(incidences),metric))
      order1<-intersect(allvar,rownames(R))
      order2<-intersect(allvar,colnames(R))
      R<-R[order1,order2, drop=F]
      Pearson<-mats2edges(R)
      colnames(Pearson)[3]<-"Pearson"
      D<-as.data.frame(Pearson)
      if("Haberman" %in% methods){
        H<-R*sqrt(nrow(incidences))
        Haberman<-mats2edges(H)
        D<-cbind(D,Haberman[,3]); colnames(D)[length(D)]<-"Haberman"
      }
      if("Z" %in% methods) {
        t<-R/sqrt((1-pmin(1L,R))/(nrow(incidences)-2))
        Z <- mats2edges(1-pt(t,nrow(incidences)-2))
        D<-cbind(D,Z[,3]); colnames(D)[length(D)]<-"Z"
      }
      D<-D[,c("Source","Target",methods)]
      D<-D[D[criteria] > minL & D[criteria] < maxL,]
      colnames(D)<-sub("^Z$","p(Z)",colnames(D))
      if(is.null(E))E<-D
      else E<-rbind_all_columns(E,D)
      
      #Layout
      if (inherits(layout,"matrix")){
        if (!is.null(nodes)){
          if(nrow(layout2)==nrow(nodes)){
            Oxy <- matrix(NA,nrow(O),2)
            rownames(Oxy) <- as.character(O[,name])
            rownames(layout2) <- as.character(nodes[,name])
            layoutnames <- intersect(rownames(Oxy),rownames(layout2))
            Oxy[layoutnames,] <- layout2[layoutnames,]
            layout2 <- Oxy
          } else warning("layout must have a coordinate per node")
        } else warning("layout must be applied to the nodes variable")
        arguments$layout <- layout2
      }
    }
    if (!is.null(exogenous)) {
      exogenous2<-intersect(exogenous,c(metric,dichotomies))
      E$chaine<-ifelse(((substr(E$Source,1,regexpr("\\:",E$Source)-1) %in% exogenous) |
                          (E$Source %in% exogenous2))  &
                         ((substr(E$Target,1,regexpr("\\:",E$Target)-1) %in% exogenous) |
                            (E$Target %in% exogenous2)),"No","Yes")
      arguments$linkFilter<-paste(ifelse(is.null(arguments$linkFilter),"",paste(arguments$linkFilter,"&")),"chaine=='Yes'")
    }
    if("showArrows" %in% names(arguments$options) & exists("nodes")) E<-orderEdges(E,nodes[[name]])
    if(exists("ltext",arguments)) {
      if(toupper(arguments$ltext) == "Z") arguments$ltext <- "p(Z)"
      if(arguments$ltext =="Fisher") arguments$ltext <- "p(Fisher)"
    }
    
    if(!is.null(dir)){
      arguments$dir <- dir
    }
    arguments$nodes <- O
    arguments$links <- E
    if(isTRUE(hideIsolated)) arguments <- hideIsolatedNodes(arguments, name)
    xNx <- do.call(netCoin,arguments)
    if (igraph) {
      return(toIgraph(xNx))
    } else {
      return(xNx)
    }
  } else warning("Input is not a dichotomous matrix of incidences")
}

## surScat ----
# surScat is a wrapper to build a netCoin object from an original non-dichotomized data.frame and see frequencies.
surScat <- function(data, variables=names(data), active=variables, columns=NULL,
                     patterns=FALSE, vPatterns=variables, weight=NULL, seed=2020, maxN=2000, jitter=0,
                     type=c("mca", "pca", "famd"), xaxis=NULL, yaxis=NULL, scaleAxes=TRUE, nfactors=2, critFactors=0,
                     layouts=NULL, suffix=NULL, alignTo=NULL,
                     nclusters=2, clusterOn=c("factors", "variables"), scaleClusters=NULL, nstart=25,
                     clusterIndex=c("ch", "silhouette", "bic"), sortClusters=TRUE,
                     clusters=NULL, force_execution=FALSE, biplot=FALSE, ...) {
  statedvPatterns <- !missing(vPatterns) # kept, as vPatterns itself may be modified below
  if(statedvPatterns) patterns <- TRUE # stating vPatterns implies patterns=TRUE
  clusterOn <- match.arg(clusterOn)
  clusterIndex <- match.arg(tolower(clusterIndex), c("ch", "silhouette", "bic"))
  # when both plotted axes are observed variables rather than factorial ones, nclusters
  # defaults to 0: the plane is drawn with no k-means groups
  isVarAxis <- function(spec) !is.null(spec) && length(unlist(spec))>0 &&
    as.character(unlist(spec)[1]) %in% names(data)
  if(missing(nclusters) && isVarAxis(xaxis) && isVarAxis(yaxis)) nclusters <- 0
  # nclusters may hold "auto": the number of groups is then chosen by clusterIndex among the
  # numbers stated next to it (2 to 10 when none is), and the chosen solution is the main one.
  # Standing alone, "auto" keeps that solution only; next to a range, it keeps them all.
  autoK <- "auto" %in% nclusters
  ks <- suppressWarnings(as.numeric(setdiff(nclusters, "auto")))
  # nclusters=0 draws the plane alone, with no k-means groups: every case then takes the
  # same color, unless color states a variable to color them by
  noK <- length(ks)>0 && all(ks==0)
  if(any(ks==0, na.rm=TRUE) && (!noK || length(ks)>1 || autoK))
    stop("nclusters=0 asks for no groups at all, so it must stand alone")
  if(noK) ks <- numeric(0)
  else if(anyNA(ks) || any(ks<1 | ks!=round(ks)))
    stop("nclusters must hold positive whole numbers, optionally next to \"auto\", or be 0")
  keepAllK <- !autoK || length(ks)>0
  statedKs <- length(ks)>0
  # a single group is no clustering: it would add a constant group variable, which no statistic
  # of the page can use, so it never gets one. Stated alone, nclusters=1 makes no groups, as
  # nclusters=0 does. Next to "auto" the BIC can still weigh it (weighOne), to find out whether
  # the cases are better described by no groups at all; the other indexes are not defined for it
  weighOne <- FALSE
  if(any(ks==1)) {
    ks <- ks[ks!=1]
    weighOne <- autoK && clusterIndex=="bic"
    if(!autoK && !length(ks)) {
      noK <- TRUE
      warning("nclusters=1 makes no groups, as a single group is no clustering: the plane is drawn alone, as with nclusters=0", call.=FALSE)
    } else if(!weighOne)
      warning("nclusters: 1 group left out, as a single group is no clustering", call.=FALSE)
  }
  if(autoK && !statedKs) ks <- 2:10
  if(autoK && !any(ks>=2)) stop("nclusters=\"auto\" needs at least one number of groups above 1")
  if(!autoK && !noK && !length(ks)) stop("nclusters must state at least one number of groups")
  ks <- ks[!duplicated(ks, fromLast=TRUE)] # a number stated twice keeps its last place
  # planes and groups to be added by looking4clusters, checked before any computation
  l4cLay  <- l4cLayout(layouts)
  rotLay  <- rotationLayout(layouts) # rotations of the components of the main plane
  comMeth <- communityClusters(clusters) # community methods named among clusters
  l4cMeth <- l4cClusters(comMeth$rest)
  comMeth <- comMeth$codes
  if(!is.null(suffix) && (!is.character(suffix) || length(suffix)!=1 || !nzchar(suffix)))
    stop("suffix must be a single non-empty string")
  if(!is.null(suffix) && !length(l4cLay) && !length(rotLay))
    warning("suffix aligns the planes added by layouts, and none was asked for", call.=FALSE)
  if(!is.null(alignTo)) {
    if(length(alignTo)!=1 || is.na(alignTo) || !(is.character(alignTo) || is.numeric(alignTo)))
      stop("alignTo must be NULL, or the name or the index of one plane")
    if(is.null(suffix)) warning("alignTo sets the plane suffix aligns to, and no suffix was stated", call.=FALSE)
  }
  if(nfactors<1) stop("nfactors must be at least 1")
  if(length(nstart)!=1 || is.na(nstart) || nstart<1) stop("nstart must be at least 1")
  force(active); force(vPatterns) # both default to variables, which the axis variables extend below
  # a variable named twice (as in variables=c("a", "b", extra=c("a", "c"))) would be repeated in
  # the text of every node, and its names mean nothing here: each variable is kept once
  repeated <- unique(c(variables[duplicated(variables)], active[duplicated(active)],
                       vPatterns[duplicated(vPatterns)]))
  if(length(repeated))
    warning("variables named more than once are kept once: ", toString(repeated), call.=FALSE)
  variables <- unique(unname(variables))
  active    <- unique(unname(active))
  vPatterns <- unique(unname(vPatterns))
  # each plotted axis is either a factorial one (a number, or a name such as "F1" or "PC2") or an
  # observed variable of the data frame, optionally followed by a logical stating whether to
  # standardize that axis. c() coerces such a pair to character, which as.logical undoes
  axisSpec <- function(spec, default, argname) {
    out <- list(variable=NA_character_, factor=default, scale=NA)
    if(is.null(spec)) return(out)
    if(is.list(spec)) spec <- unlist(spec)
    if(length(spec)<1 || length(spec)>2)
      stop(paste0(argname," must be an axis, optionally followed by TRUE or FALSE"))
    if(length(spec)==2) {
      out$scale <- as.logical(spec[2])
      if(is.na(out$scale)) stop(paste0("the second element of ",argname," must be TRUE or FALSE"))
    }
    a <- as.character(spec[1])
    if(a %in% names(data)) { # a column of the data frame prevails over the "F1"/"PC1" reading
      out$variable <- a
      return(out)
    }
    n <- suppressWarnings(as.integer(sub("^(F|PC|DIM)","",toupper(a))))
    if(is.na(n) || n<1)
      stop(paste0(argname," must be a factorial axis (1, \"F1\", \"PC2\"...) or a variable of the data frame"))
    out$factor <- n
    out
  }
  xAxis <- axisSpec(xaxis, 1, "xaxis")
  yAxis <- axisSpec(yaxis, 2, "yaxis")
  fAxes <- c(if(is.na(xAxis$variable)) xAxis$factor, if(is.na(yAxis$variable)) yAxis$factor)
  nExtract <- max(nfactors, 2, fAxes) # the plotted factorial axes must be extracted too
  if(clusterOn=="variables" && (!missing(nfactors) || !missing(critFactors)))
    warning("nfactors and critFactors are ignored when clusterOn=\"variables\"")
  if(!is.null(seed)) {
    if(exists(".Random.seed", envir = globalenv())) {
      oldseed <- get(".Random.seed", envir = globalenv())
      on.exit(assign(".Random.seed", oldseed, envir = globalenv()), add = TRUE)
    } else {
      on.exit(rm(".Random.seed", envir = globalenv()), add = TRUE)
    }
    set.seed(seed)
  }
  autoType <- missing(type)
  type <- match.arg(type)
  if(autoType && all(sapply(data[,active, drop=FALSE], is.numeric))) type <- "pca"
  if(inherits(weight,"character")) {
    if(!(weight %in% names(data))) stop("weight column not found in data")
    variables <- setdiff(variables, weight)
    active <- setdiff(active, weight)
    vPatterns <- setdiff(vPatterns, weight)
    weight <- data[[weight]]
  }
  if(!is.null(weight) && length(weight)!=nrow(data)) stop("Weights have not the correct dimensions")
  if(!all(vPatterns %in% variables)) stop("vPatterns must be a subset of variables")
  # with active variables of one kind only, the analysis of mixed data is the pca or the mca
  # itself, which are run as such (see surScatFamd.R)
  if(type=="famd") {
    numActive <- vapply(data[, active, drop=FALSE], is.numeric, NA)
    if(all(numActive)) type <- "pca" else if(!any(numActive)) type <- "mca"
  }
  # a variable plotted on an axis takes part in the analysis as an illustrative one, so that it
  # goes through the complete-cases filter below and stays aligned with the factorial coordinates
  variables <- union(variables, na.omit(c(xAxis$variable, yAxis$variable)))
  # the variables of the biplot: none, the active ones, or those named
  biVars <- if(is.null(biplot) || isFALSE(biplot)) character(0)
            else if(isTRUE(biplot)) active
            else if(is.character(biplot)) unique(unname(biplot))
            else stop("biplot must be TRUE, FALSE or the names of variables")
  if(!all(biVars %in% variables))
    stop("biplot names variables which are not among variables: ",
         toString(setdiff(biVars, variables)))
  keep <- complete.cases(data[,variables, drop=FALSE])
  if(!is.null(weight)) keep <- keep & !is.na(weight)
  # Only the cases complete over every variable are analysed, and variables defaults to every
  # column: on a survey whose filtered questions leave many of them empty, hardly a case is
  # left, and the analysis would fail further on with an error that says nothing of the cause.
  # The variables missing the most are named, so that the reader knows which ones to drop.
  if(sum(keep) < nrow(data)/2) {
    nas <- vapply(data[, variables, drop=FALSE], function(x) sum(is.na(x)), 0)
    nas <- sort(nas[nas > 0], decreasing=TRUE)
    worst <- paste0(names(nas)[seq_len(min(5, length(nas)))], " (", nas[seq_len(min(5, length(nas)))], ")",
                    collapse=", ")
    what <- paste0(" over the ", length(variables), " variables",
                   if(!is.null(weight) && any(is.na(weight))) " and the weight" else "",
                   "; those with most missing values: ", worst,
                   if(length(nas) > 5) paste0(" and ", length(nas)-5, " more") else "",
                   ". State variables to keep only those the analysis needs.")
    if(sum(keep) < 2)
      stop(if(sum(keep)) "only one case is" else "no case is", " complete", what, call.=FALSE)
    warning("only ", sum(keep), " of ", nrow(data), " cases are complete", what, call.=FALSE)
  }
  if(!is.null(weight)) weight <- weight[keep]
  # weight is case by case only until the patterns are collapsed, where it becomes the sum
  # of each pattern, so it is kept aside here, already down to the cases of the analysis and
  # thus aligned with the case-to-pattern map. addAxes averages further coordinates with it,
  # so that a plane it adds is collapsed just as the one drawn here.
  caseWeight <- weight
  D <- data[keep, variables, drop=FALSE]
  if(type=="mca") {
    B <- as.data.frame(droplevels(as_factor(D)))
    b <- B[,active, drop=FALSE]
    m <- as.matrix(dichotomize(b,variables=names(b), sort=F, add=F, nas=NULL))
    if(nExtract > ncol(m)-1)
      stop(paste0("only ",ncol(m)-1," factors can be extracted from ",ncol(m)," categories"))
    ff <- layoutMca(m, nfactors=nExtract, rows=T, weight=weight)
    vm <- m # dichotomized active variables, for clustering on clusterOn="variables"
    l4cData <- m # and for looking4clusters, as they are
  }
  else if(type=="famd") { # active variables of both kinds
    B <- as.data.frame(D) # a tibble would not take the row names set further on
    quanti <- active[vapply(D[, active, drop=FALSE], is.numeric, NA)]
    others <- setdiff(variables, quanti)
    B[, others] <- as.data.frame(droplevels(as_factor(B[,others, drop=FALSE])))
    B[, quanti] <- as.data.frame(lapply(B[,quanti, drop=FALSE], as.numeric))
    for(v in setdiff(active, quanti)) B[[v]] <- droplevels(as.factor(B[[v]]))
    b <- B[, active, drop=FALSE]
    fd <- famdData(b, weight)
    if(nExtract > fd$dims)
      stop(paste0("only ",fd$dims," factors can be extracted from these active variables"))
    ff <- layoutFamd(fd$coded, nExtract, fd$dims, weight)
    rownames(ff) <- rownames(b)
    vm <- fd$grouped # for clustering on clusterOn="variables"
    l4cData <- fd$raw # and for looking4clusters
  }
  else {
    if(length(active)<2) {
      if(autoType) stop("Only one quantitative active variable was found, so type=\"pca\" was chosen automatically. Include at least one more active variable, or set type=\"mca\" explicitly.")
      else stop("type=\"pca\" requires at least two active variables")
    }
    B <- D
    b <- as.data.frame(lapply(B[,active, drop=FALSE], as.numeric))
    factors <- setdiff(variables, active)
    B[, factors] <- as.data.frame(droplevels(as_factor(B[,factors, drop=FALSE])))
    B[, active]  <- b
    l4cData <- as.matrix(b) # the active variables unstandardized, for looking4clusters
    if(nExtract > ncol(b))
      stop(paste0("only ",ncol(b)," factors can be extracted from ",ncol(b)," active variables"))
    if(is.null(weight)) {
      m  <- prcomp(b, center = TRUE, scale. = TRUE)
      ff <- m$x[,1:nExtract, drop=FALSE]
      attr(ff,"eigenvalues") <- m$sdev^2 # full spectrum, for factor-selection criteria
      vm <- scale(as.matrix(b)) # standardized active variables, for clustering on clusterOn="variables"
    } else { # weighted PCA: weighted standardization and eigenvectors of the weighted correlation matrix
      w <- weight/sum(weight)
      ctr <- sweep(as.matrix(b), 2, colSums(as.matrix(b)*w))
      std <- sweep(ctr, 2, sqrt(colSums(ctr^2*w)), "/")
      eigres <- eigen(corr(b, weight=weight), symmetric=TRUE)
      ff <- (std %*% eigres$vectors)[,1:nExtract, drop=FALSE]
      colnames(ff) <- paste0("PC",1:nExtract) # the matrix product drops them
      attr(ff,"eigenvalues") <- eigres$values # full spectrum, for factor-selection criteria
      vm <- std
    }
  }
  # the latent model suits the type of analysis, which is only known now: LPA on the
  # quantitative active variables, LCA on the qualitative ones, both as they come
  latentM <- latentClusters(l4cMeth, type)
  l4cMeth <- intersect(l4cMeth, l4cMethods)
  if(noK && (length(l4cMeth) || length(latentM))) { # they take their numbers of groups from nclusters
    warning("clusters left out: nclusters states no number of groups to make", call.=FALSE)
    l4cMeth <- character(0)
    latentM <- character(0)
  }
  latentData <- b
  latentFound <- NULL
  # factors used for clustering: those among the first nfactors whose eigenvalue exceeds
  # critFactors times the mean eigenvalue of the full spectrum (generalizes Kaiser's rule to MCA)
  eig <- attr(ff, "eigenvalues")
  nUse <- max(1L, sum(eig[seq_len(nfactors)] > critFactors*mean(eig)))
  fm <- ff[, seq_len(nUse), drop=FALSE]
  # layoutMca takes masses which add up to the number of variables, not to 1, so its
  # eigenvalues are the right ones but its coordinates come out divided by the square root of
  # that number. It is put back, so that the variance of a factor is its eigenvalue, but only
  # once the clustering space is taken: k-means cannot tell one scale from another, whereas on
  # cases piled up on a few patterns the mere rounding of a rescaling can change its groups
  if(type=="mca") ff <- ff*sqrt(ncol(b))
  # the scattergram itself is always two-dimensional, but each of its axes is either a factorial
  # one or an observed variable, taken from D so that it keeps its own values (the copy held in B
  # may have been turned into a factor for the node table)
  axisValues <- function(ax) {
    if(is.na(ax$variable)) return(ff[, ax$factor])
    v <- D[[ax$variable]]
    if(is.ordered(v)) return(as.numeric(v)) # the level order is the order of the axis
    if(is.factor(v)) stop(paste0(ax$variable," is a nominal variable, so placing it on an axis would impose an arbitrary order. Turn it into an ordered factor or into a numeric variable."))
    v <- unclass(v) # labelled vectors keep their underlying codes
    if(!is.numeric(v)) stop(paste0(ax$variable," must be numeric or an ordered factor to be plotted on an axis"))
    as.numeric(v)
  }
  axisName <- function(ax) if(is.na(ax$variable)) colnames(ff)[ax$factor] else ax$variable
  # how each axis is named to the reader, in its labels and in the description of each case
  axisTitle <- function(ax) {
    if(is.na(ax$variable)) return(paste0(if(type=="pca") "PC" else "F", ax$factor))
    lab <- attr(data[[ax$variable]], "label")
    if(is.null(lab)) ax$variable else as.character(lab)
  }
  obs <- list(axisValues(xAxis), axisValues(yAxis)) # kept unstandardized, to describe each case
  cc <- cbind(obs[[1]], obs[[2]])
  colnames(cc) <- make.unique(c(axisName(xAxis), axisName(yAxis)))
  rownames(cc) <- rownames(ff)
  # percentage of variance (pca) or of inertia (mca) accounted for by each factor, to label the axes.
  # Raw MCA inertia percentages are heavily pessimistic, so Benzecri's adjustment is applied: factors
  # below the 1/Q threshold are taken as noise and contribute 0%. It is skipped when the second
  # factor itself falls below the threshold, which would label the second axis as 0%
  pctvar <- eig/sum(eig)*100
  if(type=="mca" && length(active)>1) {
    Q   <- length(active)
    adj <- ifelse(eig > 1/Q, (Q/(Q-1))^2*(eig-1/Q)^2, 0)
    if(isTRUE(adj[2]>0)) pctvar <- adj/sum(adj)*100
  }
  # express a plotted axis in standard-deviation units (mean 0, sd 1). On a factorial axis this is
  # equivalent to dividing by sqrt(eigenvalue), since MCA and PCA coordinates already have mean 0.
  # Factorial axes follow scaleAxes, whereas observed variables keep their own units unless the
  # second element of xaxis/yaxis states otherwise
  for(j in 1:2) {
    ax <- if(j==1) xAxis else yAxis
    sc <- if(!is.na(ax$scale)) ax$scale else is.na(ax$variable) && scaleAxes
    if(sc && stats::sd(cc[,j])>0) cc[,j] <- (cc[,j]-mean(cc[,j]))/stats::sd(cc[,j])
  }
  # the biplot is read off the cases as plotted, before they are collapsed, sampled or jittered
  biData <- if(length(biVars)) biplotData(B, biVars, active, type, caseWeight)
  mainVectors <- if(!is.null(biData)) planeVectors(cc, biData)
  # and how those variables, the active ones in any case, relate to every factor extracted
  loadData <- biplotData(B, union(active, biVars), active, type)
  loadings <- factorLoadings(ff, loadData, eig, pctvar, type, caseWeight)
  cm <- if(clusterOn=="variables") vm else fm
  # k-means weighs every column by its own spread, so a dominant first factor would cut the
  # groups along it alone and they would read as bands on a plot whose axes are standardized.
  # Standardizing the clustering space gives each axis the same say, as the picture does.
  # Dichotomized indicators, alone (mca) or next to quantitative variables (famd), are the
  # exception: standardizing them turns a "yes" in a category held by a proportion p into
  # sqrt((1-p)/p) units, so the rare ones would take over the distances and the groups would
  # single out the few cases holding them. Left raw, the squared distance between two cases on
  # qualitative variables is the number of categories they differ in.
  if(is.null(scaleClusters))
    scaleClusters <- !(clusterOn=="variables" && type!="pca")
  if(scaleClusters) {
    sdv <- apply(cm, 2, stats::sd)
    sdv[sdv==0 | is.na(sdv)] <- 1 # a constant column carries no information: leave it be
    cm <- sweep(sweep(cm, 2, colMeans(cm)), 2, sdv, "/")
  }
  arguments <- list(...)
  # the page is written at the very end: netCoin would write it before the biplot, the
  # centroids and the added planes are in the object
  dir <- arguments[["dir"]]
  arguments[["dir"]] <- NULL
  statedLabels <- !is.null(arguments$axesLabels)
  # k-means always clusters case by case (never on already-collapsed patterns), so that a
  # pattern collapsed on a subset of variables (vPatterns) can still span several groups
  groupsWord <- getByLanguage(groupsList, arguments$language)
  groupWord  <- getByLanguage(groupList,  arguments$language)
  gCols <- character(0) # names of the k-means group columns: concatenated, not averaged/moded, when collapsing patterns
  if(autoK) { # k-means cannot make more groups than there are distinct cases
    nDistinct <- nrow(unique(round(cm, 8))) # cases of one pattern differ by rounding errors only
    if(statedKs && any(ks>=nDistinct))
      warning("nclusters: ", toString(ks[ks>=nDistinct]), " groups left out, as there are only ",
              nDistinct, " distinct cases to cluster", call.=FALSE)
    ks <- ks[ks<nDistinct]
    if(!any(ks>=2)) stop("there are too few distinct cases to choose a number of groups")
  }
  # k-means only reaches a local optimum, the one its random start leads to, so it is run
  # nstart times over and the best of those runs is kept
  fits <- lapply(ks, function(i) stats::kmeans(cm, centers=i, nstart=nstart))
  kIndex <- NULL
  kAll <- ks # the numbers of groups the index weighs: those of the solutions, and 1 for the BIC when stated
  if(autoK && clusterIndex=="bic" && type=="famd") {
    warning("clusterIndex=\"bic\" rests on a latent model, and none takes quantitative and ",
            "qualitative variables together: Calinski-Harabasz is used instead", call.=FALSE)
    clusterIndex <- "ch"
  }
  if(autoK && clusterIndex=="bic") {
    # the BIC is that of the latent model suiting the type of analysis, which then settles the
    # number of groups of every method; without its package, Calinski-Harabasz stands in for
    # it, as the index of k-means closest to it (both rest on the within-group variance)
    bicModel <- latentModel(type)
    if(requireNamespace(latentPackage[[bicModel]], quietly=TRUE)) {
      if(weighOne) kAll <- c(1, ks)
      latentFound <- latentRun(latentData, bicModel, kAll, seed=seed)
      if(all(is.na(latentFound$bic))) {
        warning("the BIC of ", bicModel, " could not be computed for any number of groups: ",
                "Calinski-Harabasz is used instead", call.=FALSE)
        clusterIndex <- "ch"
        kAll <- ks
      }
    } else {
      warning("clusterIndex=\"bic\" needs '", latentPackage[[bicModel]], "' to estimate ", bicModel,
              ": Calinski-Harabasz is used instead", call.=FALSE)
      clusterIndex <- "ch"
    }
  }
  if(autoK) {
    # The groups are judged on every active variable, whatever space k-means clustered on:
    # standardized for pca, the 0/1 indicators of their categories for mca (where the squared
    # distance between two cases is the number of categories they differ in), both for famd.
    # On the few factors k-means takes by default, a plane holding no clear-cut groups can be cut ever
    # finer for an ever better index, which ends up choosing the largest number of groups
    # weighed; judged on the whole of the active variables, a cut that only splits the plane
    # gains nothing. The BIC of the latent models rests on the active variables as well.
    em <- as.matrix(vm)
    em[!is.finite(em)] <- 0 # a constant variable, which standardizing turns into NaN
    n <- nrow(em)
    if(clusterIndex=="silhouette") {
      if(!requireNamespace("cluster", quietly=TRUE))
        stop("Install 'cluster' to choose the number of groups by clusterIndex=\"silhouette\".")
      # the silhouette needs every distance between cases, so beyond silN cases it is
      # computed on a random sample of them, the same one for every number of groups
      silN <- 2000
      s <- if(n>silN) sort(sample.int(n, silN)) else seq_len(n)
      d <- stats::dist(em[s, , drop=FALSE])
    }
    totSS <- sum(sweep(em, 2, colMeans(em))^2)
    withinSS <- function(cl) # the squared distances of the cases to the centre of their group
      sum(vapply(split(seq_len(n), cl), function(i)
        sum(sweep(em[i, , drop=FALSE], 2, colMeans(em[i, , drop=FALSE]))^2), numeric(1)))
    if(clusterIndex=="bic") { # the lower the better, and defined for a single group as well
      val <- unname(latentFound$bic) # over kAll, which holds 1 first when it is weighed
      bestAll <- which.min(val)
      oneWins <- length(kAll)>length(ks) && length(bestAll) && bestAll==1
      # when no groups at all suit the cases best, no solution is the main one: NA
      best <- if(oneWins) NA_integer_ else bestAll-(length(kAll)-length(ks))
    } else {
      val <- vapply(seq_along(ks), function(j) {
        k <- ks[j]
        G <- fits[[j]]
        if(k<2) return(NA_real_) # neither index is defined for a single group
        if(clusterIndex=="ch") { # Calinski-Harabasz: between- over within-group variance, per df
          W <- withinSS(G$cluster)
          ((totSS-W)/(k-1))/(W/(n-k))
        } else {
          cs <- cluster::silhouette(G$cluster[s], d)
          if(!is.matrix(cs)) NA_real_ else mean(cs[, "sil_width"])
        }
      }, numeric(1))
      best <- bestAll <- which.max(val)
      oneWins <- FALSE
    }
    if(!length(best)) stop("clusterIndex could not be computed for any number of groups")
    kIndex <- data.frame(k=kAll, value=val, optimal=seq_along(kAll)==bestAll)
    names(kIndex)[2] <- clusterIndex
    indexName <- switch(clusterIndex, ch="Calinski-Harabasz", silhouette="silhouette",
                        bic=paste0("BIC of ", bicModel))
    attr(kIndex, "index") <- indexName
    if(oneWins) message("nclusters=\"auto\": 1 group (no clustering), by ", indexName,
                        "; every case takes the same color")
    else message("nclusters=\"auto\": ", ks[best], " groups, by ", indexName)
    # the group variables keep the order the numbers were stated in; the chosen solution is the
    # one that colors the graph (none, when one group suits best), wherever it stands
    jOrder <- if(keepAllK) seq_along(ks) else best
  } else jOrder <- seq_along(ks)
  ksUsed <- ks[jOrder]
  gMain <- NULL # the group variable coloring the graph
  for(j in jOrder) {
    i  <- ks[j]
    cl <- fits[[j]]$cluster
    if(sortClusters) { # k-means numbers its clusters by chance, which makes the order of the
      cf <- factor(cl, levels=seq_len(i)) # ordered factor below arbitrary: renumber them by their
      mu <- if(is.null(weight)) tapply(cc[,1], cf, mean) # (weighted) mean on the horizontal axis
            else tapply(seq_along(cl), cf, function(k) weighted.mean(cc[k,1], weight[k])) # as drawn,
      cl <- match(cl, order(mu)) # which is the first factor unless xaxis states an observed variable
    }
    g <- paste0(groupsWord,"(",sprintf(paste0("%0",nchar(max(ksUsed)),"d"),i),")")
    labels <- paste0(groupWord,": ",sprintf(paste0("%0",nchar(i),"d"),seq_len(i)))
    B[[g]] <- factor(labels[cl], levels=labels, ordered=TRUE)
    gCols <- c(gCols, g)
    if(!autoK || j %in% best) gMain <- g # without "auto", the last one is the main solution
  }
  idx <- NULL # will hold case-to-pattern mapping if patterns=TRUE
  shares <- NULL # and the cases of every group in every pattern
  caseGroups <- NULL # and the group of every case, which the patterns no longer tell
  if(patterns) { # collapse cases sharing a vPatterns response pattern into a single node
    key <- do.call(paste, c(D[, vPatterns, drop=FALSE], sep="\r"))
    idx <- match(key, key[!duplicated(key)]) # 1..N group id, in order of first appearance
    groups <- split(seq_along(idx), idx)
    wmean <- function(x, w) if(is.null(w)) mean(x) else sum(x*w)/sum(w)
    wmode <- function(x, w) { # most (weight-)frequent value; ties broken by first appearance
      x <- as.character(x); ux <- unique(x)
      if(is.null(w)) w <- rep(1, length(x))
      ux[which.max(tapply(w, match(x, ux), sum))]
    }
    # the (weighted) cases of every k-means group in every pattern, for the centroids of the
    # groups, which a pattern spanning several of them takes part in with the cases of each
    shares <- lapply(setNames(gCols, gCols), function(v) clusterShares(idx, length(groups), B[[v]], weight))
    caseGroups <- lapply(setNames(gCols, gCols), function(v) B[[v]])
    newB <- B[!duplicated(idx), , drop=FALSE] # one row per pattern; overwritten below except for vPatterns
    for(v in setdiff(names(B), vPatterns)) {
      if(v %in% gCols) { # a collapsed pattern can span several k-means groups: keep all of them
        # order groups by their modal (most frequent) category within each pattern
        orderedGroups <- vapply(groups, function(i) {
          # count frequency of each group within this pattern; as characters, since the
          # table of a factor would also list, with no case, the groups the pattern lacks
          gvals <- as.character(B[[v]][i])
          freq <- table(gvals)
          # order by frequency (descending), ties broken alphabetically
          ordered_unique <- names(freq)[order(-freq, names(freq))]
          paste(as.character(ordered_unique), collapse="|")
        }, character(1))
        # kept as a factor, whose levels are the groups first, in order, and the combinations
        # a pattern holds after them: the page numbers the mark of each centroid by the place
        # of its group among the levels, which a plain character column would not give it
        newB[[v]] <- patternGroups(orderedGroups, levels(B[[v]]))
      }
      else if(is.numeric(data[[v]]))
        newB[[v]] <- vapply(groups, function(i) wmean(D[[v]][i], weight[i]), numeric(1))
      else { # nominal variable: show all categories ordered by frequency
        newB[[v]] <- vapply(groups, function(i) {
          catvals <- as.character(B[[v]][i]) # only the categories the pattern holds
          if(is.null(weight)) {
            freq <- table(catvals)
          } else {
            w <- weight[i]
            freq <- tapply(w, catvals, sum)
          }
          # order by frequency (descending), ties broken alphabetically
          ordered_cats <- names(freq)[order(-freq, names(freq))]
          paste(as.character(ordered_cats), collapse="|")
        }, character(1))
      }
    }
    B <- newB
    ccnames <- colnames(cc)
    cc <- apply(cc, 2, function(col) vapply(groups, function(i) wmean(col[i], weight[i]), numeric(1)))
    colnames(cc) <- ccnames
    weight <- vapply(groups, function(i) if(is.null(weight)) length(i) else sum(weight[i]), numeric(1))
    rownames(B) <- sprintf(paste0("%0",nchar(nrow(B)),"d"),seq_len(nrow(B)))
  }
  if(patterns) {
    vars <- vPatterns
    nName <- make.unique(c(names(B),"n"))[ncol(B)+1]
    B[[nName]] <- weight
    if(is.null(arguments$size)) arguments$size <- nName
    txt <- rep("", nrow(B)) # HTML profile of each pattern: variable values plus number of cases
    for(v in vars) txt <- paste0(txt, "<b>", v, "</b>: ", as.character(B[[v]]), "<br/>")
    txt <- paste0(txt, "<b>", getByLanguage(casesList, arguments$language), "</b>: ", round(B[[nName]]))
    tName <- make.unique(c(names(B),"ntext"))[ncol(B)+1]
    B[[tName]] <- txt
    if(is.null(arguments$ntext)) arguments$ntext <- tName
  }
  arguments$name <- nameByLanguage(NULL,arguments$language,NULL)
  if(is.character(rownames(B)))  B[[arguments$name]] <- rownames(B)
  else B[[arguments$name]] <- sprintf(paste0("%0",nchar(nrow(B)),"d"),as.numeric(rownames(B)))
  # column order of the node table: the vPatterns block (only when vPatterns has been stated,
  # as it defaults to every variable), the count of each pattern, the active variables, the
  # remaining ones, the k-means groups, and finally ntext and the name column, after which
  # netCoin appends the fx/fy coordinates
  vPat   <- if(statedvPatterns) vPatterns else character(0)
  blocks <- list("_vpattern"  = vPat,
                 "_actives"   = active,
                 "_others"    = setdiff(variables, c(vPat, active)),
                 "_nclusters" = gCols)
  nCol <- if(patterns) nName else character(0) # follows the vPatterns block, or the active
  ord  <- c(vPat, if(statedvPatterns) nCol,    # variables when that block is empty
            active, if(!statedvPatterns) nCol,
            blocks[["_others"]], gCols, if(patterns) tName,
            arguments$name) # each column is kept at its first position
  if(!is.null(columns)) { # stated columns go first, blocks being expanded where they are named
    columns <- unlist(lapply(columns, function(x)
      if(tolower(x) %in% names(blocks)) blocks[[tolower(x)]] else x), use.names=FALSE)
    unknown <- setdiff(columns, names(B))
    if(length(unknown)>0)
      warning(paste0(toString(unknown)," is/are not a column of the node data frame."))
    ord <- c(columns, ord)
  }
  B <- B[, unique(c(intersect(ord, names(B)), setdiff(names(B), ord))), drop=FALSE]
  # A scattergram of too many nodes is capped by drawing a random subset of them. The subset
  # is kept sorted, so that the nodes drawn stay in the order they had, and is recorded so
  # that a caller can rebuild its own data out of the node table.
  nAll <- nrow(B)
  kept <- NULL
  if(nAll>maxN) {
    kept <- sort(sample.int(nAll, maxN))
    B  <- B[kept, , drop=FALSE]
    cc <- cc[kept, , drop=FALSE]
    if(!is.null(shares)) shares <- lapply(shares, function(sh) sh[kept, , drop=FALSE])
  }
  if(isTRUE(jitter)) jitter <- .02
  if(jitter>0) # visual spread only: clusters were computed on the exact coordinates
    cc <- cc + sweep(matrix(stats::runif(2*nrow(cc),-.5,.5), ncol=2), 2,
                     jitter*apply(cc, 2, function(z) diff(range(z))), "*")
  arguments$nodes <- B
  arguments$layout <- cc
  # the main k-means solution colors the cases, unless color states a variable to color them by
  if(is.null(arguments$color) && length(gCols)) arguments$color <- gMain
  arguments$frequencies <- TRUE
  arguments$showAxes <- TRUE
  if(is.null(arguments$axesLabels)) # a factorial axis is labelled with its percentage of
    arguments$axesLabels <- vapply(list(xAxis,yAxis), function(ax) # variance or inertia, an
      if(is.na(ax$variable))                                       # observed one with its label
        sprintf("%s (%.1f%%)", axisTitle(ax), pctvar[ax$factor])
      else axisTitle(ax), character(1))
  arguments$showCoordinates <- TRUE
  arguments$statistics <- TRUE
  arguments$degreeFilter <- NULL
  if(is.null(arguments$label)) arguments$label <- ""
  if(is.null(arguments$controls)) arguments$controls <- c(1,2,4)
  xnc <- do.call(netCoin, arguments)
  if(!patterns && is.null(arguments$ntext)){
    xnc[['options']][['nodeTextDynamic']] <- "scat"
  }
  # The plane of the first two factors is the factorial analysis itself, and is named after it
  # ("PCA", "MCA", "FAMD"); any other pair keeps the name of its two axes, as in "F1-F3"
  if(is.na(xAxis$variable) && is.na(yAxis$variable) && xAxis$factor==1 && yAxis$factor==2)
    attr(xnc, "planeName") <- toupper(type)
  # Store case-to-pattern mapping if patterns were collapsed, for later use by addClusters.
  # A sample of the patterns is no longer described by that mapping, so it is dropped when
  # maxN has drawn one: addClusters and addAxes then report the mismatch instead of guessing
  # which cases the nodes stand for.
  if(!is.null(idx) && is.null(kept)) {
    attr(xnc, "caseToPattern") <- idx
    # the weights that collapsed the patterns, so that addAxes can collapse the same way
    if(!is.null(caseWeight)) attr(xnc, "caseWeight") <- caseWeight
  } else if(!is.null(weight)) {
    # Without that mapping (nodes which are cases, or a sample of the nodes) what every node
    # drawn weighs is recorded as it is: the weight of its case, or the (weighted) cases of its
    # pattern. An unweighted scattergram of cases needs none, as every node counts once
    attr(xnc, "nodeWeight") <- as.numeric(if(is.null(kept)) weight else weight[kept])
  }
  # Which rows of data were analysed, so that addCommunities compares the same cases, and their
  # active variables and weights, so that it needs not be given them again
  attr(xnc, "usedCases") <- unname(keep)
  attr(xnc, "communityData") <- list(data=b, type=type, weight=caseWeight)
  # Which nodes were drawn out of how many, so that the mismatch can be explained, and so
  # that the caller can pull the sampled data out of the object to work on it
  if(!is.null(kept)) {
    attr(xnc, "sampledNodes") <- kept
    attr(xnc, "sampledFrom")  <- nAll
  }
  # The variables on the plane just drawn, under the name currentLayouts gives it, and the
  # cases they come from, so that addAxes can place them on the planes it adds
  if(!is.null(biData)) {
    xnc$vectors <- netCoinVectors(setNames(list(mainVectors), names(currentLayouts(xnc))[1]))
    attr(xnc, "biplotData") <- biData
  }
  # Record which columns hold clusterizations, so that replaceClusters knows what to
  # remove without having to guess it from the column names
  if(length(gCols)) {
    attr(xnc, "clusterColumns") <- gCols
    if(!is.null(shares)) attr(xnc, "clusterShares") <- shares
    # the group of every case, along with the case-to-pattern map it goes with
    if(length(caseGroups) && is.null(kept)) attr(xnc, "caseGroups") <- caseGroups
    # The centroid of every k-means group, on the plane just drawn, kept under the same
    # name currentLayouts gives that plane so that addAxes and addClusters can extend it.
    xnc$clusters <- currentClusters(xnc)
    # and the mean of every group on every numeric variable, for a variable placed on an axis
    xnc$clusterMeans <- currentClusterMeans(xnc)
  }
  # The planes and groups of looking4clusters are added last, so that asking for them leaves
  # everything above as it was, the sample drawn by maxN and the jitter included
  # and so are the classes of the latent model, which travel the same way
  if(length(l4cLay) || length(rotLay) || length(l4cMeth) || length(latentM)) {
    found <- if(length(l4cLay) || length(l4cMeth))
               l4cRun(l4cData, l4cLay, l4cMeth, ksUsed, seed=seed, force_execution=force_execution)
             else list(axes=list(), clusters=list())
    # the rotated planes come first among those added, as they are of the very components
    rotated <- rotationAxes(ff, vm, eig, caseWeight, nfactors, rotLay, type,
                            quiet=any(tolower(layouts) == "all"),
                            asked=if(is.character(layouts)) rotationName(layouts))
    loadings <- rotatedLoadings(loadings, attr(rotated, "solutions"), loadData, caseWeight)
    found$axes <- c(rotated, found$axes)
    if(length(latentM)) {
      # the BIC of nclusters="auto" has estimated it already, for every number of groups weighed
      if(is.null(latentFound) || clusterIndex!="bic")
        latentFound <- latentRun(latentData, latentM, ksUsed, seed=seed)
      lc <- latentFound$clusters[intersect(as.character(ksUsed), names(latentFound$clusters))]
      if(length(lc)) { # named as surScat names its own columns, as in "LPA(3)"
        names(lc) <- paste0(latentM, "(", sprintf(paste0("%0", nchar(max(ksUsed)), "d"),
                                                  as.integer(names(lc))), ")")
        found$clusters <- c(found$clusters, lc)
      }
    }
    xnc <- addL4C(xnc, found, idx=idx, kept=kept, caseWeight=caseWeight, sort=sortClusters,
                  suffix=suffix, alignTo=alignTo, axesLabels=if(statedLabels) NA)
  }
  # the communities are those addCommunities would add to the scattergram just built
  if(length(comMeth)) xnc <- surScatCommunitiesAdd(xnc, comMeth, seed=seed, sort=sortClusters)
  attr(xnc, "loadings") <- loadings # read by scatTables
  # the index behind nclusters="auto", for every number of groups it weighed
  if(!is.null(kIndex)) attr(xnc, "clusterIndex") <- kIndex
  if(!is.null(dir)) rD3plot:::netCreate(xnc, dir)
  return(xnc)
}

corr <- function (a, b = a, weight = NULL )
{
  if (is.null(weight)) weight= rep(1/nrow(a), nrow(a))
  s<-complete.cases(cbind(a,b,weight))
  a<-as.matrix(a[s,]);b<-as.matrix(b[s,])
  # normalize weights
  weight <- weight[s] / sum(weight[s])
  
  # center matrices
  a <- sweep(a, 2, apply((a * weight),2,sum))
  b <- sweep(b, 2, apply((b * weight),2,sum))
  
  # compute weighted correlatio
  t(a*weight) %*% b / sqrt(apply((a**2 *weight),2,sum) %*% t(apply((b**2 *weight),2,sum))) 
  
}

corrp <- function (a, b = a, weight = NULL ){
  count <- 0
  CC <- matrix( NA , nrow=(ncol(a)), ncol=ncol(b))
  rownames(CC) <- colnames(a)
  colnames(CC) <- colnames(b)
  for(i in colnames(a)) {
    for(j in colnames(b)) {
      if(i==j) CC[i,j] <- 1
      else {
        CC[i,j] <- corr(b[j],a[i],weight=weight)
      }
    }
    count <- count +1
  }
  return(CC)
}


## There is also a layoutMCA for other graphs
layoutMca<-function(matrix, nfactors=2, rows=FALSE, weight=NULL){ # Correspondencias simples clasicas aplicadas a dicotómicas.
  if(is.null(weight)) P=matrix/nrow(matrix)
  else P=matrix*(weight/sum(weight)) # weighted row masses
  column.masses<-colSums(P)
  row.masses=rowSums(P)
  E=row.masses %o% column.masses
  R=P-E
  I=R/E
  Z=R/sqrt(E) # Corrected
  SVD=svd(Z)
  rownames(SVD$v)=colnames(P)
  CC <-list()
  CC$standard.coordinates.rows = sweep(SVD$u, 1, sqrt(row.masses), "/")
  CC$principal.coordinates.rows = sweep(CC$standard.coordinates.rows, 2, SVD$d, "*")
  CC$standard.coordinates.columns = sweep(SVD$v, 1, sqrt(column.masses), "/")
  CC$principal.coordinates.columns = sweep(CC$standard.coordinates.columns, 2, SVD$d, "*")
  CC <- lapply(CC, function(X){X<-X[,2:(nfactors+1)];colnames(X) <- paste0("F",1:nfactors); return(X)})
  out <- if(rows) CC$principal.coordinates.rows else CC$principal.coordinates.columns
  attr(out, "eigenvalues") <- SVD$d[-1]^2 # full non-trivial spectrum (drops the null 1st dimension), for factor-selection criteria
  return(out)
}

dicho<-function(input,variables,value,newlabel=TRUE) {
  if(length(value)!=length(variables)){
    value <- rep(value[1],length(variables))
  }
  
  for(i in seq_along(variables)){
    dicho <- variables[i]
    vector0 <- rep(0,nrow(input))
    vector0[as.character(input[,dicho])==value[i]] <- 1
    input[,dicho] <- vector0
  }
  
  datum <- as.data.frame(input[, variables, drop=FALSE])
  j=0
  for (i in variables) {
    j=j+1
    if (!is.null(attributes(input[[i]]))) {
      if (newlabel) names(datum)[j] <- ifelse(exists("label",attributes(input[[i]])),attr(input[[i]],"label"),i)
    }
  }
  return(datum)
}


orderEdges<-function(links,nodes){ #Used in surCoin to order arrows
  A<-unlist(sapply(paste0("^",links[,"Source"],"$"),grep,x=nodes))
  B<-unlist(sapply(paste0("^",links[,"Target"],"$"),grep,x=nodes))
  links[A>B,c("Source","Target")]<-links[A>B,c("Target","Source")]
  links<-links[!is.na(links$Source) & !is.na(links$Target),]
  return(links)
}

rbind_all_columns <- function(x, y) {
  x.diff <- setdiff(colnames(x), colnames(y))
  y.diff <- setdiff(colnames(y), colnames(x))
  
  x[, c(as.character(y.diff))] <- NA
  y[, c(as.character(x.diff))] <- NA
  
  return(rbind(x, y))
}
