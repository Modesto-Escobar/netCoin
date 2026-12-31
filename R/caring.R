caring_read_file <- function(filepath){
  ext <- gsub("^.*\\.","",filepath)

  if(ext=="sav" || ext=="dta"){
    if(ext=="sav")
      data <- haven::read_spss(file=filepath)
    if(ext=="dta")
      data <- haven::read_stata(file=filepath)
    data <- as.data.frame(data)
    colnames(data) <- make.unique(sapply(colnames(data),function(col){
      label <- attr(data[[col]],"label")
      if(!is.null(label) && length(label)==1){
        return(label)
      }
      return(col)
    }), sep = "_")
    for(col in colnames(data)){
      if(inherits(data[[col]],"haven_labelled")){
        data[[col]] <- factor(haven::as_factor(data[[col]]))
      }
    }
  }else if(ext=="xlsx"){
    data <- openxlsx::read.xlsx(filepath)
    for(col in colnames(data))
      if(inherits(data[[col]],"character"))
        data[[col]] <- factor(data[[col]])
  }else{
    enc <- as.data.frame(readr::guess_encoding(filepath))[1,1]
    if(enc!="UTF-8")
      enc <- "Latin-1"
    data <- data.table::fread(file=filepath,data.table=FALSE,encoding=enc)
    if(enc!="UTF-8")
      colnames(data) <- enc2utf8(colnames(data))
    for(i in seq_along(data)){
      if(is.character(data[,i])){
        if(enc!="UTF-8")
          data[,i] <- enc2utf8(data[,i])
        data[,i] <- as.factor(data[,i])
      }
    }
  }

  colnames(data) <- gsub('"',"'",colnames(data))

  for(col in colnames(data)){
    if(is.factor(data[[col]])){
      if(all(!is.na(suppressWarnings(as.numeric(levels(data[[col]])))))){
        data[[col]] <- as.numeric(data[[col]])
      }
    }
  }

  return(data)
}

caring_create_graphs <- function(data, arguments){
  initialvariables <- arguments[['variables']]

  if(!is.null(arguments[['weight']])){
    arguments[['weight']] <- arguments[['weight']][1]
    if((!arguments[['weight']] %in% colnames(data)) || !is.numeric(data[,arguments[['weight']]])){
      arguments[['weight']] <- NULL
    }
  }

  pmax <- NULL
  if(is.null(arguments[['maxL']]) || !is.finite(arguments[['maxL']])){
    if(is.null(arguments[['criteria']]) || (arguments[['criteria']]=="Z" || arguments[['criteria']]=="hyp")){
      arguments[['maxL']] <- 0.5
    }
  }else{
    pmax <- arguments[['maxL']]
  }

  if(is.null(arguments[['dichotomies']])){
    dichotomies <- character(0)
    for(col in arguments[['variables']]){
      if(is.numeric(data[,col])){
        val <- unique(data[,col])
        if(!length(setdiff(val,c(0,1,NA))))
          dichotomies <- c(dichotomies,col)
      }
    }
    if(length(dichotomies)){
      arguments[['dichotomies']] <- dichotomies
      arguments[['valueDicho']] <- 1
    }
  }

  if(!is.null(arguments[['dichotomies']]) && !is.null(arguments[['metric']])){
    arguments[['metric']] <- setdiff(arguments[['metric']],arguments[['dichotomies']])
  }

  arguments[['frequency']] <- TRUE
  arguments[['percentage']] <- TRUE
  arguments[['color']] <- "variable"
  arguments[['data']] <- data

  plots <- arguments[['plot']]
  arguments[['plot']] <- NULL

  multiArgs <- list(dir = arguments[['dir']])
  arguments[['dir']] <- NULL

  if("surCoin" %in% plots){
    if(!is.null(arguments[['metric']]) && length(setdiff(arguments[['variables']],arguments[['metric']]))==0){
      corrArgs <- arguments
      corrArgs[['variables']] <- arguments[['data']][,arguments[['metric']]]
      keys <- union(names(formals(netCorr)),names(formals(netCoin)))
      corrArgs <- corrArgs[intersect(names(corrArgs),keys)]
      # frequency is set to TRUE above for the coincidence nets; netCorr decides it by pairwise
      corrArgs[['frequency']] <- NULL
      # weight arrives as the name of a column of data, but variables only holds the metric ones
      if(!is.null(corrArgs[['weight']])) corrArgs[['weight']] <- arguments[['data']][[corrArgs[['weight']]]]
      # the criteria of the coincidences (Z, hyp) are tests of probability: p in netCorr
      if(!is.null(corrArgs[['criteria']]) && tolower(corrArgs[['criteria']]) %in% c("z","hyp")) corrArgs[['criteria']] <- "p"
      net1 <- do.call(netCorr,corrArgs)
    }else{
      keys <- union(names(formals(surCoin)),names(formals(netCoin)))
      surArgs <- arguments[intersect(names(arguments),keys)]
      net1 <- do.call(surCoin,surArgs)
    }
    multiArgs[[plots[which(plots=="surCoin")+1]]] = net1
  }
  if("surScat" %in% plots){
    scatArgs <- arguments[intersect(names(arguments),union(formalArgs("surScat"),formalArgs("netCoin")))]
    if(!is.null(arguments[['alignedAxes']]) && arguments[['alignedAxes']]){
      scatArgs[['suffix']] <- "*"
    }
    if(!is.null(scatArgs[['patterns']])){
      scatArgs[['vPatterns']] <- scatArgs[['patterns']]
      scatArgs[['patterns']] <- TRUE
    }
    if(length(arguments[['nclustersMin']]) || length(arguments[['nclustersMax']]) || length(arguments[['nclustersDef']]) || isTRUE(arguments[['nclustersAuto']])){
      nclusters <- NULL
      if(length(arguments[['nclustersMin']]) && length(arguments[['nclustersMax']])){
        nclusters <- seq(from=arguments[['nclustersMin']],to=arguments[['nclustersMax']])
      }else{
        if(length(arguments[['nclustersMin']])){
          nclusters <- arguments[['nclustersMin']]
        }
        if(length(arguments[['nclustersMax']])){
          nclusters <- arguments[['nclustersMax']]
        }
      }
      # "auto" as default number of groups (or nclustersAuto) lets surScat choose it within the
      # range by clusterIndex, keeping the whole range, or that number alone when no range is set
      if(isTRUE(arguments[['nclustersAuto']]) || identical(tolower(as.character(arguments[['nclustersDef']])),"auto")){
        nclusters <- c("auto",nclusters)
      }else if(length(arguments[['nclustersDef']])){
        if(length(nclusters)){
          nclusters <- nclusters[nclusters!=arguments[['nclustersDef']]]
          nclusters <- c(nclusters,arguments[['nclustersDef']])
        }else{
          nclusters <- arguments[['nclustersDef']]
        }
      }
      scatArgs[['nclusters']] <- nclusters
    }
    if(length(scatArgs[['type']]) && scatArgs[['type']]==""){
      scatArgs[['type']] <- NULL
    }
    scatArgs[['degreeFilter']] <- NULL
    # surScat draws no links, so a network layout means nothing to it: its layout takes the
    # dimensionality reductions of looking4clusters, computed on the cases themselves,
    # which its argument layouts takes
    scatArgs[['layout']] <- NULL
    if(length(scatArgs[['clusters']]) && "all" %in% scatArgs[['clusters']]){
      scatArgs[['clusters']] <- TRUE
    }
    if(length(scatArgs[['layouts']]) && "all" %in% scatArgs[['layouts']]){
      scatArgs[['layouts']] <- TRUE
    }
    net2 <- do.call(surScat,scatArgs)
    # the latent profiles (LPA) or classes (LCA) come from surScat itself, by clusters=TRUE,
    # computed on the cases rather than on the nodes, which may be patterns or a sample
    # community methods named among clusters are already in net2, and are then the only ones
    if(length(scatArgs[['clusters']]) && !length(communityClusters(scatArgs[['clusters']])$codes)
       && length(scatArgs[['active']])>1 && !length(setdiff(scatArgs[['active']],arguments[['metric']]))
       && !length(setdiff(scatArgs[['variables']],arguments[['metric']]))
       && length(scatArgs[['variables']])>2){ # cases cannot be correlated over fewer variables
      net2 <- addCommunities(net2, scatArgs[['data']][,scatArgs[['variables']]],
                             variables=scatArgs[['variables']], community=c("lo", "fa", "wa", "la"))
    }
    multiArgs[[plots[which(plots=="surScat")+1]]] = net2
  }
  logs <- intersect(c("logCoin2","logCoin3","logCoin4","logCoin5"),plots)
  if(length(logs)){
    for(log in logs){
      logArgs <- arguments[intersect(names(arguments),union(formalArgs("logCoin"),formalArgs("netCoin")))]
      if(!is.null(arguments[['dichotomies']])){
        noFirstCat <- character(0)
        for(i in seq_along(arguments[['dichotomies']])){
          col <- arguments[['dichotomies']][i]
          valueDicho <- arguments[['valueDicho']][i]
          datacol <- as.character(logArgs[['data']][,col])
          logArgs[['data']][,col] <- factor(datacol,levels=union(valueDicho,setdiff(unique(datacol),valueDicho)))
          noFirstCat <- c(noFirstCat,col)
        }
        if(length(noFirstCat)){
          logArgs[['noFirstCat']] <- noFirstCat
        }
      }
      if(!is.null(pmax)){
        logArgs[['pmax']] <- pmax
      }
      logArgs[['color']] <- "var"
      logArgs[['order']] <- as.numeric(sub("logCoin","",log,fixed=TRUE))
      if(!is.null(arguments[['metric']])){
        logArgs[['variables']] <- setdiff(logArgs[['variables']],arguments[['metric']])
      }
      net3 <- do.call(logCoin,logArgs)
      multiArgs[[plots[which(plots==log)+1]]] = net3
    }
  }
  if("allNet" %in% plots){
    inciArgs <- arguments[intersect(names(arguments),union(formalArgs("allNet"),formalArgs("netCoin")))]
    inciArgs[['incidences']] <- data[,initialvariables]
    if(!inciArgs[['color']] %in% colnames(inciArgs[['incidences']])){
      inciArgs[['color']] <- NULL
    }
    for(n in colnames(inciArgs[['incidences']])){
      inciArgs[['incidences']][,n] <- as.numeric(as.logical(inciArgs[['incidences']][,n]))
    }
    net4 <- do.call(allNet,inciArgs)
    multiArgs[[plots[which(plots=="allNet")+1]]] = net4
  }
  if("glmCoin" %in% plots){
    exogenous <- arguments[['exogenous']]
    if(!length(exogenous)){
      stop("missing independent variables")
    }

    glmArgs <- arguments[intersect(names(arguments),union(formalArgs("glmCoin"),formalArgs("netCoin")))]
    glmArgs[['data']] <- data[,initialvariables]

    if(!is.null(pmax)){
      glmArgs[['pmax']] <- pmax
    }

    chaine <- arguments[['chaine']]
    family <- arguments[['family']]

    metric <- arguments[['metric']]
    dichotomies <- arguments[['dichotomies']]
    textvariables <- setdiff(initialvariables,unique(c(metric,dichotomies,exogenous)))
    finalvariables <- initialvariables

    if(!is.null(dichotomies)){
      for(i in seq_along(dichotomies)){
        dic <- dichotomies[i]
        value <- arguments[['valueDicho']][i]
        newvar <- gsub(" ","",paste0(dic,":",value))
        glmArgs[['data']][,newvar] <- ifelse(glmArgs[['data']][,dic]==value, 1, 0)
        glmArgs[['data']][,dic] <- NULL
        finalvariables[initialvariables==dic] <- newvar
      }
    }

    initialchaine <- chaine
    if(!is.null(textvariables)){
      textfamilies <- vapply(textvariables,function(dic){
        return(family[initialvariables==dic])
      },character(1))
      for(i in seq_along(textvariables)){
        dic <- textvariables[i]
        values <- unique(glmArgs[['data']][,dic])
        for(value in values){
          newvar <- gsub(" ","",paste0(dic,":",value))
          glmArgs[['data']][,newvar] <- ifelse(glmArgs[['data']][,dic]==value, 1, 0)
          chaine <- c(chaine,initialchaine[initialvariables==dic])
          family <- c(family,textfamilies[i])
          finalvariables <- c(finalvariables,newvar)
        }
        keep <- finalvariables!=dic
        chaine <- chaine[keep]
        family <- family[keep]
        finalvariables <- finalvariables[keep]
        glmArgs[['data']][,dic] <- NULL
      }
    }

    chaine[finalvariables %in% exogenous] <- 0
    family[chaine==0] <- NA

    # data.frame para la elaboración de la fórmula (ecuación)
    A <- data.frame(v=finalvariables,
                n=chaine,
                m=family,
                stringsAsFactors = FALSE)

    A <- A[order(A$n, as.numeric(rownames(A)), decreasing=TRUE),]
    formulas <- ""

    # Bucle sobre cada fila del dataframe
    for (i in seq_len(nrow(A))) {
      subvariables <- A$v[A$n < A$n[i]]
      if (length(subvariables) > 0) {
        ecuacion <- paste(A$v[i], "~", paste(subvariables, collapse = "+"), ",", A$m[i])
        if (formulas != "") {
          formulas <- paste(formulas, ecuacion, sep = "\n")
        } else {
          formulas <- ecuacion
        }
      }
    }

    glmArgs[['formulas']] <- formulas
    glmArgs[['note']] <- gsub("\n","</br>",formulas)

    net5 <- do.call(glmCoin,glmArgs)
    multiArgs[[plots[which(plots=="glmCoin")+1]]] = net5
  }

  return(do.call(multigraphCreate,multiArgs))
}

caring <- function(filepath,arguments){

  data <- caring_read_file(filepath)

  graphs <- caring_create_graphs(data,arguments)

  return(graphs)
}
