#' Calculate Group-Specific GLM Iteration Statistics
#'
#' @description
#' Server-side aggregate function that calculates group-specific score
#' vectors, information matrices and deviance values for iterative
#' fitting of generalised linear models (GLMs) within DataSHIELD.
#'
#' @details
#' This function is called iteratively by the client-side function
#' \code{ds.groupglm()} following the initial model validation
#' performed by \code{groupglmDS1()}.
#'
#' The server-side data are partitioned into groups according to
#' the grouping variable specified by \code{index}. Each group
#' is processed independently using its corresponding regression
#' coefficient vector supplied through \code{beta.vect}.
#'
#' Groups without a corresponding coefficient vector are skipped.
#' Observations with missing values in the grouping variable are
#' excluded from the group-specific analysis.
#'
#' For each group, an initial GLM is fitted using a single iteration
#' to construct the response vector and design matrix.
#' Observations with missing values in the model variables, weights
#' or offset, where applicable, are excluded from model fitting.
#'
#' The function calculates the components required for the iterative
#' reweighted least squares (IRLS) algorithm, including:
#' \itemize{
#'   \item Linear predictor using the current regression coefficients.
#'   \item Expected response using the inverse link function.
#'   \item Working weights based on the specified GLM family.
#'   \item Information matrix.
#'   \item Score vector.
#'   \item Model deviance.
#' }
#'
#' When prior weights are specified, they are incorporated into
#' the working weights and deviance calculations. When an offset
#' is specified, it is added to the linear predictor.
#'
#' The group-specific statistics are returned to the client, where
#' they can be aggregated across participating DataSHIELD studies
#' to update the regression coefficients for each group.
#'
#' @section Disclosure control:
#' Disclosure thresholds are obtained from the DataSHIELD server
#' settings using \code{dsBase::listDisclosureSettingsDS()}.
#'
#' Backup disclosure checks are performed independently for each
#' group to identify potential disclosure risks during iterative
#' model fitting.
#'
#' The following checks are performed:
#' \itemize{
#'   \item Model saturation: the number of model parameters must
#'     not exceed the proportion of observations specified by
#'     \code{nfilter.glm}.
#'   \item Response variable: if the response contains exactly two
#'     distinct non-missing values, both categories must satisfy
#'     the minimum frequency threshold specified by
#'     \code{nfilter.tab}.
#'   \item Design matrix: columns containing exactly two distinct
#'     non-missing values are checked against the minimum
#'     frequency threshold.
#'   \item Weights: if the weights vector contains exactly two
#'     distinct non-missing values, both categories must satisfy
#'     the minimum frequency threshold.
#'   \item Offset: if the offset vector contains exactly two
#'     distinct non-missing values, both categories must satisfy
#'     the minimum frequency threshold.
#' }
#'
#' If any of these disclosure checks fail, the information matrix
#' and score vector for the affected group are replaced with
#' \code{NA}, and the disclosure risk indicator is set to 1.
#' The corresponding error messages are returned to the client.
#'
#' These backup checks are intended to prevent the release of
#' score vectors and information matrices when the initial
#' disclosure checks in \code{groupglmDS1()} have been circumvented
#' or when a disclosure risk is identified during model fitting.
#'
#' @param formula A character string or formula object specifying
#'   the regression model in the form \code{response ~ predictors}.
#' @param family A GLM family specification accepted by
#'   \code{stats::glm()}, such as \code{"gaussian"},
#'   \code{"binomial"} or \code{"poisson"}.
#' @param beta.vect A named list of numeric vectors containing the
#'   current regression coefficient estimates for each group.
#'   List names must correspond to the levels of the grouping
#'   variable, and coefficients must follow the order of the
#'   columns in the corresponding design matrix.
#' @param offset Character string specifying the name of the
#'   offset variable in \code{dataName}, or \code{NULL} if no
#'   offset is specified.
#' @param weights Character string specifying the name of the
#'   prior weights variable in \code{dataName}, or \code{NULL}
#'   if no weights are specified.
#' @param dataName Character string specifying the name of the
#'   data frame available in the server-side environment.
#' @param index Character string specifying the name of the
#'   grouping column within the server-side data frame.
#'
#' @return
#' A named list containing group-specific model iteration statistics.
#' Each processed group contains the following components:
#' \describe{
#'   \item{family}{GLM family object used for model fitting.}
#'   \item{info.matrix}{Information matrix calculated using the
#'     current regression coefficients and working weights.}
#'   \item{score.vect}{Score vector calculated using the current
#'     regression coefficients.}
#'   \item{numsubs}{Number of observations used in the
#'     group-specific model calculations after excluding missing
#'     values in the model variables, weights and offset.}
#'   \item{dev}{Group-specific model deviance.}
#'   \item{Nvalid}{Number of observations with complete values
#'     in the response and predictor variables, before additional
#'     exclusions due to missing weights or offset.}
#'   \item{Nmissing}{Number of observations with missing values
#'     in the response or predictor variables.}
#'   \item{Ntotal}{Total number of observations in the group
#'     before excluding missing values.}
#'   \item{disclosure.risk}{Numeric disclosure risk indicator,
#'     where 0 indicates that the implemented disclosure checks
#'     have passed and 1 indicates a potential disclosure risk.}
#'   \item{errorMessage2}{Character vector containing disclosure
#'     error messages, or \code{"No errors"} if all implemented
#'     disclosure checks have passed.}
#' }
#'
#' Groups without a corresponding coefficient vector in
#' \code{beta.vect} retain a \code{NULL} entry in the returned list.
#'
#' @examples
#' \dontrun{
#' # Assuming DataSHIELD connections have been established and
#' # a data frame named D has been assigned on the server.
#'
#' # Fit separate logistic regression models for each LSOA.
#' # groupglmDS2() is called internally during model fitting.
#' result <- dsGeospatialClient::ds.groupglm(
#'   formula = has_asthma ~ distance_local_greenspace,
#'   data = "D",
#'   family = "binomial",
#'   index = "lsoa11cd",
#'   datasources = conns
#' )
#' }
#'
#' @seealso \code{\link{groupglmDS1}}, \code{\link[stats]{glm}}
#'
#' @author DataSHIELD Development Team
#' @export

groupglmDS2 <- function (formula, family, beta.vect, offset, weights, dataName, index) {
  
  #############################################################
  #MODULE 1: CAPTURE THE nfilter SETTINGS
  thr <- dsBase::listDisclosureSettingsDS()
  nfilter.tab <- as.numeric(thr$nfilter.tab)
  nfilter.glm <- as.numeric(thr$nfilter.glm)
  #nfilter.subset <- as.numeric(thr$nfilter.subset)
  #nfilter.string <- as.numeric(thr$nfilter.string)
  #############################################################
  
  # Get the value of the 'data' parameter provided as character on the client side
  # Same is done for offset and weights lower down function
  
  if(!is.null(dataName)){
    dataDF <- eval(parse(text=dataName), envir = parent.frame())
  }else{
    dataDF <- NULL
  }
  
  # Group setup: beta.vect is a named list, one coefficient vector per LSOA.
  if (is.null(dataDF) || !is.data.frame(dataDF))
    stop("'dataName' must identify a data frame")
  if (!is.character(index) || length(index) != 1L ||
      !index %in% names(dataDF))
    stop("'index' must be a column name in dataName")
  # NEW: Validate the transmitted character string
  if (!is.character(beta.vect) ||
      length(beta.vect) != 1L ||
      is.na(beta.vect) ||
      !nzchar(beta.vect)) {
    stop("'beta.vect' must be a non-empty character string")
  }
  
  # NEW: Reconstruct group-specific coefficient vectors
  beta.parts <- strsplit(beta.vect, ";", fixed = TRUE)[[1]]
  
  beta.parts <- strsplit(beta.parts, ":", fixed = TRUE)
  
  if (any(lengths(beta.parts) != 2L)) {
    stop("Invalid grouped coefficient format")
  }
  
  group.ids <- vapply(beta.parts, function(x) {
    x[1]
  }, character(1))
  
  if (any(!nzchar(group.ids)) || anyDuplicated(group.ids)) {
    stop("Invalid or duplicated group identifiers")
  }
  
  beta.vect <- lapply(beta.parts, function(x) {
    coefficients <- suppressWarnings(
      as.numeric(strsplit(x[2], ",", fixed = TRUE)[[1]])
    )
    
    if (length(coefficients) == 0L ||
        any(!is.finite(coefficients))) {
      stop("Invalid regression coefficients")
    }
    
    coefficients
  })
  
  names(beta.vect) <- group.ids
  
  group.rows <- split(seq_len(nrow(dataDF)), dataDF[[index]], drop = TRUE)
  results <- vector("list", length(group.rows))
  names(results) <- names(group.rows)
  beta.by.group <- beta.vect
  original.weights <- weights
  original.offset <- offset
  
  for (g in names(group.rows)) {
    group.data <- dataDF[group.rows[[g]], , drop = FALSE]
    dataName <- "group.data"
    if (is.null(beta.by.group[[g]]))
      next  # Group failed groupglmDS1 validation
    beta.vect <- paste(beta.by.group[[g]], collapse = ",")
    weights <- if (is.null(original.weights)) NULL else
      paste0("group.data$", original.weights)
    offset <- if (is.null(original.offset)) NULL else
      paste0("group.data$", original.offset)
    
    # Rewrite formula extracting variables nested in strutures like data frame or list
    # (e.g. D$A~D$B will be re-written A~B)
    # Note final product is a list of the variables in the model (yvector and covariates)
    # it is NOT a list of model terms - these are derived later
    
    # Convert formula into an editable character string
    formulatext <- Reduce(paste, deparse(formula))
    
    # First save original model formala
    originalFormula <- formulatext
    
    # Convert formula string into separate variable names split by |
    formulatext <- gsub(" ", "", formulatext, fixed=TRUE)
    formulatext <- gsub("~", "|", formulatext, fixed=TRUE)
    formulatext <- gsub("+", "|", formulatext, fixed=TRUE)
    formulatext <- gsub("*", "|", formulatext, fixed=TRUE)
    formulatext <- gsub("||", "|", formulatext, fixed=TRUE)
    
    #Remember model.variables and then varnames INCLUDE BOTH yvect AND linear predictor components 
    model.variables <- unlist(strsplit(formulatext, split="|", fixed=TRUE))
    
    varnames <- c()
    for(i in 1:length(model.variables)){
      elt <- unlist(strsplit(model.variables[i], split="$", fixed=TRUE))
      if(length(elt) > 1){
        assign(elt[length(elt)], eval(parse(text=model.variables[i]), envir = environment()), envir = environment())
        originalFormula.modified <- gsub(model.variables[i], elt[length(elt)], originalFormula, fixed=TRUE)
        varnames <- append(varnames, elt[length(elt)])
      }else{
        varnames <- append(varnames, elt)
      }
    }
    varnames <- unique(varnames)
    
    #varnames.with.df<-varnames
    
    if(!is.null(dataName)){
      for(v in 1:length(varnames)){
        varnames[v] <- paste0(dataName,"$",varnames[v])
        test.string.0 <- paste0(dataName,"$","0")
        test.string.1 <- paste0(dataName,"$","1")
        if(varnames[v]==test.string.0) varnames[v] <- "0"
        if(varnames[v]==test.string.1) varnames[v] <- "1"
      }
      cbindraw.text <- paste0("cbind(", paste(varnames, collapse=","), ")")
    }else{
      cbindraw.text <- paste0("cbind(", paste(varnames, collapse=","), ")")
    }
    
    #Identify and use variable names to count missings
    #	cbindraw.text <- paste0("cbind(", paste(varnames, collapse=","), ")")
    
    all.data <- eval(parse(text=cbindraw.text), envir = environment())
    
    #WORKS TO HERE
    
    ############################
    
    Ntotal <- dim(all.data)[1]
    
    nomiss.any <- stats::complete.cases(all.data)
    nomiss.any.data <- all.data[nomiss.any,]
    N.nomiss.any <- dim(nomiss.any.data)[1]
    
    Nvalid <- N.nomiss.any
    Nmissing <- Ntotal-Nvalid
    
    #######################################
    
    # Now fit model specified in formula: by using x=TRUE this is how we generate all of the model terms
    # and the data that underlie them. This will include a vector of 1s for the intercept and
    # any dummy variables required for factors
    
    originalFormulaFormula <- stats::as.formula(originalFormula)
    formula2use <- stats::as.formula(paste0(Reduce(paste, deparse(originalFormulaFormula))), env = environment()) # here we need the formula as a 'call' object
    mod.glm.ds <- stats::glm(formula2use, family=family, x=TRUE, control=stats::glm.control(maxit=1), contrasts=NULL, data=group.data)
    
    X.mat.orig <- as.matrix(mod.glm.ds$x)
    y.vect.orig <- as.vector(mod.glm.ds$y)
    f <- mod.glm.ds$family
    
    # Remove rows of offset or weights which contain NA in any Y or X variable
    # Rows where offset or weights are missing but Y and X are non-NA, remain at this stage
    cbindtext <- paste0("cbind(", paste(varnames, collapse=","), ")")
    dtemp <- eval(parse(text=cbindtext), envir = environment())
    # now get the above table with no missing values (i.e. complete) and grab the offset variable (the last column)
    row.noNA.YX <- stats::complete.cases(dtemp)
    
    # Both weights and offset
    if(!(is.null(weights))&&!(is.null(offset))){
      cbindtext <- paste0("cbind(", paste(varnames, collapse=","), ",", weights, ",", offset,")")
      dtemp <- eval(parse(text=cbindtext), envir = environment())
      # now get the above table with no missing values (i.e. complete) and grab the offset variable (the last column)
      cmplt <- dtemp[row.noNA.YX,]
      offsetvar.orig <- cmplt[, dim(cmplt)[2]] 
      weightsvar.orig <- cmplt[, (dim(cmplt)[2]-1)]    
    }
    
    # Offset no weights 
    if(is.null(weights)&&!(is.null(offset))){
      cbindtext <- paste0("cbind(", paste(varnames, collapse=","), ",", offset, ")")
      dtemp <- eval(parse(text=cbindtext), envir = environment())
      # now get the above table with no missing values (i.e. complete) and grab the offset variable (the last column)
      cmplt <- dtemp[row.noNA.YX,]
      offsetvar.orig <- cmplt[, dim(cmplt)[2]]
    }
    
    # Weights no offset
    if(!(is.null(weights))&&(is.null(offset))){
      cbindtext <- paste0("cbind(", paste(varnames, collapse=","), ",", weights, ")")
      dtemp <- eval(parse(text=cbindtext), envir = environment())
      # now get the above table with no missing values (i.e. complete) and grab the offset variable (the last column)
      cmplt <- dtemp[row.noNA.YX,]
      weightsvar.orig <- cmplt[, dim(cmplt)[2]]    
    } 
    
    # Now work with y vector and X matrix from actual model (with all terms explicit)
    
    # Strip rows of y, X matrix, offset and weights if missing values in offset or weights
    # If an offset is not specified then NAs in it are meaningless and so have no impact
    # If weights are not specified then NAs in it are meaningless and so have no impact
    
    # Both weights and offset
    if(!(is.null(weights))&&!(is.null(offset))){
      YXWO.orig <- cbind(y.vect.orig,X.mat.orig,weightsvar.orig,offsetvar.orig)
      YXWO.complete <- YXWO.orig[stats::complete.cases(YXWO.orig),]
      numcol.YXWO <- dim(YXWO.orig)[2]
      y.vect <- YXWO.complete[,1]
      #NB - must specify X.mat as.matrix because otherwise with a one parameter linear predictor
      #ie just the column of 1s for the intercept, X.mat is n x 1 and defaults to vector which does
      #not then work in the matrix multiplication code below 
      X.mat <- as.matrix(YXWO.complete[,(2:(numcol.YXWO-2))])
      weightsvar <- YXWO.complete[,numcol.YXWO-1]
      offsetvar <- YXWO.complete[,numcol.YXWO]
    }
    
    #Offset no weights
    if(is.null(weights)&&!(is.null(offset))){
      YXO.orig <- cbind(y.vect.orig,X.mat.orig,offsetvar.orig)
      YXO.complete <- YXO.orig[stats::complete.cases(YXO.orig),]
      numcol.YXO <- dim(YXO.orig)[2]
      y.vect <- YXO.complete[,1]
      #NB - must specify X.mat as.matrix because otherwise with a one parameter linear predictor
      #ie just the column of 1s for the intercept, X.mat is n x 1 and defaults to vector which does
      #not then work in the matrix multiplication code below 
      X.mat <- as.matrix(YXO.complete[,(2:(numcol.YXO-1))])
      weightsvar <- rep(1,length(y.vect))
      offsetvar <- YXO.complete[,numcol.YXO]
    }
    
    #Weights no offset
    if(!(is.null(weights))&&(is.null(offset))){
      YXW.orig <- cbind(y.vect.orig,X.mat.orig,weightsvar.orig)
      YXW.complete <- YXW.orig[stats::complete.cases(YXW.orig),]
      numcol.YXW <- dim(YXW.orig)[2]
      y.vect <- YXW.complete[,1]
      X.mat <- as.matrix(YXW.complete[,(2:(numcol.YXW-1))])
      weightsvar <- YXW.complete[,numcol.YXW]
      offsetvar <- rep(0,length(y.vect))
    }
    
    #No weights or offset
    if(is.null(weights)&&(is.null(offset))){
      y.vect <- y.vect.orig
      X.mat <- X.mat.orig
      weightsvar <- rep(1,length(y.vect))
      offsetvar <- rep(0,length(y.vect))
    }
    
    numsubs <- length(y.vect)
    
    #Convert beta.vect from transmittable (character) format to numeric 
    beta.vect.n <- as.numeric(unlist(strsplit(beta.vect, split=",")))
    
    #If an offset is specified, add it directly to the values in the linear predictor
    if(!is.null(offset)){
      lp.vect <- (X.mat %*% beta.vect.n)+offsetvar
    }else{
      lp.vect <- (X.mat %*% beta.vect.n)   
    }
    
    #Use the available functions for family f to generate the components giving the deviance and
    #the working weights for the IRLS algorithm
    mu.vect <- f$linkinv(lp.vect)
    mu.eta.val <- f$mu.eta(lp.vect)
    var.vect <- f$variance(mu.vect)
    
    #If a prior weights vector is specified multiply the working weights by the prior weights 
    if(!is.null(weights)){
      W.vect <- as.vector(mu.eta.val^2/var.vect)
      W.vect <- W.vect*weightsvar
      dev <- sum(f$dev.resids(y.vect, mu.vect, rep(1, length(y.vect)))*weightsvar)
    }else{
      W.vect <- as.vector(mu.eta.val^2/var.vect)
      dev <- sum(f$dev.resids(y.vect, mu.vect, rep(1, length(y.vect))))
    }
    
    #Generate information matrix as XWX  
    WX.mat <- W.vect*X.mat
    info.matrix <- t(X.mat)%*%WX.mat
    
    #Generate score vector as XWz (where z is working response vector on scale of linear predictor)
    #See theoretical basis in the .pdf in RELEVANT.GLM.THEORY directory.
    #Note mu.et.val is first differential of inverse link function (d.mu by d.eta)
    #which is inverse of first diff of link function (g') in thoretical explanation
    
    u.vect <- (y.vect-mu.vect)*1/mu.eta.val
    W.u.mat <- matrix(W.vect*u.vect)
    score.vect <- t(X.mat)%*%W.u.mat
    
    ##########################
    #BACKUP DISCLOSURE TRAP
    #If y, X or w data are invalid but user has modified clientside
    #function (ds.glm) to circumvent trap, model will get to this point without
    #giving a controlled shut down with a warning about invalid data.
    #So as a safety measure, we will now use the same test that is used to
    #trigger a controlled trap in the clientside function to destroy the
    #score.vector and information.matrix in the study with the problem.
    #So this will make model fail without explanation
    
    #Disclosure code from glmDS1
    
    errorMessage.combined <- NULL
    
    dimX <- dim((X.mat))
    
    ##############################################################
    #FIRST TYPE OF DISCLOSURE TRAP - TEST FOR OVERSATURATED MODEL#
    ##############################################################
    glm.saturation.invalid <- 0
    num.p <- dimX[2]
    num.N <- dimX[1]
    
    if(num.p>nfilter.glm*num.N){
      glm.saturation.invalid <- 1
      errorMessage.combined <- c(errorMessage.combined,"ERROR: Model has too many parameters, there is a possible risk of disclosure - please simplify model")
    }
    
    ################################
    #SECOND TYPE OF DISCLOSURE TRAP#
    ################################
    
    #CHECK Y VECTOR VALIDITY
    y.invalid <- 0
    
    #COUNT NUMBER OF UNIQUE NON-MISSING VALUES - DISCLOSURE RISK ONLY ARISES WITH TWO LEVELS
    unique.values.noNA.y <- unique(y.vect[stats::complete.cases(y.vect)])
    
    #IF TWO LEVELS, CHECK WHETHER EITHER LEVEL 0 < n < nfilter.tab
    
    if(length(unique.values.noNA.y)==2){
      tabvar <- table(y.vect)[table(y.vect)>=1]   #tabvar COUNTS N IN ALL CATEGORIES WITH AT LEAST ONE OBSERVATION
      min.category <- min(tabvar)
      if(min.category<nfilter.tab){
        y.invalid <- 1
        errorMessage.combined <- c(errorMessage.combined,"ERROR: y vector is binary with one category less than filter threshold for table cell size")
      }
    }
    
    
    #CHECK X MATRIX VALIDITY 
    #Check no dichotomous X vectors with between 1 and filter.threshold 
    #observations at either level 
    dimX <- dim((X.mat))
    
    num.Xpar <- dimX[2]
    
    Xpar.invalid <- rep(0,num.Xpar)
    x.invalid <- 0
    
    for(pj in 1:num.Xpar){
      unique.values.noNA <- unique((X.mat[,pj])[stats::complete.cases(X.mat[,pj])]) 
      if(length(unique.values.noNA)==2){
        tabvar <- table(X.mat[,pj])[table(X.mat[,pj])>=1] #tabvar COUNTS N IN ALL CATEGORIES WITH AT LEAST ONE OBSERVATION
        min.category <- min(tabvar)
        if(min.category<nfilter.tab){
          Xpar.invalid[pj] <- 1
          x.invalid <- 1
        }
      }
    }
    
    if(x.invalid==1){
      errorMessage.combined <- c(errorMessage.combined, "ERROR: at least one column in X matrix is binary with one category less than filter threshold for table cell size")
    }
    
    #CHECK W VECTOR VALIDITY
    w.invalid <- 0
    
    #Keep same object name as in glmDS1
    w.vect <- weightsvar
    
    unique.values.noNA.w <- unique(w.vect[stats::complete.cases(w.vect)])
    
    if(length(unique.values.noNA.w)==2){
      tabvar <- table(w.vect)[table(w.vect)>=1]   #tabvar COUNTS N IN ALL CATEGORIES WITH AT LEAST ONE OBSERVATION
      min.category <- min(tabvar)
      if(min.category<nfilter.tab){
        w.invalid <- 1
        errorMessage.combined <- c(errorMessage.combined,"ERROR: w vector is binary with one category less than filter threshold for table cell size")
      }
    }
    
    #Check o vector validity
    o.invalid <- 0
    
    #if(!is.null(offsetvar))
    #{	
    #Keep vector name consistent
    o.vect <- offsetvar
    
    unique.values.noNA.o <- unique(o.vect[stats::complete.cases(o.vect)])
    
    if(length(unique.values.noNA.o)==2){
      tabvar <- table(o.vect)[table(o.vect)>=1]   #tabvar counts n in all categories with at least one observation
      min.category <- min(tabvar)
      if(min.category<nfilter.tab){
        o.invalid <- 1
        errorMessage.combined<-c(errorMessage.combined,"ERROR: offset vector is binary with one category less than filter threshold for table cell size")
      }
    }
    #}
    
    disclosure.risk<-0
    
    ########################################################################
    #If there is a disclosure risk DESTROY the info.matrix and score.vector#
    ########################################################################
    
    if(y.invalid>0||w.invalid>0||o.invalid>0||sum(Xpar.invalid)>0||glm.saturation.invalid>0){
      info.matrix <- NA
      score.vect <- NA
      disclosure.risk <- 1
      errorMessage.combined <- c(errorMessage.combined,"MODEL FAILED: model or data invalid, info.matrix and score.vector destroyed")
    }else{
      errorMessage.combined <- "No errors"
    }
    
    results[[g]] <- list(family=f, info.matrix=info.matrix, score.vect=score.vect, numsubs=numsubs, dev=dev,
                         Nvalid=Nvalid, Nmissing=Nmissing, Ntotal=Ntotal, disclosure.risk=disclosure.risk,
                         errorMessage2=errorMessage.combined)
  } # end group loop
  
  return(results)
}