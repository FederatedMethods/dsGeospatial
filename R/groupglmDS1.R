#' Initialise and Validate Grouped Generalised Linear Models
#'
#' @description
#' Server-side aggregate function that initialises generalised linear
#' models (GLMs) and performs disclosure checks separately for each
#' level of a specified grouping variable.
#'
#' @details
#' This function is called by the client-side function
#' \code{ds.groupglm()} before iterative model fitting begins.
#'
#' The data are partitioned into groups according to the grouping
#' variable specified by \code{index}. An initial GLM is fitted
#' for each group using a single iteration to obtain the response
#' vector, design matrix and coefficient names.
#'
#' Disclosure thresholds are obtained from the DataSHIELD server
#' settings using \code{dsBase::listDisclosureSettingsDS()}.
#'
#' The following disclosure checks are performed separately for
#' each group:
#' \itemize{
#'   \item Minimum group size: the number of observations in the
#'     group must satisfy the \code{nfilter.tab} threshold.
#'   \item Model saturation: the number of model parameters must
#'     not exceed the proportion of observations specified by
#'     \code{nfilter.glm}.
#'   \item Response variable: if the response contains exactly two
#'     distinct non-missing values, both categories must satisfy
#'     the minimum frequency threshold.
#'   \item Design matrix: each column containing exactly two
#'     distinct non-missing values is checked against the minimum
#'     frequency threshold.
#'   \item Weights: if specified, the weights variable must exist.
#'     If it contains exactly two distinct non-missing values,
#'     both categories must satisfy the minimum frequency threshold.
#'   \item Offset: if specified, the offset variable must exist.
#'     If it contains exactly two distinct non-missing values,
#'     both categories must satisfy the minimum frequency threshold.
#' }
#'
#' Groups that do not satisfy the minimum group size requirement
#' or for which the initial GLM cannot be fitted are marked as
#' invalid, and validation proceeds to the next group.
#'
#' Observations with missing values in the grouping variable are
#' excluded from the group-specific analysis.
#'
#' The function returns group-specific validation information
#' without returning individual-level observations, response
#' vectors or design matrices.
#'
#' @param formula A character string or formula object specifying
#'   the regression model in the form \code{response ~ predictors}.
#' @param family A GLM family specification accepted by
#'   \code{stats::glm()}, such as \code{"gaussian"},
#'   \code{"binomial"} or \code{"poisson"}.
#' @param weights Character string specifying the name of the
#'   weights variable in \code{data}, or \code{NULL} if no weights
#'   are specified.
#' @param offset Character string specifying the name of the
#'   offset variable in \code{data}, or \code{NULL} if no offset
#'   is specified.
#' @param data Character string specifying the name of the data
#'   frame available in the server-side environment.
#' @param index Character string specifying the name of the
#'   grouping column within \code{data}.
#'
#' @return
#' A named list containing validation results for each observed
#' level of the grouping variable. Each group for which the
#' initial GLM is successfully fitted contains:
#' \describe{
#'   \item{valid}{Logical indicating whether the group satisfies
#'     all implemented disclosure checks.}
#'   \item{dimX}{Integer vector containing the dimensions of the
#'     group-specific design matrix.}
#'   \item{coef.names}{Character vector containing the names of
#'     the regression coefficients.}
#'   \item{y.invalid}{Disclosure indicator for the response vector.}
#'   \item{Xpar.invalid}{Vector of disclosure indicators for the
#'     columns of the design matrix.}
#'   \item{w.invalid}{Disclosure indicator for the weights variable.}
#'   \item{o.invalid}{Disclosure indicator for the offset variable.}
#'   \item{glm.saturation.invalid}{Disclosure indicator for model
#'     saturation or overparameterisation.}
#'   \item{errorMessage}{Message describing the validation outcome.}
#' }
#'
#' A disclosure indicator of 0 denotes that the corresponding
#' check has passed, whereas a value of 1 indicates that the
#' check has failed.
#'
#' Groups that fail the minimum group size check or cannot be
#' initialised return only \code{valid} and \code{errorMessage}.
#' @examples
#' \dontrun{
#' # Assuming DataSHIELD connections have been established and
#' # a data frame named D has been assigned on the server.
#'
#' # Fit separate logistic regression models for each LSOA.
#' result <- dsGeospatialClient::ds.groupglm(
#'   formula = has_asthma ~ distance_local_greenspace,
#'   data = "D",
#'   family = "binomial",
#'   index = "lsoa11cd",
#'   datasources = conns
#' )
#' }
#' @seealso \code{\link{groupglmDS2}}, \code{\link[stats]{glm}}
#'
#' @author DataSHIELD Development Team
#' @export
groupglmDS1 <- function(formula, family, weights, offset, data, index){

    
    #############################################################
    # MODULE 1: CAPTURE DISCLOSURE SETTINGS
    #############################################################
    
    thr <- dsBase::listDisclosureSettingsDS()
    
    nfilter.tab <- as.numeric(thr$nfilter.tab)
    nfilter.glm <- as.numeric(thr$nfilter.glm)
    
    #############################################################
    # MODULE 2: PREPARE DATA AND GROUPING VARIABLE
    #############################################################
    
    if (is.null(data)) {
      stop("'data' must be specified for grouped GLM fitting.")
    }
    
    dataTable <- eval(parse(text = data), envir = parent.frame())
    
    if (!is.data.frame(dataTable)) {
      stop("'data' must resolve to a data frame.")
    }
    
    # index is a column name within dataTable
    if (!is.character(index) || length(index) != 1L) {
      stop("'index' must be a single character string.")
    }
    
    if (!index %in% names(dataTable)) {
      stop("Grouping variable not found in data.")
    }
    
    group.index <- as.factor(dataTable[[index]])
    
    group.rows <- split(
      seq_len(nrow(dataTable)),
      group.index,
      drop = TRUE
    )
    
    group.names <- names(group.rows)
    
    #############################################################
    # MODULE 3: INITIALISE GROUP RESULTS
    #############################################################
    
    group.results <- vector("list", length(group.rows))
    names(group.results) <- group.names
    
    #############################################################
    # MODULE 4: VALIDATE EACH GROUP
    #############################################################
    
    for (g in seq_along(group.rows)) {
      
      rows <- group.rows[[g]]
      
      group.data <- dataTable[rows, , drop = FALSE]
      
      errorMessage <- "No errors"
      
      y.invalid <- 0
      w.invalid <- 0
      o.invalid <- 0
      glm.saturation.invalid <- 0
      
      ###########################################################
      # CHECK MINIMUM GROUP SIZE
      ###########################################################
      
      if (nrow(group.data) < nfilter.tab) {
        
        group.results[[g]] <- list(
          valid = FALSE,
          errorMessage = "Group does not satisfy disclosure requirements"
        )
        
        next
      }
      
      ###########################################################
      # FIT INITIAL GLM (ONE ITERATION)
      ###########################################################
      
      formula2use <- stats::as.formula(formula)
      
      mod.glm.ds <- tryCatch(
        stats::glm(
          formula = formula2use,
          family = family,
          data = group.data,
          x = TRUE,
          y = TRUE,
          control = stats::glm.control(maxit = 1)
        ),
        error = function(e) NULL
      )
      
      if (is.null(mod.glm.ds)) {
        
        group.results[[g]] <- list(
          valid = FALSE,
          errorMessage = "Unable to initialise GLM for this group"
        )
        
        next
      }
      
      X.mat <- as.matrix(mod.glm.ds$x)
      y.vect <- as.vector(mod.glm.ds$y)
      
      dimX <- dim(X.mat)
      
      num.p <- dimX[2]
      num.N <- dimX[1]
      
      ###########################################################
      # FIRST DISCLOSURE TRAP: MODEL SATURATION
      ###########################################################
      
      if (num.p > nfilter.glm * num.N) {
        glm.saturation.invalid <- 1
      }
      
      ###########################################################
      # SECOND DISCLOSURE TRAP: RESPONSE VARIABLE
      ###########################################################
      
      unique.values.noNA.y <- unique(
        y.vect[stats::complete.cases(y.vect)]
      )
      
      if (length(unique.values.noNA.y) == 2) {
        
        tabvar <- table(y.vect)
        tabvar <- tabvar[tabvar >= 1]
        
        if (min(tabvar) < nfilter.tab) {
          y.invalid <- 1
        }
      }
      
      ###########################################################
      # THIRD DISCLOSURE TRAP: DESIGN MATRIX
      ###########################################################
      
      num.Xpar <- ncol(X.mat)
      
      Xpar.invalid <- rep(0, num.Xpar)
      
      for (pj in seq_len(num.Xpar)) {
        
        xcol <- X.mat[, pj]
        
        unique.values.noNA <- unique(
          xcol[stats::complete.cases(xcol)]
        )
        
        if (length(unique.values.noNA) == 2) {
          
          tabvar <- table(xcol)
          tabvar <- tabvar[tabvar >= 1]
          
          if (min(tabvar) < nfilter.tab) {
            Xpar.invalid[pj] <- 1
          }
        }
      }
      
      ###########################################################
      # FOURTH DISCLOSURE TRAP: WEIGHTS
      ###########################################################
      
      if (!is.null(weights)) {
        
        w.vect <- group.data[[weights]]
        
        if (is.null(w.vect)) {
          w.invalid <- 1
        } else {
          
          unique.values.noNA.w <- unique(
            w.vect[stats::complete.cases(w.vect)]
          )
          
          if (length(unique.values.noNA.w) == 2) {
            
            tabvar <- table(w.vect)
            tabvar <- tabvar[tabvar >= 1]
            
            if (min(tabvar) < nfilter.tab) {
              w.invalid <- 1
            }
          }
        }
      }
      
      ###########################################################
      # FIFTH DISCLOSURE TRAP: OFFSET
      ###########################################################
      
      if (!is.null(offset)) {
        
        o.vect <- group.data[[offset]]
        
        if (is.null(o.vect)) {
          o.invalid <- 1
        } else {
          
          unique.values.noNA.o <- unique(
            o.vect[stats::complete.cases(o.vect)]
          )
          
          if (length(unique.values.noNA.o) == 2) {
            
            tabvar <- table(o.vect)
            tabvar <- tabvar[tabvar >= 1]
            
            if (min(tabvar) < nfilter.tab) {
              o.invalid <- 1
            }
          }
        }
      }
      
      ###########################################################
      # FINAL VALIDITY CHECK
      ###########################################################
      
      valid <- !(
        y.invalid > 0 ||
          w.invalid > 0 ||
          o.invalid > 0 ||
          any(Xpar.invalid > 0) ||
          glm.saturation.invalid > 0
      )
      
      if (!valid) {
        errorMessage <- "STUDY DATA OR APPLIED MODEL INVALID FOR THIS GROUP"
      }
      
      group.results[[g]] <- list(
        valid = valid,
        dimX = dimX,
        coef.names = names(mod.glm.ds$coefficients),
        y.invalid = y.invalid,
        Xpar.invalid = Xpar.invalid,
        w.invalid = w.invalid,
        o.invalid = o.invalid,
        glm.saturation.invalid = glm.saturation.invalid,
        errorMessage = errorMessage
      )
    }
    
    #############################################################
    # MODULE 5: RETURN GROUP VALIDATION RESULTS
    #############################################################
    
    return(group.results)
  
}