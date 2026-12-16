#' Calculate spatial statistics for study data
#'
#' Processes spatial study data by filtering cases based on their network
#' neighbourhood, aggregating participants by spatial location, and calculating
#' a spatial surface of log relative risk, case intensity or prevalence using
#' Gaussian kernel smoothing.
#'
#' @param study A data.table containing study records with columns
#'   \code{matrix_row_id}, \code{x}, \code{y}, and a binary case indicator
#'   column if the dataset contains both cases and negative observations.
#'   Coordinates must be expressed in metres.
#' @param case_var A character string specifying the name of the binary
#'   case indicator column, where 1 represents a case and 0 represents a
#'   negative observation. If NULL, all observations are treated as cases.
#'   Default is "case".
#' @param h A positive numeric value specifying the Gaussian kernel bandwidth
#'   in metres. Default is 400.
#' @param statistic A character string specifying the spatial statistic
#'   to calculate. Options are:
#'   \itemize{
#'     \item \code{"risk"}: Log ratio of the normalised kernel densities
#'       of cases and negative observations.
#'     \item \code{"intensity"}: Kernel-smoothed case density expressed
#'       as cases per square kilometre.
#'     \item \code{"prevalence"}: Ratio of kernel-smoothed case counts
#'       to kernel-smoothed participant counts.
#'   }
#'   Default is "risk".
#' @param min_count An integer specifying the minimum number of relevant
#'   observations required within a Euclidean distance of \code{h} metres
#'   from each grid point. The relevant observations are negatives for
#'   risk, cases for intensity, and participants for prevalence.
#'   Grid points below this threshold are excluded. Default is 5.
#'
#' @details
#' Cases are retained only if they have at least five other cases within
#' their 5 km network neighbourhood, including other cases at the same
#' matrix row. Negative observations are retained without this filtering.
#'
#' Retained cases and negative observations are combined and aggregated
#' by \code{matrix_row_id}, \code{x}, and \code{y} to obtain participant,
#' case and negative observation counts at each spatial location.
#'
#' Spatial statistics are calculated on a regular grid with a resolution
#' of 50 metres using Gaussian kernel smoothing. Grid points that do not
#' satisfy the minimum observation count criterion are excluded from the
#' resulting surface.
#'
#' The function requires the following objects to be available in its
#' enclosing environment:
#' \itemize{
#'   \item \code{D}: A 5 km network distance matrix whose row and column
#'     indices correspond to \code{matrix_row_id}. Non-zero entries
#'     identify neighbouring locations. The diagonal is assumed to be zero.
#'   \item \code{view}: A named numeric vector specifying the spatial
#'     extent of the grid, containing \code{xmin}, \code{ymin},
#'     \code{xmax}, and \code{ymax}.
#' }
#'
#' Intensity can be calculated for both case-only and binary outcome
#' datasets. Risk requires both retained cases and negative observations.
#' Prevalence requires a meaningful participant denominator and is
#' calculated using retained participants only.
#'
#' @return A list containing:
#' \describe{
#'   \item{cases}{A data.table containing retained case observations.}
#'   \item{negatives}{A data.table containing negative observations.}
#'   \item{by_row}{A data.table containing aggregated spatial observations
#'     with columns \code{matrix_row_id}, \code{x}, \code{y},
#'     \code{n} (participant count), \code{cases} (case count), and
#'     \code{negatives} (negative observation count).}
#'   \item{surface}{A data.table containing grid coordinates \code{x}
#'     and \code{y}, and the calculated spatial statistic \code{value},
#'     after applying the minimum observation count threshold.}
#' }
#'
#' @note
#' The returned objects can be used to generate point, hexagon and surface
#' plots. The function itself does not generate plots.
#'
#' Removing cases before calculating prevalence may bias prevalence
#' estimates. The filtering and minimum count criteria do not guarantee
#' disclosure-safe outputs, particularly for individual-level records
#' and location-level counts.
#'
#' @examples
#' \dontrun{
#' risk <- spatialPlotDS(
#'   D, study1, mapping,
#'   pos, basemap, area = "east",
#'   case_var = "case", h = 800,
#'   statistic = "risk", min_count = 5, grid
#' )
#' 
#' # Case intensity
#' intensity <- spatialPlotDS(
#'   D,study2, mapping,
#'   pos, basemap, area = "east",
#'   case_var = NULL, h = 500,
#'   statistic = "intensity", min_count = 5, grid
#' )
#' 
#' # Prevalence
#' prevalence <- spatialPlotDS(
#'   D, study3, mapping,
#'   pos, basemap, area = "east",
#'   case_var = "case", h = 400,
#'   statistic = "prevalence", min_count = 20, grid
#' )
#' @export
# risk <- visualise.stat(study1,  case_var = "case", h = 800, statistic = "risk", min_count = 5)
# intensity <- visualise.stat(study2, case_var = NULL, h=500, statistic = "intensity", min_count = 5)
# prevelance <- visualise.stat(study3, h=400, statistic = "prevalence", min_count = 20)
spatialPlotDS <- function(D,
                          study,
                          mapping,
                          pos,
                          basemap,
                          area,
                          case_var,
                          h,
                          statistic,
                          min_count,
                          xmin,
                          ymin,
                          xmax,
                          ymax) {
  
  # Convert to data frames
  study <- as.data.frame(study)
  mapping <- as.data.frame(mapping)
  pos <- as.data.frame(pos)
  
  # Make view
  window <- c(xmin = xmin, ymin = ymin,
              xmax = xmax, ymax = ymax)
  
  view <- window + c(-1000, -1000, 1000, 1000)
  
  grid <- expand.grid(
    x = seq(view["xmin"] + 25, view["xmax"] - 25, by = 50),
    y = seq(view["ymin"] + 25, view["ymax"] - 25, by = 50)
  )
  
  # Retain positions within the view
  # pos <- pos[pos$area == area, ]
  
  pos <- pos[pos$x >= view["xmin"] &
               pos$x < view["xmax"] &
               pos$y >= view["ymin"] &
               pos$y < view["ymax"], ]
  
  study <- merge(study, mapping, by = "cell_id")
  study <- merge(study, pos, by = "matrix_row_id")
  
  # Extract cases and negative observations
  if (is.null(case_var)) {
    
    cases <- study
    cases$case <- rep(1L, nrow(cases))
    negatives <- cases[0, ]
    
  } else {
    
    cases <- study[which(study[[case_var]] == 1), ]
    negatives <- study[which(study[[case_var]] == 0), ]
    
    cases$case <- rep(1L, nrow(cases))
    negatives$case <- rep(0L, nrow(negatives))
  }
  
  # Define keep_cases
  keep_cases <- function(case_rows, k = 5) {
    
    cases_per_row <- tabulate(case_rows, nbins = ncol(D))
    
    cases_within_5km <- as.vector(
      (D != 0) %*% cases_per_row
    )
    
    other_cases <- cases_within_5km[case_rows] +
      cases_per_row[case_rows] - 1
    
    other_cases >= k
  }
  
  # Retain cases with at least k other cases within 5 km
  cases <- cases[keep_cases(cases$matrix_row_id), ]
  
  # Combine retained cases and negative observations
  study <- rbind(cases, negatives)
  
  if (nrow(study) == 0) {
    stop("No observations remain after filtering.")
  }
  
  # Count participants and cases on each matrix row
  by_row <- aggregate(
    cbind(
      n = rep(1L, nrow(study)),
      cases = study$case,
      negatives = as.integer(study$case == 0)
    ),
    by = list(
      matrix_row_id = study$matrix_row_id,
      x = study$x,
      y = study$y
    ),
    FUN = sum
  )
  
  # Define grid sum
  grid_sum <- function(px, py, w, h,
                       kernel = c("gaussian", "count")) {
    
    kernel <- match.arg(kernel)
    
    out <- numeric(nrow(grid))
    
    chunks <- split(
      seq_len(nrow(grid)),
      ceiling(seq_len(nrow(grid)) / 2000)
    )
    
    for (grid_rows in chunks) {
      
      sq_dist <- outer(grid$x[grid_rows], px, "-")^2 +
        outer(grid$y[grid_rows], py, "-")^2
      
      if (kernel == "gaussian") {
        
        kernel_weights <- exp(-sq_dist / (2 * h^2))
        
      } else {
        
        kernel_weights <- sq_dist <= h^2
      }
      
      out[grid_rows] <- drop(kernel_weights %*% w)
    }
    
    out
  }
  
  # Common kernel smoothing of cases
  smoothed_cases <- grid_sum(
    by_row$x, by_row$y, by_row$cases, h
  )
  
  # Initialise surface
  surface <- grid[, c("x", "y")]
  
  if (statistic == "risk") {
    
    if (sum(by_row$cases) == 0 ||
        sum(by_row$negatives) == 0) {
      stop("Risk requires both cases and negative observations.")
    }
    
    smoothed_negatives <- grid_sum(
      by_row$x, by_row$y, by_row$negatives, h
    )
    
    case_density <- smoothed_cases / sum(by_row$cases)
    negative_density <- smoothed_negatives / sum(by_row$negatives)
    
    surface$value <- log(
      pmax(case_density, 1e-12) /
        pmax(negative_density, 1e-12)
    )
    
    nearby <- grid_sum(
      by_row$x, by_row$y, by_row$negatives, h, "count"
    )
    
  } else if (statistic == "intensity") {
    
    surface$value <- smoothed_cases / (2 * pi * h^2) * 1e6
    
    nearby <- grid_sum(
      by_row$x, by_row$y, by_row$cases, h, "count"
    )
    
  } else if (statistic == "prevalence") {
    
    if (is.null(case_var)) {
      stop("Prevalence requires a binary outcome variable.")
    }
    
    smoothed_participants <- grid_sum(
      by_row$x, by_row$y, by_row$n, h
    )
    
    surface$value <- smoothed_cases /
      pmax(smoothed_participants, 1e-9)
    
    nearby <- grid_sum(
      by_row$x, by_row$y, by_row$n, h, "count"
    )
    
  } else {
    
    stop("Invalid statistic")
  }
  
  # Apply disclosure threshold
  surface <- surface[nearby >= min_count, ]
  
  result <- list(
    cases = cases,
    negatives = negatives,
    by_row = by_row,
    surface = surface,
    basemap = basemap
  )
  
  return(result)
}