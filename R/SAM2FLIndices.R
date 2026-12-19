# SAM2FLIndices.R - Convert stockassessment results to FLIndices
# FLSAM/R/SAM2FLIndices.R

# Copyright European Union, 2024
# Distributed under the terms of the European Union Public Licence (EUPL) V.1.1.

#' Convert stockassessment results to FLIndices
#'
#' Creates FLIndices objects from stockassessment dat, conf, and fit objects.
#' Populates the index slot with fitted values and sel.pattern with 
#' estimated catchabilities.
#'
#' @param fit stockassessment fit object (output from sam.fit)
#' @param dat stockassessment data object 
#' @param conf stockassessment configuration object
#' @param use_obs logical, use observed values (TRUE) or fitted values (FALSE) for index slot
#'
#' @return FLIndices object with index and sel.pattern slots populated
#'
#' @examples
#' \dontrun{
#' # After running SAM
#' fit <- sam.fit(dat, conf, par)
#' indices <- SAM2FLIndices(fit, dat, conf)
#' }
#'
#' @export

SAM2FLIndices <- function(fit, dat, conf, use_obs = TRUE) {
  
  # Get survey fleet indices (fleet types > 0)
  survey_fleets <- which(dat$fleetTypes > 0)
  n_surveys <- length(survey_fleets)
  
  if(n_surveys == 0) {
    stop("No survey fleets found in dat$fleetTypes")
  }
  
  # Get fleet names
  fleet_names <- attr(dat, "fleetNames")
  if(is.null(fleet_names)) {
    fleet_names <- paste0("Survey_", seq_len(n_surveys))
  } else {
    fleet_names <- fleet_names[survey_fleets]
  }
  
  # Create list to hold FLIndex objects
  idx_list <- list()
  
  # Loop through each survey
  for(i in seq_along(survey_fleets)) {
    
    fleet_idx <- survey_fleets[i]
    
    # Get observations for this fleet
    obs_idx <- which(dat$aux[, "fleet"] == fleet_idx)
    
    # Extract years, ages, and values
    obs_data <- data.frame(
      year = dat$aux[obs_idx, "year"],
      age = dat$aux[obs_idx, "age"],
      obs = exp(dat$logobs[obs_idx]),
      fitted = exp(fit$rep$predObs[obs_idx])
    )
    
    # Get age range for this survey
    min_age <- min(obs_data$age)
    max_age <- max(obs_data$age)
    ages <- min_age:max_age
    
    # Get year range
    years <- sort(unique(obs_data$year))
    min_year <- min(years)
    max_year <- max(years)
    
    # Create FLQuant for index
    if(use_obs) {
      index_data <- obs_data$obs
    } else {
      index_data <- obs_data$fitted
    }
    
    # Create matrix for FLQuant
    index_mat <- matrix(NA, 
                        nrow = length(ages), 
                        ncol = length(years),
                        dimnames = list(age = as.character(ages),
                                       year = as.character(years)))
    
    # Fill matrix with data
    for(j in seq_len(nrow(obs_data))) {
      age_char <- as.character(obs_data$age[j])
      year_char <- as.character(obs_data$year[j])
      if(age_char %in% rownames(index_mat) && year_char %in% colnames(index_mat)) {
        index_mat[age_char, year_char] <- index_data[j]
      }
    }
    
    # Create FLQuant for index
    index_flq <- FLQuant(index_mat,
                         dimnames = list(age = as.character(ages),
                                       year = as.character(years),
                                       unit = "unique",
                                       season = "all",
                                       area = "unique",
                                       iter = "1"))
    
    # Extract catchability (selection pattern) from fit
    # Get catchability parameters for this survey
    q_idx <- conf$keyLogFpar[fleet_idx, ]
    q_idx <- q_idx[q_idx >= 0] + 1  # +1 because R indexing starts at 1
    
    # Extract catchability values (selection pattern)
    if(length(q_idx) > 0 && !is.null(fit$pl$logFpar)) {
      q_values <- exp(fit$pl$logFpar[q_idx])
      
      # Create FLQuant for sel.pattern
      sel_ages <- ages[seq_along(q_idx)]
      sel_mat <- matrix(NA, 
                        nrow = length(ages), 
                        ncol = 1,
                        dimnames = list(age = as.character(ages),
                                       year = "all"))
      sel_mat[as.character(sel_ages), ] <- q_values
      
      sel_pattern <- FLQuant(sel_mat,
                            dimnames = list(age = as.character(ages),
                                          year = "all",
                                          unit = "unique",
                                          season = "all",
                                          area = "unique",
                                          iter = "1"))
    } else {
      # No catchability estimated, create empty sel.pattern
      sel_pattern <- FLQuant(NA,
                            dimnames = list(age = as.character(ages),
                                          year = "all",
                                          unit = "unique",
                                          season = "all",
                                          area = "unique",
                                          iter = "1"))
    }
    
    # Create index variance (if available)
    obs_var_idx <- conf$keyVarObs[fleet_idx, ]
    obs_var_idx <- obs_var_idx[obs_var_idx >= 0] + 1
    
    if(length(obs_var_idx) > 0 && !is.null(fit$pl$logSdLogObs)) {
      var_values <- exp(fit$pl$logSdLogObs[obs_var_idx])^2
      
      var_ages <- ages[seq_along(obs_var_idx)]
      var_mat <- matrix(NA,
                       nrow = length(ages),
                       ncol = length(years),
                       dimnames = list(age = as.character(ages),
                                     year = as.character(years)))
      
      # Replicate variance across years (time-invariant)
      for(year_char in as.character(years)) {
        var_mat[as.character(var_ages), year_char] <- var_values
      }
      
      index_var <- FLQuant(var_mat,
                          dimnames = list(age = as.character(ages),
                                        year = as.character(years),
                                        unit = "unique",
                                        season = "all",
                                        area = "unique",
                                        iter = "1"))
    } else {
      index_var <- FLQuant(NA, dimnames = dimnames(index_flq))
    }
    
    # Get survey timing (if available)
    survey_time <- attr(dat$surveys[[i]], "time")
    if(is.null(survey_time)) {
      survey_time <- c(0, 0)
    }
    
    # Create FLIndex object
    idx <- FLIndex(index = index_flq,
                   name = fleet_names[i],
                   desc = paste("Survey", fleet_names[i], "from SAM"))
    
    # Add sel.pattern
    sel.pattern(idx) <- sel_pattern
    
    # Add index.var
    index.var(idx) <- index_var
    
    # Set range
    range(idx) <- c(min = min_age, max = max_age,
                   plusgroup = NA,
                   minyear = min_year, maxyear = max_year,
                   startf = survey_time[1], endf = survey_time[2])
    
    # Determine type
    if(length(ages) == 1 || all(ages == -1)) {
      type(idx) <- "biomass"
    } else {
      type(idx) <- "number"
    }
    
    # Add to list
    idx_list[[fleet_names[i]]] <- idx
  }
  
  # Convert to FLIndices
  indices <- FLIndices(idx_list)
  
  return(indices)
}
