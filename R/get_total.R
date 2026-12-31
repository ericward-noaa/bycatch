#' get_total is a helper function to return a matrix of total estimated bycatch
#'
#' @param fitted_model Data and fitted model returned from estimation
#'
#' @return matrix (MCMC draws x time steps) of posterior predictive values for total bycatch (observed + unobserved)
#'
#' @export
#' @importFrom rstan extract
#'
#' @examples
#' \donttest{
#' d <- data.frame(
#'   "Year" = 2002:2014,
#'   "Takes" = c(0, 0, 0, 0, 0, 0, 0, 0, 1, 3, 0, 0, 0),
#'   "expansionRate" = c(24, 22, 14, 32, 28, 25, 30, 7, 26, 21, 22, 23, 27),
#'   "Sets" = c(391, 340, 330, 660, 470, 500, 330, 287, 756, 673, 532, 351, 486)
#' )
#' fit <- fit_bycatch(Takes ~ 1,
#'   data = d, time = "Year",
#'   effort = "Sets",
#'   family = "poisson",
#'   expansion_rate = "expansionRate",
#'   time_varying = FALSE
#' )
#' total <- get_total(fit)
#'
#' # Calculate total bycatch summaries
#' total_mean <- colMeans(total)
#' total_quantiles <- apply(total, 2, quantile, probs = c(0.025, 0.975))
#' }
get_total <- function(fitted_model) {
  # Get expanded estimates for unobserved effort
  expanded_estimates <- get_expanded(fitted_model)

  # y_new / y_new_real have one column per calendar time step -- n_year in
  # fitting.R, which is length(seq(min(time), max(time))) -- and not one column
  # per row of data. Aggregate the observed takes onto the same time steps.
  observed_by_time <- obs_takes_by_time(fitted_model,
                                        ncol(expanded_estimates))

  total_estimates <- sweep(expanded_estimates, 2, observed_by_time, "+")

  return(total_estimates)
}

# Total observed takes per calendar time step, summed over every data stream.
# n_time is the number of time steps the Stan model returned. Time steps with no
# rows in the data get zero. Indexing follows fitting.R: time - min(time) + 1.
obs_takes_by_time <- function(fitted_model, n_time) {
  d <- fitted_model$data
  time_values <- d[[fitted_model$time]]
  time_idx <- time_values - min(time_values) + 1

  streams <- fitted_model$events
  if (isTRUE(fitted_model$multi_stream)) {
    streams <- c(streams,
                 fitted_model$stream_info$takes_em,
                 fitted_model$stream_info$takes_both)
  }

  obs_by_time <- rep(0, n_time)
  for (stream in streams) {
    for (i in seq_len(nrow(d))) {
      obs_by_time[time_idx[i]] <- obs_by_time[time_idx[i]] + d[[stream]][i]
    }
  }

  return(obs_by_time)
}
