# Observed takes have to be aggregated onto the same calendar time steps the
# Stan model returns (n_year = length(seq(min(time), max(time))) in fitting.R),
# not onto the rows of the data frame. These run without fitting a model.

library(testthat)
library(bycatch)

fake_fit <- function(d, multi = FALSE, stream_info = list()) {
  list(data = d, time = "Year", events = "Takes",
       multi_stream = multi, stream_info = stream_info)
}

test_that("observed takes land on the right year when a year is missing", {
  # 2008 absent: no observer programme that year, so no row
  d <- data.frame(
    Year = c(2002:2007, 2009:2014),
    Takes = c(0, 0, 0, 0, 0, 0, 1, 3, 0, 0, 0, 2)
  )
  n_year <- length(seq(min(d$Year), max(d$Year))) # 13, while nrow(d) is 12

  expect_equal(
    obs_takes_by_time(fake_fit(d), n_year),
    c(0, 0, 0, 0, 0, 0, 0, 1, 3, 0, 0, 0, 2)
  )
  expect_equal(
    obs_takes_by_time(fake_fit(d, multi = TRUE), n_year),
    c(0, 0, 0, 0, 0, 0, 0, 1, 3, 0, 0, 0, 2)
  )
  # nothing is lost off the end of the series
  expect_equal(sum(obs_takes_by_time(fake_fit(d), n_year)), sum(d$Takes))
})

test_that("several rows in one year are summed, not spread over later years", {
  d <- data.frame(
    Year = rep(2002:2007, each = 2),
    Takes = c(0, 0, 0, 0, 0, 0, 1, 3, 0, 0, 0, 2)
  )
  n_year <- length(seq(min(d$Year), max(d$Year))) # 6, while nrow(d) is 12

  expect_equal(
    obs_takes_by_time(fake_fit(d), n_year),
    c(0, 0, 0, 4, 0, 2)
  )
  expect_equal(sum(obs_takes_by_time(fake_fit(d), n_year)), sum(d$Takes))
})

test_that("extra data streams are added to the same time steps", {
  d <- data.frame(
    Year = c(2002:2007, 2009:2014),
    Takes = c(0, 0, 0, 0, 0, 0, 1, 3, 0, 0, 0, 2),
    Takes_em = c(0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0)
  )
  n_year <- length(seq(min(d$Year), max(d$Year)))

  expect_equal(
    obs_takes_by_time(fake_fit(d, multi = TRUE,
                               stream_info = list(takes_em = "Takes_em")),
                      n_year),
    c(0, 0, 0, 0, 0, 0, 0, 1, 4, 0, 0, 0, 2)
  )
})

test_that("one row per year with no gaps is unchanged", {
  d <- data.frame(
    Year = 2002:2014,
    Takes = c(0, 0, 0, 0, 0, 0, 0, 0, 1, 3, 0, 0, 0)
  )
  expect_equal(obs_takes_by_time(fake_fit(d), nrow(d)), d$Takes)
})
