context("Testing `sms` function")
library(SMStat)
library(testthat)

data(sim.beta)

# test
test_that("`sms` function provides expected results", {
  res <- sms(sim.beta$beta1, sim.beta$beta2, seed=123)
  expect_equal(head(res$idx_selected, 3), c(1, 2, 3))
  expect_equal(head(res$rank_by_sms, 3), c(19, 43, 29))
  expect_equal(length(res$rank_by_sms), 67)
})
