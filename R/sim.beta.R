#' Simulated Z-scores for mediation analysis
#'
#' This dataset contains simulated Z-scores for the exposure--mediator effect (\code{beta1}) and the mediator--outcome effect (\code{beta2}).
#' The data were generated under a high-dimensional mediation setting with sample size \eqn{n = 500}, total number of mediators \eqn{J = 1000}, 100 true mediators, and the SS scenario (10 type-I nulls and 10 type-II nulls).
#'
#' @docType data
#'
#' @usage data("sim.beta")
#'
#' @format A data frame with 1000 observations on the following 2 variables:
#' \describe{
#'   \item{beta1}{Z-scores for the exposure--mediator effects.}
#'   \item{beta2}{Z-scores for the mediator--outcome effects.}
#' }
#'
#' @keywords datasets
#' 
#' @examples
#' data(sim.beta)
"sim.beta"