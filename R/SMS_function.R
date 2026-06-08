#' SMS: Symmetric Mediation Statistics for Powerful High-Dimensional Mediation Analysis
#' 
#' This function identifies potential mediators while controlling the false discovery rate (FDR).
#' 
#' @param beta1 Estimated exposure--feature effect sizes. Values may be provided as
#'   Z-scores (recommended) or as regression coefficients after feature standardization. 
#' @param beta2 Estimated feature--outcome effect sizes. Values may be provided as
#'   Z-scores (recommended) or as regression coefficients after feature standardization. 
#' @param p1 P-values from exposure--feature association tests. The default is NULL.
#' @param p2 P-values from feature--outcome association tests. The default is NULL.
#' @param sms_method Character string specifying the SMS statistic to use. Must be one of \code{"product"}, \code{"min"}, or \code{"omni"}. 
#'   The default is \code{"omni"}, which combines information from the \code{"product"} and \code{"min"} methods.
#' @param fdr_level The nominal FDR level. The default is 0.2. 
#' @param win_size One-sided window size used in the stabilization procedure. Must be a nonnegative integer. The default is 2. Stabilization can be diabled by setting \code{win_size=0}.
#' @param n_augment Number of augmented statistics used in the correction procedure. The default is 100000.
#' @param seed Single-value integer seed for the random generation of augmented statistics. The default is NULL, in which case an integer seed is
#'   generated internally at random. The seed is stored in the output object to enable reproducibility.
#' @param start_search Proportion of lower-ranked SMS statistics skipped before threshold search. Must be NULL or a value between 0 and 1. 
#' Larger values restrict the search to a smaller region and thus speed up computation. The default is NULL, in which case the search region is determined internally.
#' @param plot_sms Logical value indicating whether to display the distribution of the SMS statistics together with the selected cutoff. Defaults to TRUE.
#' @return a list consisting of 
#'   \item{idx_selected}{Indices of the selected mediators in the original feature list.}
#'   \item{rank_by_sms}{Ranks of the selected mediators based on their SMS statistics, starting from the largest SMS statistic and the strongest signal.}
#'   \item{seed}{Seed used to generate the augmented statistics}
#' @keywords high-dimensional mediation
#' @author Yi Wang <yiwang@stu.pku.edu.cn> and Yi-Juan Hu <yijuanhu@bicmr.pku.edu.cn>
#' @importFrom stats qnorm qbinom
#' @importFrom graphics hist abline
#' @export
#' @references Wang Y, Yan S, Wang H, Hu YJ. SMS: Symmetric Mediation Statistics for Powerful High-Dimensional Mediation Analysis. BioRxiv.
#' @examples
#' data(sim.beta)
#' sms.res <- sms(sim.beta$beta1, sim.beta$beta2) 

sms <- function(beta1,
                beta2,
                p1 = NULL,
                p2 = NULL, 
                sms_method = "omni",
                fdr_level = 0.2,
                win_size = 2,
                n_augment = 100000,
                seed = NULL,
                start_search = NULL,
                plot_sms = TRUE) {
    
    ## -----------------------------
    ## Check input values
    ## -----------------------------
    
    sms_method <- match.arg(sms_method, choices = c("omni", "product", "min"))
    
    if (!is.numeric(beta1) || !is.numeric(beta2)) {
        stop("'beta1' and 'beta2' must be numeric vectors.")
    }
    
    if (length(beta1) != length(beta2)) {
        stop("'beta1' and 'beta2' must have the same length.")
    }
    
    if (any(!is.finite(beta1)) || any(!is.finite(beta2))) {
        stop("'beta1' and 'beta2' must not contain NA, NaN, or Inf values.")
    }
    
    J <- length(beta1)
    if (J < 1) {
        stop("'beta1' and 'beta2' must contain at least one feature.")
    }
    
    if (!is.null(p1) || !is.null(p2)) {
        if (is.null(p1) || is.null(p2)) {
            stop("'p1' and 'p2' must either both be NULL or both be provided.")
        }
        
        if (!is.numeric(p1) || !is.numeric(p2)) {
            stop("'p1' and 'p2' must be numeric vectors.")
        }
        
        if (length(p1) != J || length(p2) != J) {
            stop("'p1' and 'p2' must have the same length as 'beta1' and 'beta2'.")
        }
        
        if (any(!is.finite(p1)) || any(!is.finite(p2))) {
            stop("'p1' and 'p2' must not contain NA, NaN, or Inf values.")
        }
        
        if (any(p1 <= 0 | p1 > 1) || any(p2 <= 0 | p2 > 1)) {
            stop("'p1' and 'p2' must be valid p-values in (0, 1].")
        }
    }
    
    if (!is.null(p1) && !is.null(p2)) {
        
        beta1 <- sign(beta1) * qnorm(p1 / 2, lower.tail = FALSE)
        beta2 <- sign(beta2) * qnorm(p2 / 2, lower.tail = FALSE)
        
    }
    
    if (!is.numeric(win_size) || length(win_size) != 1 ||
        win_size < 0 || win_size != floor(win_size)) {
        stop("'win_size' must be a non-negative integer.")
    }
    
    if (!is.numeric(n_augment) || length(n_augment) != 1 ||
        n_augment < 1 || n_augment != floor(n_augment)) {
        stop("'n_augment' must be a positive integer.")
    }
    n_augment_batch <- ceiling(n_augment / J)
    
    if (!is.null(start_search)) {
        if (!is.numeric(start_search) || length(start_search) != 1 ||
            start_search < 0 || start_search >= 1) {
            stop("'start_search' must be NULL or a number in [0, 1).")
        }
    }
    
    if (!is.numeric(fdr_level) || length(fdr_level) != 1 ||
        fdr_level <= 0 || fdr_level >= 1) {
        stop("'fdr_level' must be a number between 0 and 1.")
    }
    
    if (!is.logical(plot_sms) || length(plot_sms) != 1) {
        stop("'plot_sms' must be TRUE or FALSE.")
    }
    
    if (is.null(seed)) {
        seed <- sample(1:10^6, 1)
    }
    
    if (!is.numeric(seed) || length(seed) != 1 ||
        !is.finite(seed) || seed != floor(seed)) {
        stop("'seed' must be a single integer.")
    }
    
    
    #---------------------------
    # Construct SMS statistics
    #---------------------------
    
    if (sms_method == "omni" || sms_method == "product") {
        SMS_x <- beta1 * beta2
        SMS_null <- gen_null(beta1, beta2, n_augment_batch = n_augment_batch, seed = seed)
    }
    if (sms_method == "omni" || sms_method == "min") {
        SMS_min <- sign(beta1 * beta2) * pmin(abs(beta1), abs(beta2))
        SMS_null_min <- gen_null_min(beta1, beta2, n_augment_batch = n_augment_batch, seed = seed)
    }
    
    if (sms_method == "omni") {
        SMS <- sign(beta1 * beta2) * abs(SMS_x) * abs(SMS_min)
        SMS_null_abs <- abs(SMS_null) * abs(SMS_null_min)
    } else if (sms_method == "product") {
        SMS <- SMS_x
        SMS_null_abs <- abs(SMS_null)
    } else if (sms_method == "min") {
        SMS <- SMS_min
        SMS_null_abs <- abs(SMS_null_min)
    }
    
    
    #---------------------------
    # Search for the threshold
    #---------------------------
    
    if (is.null(start_search)) {
        start_idx <- J - (sum(SMS > abs(min(SMS))) * 5)
    } else {
        start_idx <- max(1, ceiling(J * start_search))
    }
    
    threshold_seq <- sort(unique(abs(SMS)))[start_idx:J]
    idx_selected <- NULL
    K <- length(threshold_seq)
    FDP_seq <- numeric(K)
    
    # Step 1: calculate the whole FDP sequence
    
    for (i in 1:K) {
        t <- threshold_seq[i]
        R_pos <- which(SMS > t)
        R_neg <- which(SMS < -t)
        if (length(R_neg) == 0) {
            prob <- sum(SMS_null_abs > t) / length(SMS_null_abs) / 2
            c <- qbinom(p = 1 - 2 * fdr_level,
                        size = J,
                        prob = prob)
            c <- max(1, c)
            w <- fdr_level * c
        } else {
            w <- 0
        }
        
        FDP_seq[i] <- (length(R_neg) + w) / max(length(R_pos), 1)
    }
    
    # Step 2: smooth FDP by (2k+1)-point moving average & find selected threshold using the smoothed FDP
    
    FDP_smooth <- rep(NA, K)
    
    for (i in 1:K) {
        left  <- max(1, i - win_size)
        right <- min(K, i + win_size)
        FDP_smooth[i] <- mean(FDP_seq[left:right])
        if (FDP_smooth[i] < fdr_level) {
            t <- threshold_seq[i]
            idx_selected <- which(SMS > t)
            break
        }
    }
    
    if (length(idx_selected) > 0) {
        rank_by_sms <- rank(-SMS[idx_selected])
    } else {
        rank_by_sms <- integer(0)
    }
    
    #----------------------------------------
    # Plot SMS statistics with the threshold
    #----------------------------------------
    
    if (plot_sms) {
        hist(
            SMS,
            breaks = 50,
            main = paste0("Distribution of SMS-", sms_method),
            xlab = "SMS statistic",
            col = "gray80"
        )
        
        abline(
            v = t,
            col = "red",
            lwd = 2,
            lty = 2
        )
    }
    
    return(list(idx_selected = idx_selected, 
                rank_by_sms = rank_by_sms,
                seed = seed))
    
} # sms


gen_null <- function(beta1,
                     beta2,
                     n_augment_batch = 200,
                     seed = 123) {
    
    stopifnot(length(beta1) == length(beta2))
    set.seed(seed)
    pool <- vector("list", n_augment_batch)
    
    for (b in 1:n_augment_batch) {
        beta2_perm <- sample(beta2)           # shuffle only beta2
        pool[[b]] <- beta1 * beta2_perm
    }
    unlist(pool, use.names = FALSE)           # pool together
    
} # gen_null


gen_null_min <- function(beta1,
                         beta2,
                         n_augment_batch = 200,
                         seed = 123) {
    
    stopifnot(length(beta1) == length(beta2))
    set.seed(seed)
    pool <- vector("list", n_augment_batch)
    for (b in 1:n_augment_batch) {
        beta2_perm <- sample(beta2)           # shuffle only beta2
        pool[[b]] <- sign(beta1 * beta2_perm) * pmin(abs(beta1), abs(beta2_perm))
    }
    unlist(pool, use.names = FALSE)           # pool together
    
} # gen_null_min


