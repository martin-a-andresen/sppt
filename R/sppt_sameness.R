#' Test a robust S index against sameness
#'
#' @description
#' Tests whether two spatial patterns are more different than two realisations
#' of a single process would be: whether S is lower than sameness would
#' produce.
#'
#' **Permutation p-values** (the default in [sppt()]). Under sameness the
#' probability that unit \eqn{i} is flagged, \eqn{a_i}, is known exactly from
#' its permutation distribution, and it is often below `alpha` in units with
#' few events. Treating units as independent, the number of flagged units
#' follows a Poisson-binomial distribution with probabilities
#' \eqn{a_1, \ldots, a_n}, and the p-value is the probability that this
#' number is at least the observed number of flagged units. Because the
#' \eqn{a_i} are exact, the test does not assume that every unit attains
#' `alpha`. In null simulations (21 crime type pairs, 55 spatial layers,
#' annual counts) its rejection rate at `tau = 0.05` did not exceed 0.041.
#' [sppt()] passes the \eqn{a_i} as `flag_rates`.
#'
#' **Without flagging rates** (bootstrap p-values, or an S index computed
#' elsewhere). A proportion `alpha` of eligible units is taken to flag by
#' chance, so the number flagged is \eqn{\mathrm{Binomial}(n, \alpha)} and S
#' is centred at \eqn{1 - \alpha} with standard error
#' \eqn{\sqrt{\alpha(1 - \alpha)/n}}, where \eqn{n} is the number of eligible
#' units. This is the test of sppt 1.1.0. Where many units have few events it
#' is conservative, because discreteness lowers the realised flagging rate
#' below `alpha`.
#'
#' @param s_index Numeric. Observed robust S index.
#' @param n_sig Integer. Number of units flagged as dissimilar. Used for the
#'   exact tail; may be `NA`, in which case the normal approximation is used
#'   (without `flag_rates`) or it is recovered from `s_index` (with them).
#' @param n_eligible Integer. Number of units in the S index denominator, that
#'   is, the total less units empty in both patterns.
#' @param alpha Numeric in (0, 1). The unit-level significance level used in
#'   the spatial point pattern test. Default `0.05`.
#' @param tau Numeric in (0, 1). Significance level for the sameness test
#'   itself. This is a separate choice from `alpha`: `alpha` governs when an
#'   individual unit is flagged, `tau` governs how much of the lower tail of
#'   the null distribution of S is treated as ordinary. Default `0.05`.
#' @param exact Logical or `NULL`. Without `flag_rates`: use the exact
#'   binomial tail rather than the normal approximation. `NULL` (default)
#'   selects the exact test when `n_eligible < 200`, where the two diverge
#'   materially and the normal approximation is anti-conservative.
#' @param flag_rates Numeric vector or `NULL`. The probability under sameness
#'   that each eligible unit is flagged, one value per eligible unit. When
#'   given, the Poisson-binomial test is used. Default `NULL`.
#'
#' @return A list of class `sppt_sameness` with elements `s_index`,
#'   `n_eligible`, `alpha`, `tau`, `s_expected`, `se`, `threshold` (the
#'   smallest S that counts as the same), `z`, `p_value`, `method`, `same`
#'   (`TRUE` when the two patterns are no more different than two
#'   realisations of one process) and `n_sig`.
#'
#' @references
#' Andresen, M.A. (2027). Properties of the spatial point pattern test:
#' Unit-level performance, error geography, and cluster-level inference
#' across scales. *Journal of Criminal Justice*, 108, Article 102802.
#' \doi{10.1016/j.jcrimjus.2026.102802}
#'
#' @seealso [sppt()]
#' @examples
#' sppt_sameness(s_index = 0.90, n_sig = 20, n_eligible = 200, alpha = 0.05)
#' # Units with few events flag less often than alpha by chance
#' sppt_sameness(s_index = 0.90, n_sig = 20, n_eligible = 200, alpha = 0.05,
#'               flag_rates = rep(c(0.05, 0.02), each = 100))
#'
#' @export
sppt_sameness <- function(s_index, n_sig, n_eligible, alpha = 0.05,
                          tau = 0.05, exact = NULL, flag_rates = NULL) {

  out <- list(s_index = s_index, n_eligible = n_eligible, alpha = alpha,
              tau = tau, s_expected = NA_real_, se = NA_real_,
              threshold = NA_real_, z = NA_real_, p_value = NA_real_,
              method = NA_character_, same = NA)

  if (length(s_index) != 1L || is.na(s_index) ||
      length(n_eligible) != 1L || is.na(n_eligible) || n_eligible < 1L ||
      length(alpha) != 1L || is.na(alpha) || alpha <= 0 || alpha >= 1)
    return(out)

  if (!is.null(flag_rates)) {
    a <- flag_rates[!is.na(flag_rates)]
    if (length(a) != n_eligible || any(a < 0 | a > 1))
      stop("`flag_rates` must hold one probability per eligible unit.",
           call. = FALSE)
    if (is.na(n_sig)) n_sig <- round((1 - s_index) * n_eligible)
    f    <- pb_pmf(a[a > 0])
    tail <- rev(cumsum(rev(f)))          # tail[j] = P(flagged >= j - 1)
    p    <- if (n_sig + 1L <= length(tail)) min(tail[n_sig + 1L], 1) else 0
    s_exp <- 1 - sum(a) / n_eligible
    se    <- sqrt(sum(a * (1 - a))) / n_eligible
    # Largest number flagged that still counts as the same
    c_max <- max(which(tail >= tau)) - 1L
    out$threshold <- 1 - c_max / n_eligible
    out$z         <- if (se > 0) (s_index - s_exp) / se else NA_real_
    out$method    <- "Poisson-binomial"
  } else {
    if (is.null(exact)) exact <- n_eligible < 200L
    use_exact <- isTRUE(exact) && !is.na(n_sig)
    s_exp <- 1 - alpha
    se    <- sqrt(alpha * (1 - alpha) / n_eligible)
    out$threshold <- s_exp - stats::qnorm(1 - tau) * se
    out$z         <- (s_index - s_exp) / se
    # One-sided: is S LOWER than sameness would produce?
    p <- if (use_exact) {
      # P(flagged >= n_sig) under Binomial(n_eligible, alpha)
      stats::pbinom(n_sig - 1L, size = n_eligible, prob = alpha,
                    lower.tail = FALSE)
    } else {
      stats::pnorm(out$z)
    }
    out$method <- if (use_exact) "exact binomial" else "normal"
  }

  out$s_expected <- s_exp
  out$se         <- se
  out$p_value    <- p
  out$same       <- p >= tau
  out$n_sig      <- if (is.na(n_sig)) NA_integer_ else as.integer(n_sig)
  class(out) <- c("sppt_sameness", "list")
  out
}

#' @rdname sppt_sameness
#' @param x A result of `sppt_sameness()`.
#' @param ... Unused.
#' @export
print.sppt_sameness <- function(x, ...) {
  cat("\n", rule_line(), "Sameness Test\n", rule_line(), sep = "")
  if (is.na(x$p_value)) {
    cat(field_lines("Result", "not computed (check the inputs)"))
  } else {
    cat(field_lines("S index", sprintf(
      "%.4f%s, alpha = %.3f", x$s_index,
      if (is.na(x$n_sig)) sprintf(" (%d eligible units)", x$n_eligible) else
        sprintf(" (%d of %d units flagged)", x$n_sig, x$n_eligible),
      x$alpha)))
    cat(field_lines("Sameness", sprintf(
      "S = %.4f expected; S >= %.4f needed at tau = %.2f", x$s_expected,
      x$threshold, x$tau)))
    cat(field_lines("p-value", sprintf(
      "%s (%s); %s", fmt_p(x$p_value), x$method,
      if (x$same) "no more different than two realisations of one process"
      else "more different than two realisations of one process")))
  }
  cat(rule_line())
  invisible(x)
}
