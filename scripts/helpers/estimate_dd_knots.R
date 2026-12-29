#' Estimate degree-day knots and slopes by constrained nonlinear least squares
#'
#' Three-segment piecewise-linear degree-day model with unit fixed effects. The knots and
#' slopes are chosen together to minimize the sum of squared residuals, subject to sign
#' limits on the slopes. For given knots the model is linear, so the fixed effects and
#' controls are partialled out once and the fit is searched over the knots only. A slope
#' that would break its sign limit is held at zero.
#'
#' @param data Data frame, one row per unit and period.
#' @param outcome Outcome column, already transformed (e.g. "lny").
#' @param unit Fixed-effect column (e.g. county, farm).
#' @param time Time column (e.g. year).
#' @param controls One-sided formula for the other regressors, or NULL.
#' @param weights Weight column, or NULL for equal weights.
#' @param by Grouping column to estimate separately (e.g. cluster), or NULL.
#' @param dd_prefix Prefix of the cumulative degree-day columns; dday10 = degree days above 10.
#' @param dd_base Temperature where the lowest segment starts.
#' @param lower_knot NULL estimates the lower knot; a number fixes it.
#' @param lower_range Search range for the lower knot, used when lower_knot is NULL.
#' @param upper_range Search range for the upper knot.
#' @param min_gap Minimum distance between the knots.
#' @param slope_signs Low, middle, high segment: 1 = zero or positive, -1 = zero or negative,
#'   0 = unrestricted.
#' @param grid_step Spacing of the first search, in degrees.
#' @param tol Precision of the final knots, in degrees.
#' @param n_boot Number of bootstrap draws.
#' @param boot_block Column whose values are resampled as whole blocks.
#' @param boot_draws Optional named list of pre-drawn blocks, used instead of n_boot.
#' @param conf_level Confidence level of the percentile intervals.
#' @param seed Random seed for n_boot.
#'
#' @return List: estimates (one row per group), controls, boot and boot_controls (every draw),
#'   intervals, and flags (knots at a search limit, slopes held at zero).
#' @export
estimate_dd_knots <- function(data, outcome, unit, time, controls = NULL, weights = NULL, by = NULL,
                              dd_prefix = "dday", dd_base = 0,
                              lower_knot = NULL, lower_range = NULL, upper_range, min_gap = 3,
                              slope_signs = c(1, 1, -1), grid_step = 1, tol = 0.1,
                              n_boot = 0, boot_block = time, boot_draws = NULL, conf_level = 0.95, seed = NULL){

  #-----------------------------------------------
  # Data prep                                  ####
  data <- as.data.frame(data)
  if(!is.null(lower_knot)) lower_range <- c(lower_knot, lower_knot)
  if(is.null(lower_range)) stop("give lower_knot, or lower_range to estimate it")

  dd_cols <- sort(names(data)[grepl(paste0("^", dd_prefix, "[0-9]+$"), names(data))])
  temps   <- as.numeric(gsub(dd_prefix, "", dd_cols))
  dd_cols <- dd_cols[temps >= dd_base]; temps <- temps[temps >= dd_base]
  if(upper_range[2] > max(temps) | lower_range[1] < dd_base) stop("knot ranges are outside the degree-day columns")

  data$w_   <- if(is.null(weights)) 1 else data[, weights]
  data$grp_ <- if(is.null(by)) "all" else as.character(data[, by])
  data <- data[complete.cases(data[c(outcome, unit, boot_block, "w_", dd_cols, all.vars(controls))]),]

  # "0000" is the full sample; the other draws are resampled blocks
  if(is.null(boot_draws) & n_boot > 0){
    if(!is.null(seed)) set.seed(seed)
    blocks <- sort(unique(data[, boot_block]))
    boot_draws <- lapply(1:n_boot, function(b) sample(blocks, length(blocks), replace = TRUE))
    names(boot_draws) <- stringr::str_pad(1:n_boot, 4, pad = "0")
  }
  draws <- c(list("0000" = unique(data[, boot_block])), boot_draws)

  # candidate pairs for the first search
  grid <- expand.grid(lower = unique(c(seq(lower_range[1], lower_range[2], grid_step), lower_range[2])),
                      upper = unique(c(seq(upper_range[1], upper_range[2], grid_step), upper_range[2])))
  grid <- grid[grid$upper - grid$lower >= min_gap,]

  # which slopes are free (the rest are held at zero); an unrestricted slope is never held
  free <- expand.grid(low = c(T,F), mid = c(T,F), high = c(T,F))
  free <- as.matrix(free[apply(free, 1, function(f) all(f | slope_signs != 0)),])

  #-----------------------------------------------
  # Estimation: one group x draw at a time     ####
  res <- lapply(
    sort(unique(data$grp_)),
    function(gg){
      # gg <- "all"
      d <- data[data$grp_ %in% gg,]
      X <- as.matrix(d[dd_cols])/1000
      Z <- if(is.null(controls)) NULL else model.matrix(controls, d)[, -1, drop = FALSE]
      Z <- Z[, colSums(Z != 0) > 0, drop = FALSE]
      zscale <- apply(abs(Z), 2, max)
      A <- cbind(d[, outcome], X, sweep(Z, 2, zscale, "/"))
      xx <- 1 + 1:length(dd_cols); zz <- setdiff(1:ncol(A), c(1, xx))

      lapply(
        names(draws),
        function(b){
          # b <- "0000"
          w  <- d$w_*as.numeric(table(factor(draws[[b]], levels = unique(d[, boot_block])))[as.character(d[, boot_block])])
          id <- as.character(d[, unit])[w > 0]
          a  <- A[w > 0,]; w <- w[w > 0]

          # Partial out the fixed effects, then the controls
          a <- (a - (rowsum(a*w, id)/c(rowsum(w, id)))[id,])*sqrt(w)
          G <- crossprod(a); S <- G; B <- NULL
          if(length(zz) > 0){
            B <- MASS::ginv(G[zz, zz], tol = 1e-13) %*% G[zz, c(1, xx)]
            S <- G[c(1, xx), c(1, xx)] - G[c(1, xx), zz] %*% B
          }

          # Slopes and sum of squares at each candidate pair
          fit_pairs <- function(pairs){
            lo <- spline_weights(temps, pairs$lower); up <- spline_weights(temps, pairs$upper)
            t(sapply(1:nrow(pairs), function(i){
              L  <- cbind((temps %in% dd_base) - lo[, i], lo[, i] - up[, i], up[, i])
              XX <- crossprod(L, S[xx, xx] %*% L); Xy <- crossprod(L, S[xx, 1])
              best <- c(rss = Inf, 0, 0, 0)
              for(k in 1:nrow(free)){
                f <- free[k,]; bb <- c(0, 0, 0)
                if(any(f)) bb[f] <- solve(XX[f, f], Xy[f])
                rss <- S[1, 1] - 2*sum(bb*Xy) + sum(bb*(XX %*% bb))
                if(all(slope_signs*bb >= 0) & rss < best[1]) best <- c(rss, bb)
              }
              c(pairs$lower[i], pairs$upper[i], best)
            }))
          }

          # Coarse search, then search finely around the three best pairs
          fit  <- fit_pairs(grid)
          top  <- fit[order(fit[, 3]), , drop = FALSE][1:min(3, nrow(fit)), , drop = FALSE]
          fine <- do.call(rbind, lapply(1:nrow(top), function(i) expand.grid(
            lower = unique(pmin(pmax(top[i, 1] + seq(-grid_step, grid_step, tol), lower_range[1]), lower_range[2])),
            upper = unique(pmin(pmax(top[i, 2] + seq(-grid_step, grid_step, tol), upper_range[1]), upper_range[2])))))
          fine <- unique(round(fine, 6)); fine <- fine[fine$upper - fine$lower >= min_gap - 1e-6,]
          fit  <- fit_pairs(fine)
          fit  <- fit[which.min(fit[, 3]),]

          est <- data.frame(group = gg, draw = b, lower = fit[1], upper = fit[2],
                            b_low = fit[4]/1000, b_mid = fit[5]/1000, b_high = fit[6]/1000,
                            r2 = 1 - fit[3]/G[1, 1], rss = fit[3], n = nrow(a), n_unit = length(unique(id)), row.names = NULL)
          ctl <- NULL
          if(length(zz) > 0){
            W   <- spline_weights(temps, fit[1:2])
            L   <- cbind((temps %in% dd_base) - W[, 1], W[, 1] - W[, 2], W[, 2])
            ctl <- data.frame(group = gg, draw = b, term = colnames(Z),
                              estimate = c(B[, 1] - B[, -1] %*% (L %*% fit[4:6]))/zscale, row.names = NULL)
          }
          list(est = est, ctl = ctl)
        })
    })
  res <- unlist(res, recursive = FALSE)
  est <- do.call(rbind, lapply(res, function(x) x$est))
  ctl <- do.call(rbind, lapply(res, function(x) x$ctl))

  #-----------------------------------------------
  # Intervals and flags                        ####
  full <- est[est$draw %in% "0000",]; boot <- est[!est$draw %in% "0000",]
  intervals <- NULL
  if(nrow(boot) > 0){
    intervals <- do.call(rbind, lapply(c("lower","upper","b_low","b_mid","b_high"), function(v){
      q <- function(p) as.numeric(tapply(boot[, v], boot$group, quantile, p)[full$group])
      data.frame(group = full$group, parameter = v, estimate = full[, v],
                 conf_low = q((1 - conf_level)/2), conf_high = q((1 + conf_level)/2))
    }))
  }
  flags <- data.frame(group = full$group, upper_at_limit = full$upper %in% upper_range,
                      lower_at_limit = is.null(lower_knot) & full$lower %in% lower_range,
                      b_low_zero = full$b_low %in% 0, b_mid_zero = full$b_mid %in% 0, b_high_zero = full$b_high %in% 0)
  if(any(flags$upper_at_limit | flags$lower_at_limit)) warning("a knot is at the edge of its search range")

  list(estimates = full, controls = ctl[ctl$draw %in% "0000",], intervals = intervals,
       boot = boot, boot_controls = ctl[!ctl$draw %in% "0000",], flags = flags)
}

#' Degree days in the three segments at any pair of knots
#'
#' @param data Data frame with cumulative degree-day columns.
#' @param lower,upper Knots: one number, or one per row.
#' @param dd_prefix,dd_base As in estimate_dd_knots().
#' @return Data frame with DD1 (base to lower), DD2 (lower to upper) and DD3 (above upper).
#' @export
build_dd_segments <- function(data, lower, upper, dd_prefix = "dday", dd_base = 0){
  data    <- as.data.frame(data)
  dd_cols <- sort(names(data)[grepl(paste0("^", dd_prefix, "[0-9]+$"), names(data))])
  temps   <- as.numeric(gsub(dd_prefix, "", dd_cols))
  X       <- as.matrix(data[dd_cols[temps >= dd_base]]); temps <- temps[temps >= dd_base]
  knots   <- data.frame(lower = rep_len(lower, nrow(X)), upper = rep_len(upper, nrow(X)))
  res     <- data.frame(DD1 = rep(NA_real_, nrow(X)), DD2 = NA_real_, DD3 = NA_real_)
  pairs   <- unique(knots)
  for(i in 1:nrow(pairs)){
    r  <- which(knots$lower == pairs$lower[i] & knots$upper == pairs$upper[i])
    DD <- X[r, , drop = FALSE] %*% spline_weights(temps, c(pairs$lower[i], pairs$upper[i]))
    res[r,] <- cbind(X[r, temps %in% dd_base] - DD[, 1], DD[, 1] - DD[, 2], DD[, 2])
  }
  res[] <- lapply(res, function(x) ifelse(x < 0, 0, x))
  res
}

# weights that interpolate the degree-day columns at temperature k (natural cubic spline)
spline_weights <- function(temps, k){
  t(matrix(apply(diag(length(temps)), 2, function(e) spline(temps, e, xout = k, method = "natural")$y), nrow = length(k)))
}
