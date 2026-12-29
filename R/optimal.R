# A mask is a fixed assignment, never an outcome matrix.
dsma_design_check <- function(mask) {
  stopifnot(is.matrix(mask), is.logical(mask), !anyNA(mask))
  d <- rowSums(mask)
  square <- nrow(mask) == ncol(mask) && nrow(mask) >= 2
  regular <- square && min(d) >= 2 && all(c(d, colSums(mask)) == d[1])
  connected <- regular && svd(mask / d[1], nu = 0, nv = 0)$d[2] < 1 - 1e-9
  list(eligible = connected, square = square, regular = regular,
       connected_regular = connected, rows = d, columns = colSums(mask))
}

.opt_basis <- function(mask) {
  stopifnot(dsma_design_check(mask)$eligible)
  edges <- which(t(mask), arr.ind = TRUE)[, 2:1, drop = FALSE]
  h <- qr.Q(qr(stats::contr.helmert(nrow(mask)))) / sqrt(sum(mask[1, ]))
  a <- h[edges[, 1], , drop = FALSE]
  b <- h[edges[, 2], , drop = FALSE]
  s <- svd(crossprod(a, b))
  list(edges = edges, a = a %*% s$u, b = b %*% s$v, cosine = s$d)
}

dsma_principal_angles <- function(mask) {
  s <- .opt_basis(mask)$cosine
  data.frame(cosine = s, radians = acos(pmin(1, s)), price = 2 / (1 + s))
}

.opt_tail <- function(x, j = 0L) {
  stats::integrate(function(t) {
    a <- sin(t)^2
    p <- exp(-0.5 * rowSums(log1p(outer(1 / a, x)))) * 2 / pi
    if (j == 0L) p else -p / (2 * (a + x[j]))
  }, 0, pi / 2, rel.tol = 1e-10, abs.tol = 1e-13)$value
}

.opt_weights <- function(s, alpha) {
  price <- 2 / (1 + s)
  group <- match(round(s, 10), unique(round(s, 10)))
  share <- function(u) {
    z <- c(1, u)[group]
    z / sum(z * price)
  }
  cost <- function(u) {
    z <- share(u)
    stats::uniroot(function(a) .opt_tail(z * a) - alpha + 1e-11,
                   c(0, 2 * stats::qt(alpha / 2, 1)^2 * 2 * length(s)),
                   tol = 1e-12)$root
  }
  u <- rep(1, max(group) - 1L)
  if (length(u)) {
    # Implicit differentiation of the angular tail at the calibrated scale.
    gradient <- function(u) {
      z <- share(u)
      a <- cost(u)
      g <- vapply(seq_along(z), function(j) .opt_tail(z * a, j), numeric(1))
      delta <- a * (price - g / sum(g * z)) / sum(c(1, u)[group] * price)
      as.vector(rowsum(delta, group))[-1L]
    }
    fit <- stats::nlminb(u, cost, gradient, lower = 0,
                         control = list(rel.tol = 1e-13))
    u <- fit$par
  }
  share(u) * cost(u)
}

# Tangent lower bound for the reduced convex problem.
.opt_certificate <- function(s, x, n, alpha) {
  f <- .opt_tail(x)
  g <- vapply(seq_along(x), function(j) .opt_tail(x, j), numeric(1))
  price <- 2 / (1 + s)
  lower <- (f - alpha - sum(g * x)) * min(price / (-g)) / n
  trace <- sum(price * x) / n
  data.frame(tail = f, trace = trace, lower = lower, gap = 1 - lower / trace)
}

.opt_q <- function(b, x) {
  n <- nrow(b$a)
  w <- sqrt(x / n) / (1 + b$cosine)
  zero <- b$cosine < 1e-10
  # Separate orthogonal pairs to select a canonical minimizer.
  a <- sweep(b$a, 2, w, "*")
  d <- sweep(b$b, 2, w, "*")
  tcrossprod(a + sweep(d, 2, !zero, "*")) + tcrossprod(d[, zero, drop = FALSE])
}

dsma_optimal_matrix <- function(mask, level = 0.95) {
  stopifnot(is.numeric(level), length(level) == 1, level >= 0.5, level <= 0.999)
  b <- .opt_basis(mask)
  x <- .opt_weights(b$cosine, 1 - level)
  out <- list(Q = .opt_q(b, x), mask = mask, edges = b$edges,
              level = level, weights = x, cosine = b$cosine)
  out$certificate <- dsma_optimality_check(out)
  stopifnot(out$certificate$passed)
  out
}

dsma_optimality_check <- function(fit, tolerance = 1e-5) {
  b <- .opt_basis(fit$mask)
  x <- fit$weights
  stopifnot(length(x) == length(b$cosine), all(is.finite(x)), all(x >= 0),
            sum(x) > 0, identical(dim(fit$Q), rep(nrow(b$a), 2)),
            length(tolerance) == 1, is.finite(tolerance), tolerance > 0)
  z <- .opt_certificate(b$cosine, x, nrow(b$a), 1 - fit$level)
  z$error <- max(abs(fit$Q - .opt_q(b, x)))
  z$passed <- identical(b$edges, fit$edges) && z$error <= 1e-10 &&
    z$tail <= 1 - fit$level && abs(z$gap) <= tolerance
  z
}

.opt_data <- function(data, outcome, participant, stimulus) {
  if (is.data.frame(data)) {
    keys <- c(outcome, participant, stimulus)
    stopifnot(length(unique(keys)) == 3, all(keys %in% names(data)))
    i <- data[[participant]]
    j <- data[[stimulus]]
    y <- data[[outcome]]
    stopifnot(!anyNA(data[keys]), !anyDuplicated(data[c(participant, stimulus)]),
              is.numeric(y))
    m <- matrix(NA_real_, length(unique(i)), length(unique(j)),
                dimnames = list(unique(i), unique(j)))
    m[cbind(match(i, unique(i)), match(j, unique(j)))] <- y
    data <- m
  }
  stopifnot(is.matrix(data), is.numeric(data), !any(is.nan(data)), !any(is.infinite(data)))
  data
}

dsma_optimal_interval <- function(data, outcome = NULL, participant = NULL,
                                  stimulus = NULL, level = 0.95) {
  m <- .opt_data(data, outcome, participant, stimulus)
  fit <- dsma_optimal_matrix(!is.na(m), level)
  y <- m[fit$edges]
  mu <- mean(y)
  r <- y - mu
  half <- sqrt(max(0, drop(crossprod(r, fit$Q %*% r))))
  data.frame(method = "Proposition 3", used = length(y), estimate = mu,
             low = mu - half, high = mu + half, level = level)
}

dsma_interval_compare <- function(data, outcome = NULL, participant = NULL,
                                  stimulus = NULL, level = 0.95) {
  m <- .opt_data(data, outcome, participant, stimulus)
  ans <- dsma_optimal_interval(m, level = level)
  tab <- dsma_mask_interval(m, level)$intervals
  tab$level <- level
  rbind(tab[names(ans)], ans)
}

dsma_plot_geometry <- function(mask) {
  z <- dsma_principal_angles(mask)
  graphics::barplot(z$radians * 180 / pi, names.arg = seq_len(nrow(z)),
                    ylim = c(0, 90), col = "#087D79", border = NA,
                    xlab = "Principal direction", ylab = "Angle (degrees)")
  invisible(z)
}
