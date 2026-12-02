# Base-R regression tests: no testthat dependency.
# R CMD check uses the installed package. To test just the replacement file:
# TRAJMSM_GGTRAJ_SOURCE=R/ggtraj.R Rscript tests/ggtraj.R
src <- Sys.getenv("TRAJMSM_GGTRAJ_SOURCE")
if (nzchar(src)) source(src) else library(trajmsm)
expect_error <- function(expr, pattern) {
  result <- tryCatch(force(expr), error = identity)
  stopifnot(inherits(result, "error"), grepl(pattern, conditionMessage(result)))
}
expect_warning <- function(expr, pattern) {
  seen <- FALSE
  result <- withCallingHandlers(expr, warning = function(w) {
    if (grepl(pattern, conditionMessage(w))) {
      seen <<- TRUE
      invokeRestart("muffleWarning")
    }
  })
  stopifnot(seen)
  result
}
num_equal <- function(a, b) isTRUE(all.equal(a, b, check.attributes = FALSE))
raw <- data.frame(id = rep(1:4, each = 3), visit = rep(c(0, 1.5, 4), 4),
                  group = rep(c("A", "B"), each = 6),
                  a = c(0, 1, NA, 1, NA, NA, 1, 0, 1, 1, 1, 0))
plot_raw <- function(d = raw, ...) ggtraj(d, "a", "visit", "id", "group", ...)
p <- plot_raw()
stopifnot(inherits(p, "ggplot"), nrow(p$data) == 6L,
          num_equal(p$data$a, c(.5, 1, NA, 1, .5, .5)),
          num_equal(p$data$.ggtraj_n_rows, rep(2L, 6)),
          num_equal(p$data$.ggtraj_n_observed, c(2, 1, 0, 2, 2, 2)),
          num_equal(p$data$visit, rep(c(0, 1.5, 4), 2)))
stopifnot(num_equal(plot_raw(raw[nrow(raw):1, ])$data$a, p$data$a))
stopifnot(num_equal(plot_raw(FUN = sum)$data$a, c(1, 1, NA, 2, 1, 1)))
stopifnot(num_equal(plot_raw(na.rm = FALSE)$data$a, c(.5, NA, NA, 1, .5, .5)))
stopifnot(num_equal(plot_raw(FUN = function(x) length(x))$data$a, c(2, 1, NA, 2, 2, 2)))
stopifnot(num_equal(plot_raw(FUN = "mean")$data$a, p$data$a))
stopifnot(num_equal(plot_raw(FUN = function(x) NA)$data$a, rep(NA_real_, 6)))
stopifnot(grepl("Observed mean", p$labels$y))
continuous <- data.frame(id = 1:3, visit = 0, group = 7, a = c(1, 2, 30))
stopifnot(num_equal(plot_raw(continuous)$data$a, 11),
          num_equal(plot_raw(continuous, FUN = median)$data$a, 2),
          num_equal(plot_raw(continuous, FUN = mean, fun_args = list(trim = .34))$data$a, 2),
          num_equal(plot_raw(continuous, FUN = quantile, fun_args = list(probs = .75))$data$a, 16),
          is.factor(plot_raw(continuous)$data$group))
# Formula aggregate drops all-missing cells; compare only cells it retains.
legacy <- aggregate(a ~ visit + group, raw, mean)
legacy$group <- factor(legacy$group)
q <- ggtraj(legacy, "a", "visit", "id", "group", FUN = mean)
stopifnot(num_equal(q$data$a, p$data$a[!is.na(p$data$a)]),
          !".ggtraj_n_rows" %in% names(q$data))
stopifnot(num_equal(ggtraj(legacy, "a", "visit", class = "group")$data$a, q$data$a))
legacy$id <- seq_len(nrow(legacy))
legacy$n <- 10L
s <- ggtraj(legacy, "a", "visit", "id", "group", data_mode = "summary")
stopifnot(all(s$data$n == 10L), num_equal(s$data$a, q$data$a))
w <- expect_warning(ggtraj(legacy, "a", "visit", "id", "group", FUN = sum,
                           data_mode = "summary"), "do not change")
stopifnot(num_equal(w$data$a, q$data$a))
# Missingness and explicit visit gaps.
visits <- c(0, 1, 1.5, 4)
g <- plot_raw(visit_grid = visits)
stopifnot(nrow(g$data) == 8L, all(is.na(g$data$a[g$data$visit == 1])),
          all(g$data$.ggtraj_n_rows[g$data$visit == 1] == 0L),
          all(g$data$.ggtraj_n_observed[g$data$visit == 1] == 0L))
gs <- ggtraj(legacy, "a", "visit", "id", "group", data_mode = "summary", visit_grid = visits)
stopifnot(all(is.na(gs$data$n[gs$data$visit == 1])))
# All-missing cells never call the supplied statistic.
missing_only <- raw[raw$group == "A" & raw$visit == 4, ]
stopifnot(is.na(plot_raw(missing_only, FUN = function(x) stop("not called"))$data$a))
# Real Date and POSIXct coordinates, non-syntactic column names.
dates <- raw; dates$visit <- as.Date("2020-01-01") + 2 * raw$visit
stopifnot(inherits(plot_raw(dates)$data$visit, "Date"))
datetimes <- raw; datetimes$visit <- as.POSIXct("2020-01-01", tz = "UTC") + raw$visit * 3600
stopifnot(inherits(plot_raw(datetimes)$data$visit, "POSIXct"))
weird <- raw; names(weird) <- c("subject id", "visit time", "class label", "treatment dose")
wp <- ggtraj(weird, "treatment dose", "visit time", "subject id", "class label")
built <- ggplot2::ggplot_build(wp)
stopifnot(num_equal(built$data[[1]]$y, p$data$a))
# Graphical arguments: common alpha; layer-specific dimensions and override.
style <- plot_raw(alpha = .4, point_args = list(size = 2, alpha = .8),
                  line_args = list(linewidth = .6))
layers <- ggplot2::ggplot_build(style)$data
stopifnot(all(layers[[1]]$linewidth == .6), all(layers[[1]]$alpha == .4),
          all(layers[[2]]$size == 2), all(layers[[2]]$alpha == .8))
# Fitted probabilities are supplied, not estimated or re-aggregated.
fitted <- ggtraj(legacy, "a", "visit", class = "group", data_mode = "summary",
                 value_type = "fitted_probability")
stopifnot(grepl("Fitted treatment probability", fitted$labels$y),
          num_equal(fitted$data$a, q$data$a))
# Input failures.
expect_error(plot_raw(rbind(raw, raw[1, ])), "Duplicate subject-visit")
changed <- raw; changed$group[1] <- "B"
expect_error(plot_raw(changed), "one fixed trajectory group")
for (key in c("id", "visit", "group")) {
  bad <- raw; bad[[key]][1] <- NA
  expect_error(plot_raw(bad), switch(key, id = "identifier", visit = "time", group = "class"))
}
expect_error(plot_raw(raw[FALSE, ]), "non-empty")
expect_error(plot_raw(raw[, -1], data_mode = "raw"), "identifier")
expect_error(plot_raw(raw[, -1]), "one row per group-visit")
expect_error(plot_raw(FUN = range), "one finite")
expect_error(plot_raw(FUN = function(x) "text"), "one finite")
expect_error(plot_raw(FUN = function(x) Inf), "one finite")
expect_error(plot_raw(visit_grid = c(0, 4)), "every recorded time")
expect_error(plot_raw(visit_grid = as.Date("2020-01-01")), "same time type")
expect_error(plot_raw(value_type = "fitted_probability"), "summary mode")
invalid <- legacy; invalid$a[1] <- 1.1
expect_error(ggtraj(invalid, "a", "visit", class = "group", value_type = "fitted_probability"), "lie in")
expect_error(plot_raw(size = 2), "point_args")
expect_error(plot_raw(point_args = list(data = raw)), "cannot replace")
# A palette or shape limit must not silently hide trajectory groups.
many_groups <- expand.grid(id = seq_len(10L), visit = c(0, 1.5))
many_groups$group <- factor(many_groups$id)
many_groups$a <- many_groups$id / 10
ten <- ggplot2::ggplot_build(plot_raw(many_groups))$data
stopifnot(length(unique(ten[[2]]$group[!is.na(ten[[2]]$shape)])) == 10L,
          length(unique(ten[[1]]$group[!is.na(ten[[1]]$linetype)])) == 10L,
          !anyNA(ten[[1]]$colour), !anyNA(ten[[2]]$colour))
# Draw a plot on a temporary device to exercise the layer rendering, not just build.
file <- tempfile(fileext = ".pdf")
grDevices::pdf(file)
tryCatch(print(g), finally = grDevices::dev.off())
stopifnot(file.info(file)$size > 0)
unlink(file)
cat("ggtraj regression tests passed\n")
