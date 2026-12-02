#' Plot observed treatment trajectories by assigned group
#'
#' Summarize longitudinal treatment observations by group and visit, or plot
#' supplied group-visit summaries without aggregating them again.
#' @param traj_data A data frame in long or pre-aggregated format.
#' @param treatment,time,identifier,class Column names (character strings).
#'   Treatment must be numeric or logical; time numeric, Date or POSIXct.
#'   The identifier is required for raw data and optional for summaries.
#' @param FUN Function (or function name) returning one numeric or logical
#'   value per group-visit. Defaults to mean; used only for raw data.
#' @param ... Named graphical arguments shared by geom_point and geom_line,
#'   e.g. alpha. Use point_args and line_args for layer-specific arguments.
#' @param data_mode One of "auto", "raw" or "summary". Auto uses raw mode
#'   when the identifier column exists; otherwise it requires unique group-visit
#'   rows and uses summary mode. Set explicitly to avoid ambiguity.
#' @param na.rm Logical. In raw mode, omit missing treatment values (TRUE,
#'   default) or return NA for any group-visit containing a missing value (FALSE).
#' @param fun_args Named list of extra arguments to FUN, e.g. list(trim = .1).
#' @param point_args,line_args Named lists of layer-specific graphical arguments.
#'   These override shared arguments. Use size for points and linewidth for lines.
#' @param summary_label Optional descriptive y-axis label, e.g. "Proportion treated".
#' @param visit_grid Optional vector of expected visits, of the same time type.
#'   It must include every observed time. Missing group-visits are inserted as
#'   NA, breaking lines at those visits. NULL connects successive recorded visits.
#' @param value_type Either "observed" (default) or "fitted_probability".
#'   The latter is only for externally supplied probabilities in summary mode.
#' @details Raw data must have at most one row per participant and visit, with
#'   one fixed group per participant. Missing identifiers, times or groups are
#'   rejected. All-missing group-visits yield NA, without calling FUN. Missing
#'   treatment is not imputed; denominators can change across visits. Absent
#'   visits are not inferred unless visit_grid is supplied. No interpolation,
#'   weighting, model fitting or uncertainty estimation is performed. Fitted
#'   treatment probabilities are not posterior class-assignment probabilities.
#'   In summary mode FUN, fun_args and na.rm do not alter supplied values.
#'   When more than six trajectory groups are shown, point shapes and line
#'   types are reused so all groups stay visible. Consider faceting for clarity.
#' @return A ggplot object. Its data retain the selected column names. In raw
#'   mode, .ggtraj_n_rows and .ggtraj_n_observed give the number of participant
#'   rows and nonmissing treatments per group-visit (zero for inserted visits).
#'   Summary mode preserves supplied columns; unknown values at inserted visits
#'   are NA, including any user-supplied counts.
#' @export
#' @examples
#' d <- data.frame(id = c(1, 2, 1, 2), visit = c(0, 0, 1.5, 1.5),
#'                 group = "A", treated = c(0, 1, 1, NA))
#' ggtraj(d, "treated", "visit", "id", "group")
#' ggtraj(d, "treated", "visit", "id", "group", FUN = sum)
#' ggtraj(d, "treated", "visit", "id", "group", visit_grid = c(0, 1, 1.5))
#' s <- data.frame(visit = c(0, 1.5), group = "A", treated = c(.5, 1))
#' ggtraj(s, "treated", "visit", "id", "group")
ggtraj <- function(traj_data, treatment, time, identifier = NULL, class,
                   FUN = mean, ..., data_mode = c("auto", "raw", "summary"),
                   na.rm = TRUE, fun_args = list(), point_args = list(),
                   line_args = list(), summary_label = NULL, visit_grid = NULL,
                   value_type = c("observed", "fitted_probability")) {
  fail <- function(...) stop(..., call. = FALSE)
  scalar_name <- function(x) is.character(x) && length(x) == 1L &&
    !is.na(x) && nzchar(x)
  named_list <- function(x, label) {
    if (!is.list(x) || (length(x) && (is.null(names(x)) ||
        anyNA(names(x)) || any(!nzchar(names(x))) || anyDuplicated(names(x)))))
      fail(label, " must be a list of uniquely named arguments.")
    invisible(x)
  }
  time_kind <- function(x) {
    if (!is.null(dim(x))) return("invalid")
    if (inherits(x, "Date")) return("Date")
    if (inherits(x, "POSIXct")) return("POSIXct")
    if (is.numeric(x) && !is.complex(x)) return("numeric")
    "invalid"
  }
  valid_key <- function(x) is.atomic(x) && is.null(dim(x)) &&
    !is.complex(x) && !anyNA(x) && (!is.numeric(x) || all(is.finite(x)))
  valid_value <- function(x) (is.numeric(x) || is.logical(x)) &&
    !is.complex(x) && is.null(dim(x)) && all(is.na(x) | is.finite(x))
  overlay <- function(base, extra) {
    if (length(extra)) base[names(extra)] <- extra
    base
  }

  if (missing(traj_data) || !is.data.frame(traj_data) || !nrow(traj_data))
    fail("traj_data must be a non-empty data frame.")
  if (missing(treatment) || missing(time) || missing(class) ||
      !all(vapply(list(treatment, time, class), scalar_name, logical(1))))
    fail("treatment, time and class must be single column names.")
  cols <- c(time, treatment, class)
  if (anyDuplicated(cols) || anyDuplicated(names(traj_data)))
    fail("Selected columns and data-frame column names must be distinct.")
  if (!all(cols %in% names(traj_data)))
    fail("Missing column(s): ", paste(setdiff(cols, names(traj_data)), collapse = ", "))
  if (!is.null(identifier) && (!scalar_name(identifier) || identifier %in% cols))
    fail("identifier must be NULL or a distinct single column name.")
  data_mode <- match.arg(data_mode)
  value_type <- match.arg(value_type)
  if (!is.logical(na.rm) || length(na.rm) != 1L || is.na(na.rm))
    fail("na.rm must be TRUE or FALSE.")
  if (!is.null(summary_label) && !scalar_name(summary_label))
    fail("summary_label must be NULL or a non-empty string.")
  named_list(fun_args, "fun_args")
  shared <- list(...)
  named_list(shared, "...")
  named_list(point_args, "point_args")
  named_list(line_args, "line_args")
  reserved <- c("mapping", "data", "inherit.aes", "stat")
  if (any(c(names(shared), names(point_args), names(line_args)) %in% reserved))
    fail("Layer arguments cannot replace data, mapping, inherit.aes or stat.")
  if (any(names(shared) %in% c("size", "linewidth", "stroke")) ||
      "size" %in% names(line_args) || "linewidth" %in% names(point_args))
    fail("Use point_args for size/stroke and line_args for linewidth.")

  d <- as.data.frame(traj_data)
  has_id <- !is.null(identifier) && identifier %in% names(d)
  if (data_mode == "auto") data_mode <- if (has_id) "raw" else "summary"
  if (data_mode == "raw" && !has_id)
    fail("Raw data require an existing identifier column.")
  if (value_type == "fitted_probability" && data_mode != "summary")
    fail("Fitted probabilities must be supplied in summary mode.")
  if (time_kind(d[[time]]) == "invalid" || anyNA(d[[time]]) ||
      !all(is.finite(as.numeric(d[[time]]))))
    fail("time must contain finite, nonmissing numeric, Date or POSIXct values.")
  if (!valid_key(d[[class]])) fail("class must contain nonmissing group labels.")
  if (!valid_value(d[[treatment]]))
    fail("treatment must be numeric/logical, with finite values or NA.")
  if (value_type == "fitted_probability" &&
      any(d[[treatment]] < 0 | d[[treatment]] > 1, na.rm = TRUE))
    fail("Fitted probabilities must lie in [0, 1].")
  d[[class]] <- if (is.factor(d[[class]])) droplevels(d[[class]]) else factor(d[[class]])

  counts <- c(".ggtraj_n_rows", ".ggtraj_n_observed")
  if (data_mode == "raw") {
    if (any(cols %in% counts)) fail("Selected column names conflict with diagnostic names.")
    if (!valid_key(d[[identifier]])) fail("identifier must contain nonmissing subject IDs.")
    if (anyDuplicated(d[c(identifier, time)]))
      fail("Duplicate subject-visit records: resolve them before plotting.")
    if (anyDuplicated(unique(d[c(identifier, class)])[[identifier]]))
      fail("Each subject must belong to one fixed trajectory group.")
    fun <- match.fun(FUN)
    d <- d[order(d[[class]], d[[time]]), , drop = FALSE]
    n <- nrow(d)
    starts <- c(TRUE, d[[class]][-1L] != d[[class]][-n] |
                       d[[time]][-1L] != d[[time]][-n])
    cells <- split(seq_len(n), cumsum(starts))
    out <- d[which(starts), cols, drop = FALSE]
    observed <- vapply(cells, function(i) sum(!is.na(d[[treatment]][i])), integer(1))
    out[[treatment]] <- vapply(cells, function(i) {
      x <- d[[treatment]][i]
      if (all(is.na(x)) || (!na.rm && anyNA(x))) return(NA_real_)
      if (na.rm) x <- x[!is.na(x)]
      ans <- do.call(fun, c(list(x), fun_args))
      if (length(ans) != 1L || !valid_value(ans))
        fail("FUN must return one finite numeric/logical value or NA per group-visit.")
      as.numeric(ans)
    }, numeric(1))
    out[[counts[1L]]] <- lengths(cells)
    out[[counts[2L]]] <- observed
    stat_label <- if (identical(fun, base::mean)) "mean" else
      if (identical(fun, stats::median)) "median" else
      if (identical(fun, base::sum)) "sum" else "summary"
    default_label <- paste("Observed", stat_label)
    title <- paste(default_label, "by trajectory group")
  } else {
    if (anyDuplicated(d[c(class, time)]))
      fail("Summary data require one row per group-visit; supply an identifier and use raw mode for longitudinal data.")
    if ((!missing(FUN) && !identical(FUN, base::mean) && !identical(FUN, "mean")) ||
        length(fun_args) || !na.rm)
      warning("FUN, fun_args and na.rm do not change pre-aggregated values.", call. = FALSE)
    out <- d
    out[[treatment]] <- as.numeric(out[[treatment]])
    default_label <- if (value_type == "fitted_probability")
      "Fitted treatment probability (supplied)" else "Supplied observed summary"
    title <- paste(default_label, "by trajectory group")
  }

  if (!is.null(visit_grid)) {
    if (!length(visit_grid) || time_kind(visit_grid) != time_kind(out[[time]]) ||
        anyNA(visit_grid) || !all(is.finite(as.numeric(visit_grid))))
      fail("visit_grid must be a nonempty finite vector of the same time type.")
    visit_grid <- sort(unique(visit_grid))
    if (!all(out[[time]] %in% visit_grid))
      fail("visit_grid must contain every recorded time.")
    groups <- levels(out[[class]])
    out <- do.call(rbind, lapply(groups, function(g) {
      z <- out[out[[class]] == g, , drop = FALSE]
      at <- match(visit_grid, z[[time]])
      expanded <- z[at, , drop = FALSE]
      expanded[[time]] <- visit_grid
      expanded[[class]] <- factor(rep(g, length(visit_grid)), levels = groups,
                                   ordered = is.ordered(z[[class]]))
      if (data_mode == "raw") {
        expanded[[counts[1L]]][is.na(at)] <- 0L
        expanded[[counts[2L]]][is.na(at)] <- 0L
      }
      expanded
    }))
  }
  out <- out[order(out[[class]], out[[time]]), , drop = FALSE]
  rownames(out) <- NULL

  # Inject validated column symbols into ggplot2's tidy-evaluation mapping.
  # Unlike aes_string(), this supports non-syntactic names without parsing them.
  mapping <- ggplot2::aes(x = !!as.name(time), y = !!as.name(treatment),
    group = !!as.name(class), colour = !!as.name(class),
    shape = !!as.name(class), linetype = !!as.name(class))
  p_args <- overlay(overlay(list(size = 3.1, na.rm = TRUE), shared), point_args)
  l_args <- overlay(overlay(list(linewidth = 1.1, na.rm = TRUE), shared), line_args)
  n_groups <- nlevels(out[[class]])
  group_scales <- if (n_groups <= 6L) {
    ggplot2::scale_colour_brewer(palette = "Set1")
  } else {
    list(
      ggplot2::scale_colour_hue(),
      ggplot2::scale_shape_manual(values = rep_len(c(16, 17, 15, 3, 7, 8), n_groups)),
      ggplot2::scale_linetype_manual(values =
        rep_len(c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash"),
                n_groups))
    )
  }
  ggplot2::ggplot(out, mapping) +
    do.call(ggplot2::geom_line, l_args) +
    do.call(ggplot2::geom_point, p_args) +
    group_scales +
    ggplot2::labs(title = title, x = "Time",
      y = if (is.null(summary_label)) default_label else summary_label,
      colour = "Trajectory Group", shape = "Trajectory Group",
      linetype = "Trajectory Group") +
    ggplot2::theme_minimal(base_size = 14) +
    ggplot2::theme(legend.position = "bottom",
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5))
}
