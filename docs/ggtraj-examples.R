# Run after installing the proposed package (or source R/ggtraj.R first).
if (!exists("ggtraj", mode = "function")) library(trajmsm)
# 1. Direct observed binary proportions: A has an explicit missing treatment.
d <- data.frame(id = rep(1:4, each = 3), visit = rep(c(0, 1.5, 4), 4),
                group = rep(c("A", "B"), each = 6),
                treated = c(0, 1, NA, 1, NA, NA, 1, 0, 1, 1, 1, 0))
p <- ggtraj(d, "treated", "visit", "id", "group", data_mode = "raw",
            summary_label = "Proportion treated") +
  ggplot2::scale_y_continuous(labels = function(x) paste0(100*x, "%")) +
  ggplot2::coord_cartesian(ylim = c(0, 1))
print(p)
print(p$data) # inspect observed versus recorded counts
# 2. Explicit expected visits: group A's last visit is all missing; visit 2 is absent.
print(ggtraj(d, "treated", "visit", "id", "group", visit_grid = c(0, 1.5, 2, 4)))
# 3. Continuous observations: the median differs from the mean with skewed values.
dose <- data.frame(id = rep(1:3, each = 2), visit = rep(c(0, 2.5), 3),
                   group = "A", dose = c(1, 2, 2, 4, 30, 40))
print(ggtraj(dose, "dose", "visit", "id", "group", FUN = median,
             summary_label = "Median dose (mg)", alpha = .8,
             point_args = list(size = 2), line_args = list(linewidth = .8)))
print(ggtraj(dose, "dose", "visit", "id", "group", FUN = quantile,
             fun_args = list(probs = .75), summary_label = "75th percentile dose (mg)"))
# 4. Pre-aggregated observed values from another analysis.
s <- data.frame(visit = c(0, 2.5), group = "A", dose = c(2, 4))
print(ggtraj(s, "dose", "visit", class = "group", data_mode = "summary",
             summary_label = "Median dose (mg)"))
# 5. Illustrative external binomial-model probabilities (NOT estimated by ggtraj).
# In real use replace beta values with coefficients from a fitted class-specific model.
pred <- expand.grid(visit = c(0, 1.5, 4), group = c("A", "B"))
pred$prob <- with(pred, plogis(ifelse(group == "A", -1 + .5*visit, 1 - .2*visit)))
print(ggtraj(pred, "prob", "visit", class = "group", data_mode = "summary",
             value_type = "fitted_probability") +
        ggplot2::coord_cartesian(ylim = c(0, 1)))
