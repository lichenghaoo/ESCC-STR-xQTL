# Fig5h 多因素Cox森林图 沿用已有Cox系数。
dir.create("PDF", showWarnings = FALSE)

library(ggplot2)
cox_file <- "Fig5h_Cox_HR与置信区间.csv"
legacy_cox_file <- "Fig5h_Cox_敏感性情景_HR与置信区间.csv"
if (!file.exists(cox_file) && file.exists(legacy_cox_file)) {
  cox_file <- legacy_cox_file
}
t <- read.csv(cox_file, check.names = FALSE, colClasses = c(HR_label = "character",
  P_label = "character"))
ink <- "#263442"
red <- "#BD614E"
est <- t[!t$is_reference, ]
hr_range <- c(0.025, 12)
forest_left <- 3.65
forest_right <- 6.8
hr_x <- function(h) forest_left + (log10(h) - log10(hr_range[1]))/diff(log10(hr_range)) * (forest_right -
  forest_left)
tick_values <- c(0.05, 0.2, 1, 5, 9)
ticks <- hr_x(tick_values)

g <- ggplot(t, aes(y = row)) +
  geom_rect(data = data.frame(y = 1:7), aes(xmin = 0, xmax = 10.1, ymin = y -
  0.47, ymax = y + 0.47), inherit.aes = FALSE, fill = rep(c("#F5F7F9", "white"), length.out = 7), color = NA) +
  annotate("segment", x = hr_x(1), xend = hr_x(1), y = 0.5, yend = 7.5, linetype = 2, color = "#A6ADB5",
    linewidth = 0.35) +
  geom_segment(data = est, aes(x = hr_x(lower95), xend = hr_x(upper95), yend = row),
  linewidth = 0.65, color = red) +
  geom_point(data = est, aes(x = hr_x(HR)), shape = 15, size = 2.3,
  color = red) +
  geom_text(aes(x = 0.12, label = factor), hjust = 0, size = 3.2, color = ink) +
  geom_text(aes(x = 8.02,
  label = HR_label), hjust = 0.5, size = 3.2, color = ink) +
  geom_text(aes(x = 9.72, label = P_label),
  hjust = 0.5, size = 3.2, color = ink) +
  annotate("text", x = c(0.12, mean(c(forest_left, forest_right)),
  8.02, 9.72), y = 8.02, label = c("Factor", "Adjusted HR", "Adjusted HR (95% CI)", "P"), hjust = c(0,
  0.5, 0.5, 0.5), size = 3.2, fontface = "bold", color = ink) +
  annotate("segment", x = 0, xend = 10.1,
  y = 7.67, yend = 7.67, linewidth = 0.35, color = "#AAB1B9") +
  annotate("segment", x = forest_left,
  xend = forest_right, y = 0.35, yend = 0.35, linewidth = 0.3, color = ink) +
  annotate("segment", x = ticks,
  xend = ticks, y = 0.35, yend = 0.25, linewidth = 0.3, color = ink) +
  annotate("text", x = ticks,
  y = -0.01, label = as.character(tick_values), size = 2.7, color = ink) +
  annotate("text", x = mean(c(forest_left,
  forest_right)), y = -0.53, label = "Hazard ratio", size = 3, color = ink) +
  coord_cartesian(xlim = c(-0.04,
  10.18), ylim = c(-0.76, 8.3), expand = FALSE, clip = "off") +
  labs(title = NULL, subtitle = NULL) +
  theme_void(base_family = "Arial") +
  theme(plot.title = element_text(size = 12, face = "bold", color = ink),
  plot.subtitle = element_text(size = 9, color = ink, margin = margin(b = 9)), plot.margin = margin(9,
    9, 9, 9))
ggsave("PDF/Fig5h_sensitivity.pdf", g, width = 9.3, height = 5.1, device = cairo_pdf, bg = "white")
