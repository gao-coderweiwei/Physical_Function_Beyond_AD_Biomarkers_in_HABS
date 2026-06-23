make_figure2a <- function(df) {
  ggplot(df, aes(beta, outcome_label, colour = dataset)) +
    annotate("rect", xmin = -0.42, xmax = 0, ymin = -Inf, ymax = Inf, fill = palette_new[["pale_orange"]], alpha = 0.55) +
    annotate("rect", xmin = 0, xmax = 0.42, ymin = -Inf, ymax = Inf, fill = palette_new[["pale_teal"]], alpha = 0.55) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.30, colour = palette_new[["dark"]]) +
    geom_errorbar(
      aes(xmin = lo, xmax = hi),
      orientation = "y",
      position = position_dodge(width = 0.62),
      width = 0.13,
      linewidth = 0.40
    ) +
    geom_point(position = position_dodge(width = 0.62), size = 2.0) +
    scale_colour_manual(values = model_palette) +
    scale_x_continuous(breaks = seq(-0.4, 0.4, by = 0.2)) +
    coord_cartesian(xlim = c(-0.42, 0.42), clip = "off") +
    labs(
      title = "Adjusted physical-function associations",
      x = "Standardized beta (HC3 95% CI)",
      y = NULL,
      colour = NULL
    ) +
    guides(colour = guide_legend(nrow = 1, byrow = TRUE)) +
    theme_pub() +
    theme(
      legend.position = "top",
      legend.justification = "left",
      axis.text.y = element_text(size = 6.2)
    )
}

make_figure2b <- function(df) {
  ggplot(df, aes(delta_r2_pct, outcome_label, fill = dataset)) +
    geom_col(
      position = position_dodge(width = 0.70),
      width = 0.58,
      colour = "white",
      linewidth = 0.18
    ) +
    geom_text(
      aes(label = sprintf("%.1f", delta_r2_pct)),
      position = position_dodge(width = 0.70),
      hjust = -0.12,
      size = 1.65,
      family = font_main,
      colour = palette_new[["dark"]]
    ) +
    scale_fill_manual(values = model_palette) +
    scale_x_continuous(
      breaks = seq(0, 8, by = 2),
      expand = expansion(mult = c(0, 0.14))
    ) +
    labs(
      title = "Incremental variance explained",
      x = expression(Delta * R^2 ~ "(percentage points)"),
      y = NULL,
      fill = NULL
    ) +
    guides(fill = guide_legend(nrow = 1, byrow = TRUE)) +
    theme_pub() +
    theme(
      legend.position = "top",
      legend.justification = "left",
      axis.text.y = element_text(size = 6.0)
    )
}

make_figure2c <- function(df) {
  ggplot(df, aes(pf_z, outcome_z, colour = density)) +
    geom_point(size = 0.55, alpha = 0.48) +
    geom_smooth(
      method = "lm",
      formula = y ~ x,
      se = TRUE,
      linewidth = 0.55,
      colour = palette_new[["dark"]],
      fill = palette_new[["neutral"]],
      alpha = 0.18
    ) +
    facet_wrap(~ outcome, nrow = 1) +
    scale_colour_gradient(
      low = "#DDEBE8",
      high = palette_new[["teal_dark"]],
      guide = "none"
    ) +
    coord_cartesian(xlim = c(-2.8, 2.8), ylim = c(-3.0, 3.0)) +
    labs(
      title = "Core-adjusted residual structure",
      x = "Objective PF residual (z score)",
      y = "Outcome residual (z score)"
    ) +
    theme_pub() +
    theme(
      strip.text = element_text(size = 6.5),
      panel.spacing = unit(3.5, "mm")
    )
}

make_figure2d <- function(df) {
  ggplot(df, aes(x_label, y_label)) +
    geom_tile(fill = "white", colour = "#E5E3E7", linewidth = 0.16) +
    geom_point(
      aes(size = abs(rho), fill = rho),
      shape = 21,
      colour = "#D4D1D7",
      stroke = 0.20
    ) +
    geom_text(
      data = df %>% filter(abs(rho) >= 0.45 | abs(rho - 1) < 1e-8),
      aes(label = sprintf("%.2f", rho)),
      size = 1.45,
      family = font_main,
      colour = palette_new[["dark"]]
    ) +
    scale_size_continuous(range = c(1.35, 5.2), limits = c(0, 1), guide = "none") +
    scale_fill_gradient2(
      low = "#668CB7",
      mid = "white",
      high = "#C97979",
      midpoint = 0,
      limits = c(-1, 1),
      breaks = c(-1, -0.5, 0, 0.5, 1),
      name = "Spearman rho",
      guide = guide_colorbar(
        direction = "horizontal",
        title.position = "top",
        barwidth = unit(28, "mm"),
        barheight = unit(2.4, "mm")
      )
    ) +
    coord_fixed(clip = "off") +
    labs(
      title = "Multimodal correlation structure",
      x = NULL,
      y = NULL
    ) +
    theme_pub() +
    theme(
      axis.text.x = element_text(angle = 52, hjust = 1, vjust = 1, size = 5.25),
      axis.text.y = element_text(size = 5.45),
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      legend.position = "bottom",
      legend.justification = "left"
    )
}

make_figure2e <- function(df) {
  ggplot(df, aes(pf_z, biomarker_z, colour = biomarker_label, fill = biomarker_label)) +
    geom_point(size = 0.42, alpha = 0.24) +
    geom_smooth(
      method = "lm",
      formula = y ~ x,
      se = TRUE,
      linewidth = 0.48,
      alpha = 0.13
    ) +
    facet_wrap(~ facet_label, ncol = 3) +
    scale_colour_manual(values = biomarker_palette, guide = "none") +
    scale_fill_manual(values = biomarker_palette, guide = "none") +
    coord_cartesian(xlim = c(-2.7, 2.7), ylim = c(-3.0, 3.0)) +
    labs(
      title = "Objective PF and AD biomarkers",
      x = "Objective PF (z score)",
      y = "Biomarker (z score)"
    ) +
    theme_pub() +
    theme(
      strip.text = element_text(size = 5.55),
      panel.spacing = unit(2.0, "mm"),
      axis.text = element_text(size = 5.2),
      axis.title = element_text(size = 5.8)
    )
}
