make_figure3a <- function(df) {
  ggplot(df, aes(beta, outcome_label, colour = adjustment)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.30, colour = palette_new[["dark"]]) +
    geom_errorbar(
      aes(xmin = lo, xmax = hi),
      orientation = "y",
      position = position_dodge(width = 0.64),
      width = 0.14,
      linewidth = 0.39
    ) +
    geom_point(position = position_dodge(width = 0.64), size = 1.9) +
    scale_colour_manual(values = speed_palette) +
    scale_x_continuous(breaks = seq(-0.4, 0.4, by = 0.2)) +
    coord_cartesian(xlim = c(-0.42, 0.42)) +
    labs(
      title = "Motor-speed sensitivity",
      x = "Standardized beta",
      y = NULL,
      colour = NULL
    ) +
    guides(colour = guide_legend(nrow = 1, byrow = TRUE)) +
    theme_pub() +
    theme(
      legend.position = "top",
      legend.justification = "left",
      axis.text.y = element_text(size = 6.0)
    )
}

make_figure3b <- function(df) {
  position_map <- c("Hispanic-MA" = -0.20, "NHB" = 0, "NHW" = 0.20)
  plot_df <- df %>%
    mutate(
      outcome_index = as.numeric(outcome_label_chr),
      plot_y = outcome_index + unname(position_map[as.character(RaceGroup)])
    )

  band_df <- plot_df %>%
    distinct(outcome_label_chr, outcome_index, direction) %>%
    mutate(
      ymin = outcome_index - 0.43,
      ymax = outcome_index + 0.43,
      fill = if_else(direction == "higher_is_better", palette_new[["pale_teal"]], palette_new[["pale_orange"]])
    )

  ggplot(plot_df, aes(aligned_beta, plot_y)) +
    geom_rect(
      data = band_df %>% filter(direction == "higher_is_better"),
      aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
      inherit.aes = FALSE,
      fill = palette_new[["pale_teal"]],
      alpha = 0.58,
      colour = NA
    ) +
    geom_rect(
      data = band_df %>% filter(direction != "higher_is_better"),
      aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
      inherit.aes = FALSE,
      fill = palette_new[["pale_orange"]],
      alpha = 0.58,
      colour = NA
    ) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.30, colour = palette_new[["dark"]]) +
    geom_segment(
      aes(x = aligned_lo, xend = aligned_hi, yend = plot_y),
      linewidth = 0.36,
      colour = palette_new[["dark"]]
    ) +
    geom_point(
      aes(fill = RaceGroup),
      shape = 22,
      size = 1.9,
      colour = palette_new[["dark"]],
      stroke = 0.22
    ) +
    scale_fill_manual(values = race_palette) +
    scale_y_continuous(
      breaks = seq_along(levels(plot_df$outcome_label_chr)),
      labels = levels(plot_df$outcome_label_chr),
      expand = expansion(mult = c(0.04, 0.05))
    ) +
    scale_x_continuous(limits = c(-0.03, 0.50), breaks = c(0, 0.2, 0.4)) +
    labs(
      title = "Race and ethnicity consistency",
      x = "Beneficial-direction standardized beta",
      y = NULL,
      fill = NULL
    ) +
    guides(fill = guide_legend(nrow = 1, byrow = TRUE)) +
    theme_pub() +
    theme(
      legend.position = "top",
      legend.justification = "left",
      axis.text.y = element_text(size = 5.7)
    )
}

make_figure3c <- function(df) {
  component_colors <- setNames(
    c(
      palette_new[["navy"]], palette_new[["teal"]], palette_new[["green"]],
      palette_new[["orange"]], palette_new[["rose"]], palette_new[["purple"]]
    ),
    levels(df$component)
  )

  ggplot(df, aes(rho, component, colour = component)) +
    geom_segment(aes(x = 0, xend = rho, yend = component), linewidth = 0.72, alpha = 0.82) +
    geom_point(size = 2.5) +
    geom_text(
      aes(label = sprintf("%.2f", rho)),
      hjust = -0.30,
      size = 1.65,
      family = font_main,
      colour = palette_new[["dark"]]
    ) +
    scale_colour_manual(values = component_colors, guide = "none") +
    scale_x_continuous(
      limits = c(0, 1.12),
      breaks = c(0, 0.25, 0.5, 0.75, 1.0),
      expand = expansion(mult = c(0, 0))
    ) +
    labs(
      title = "PF component coherence",
      x = "Spearman rho",
      y = NULL
    ) +
    theme_pub() +
    theme(axis.text.y = element_text(size = 5.75))
}

make_figure3d <- function(df) {
  ggplot(df, aes(RaceGroup, pf_z, fill = RaceGroup, colour = RaceGroup)) +
    geom_violin(width = 0.88, alpha = 0.34, linewidth = 0.34, trim = TRUE) +
    geom_boxplot(
      width = 0.18,
      outlier.shape = NA,
      alpha = 0.78,
      linewidth = 0.34,
      colour = palette_new[["dark"]]
    ) +
    geom_point(
      position = position_jitter(width = 0.16, height = 0, seed = 20260619),
      size = 0.30,
      alpha = 0.12
    ) +
    scale_fill_manual(values = race_palette, guide = "none") +
    scale_colour_manual(values = race_palette, guide = "none") +
    coord_cartesian(ylim = c(-3.5, 3.5)) +
    labs(
      title = "Physical-function distribution",
      x = NULL,
      y = "Objective PF (z score)"
    ) +
    theme_pub() +
    theme(axis.text.x = element_text(size = 5.8))
}

make_figure3e <- function(df) {
  ggplot(df, aes(pf_z, outcome_z, colour = outcome_label, fill = outcome_label)) +
    geom_point(size = 0.33, alpha = 0.13) +
    geom_smooth(
      method = "lm",
      formula = y ~ x,
      se = TRUE,
      linewidth = 0.50,
      alpha = 0.12
    ) +
    facet_wrap(~ facet_label, ncol = 2) +
    scale_colour_manual(values = cognition_palette, guide = "none") +
    scale_fill_manual(values = cognition_palette, guide = "none") +
    coord_cartesian(xlim = c(-3.0, 3.0), ylim = c(-3.2, 3.2)) +
    labs(
      title = "PF-cognition gradients",
      x = "Objective PF (z score)",
      y = "Beneficial-direction outcome (z score)"
    ) +
    theme_pub() +
    theme(
      strip.text = element_text(size = 5.75),
      panel.spacing = unit(2.1, "mm"),
      axis.text = element_text(size = 5.2),
      axis.title = element_text(size = 5.8)
    )
}

make_figure3f <- function(df) {
  group_counts <- df %>%
    count(AT_group, name = "n") %>%
    mutate(axis_label = paste0(AT_group, "\nN=", n))

  plot_df <- df %>%
    left_join(group_counts, by = "AT_group") %>%
    mutate(axis_label = factor(axis_label, levels = group_counts$axis_label))

  ggplot(plot_df, aes(axis_label, pf_z, fill = AT_group, colour = AT_group)) +
    geom_point(
      position = position_jitter(width = 0.16, height = 0, seed = 20260619),
      size = 0.52,
      alpha = 0.30
    ) +
    geom_boxplot(
      width = 0.36,
      outlier.shape = NA,
      alpha = 0.68,
      linewidth = 0.40,
      colour = palette_new[["dark"]]
    ) +
    scale_fill_manual(values = at_palette, guide = "none") +
    scale_colour_manual(values = at_palette, guide = "none") +
    scale_y_continuous(
      breaks = c(-6, -4, -2, 0, 1),
      limits = c(-6.9, 1.55),
      expand = expansion(mult = c(0.01, 0.02))
    ) +
    labs(
      title = "PF by A/T group",
      x = NULL,
      y = "Objective PF (z score)"
    ) +
    theme_pub() +
    theme(axis.text.x = element_text(size = 5.25, lineheight = 0.88))
}
