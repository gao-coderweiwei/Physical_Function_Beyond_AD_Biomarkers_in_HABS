make_figure3g <- function(distribution_df, summary_df) {
  summary_plot <- summary_df %>%
    mutate(outcome_label = factor(outcome_label, levels = rev(c(
      "CDR Global", "CDR-SB", "Digit Symbol", "Exec-speed", "MemExec", "Trails B"
    ))))
  distribution_plot <- distribution_df %>%
    mutate(outcome_label = factor(outcome_label, levels = levels(summary_plot$outcome_label)))

  ggplot(distribution_plot, aes(beta_int_boot, outcome_label, fill = outcome_label)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.30, colour = palette_new[["dark"]]) +
    geom_violin(
      orientation = "y",
      scale = "width",
      width = 0.82,
      trim = TRUE,
      alpha = 0.55,
      colour = "white",
      linewidth = 0.22
    ) +
    geom_errorbar(
      data = summary_plot,
      aes(x = beta_int, xmin = beta_ci_low, xmax = beta_ci_high, y = outcome_label),
      inherit.aes = FALSE,
      orientation = "y",
      width = 0.14,
      linewidth = 0.48,
      colour = palette_new[["dark"]]
    ) +
    geom_point(
      data = summary_plot,
      aes(x = beta_int, y = outcome_label, fill = outcome_label),
      inherit.aes = FALSE,
      shape = 21,
      size = 2.0,
      colour = palette_new[["dark"]],
      stroke = 0.24
    ) +
    scale_fill_manual(values = interaction_palette, guide = "none") +
    scale_x_continuous(breaks = seq(-0.4, 0.3, by = 0.1)) +
    coord_cartesian(xlim = c(-0.40, 0.30)) +
    labs(
      title = "Bootstrap interaction distributions",
      x = "p-tau217 by objective PF interaction beta",
      y = NULL
    ) +
    theme_pub() +
    theme(axis.text.y = element_text(size = 5.9))
}

make_figure3h <- function(df) {
  slope_palette <- c(
    "Low PF" = palette_new[["rose"]],
    "Mid PF" = palette_new[["purple"]],
    "High PF" = palette_new[["teal"]]
  )

  plot_df <- df %>%
    mutate(pf_level = factor(pf_level, levels = c("Low PF", "Mid PF", "High PF")))

  ggplot(plot_df, aes(.ptau, fit, colour = pf_level)) +
    geom_line(aes(y = lwr), linetype = "dashed", linewidth = 0.34, alpha = 0.72) +
    geom_line(aes(y = upr), linetype = "dashed", linewidth = 0.34, alpha = 0.72) +
    geom_line(linewidth = 0.92) +
    scale_colour_manual(values = slope_palette) +
    coord_cartesian(xlim = c(-1.5, 1.5)) +
    labs(
      title = "MemExec slope pattern",
      x = "Plasma p-tau217 (z score)",
      y = "Predicted MemExec (z score)",
      colour = NULL
    ) +
    guides(colour = guide_legend(nrow = 1, byrow = TRUE)) +
    theme_pub() +
    theme(
      legend.position = "top",
      legend.justification = "left"
    )
}

make_figure3i <- function(df) {
  plot_df <- df %>%
    mutate(
      pf_group = factor(pf_group, levels = unique(pf_group)),
      cdr_group = factor(cdr_group, levels = rev(unique(cdr_group)))
    )

  ggplot(plot_df, aes(pf_group, pct, fill = cdr_group)) +
    geom_col(width = 0.70, colour = "white", linewidth = 0.22) +
    scale_fill_manual(
      values = c(
        palette_new[["neutral_light"]],
        palette_new[["gold"]],
        palette_new[["rose"]]
      )
    ) +
    scale_y_continuous(labels = scales::label_percent(scale = 1), expand = expansion(mult = c(0, 0.02))) +
    labs(
      title = "CDR floor across physical function",
      x = NULL,
      y = "Participants",
      fill = NULL
    ) +
    theme_pub() +
    theme(
      legend.position = "top",
      legend.justification = "left",
      axis.text.x = element_text(size = 5.8)
    )
}

make_figure3j <- function(df) {
  plot_df <- df %>%
    mutate(
      component = factor(component, levels = rev(component)),
      significant = if_else(ci_low > 0 | ci_high < 0, "CI excludes zero", "CI crosses zero")
    )

  ggplot(plot_df, aes(beta, component, colour = significant)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.30, colour = palette_new[["dark"]]) +
    geom_errorbar(
      aes(xmin = ci_low, xmax = ci_high),
      orientation = "y",
      width = 0.14,
      linewidth = 0.48
    ) +
    geom_point(size = 2.2) +
    scale_colour_manual(
      values = c(
        "CI excludes zero" = palette_new[["teal"]],
        "CI crosses zero" = palette_new[["neutral"]]
      ),
      guide = "none"
    ) +
    labs(
      title = "CDR interaction decomposition",
      x = "Interaction beta (95% CI)",
      y = NULL
    ) +
    theme_pub() +
    theme(axis.text.y = element_text(size = 5.8))
}

make_figure3k <- function(df) {
  plot_df <- df %>%
    filter(is.finite(same_sign_pct)) %>%
    arrange(same_sign_pct) %>%
    mutate(outcome_label = factor(as.character(outcome_label), levels = unique(as.character(outcome_label))))

  ggplot(plot_df, aes(same_sign_pct, outcome_label, colour = outcome_label)) +
    geom_segment(
      aes(x = 50, xend = same_sign_pct, yend = outcome_label),
      linewidth = 0.70,
      alpha = 0.78
    ) +
    geom_point(size = 2.4) +
    geom_text(
      aes(label = sprintf("%.0f%%", same_sign_pct)),
      hjust = -0.38,
      size = 1.55,
      family = font_main,
      colour = palette_new[["dark"]]
    ) +
    scale_colour_manual(values = interaction_palette, guide = "none") +
    scale_x_continuous(
      limits = c(50, 104),
      breaks = c(50, 75, 100),
      labels = function(x) paste0(x, "%"),
      expand = expansion(mult = c(0, 0))
    ) +
    labs(
      title = "Bootstrap sign stability",
      x = "Resamples matching point-estimate sign",
      y = NULL
    ) +
    theme_pub() +
    theme(axis.text.y = element_text(size = 5.6))
}

