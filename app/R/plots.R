# ============================================================
# Shared plot style (matches the lab's existing figures)
# ============================================================
col_low  <- "#1f78b4"
col_high <- "#e31a1c"

theme_pub <- ggplot2::theme_bw(base_size = 13) +
  ggplot2::theme(
    plot.title       = ggplot2::element_text(face = "bold", hjust = 0.5, size = 14),
    axis.title       = ggplot2::element_text(face = "bold"),
    legend.title     = ggplot2::element_text(face = "bold"),
    panel.grid.minor = ggplot2::element_blank()
  )

# Kaplan-Meier curve drawn directly with ggplot2 (no survminer needed)
plot_km <- function(time, event, group, gene, split_label, p_value) {
  fit <- survival::survfit(survival::Surv(time, event) ~ group)
  df  <- km_steps(fit)
  
  n_tab  <- table(group)
  labels <- c(
    Low  = sprintf("Low %s (n = %d)",  gene, n_tab[["Low"]]),
    High = sprintf("High %s (n = %d)", gene, n_tab[["High"]])
  )
  p_txt <- if (is.na(p_value)) "Log-rank p = NA" else
    sprintf("Log-rank p = %s", format.pval(p_value, digits = 3, eps = 1e-4))
  
  ggplot2::ggplot(df, ggplot2::aes(time, surv, colour = strata)) +
    ggplot2::geom_step(linewidth = 0.9) +
    ggplot2::geom_point(data = df[df$n.censor > 0, ], shape = 124, size = 3) +
    ggplot2::annotate("text", x = 0, y = 0.08, hjust = 0, size = 4, label = p_txt) +
    ggplot2::scale_colour_manual(values = c(Low = col_low, High = col_high),
                                 labels = labels, name = NULL) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::scale_x_continuous(breaks = seq(0, max(df$time, 12), by = 12)) +
    ggplot2::labs(title = paste0("Overall survival: ", gene, " (", split_label, ")"),
                  x = "Time (months)", y = "Overall survival probability") +
    theme_pub +
    ggplot2::theme(legend.position = "top")
}

# Convert a survfit object into step-plot rows, adding the (0, 1) start per group
km_steps <- function(fit) {
  strata <- if (is.null(fit$strata)) rep("All", length(fit$time)) else
    rep(sub("^group=", "", names(fit$strata)), fit$strata)
  df <- data.frame(time = fit$time, surv = fit$surv,
                   n.censor = fit$n.censor, strata = strata)
  start <- data.frame(time = 0, surv = 1, n.censor = 0, strata = unique(strata))
  df <- rbind(start, df)
  df$strata <- factor(df$strata, levels = c("Low", "High"))
  df[order(df$strata, df$time), ]
}