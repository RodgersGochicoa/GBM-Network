# ============================================================
# Figures. Publication style (white), matching the lab's figures.
# ============================================================
col_low  <- "#1f78b4"
col_high <- "#e31a1c"
grp_cols <- c(Low = col_low, High = col_high)

subtype_cols   <- c(Classical = "#66c2a5", Mesenchymal = "#e78ac3", Neural = "#8da0cb", Proneural = "#fdbf6f")
treatment_cols <- c(`Combination Therapy` = "#525252", Radiotherapy = "#9ecae1",
                    Chemotherapy = "#a1d99b", `None/Unknown` = "#d9d9d9",
                    `Other or unknown` = "#d9d9d9")
sex_cols <- c(female = "#fb6a4a", male = "#4292c6")
age_cols <- c(`>60` = "#fcbba1", `<=60` = "#c6dbef")

theme_pub <- ggplot2::theme_bw(base_size = 13) +
  ggplot2::theme(
    plot.title       = ggplot2::element_text(face = "bold", hjust = 0.5, size = 14),
    plot.subtitle    = ggplot2::element_text(hjust = 0.5, colour = "grey30"),
    axis.title       = ggplot2::element_text(face = "bold"),
    legend.title     = ggplot2::element_text(face = "bold"),
    strip.background = ggplot2::element_rect(fill = "grey95", colour = "grey70"),
    strip.text       = ggplot2::element_text(face = "bold"),
    panel.grid.minor = ggplot2::element_blank()
  )

group_labels <- function(gene) c(Low = paste("Low", gene), High = paste("High", gene))
fmt_p  <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
fmt_pe <- function(p) ifelse(is.na(p), "p = NA", ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p)))
fmt_hr <- function(hr, lo, hi) ifelse(is.na(hr), "NA", sprintf("%.2f (%.2f\u2013%.2f)", hr, lo, hi))

km_steps <- function(fit) {
  strata <- if (is.null(fit$strata)) rep("All", length(fit$time)) else
    rep(sub("^[^=]*=", "", names(fit$strata)), fit$strata)
  df <- data.frame(time = fit$time, surv = fit$surv, n.censor = fit$n.censor,
                   strata = strata, stringsAsFactors = FALSE)
  start <- data.frame(time = 0, surv = 1, n.censor = 0, strata = unique(strata))
  df <- rbind(start, df)
  df$strata <- factor(df$strata, levels = c("Low", "High"))
  df[order(df$strata, df$time), ]
}

# Tick spacing adapts to follow-up: 12 months for GBM-length follow-up, wider for LGG
month_breaks <- function(t) {
  mx <- max(t, na.rm = TRUE)
  by <- if (mx <= 84) 12 else if (mx <= 168) 24 else if (mx <= 300) 48 else 60
  seq(0, max(by, ceiling(mx / by) * by), by = by)
}

# ---- stacking ggplots with aligned axes (KM + risk table) ----
stack_plots <- function(plots, heights) {
  grobs <- lapply(plots, ggplot2::ggplotGrob)
  if (length(unique(vapply(grobs, function(g) length(g$widths), integer(1)))) == 1) {
    w <- do.call(grid::unit.pmax, lapply(grobs, function(g) g$widths))
    grobs <- lapply(grobs, function(g) { g$widths <- w; g })
  }
  list(grobs = grobs, heights = heights)
}
draw_stacked <- function(sp, vp = NULL) {
  grid::grid.newpage()
  if (!is.null(vp)) grid::pushViewport(vp)
  lay <- grid::grid.layout(length(sp$grobs), 1, heights = grid::unit(sp$heights, "null"))
  grid::pushViewport(grid::viewport(layout = lay))
  for (i in seq_along(sp$grobs)) {
    grid::pushViewport(grid::viewport(layout.pos.row = i))
    grid::grid.draw(sp$grobs[[i]])
    grid::popViewport()
  }
  grid::popViewport()
  if (!is.null(vp)) grid::popViewport()
}

# ---------------- cutoff scan: five KM panels ----------------
plot_km_scan <- function(df, scan, gene) {
  parts <- lapply(seq_len(nrow(split_defs)), function(i) {
    d <- data.frame(time = df$time, event = df$event, g = make_split(df$expr, split_defs$prob[i]))
    if (length(unique(d$g)) < 2) return(NULL)
    st <- km_steps(survival::survfit(Surv(time, event) ~ g, data = d))
    st$panel <- sprintf("%s\n%s", split_defs$label[i], fmt_pe(scan$p_logrank[i]))
    st
  })
  st <- do.call(rbind, parts)
  st$panel <- factor(st$panel, levels = unique(st$panel))
  ggplot2::ggplot(st, ggplot2::aes(time, surv, colour = strata)) +
    ggplot2::geom_step(linewidth = 0.8) +
    ggplot2::geom_point(data = st[st$n.censor > 0, ], shape = 124, size = 2) +
    ggplot2::facet_wrap(~ panel, nrow = 1) +
    ggplot2::scale_colour_manual(values = grp_cols, labels = group_labels(gene), name = NULL) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::scale_x_continuous(breaks = month_breaks(df$time)[c(TRUE, FALSE)]) +
    ggplot2::labs(x = "Time (months)", y = "Overall survival") +
    theme_pub + ggplot2::theme(legend.position = "top")
}

# ---------------- KM with risk table ----------------
plot_km_risk <- function(df, gene, split_label, p, hr) {
  fit <- survival::survfit(Surv(time, event) ~ group, data = df)
  st  <- km_steps(fit)
  brk <- month_breaks(df$time)
  n   <- table(df$group)
  labs_g <- c(Low  = sprintf("Low %s (n = %d)",  gene, n[["Low"]]),
              High = sprintf("High %s (n = %d)", gene, n[["High"]]))
  txt <- paste0("Log-rank ", fmt_pe(p), "\nHR = ", fmt_hr(hr$HR, hr$lower, hr$upper))
  
  km <- ggplot2::ggplot(st, ggplot2::aes(time, surv, colour = strata)) +
    ggplot2::geom_step(linewidth = 0.9) +
    ggplot2::geom_point(data = st[st$n.censor > 0, ], shape = 124, size = 3) +
    ggplot2::annotate("text", x = 0, y = 0.08, hjust = 0, size = 3.7, label = txt) +
    ggplot2::scale_colour_manual(values = grp_cols, labels = labs_g, name = NULL) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::scale_x_continuous(breaks = brk, limits = range(brk)) +
    ggplot2::labs(title = paste0("Overall survival (", split_label, ")"), x = NULL,
                  y = "Overall survival probability") +
    theme_pub + ggplot2::theme(legend.position = "top")
  
  risk <- expand.grid(time = brk, strata = c("Low", "High"), stringsAsFactors = FALSE)
  risk$n <- mapply(function(t, s) sum(df$time >= t & df$group == s), risk$time, risk$strata)
  risk$strata <- factor(risk$strata, levels = c("High", "Low"))
  tab <- ggplot2::ggplot(risk, ggplot2::aes(time, strata, label = n, colour = strata)) +
    ggplot2::geom_text(size = 3.6) +
    ggplot2::scale_colour_manual(values = grp_cols) +
    ggplot2::scale_y_discrete(labels = group_labels(gene)) +
    ggplot2::scale_x_continuous(breaks = brk, limits = range(brk)) +
    ggplot2::labs(title = "Number at risk", x = "Time (months)", y = NULL) +
    theme_pub +
    ggplot2::theme(legend.position = "none", panel.grid = ggplot2::element_blank(),
                   panel.border = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
                   plot.title = ggplot2::element_text(size = 11, hjust = 0, face = "bold"))
  stack_plots(list(km, tab), heights = c(3.2, 1))
}

# ---------------- violin ----------------
plot_violin <- function(df, gene, cutoff, split_label) {
  n <- table(df$group); lg <- group_labels(gene)
  xl <- c(Low  = sprintf("%s\n(n = %d)", lg[["Low"]],  n[["Low"]]),
          High = sprintf("%s\n(n = %d)", lg[["High"]], n[["High"]]))
  ggplot2::ggplot(df, ggplot2::aes(group, expr, fill = group)) +
    ggplot2::geom_violin(trim = TRUE, alpha = 0.75, colour = NA, scale = "width") +
    ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
    ggplot2::geom_hline(yintercept = cutoff, linetype = "dashed", colour = "grey40") +
    ggplot2::annotate("text", x = 2.45, y = cutoff, hjust = 0, size = 3.2,
                      label = sprintf("Cutoff\n%.2f", cutoff)) +
    ggplot2::scale_fill_manual(values = grp_cols) +
    ggplot2::scale_x_discrete(labels = xl) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(title = paste0(gene, " expression (", split_label, ")"), x = NULL,
                  y = bquote(bold(.(gene)~"expression ("*log[2]*"(TPM+1))"))) +
    theme_pub + ggplot2::theme(legend.position = "none", plot.margin = ggplot2::margin(10, 60, 10, 10))
}

# ---------------- forest ----------------
plot_forest <- function(td, title) {
  td$label <- factor(td$label, levels = rev(td$label))
  td$txt <- paste0(fmt_hr(td$HR, td$lower, td$upper), "   ", fmt_pe(td$p))
  lo <- min(td$lower, na.rm = TRUE); hi <- max(td$upper, na.rm = TRUE)
  ggplot2::ggplot(td, ggplot2::aes(HR, label)) +
    ggplot2::geom_vline(xintercept = 1, linetype = "dashed", colour = "grey55") +
    ggplot2::geom_linerange(ggplot2::aes(xmin = lower, xmax = upper, colour = is_gene), linewidth = 0.8) +
    ggplot2::geom_point(ggplot2::aes(colour = is_gene, shape = is_gene), size = 3) +
    ggplot2::geom_text(ggplot2::aes(x = hi * 1.35, label = txt), hjust = 0, size = 3.1, colour = "grey15") +
    ggplot2::scale_x_log10() +
    ggplot2::scale_colour_manual(values = c(`TRUE` = col_high, `FALSE` = "black")) +
    ggplot2::scale_shape_manual(values = c(`TRUE` = 15, `FALSE` = 16)) +
    ggplot2::coord_cartesian(xlim = c(lo / 1.15, hi * 1.15), clip = "off") +
    ggplot2::labs(title = title, x = "Hazard ratio (log scale)", y = NULL) +
    theme_pub + ggplot2::theme(legend.position = "none", plot.margin = ggplot2::margin(10, 190, 10, 10))
}

# ---------------- volcano ----------------
plot_volcano <- function(res, gene, fdr = 0.05, lfc = 1) {
  res$Category  <- classify_de(res, fdr, lfc)
  res$negLogFDR <- -log10(pmax(res$FDR, 1e-300))
  res <- res[!is.na(res$negLogFDR) & is.finite(res$logFC), ]
  up <- res[res$Category == "Up", ];   up <- utils::head(up[order(up$FDR), ], 10)
  dn <- res[res$Category == "Down", ]; dn <- utils::head(dn[order(dn$FDR), ], 10)
  top <- rbind(up, dn)
  q <- res[res$gene == gene, ]
  p <- ggplot2::ggplot(res, ggplot2::aes(logFC, negLogFDR, colour = Category)) +
    ggplot2::geom_point(size = 1.3, alpha = 0.65) +
    ggplot2::geom_vline(xintercept = c(-lfc, lfc), linetype = "dashed", colour = "grey55") +
    ggplot2::geom_hline(yintercept = -log10(fdr), linetype = "dashed", colour = "grey55") +
    ggplot2::scale_colour_manual(values = c(Up = col_high, Down = col_low, NS = "grey78")) +
    ggplot2::labs(title = paste("High vs low", gene),
                  subtitle = sprintf("Up: %d genes    Down: %d genes    (FDR < %.2f, |log2FC| > %g)",
                                     sum(res$Category == "Up"), sum(res$Category == "Down"), fdr, lfc),
                  x = expression(bold(log[2]~"fold change")), y = expression(bold(-log[10]~"FDR"))) +
    theme_pub + ggplot2::theme(legend.position = "none")
  if (nrow(q)) p <- p + ggplot2::geom_point(data = q, shape = 21, size = 3.6, stroke = 1.1,
                                            colour = "black", fill = NA)
  lab <- rbind(top, q[!q$gene %in% top$gene, ])
  if (nrow(lab)) {
    rep <- "ggrepel"
    if (requireNamespace(rep, quietly = TRUE)) {
      gtr <- getExportedValue(rep, "geom_text_repel")
      p <- p + gtr(data = lab, ggplot2::aes(label = gene), colour = "black", size = 2.8,
                   max.overlaps = 30, box.padding = 0.4, segment.color = "grey60")
    } else {
      p <- p + ggplot2::geom_text(data = lab, ggplot2::aes(label = gene), colour = "black",
                                  size = 2.6, vjust = -0.8, check_overlap = TRUE)
    }
  }
  p
}

# ---------------- heatmap with annotation tracks ----------------
heatmap_tracks <- function(dd, gene) {
  tr <- list(Group = list(v = as.character(dd$group), cols = grp_cols, labels = group_labels(gene)))
  if ("subtype" %in% names(dd))
    tr[["Verhaak subtype"]] <- list(v = as.character(dd$subtype), cols = subtype_cols)
  tr$Treatment  <- list(v = as.character(dd$treatment), cols = treatment_cols)
  tr$Sex        <- list(v = as.character(dd$sex), cols = sex_cols)
  tr[["Age"]]   <- list(v = ifelse(dd$age > 60, ">60", "<=60"), cols = age_cols,
                        labels = c(`>60` = "Over 60", `<=60` = "60 or under"))
  tr
}

plot_heatmap <- function(mat, df, de, gene, n_each = 25) {
  ok <- de[is.finite(de$t) & de$gene != gene, ]
  up <- utils::head(ok$gene[order(-ok$t)], n_each)
  dn <- utils::head(ok$gene[order(ok$t)], n_each)
  genes <- c(up, dn)
  ord <- order(df$group, df$expr)
  z <- t(scale(t(mat[genes, ord, drop = FALSE])))
  z[is.na(z)] <- 0; z <- pmax(pmin(z, 2.5), -2.5)
  G <- length(genes); S <- ncol(z)
  hm <- data.frame(x = rep(seq_len(S), each = G), y = rep(rev(seq_len(G)), times = S), z = as.vector(z))
  
  tracks <- heatmap_tracks(df[ord, ], gene); nt <- length(tracks)
  ty <- G + 1.4 + (nt - seq_len(nt))
  anno <- do.call(rbind, lapply(seq_len(nt), function(k) {
    hex <- unname(tracks[[k]]$cols[tracks[[k]]$v]); hex[is.na(hex)] <- "#bdbdbd"
    data.frame(x = seq_len(S), y = ty[k], hex = hex, stringsAsFactors = FALSE)
  }))
  ggplot2::ggplot() +
    ggplot2::geom_tile(data = hm, ggplot2::aes(x, y, fill = z)) +
    ggplot2::geom_tile(data = anno, ggplot2::aes(x, y), fill = anno$hex, height = 0.85) +
    ggplot2::geom_vline(xintercept = sum(df$group == "Low") + 0.5, colour = "black", linewidth = 0.6) +
    ggplot2::geom_hline(yintercept = length(dn) + 0.5, colour = "white", linewidth = 0.8) +
    ggplot2::scale_fill_gradient2(low = col_low, mid = "white", high = col_high, midpoint = 0,
                                  limits = c(-2.5, 2.5), name = "Row z-score") +
    ggplot2::scale_y_continuous(breaks = c(rev(seq_len(G)), ty), labels = c(genes, names(tracks)),
                                expand = c(0, 0)) +
    ggplot2::scale_x_continuous(expand = c(0, 0)) +
    ggplot2::labs(title = paste("Top genes, high vs low", gene),
                  x = paste("Patients ordered by group, then", gene, "expression"), y = NULL) +
    theme_pub +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
                   panel.grid = ggplot2::element_blank(), panel.border = ggplot2::element_blank(),
                   axis.text.y = ggplot2::element_text(size = 7.5))
}

# ---------------- GSEA ----------------
plot_gsea_lollipop <- function(gs, gene, n = 12) {
  sig <- gs[!is.na(gs$FDR) & gs$FDR < 0.25, ]
  top <- utils::head(if (nrow(sig) >= 3) sig else gs, n)
  top$name <- pretty_pathway(top$pathway)
  top$dir  <- ifelse(top$NES > 0, "Up", "Down")
  top$name <- factor(top$name, levels = top$name[order(top$NES)])
  xr <- max(abs(top$NES), na.rm = TRUE) * 1.15
  x1 <- xr * 1.18; x2 <- xr * 1.62
  ggplot2::ggplot(top, ggplot2::aes(NES, name, colour = dir)) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey40") +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = NES, y = name, yend = name), linewidth = 1.3) +
    ggplot2::geom_point(size = 3.6) +
    ggplot2::geom_text(ggplot2::aes(x = x1, label = sprintf("%.2f", NES)), hjust = 0.5, size = 3.1, colour = "grey15") +
    ggplot2::geom_text(ggplot2::aes(x = x2, label = fmt_p(FDR)), hjust = 0.5, size = 3.1, colour = "grey15") +
    ggplot2::annotate("text", x = c(x1, x2), y = nrow(top) + 0.9, label = c("NES", "FDR"),
                      fontface = "bold", size = 3.2) +
    ggplot2::scale_colour_manual(values = c(Up = col_high, Down = col_low)) +
    ggplot2::coord_cartesian(xlim = c(-xr, xr), ylim = c(0.5, nrow(top) + 0.5), clip = "off") +
    ggplot2::labs(title = paste("Hallmark pathways, high vs low", gene),
                  x = "Normalized enrichment score", y = NULL) +
    theme_pub + ggplot2::theme(legend.position = "none", panel.grid.major.y = ggplot2::element_blank(),
                               plot.margin = ggplot2::margin(22, 110, 10, 10))
}

plot_gsea_curve <- function(curve, name, nes, fdr) {
  ymin <- min(curve$rs); rng <- max(curve$rs) - ymin
  hits <- curve[curve$hit, ]
  ggplot2::ggplot(curve, ggplot2::aes(rank, rs)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60") +
    ggplot2::geom_line(colour = if (isTRUE(nes > 0)) col_high else col_low, linewidth = 0.9) +
    ggplot2::geom_segment(data = hits, ggplot2::aes(x = rank, xend = rank,
                                                    y = ymin - rng * 0.06, yend = ymin - rng * 0.18),
                          colour = "grey20", linewidth = 0.3) +
    ggplot2::labs(title = name, subtitle = sprintf("NES = %.2f    FDR = %s", nes, fmt_p(fdr)),
                  x = "Gene rank (most up in High group first)", y = "Running enrichment score") +
    theme_pub
}

# ---------------- Verhaak ----------------
plot_verhaak_composition <- function(df, gene, assoc) {
  tab <- as.data.frame(table(group = df$group, subtype = droplevels(df$subtype)))
  tab$prop <- stats::ave(tab$Freq, tab$group, FUN = function(v) if (sum(v)) v / sum(v) else v)
  ggplot2::ggplot(tab, ggplot2::aes(group, prop, fill = subtype)) +
    ggplot2::geom_col(width = 0.6) +
    ggplot2::geom_text(ggplot2::aes(label = ifelse(Freq > 0, Freq, "")),
                       position = ggplot2::position_stack(vjust = 0.5), size = 3.3, colour = "grey10") +
    ggplot2::scale_fill_manual(values = subtype_cols) +
    ggplot2::scale_x_discrete(labels = group_labels(gene)) +
    ggplot2::scale_y_continuous(labels = function(v) paste0(round(v * 100), "%"),
                                expand = ggplot2::expansion(mult = c(0, 0.02))) +
    ggplot2::labs(title = "Verhaak subtype by group",
                  subtitle = paste0(assoc$test, ", ", fmt_pe(assoc$p)),
                  x = NULL, y = "Patients", fill = "Subtype") +
    theme_pub
}

plot_verhaak_scores <- function(df, vh, gene) {
  subs <- intersect(subtype_names, names(vh))
  m <- match(df$patient_id, vh$patient_id)
  long <- data.frame(group = rep(df$group, length(subs)),
                     subtype = factor(rep(subs, each = nrow(df)), levels = subs),
                     score = unlist(lapply(subs, function(s) vh[[s]][m])))
  ggplot2::ggplot(long, ggplot2::aes(group, score, fill = group)) +
    ggplot2::geom_violin(scale = "width", colour = NA, alpha = 0.75) +
    ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
    ggplot2::facet_wrap(~ subtype, nrow = 1) +
    ggplot2::scale_fill_manual(values = grp_cols) +
    ggplot2::labs(title = "Verhaak signature scores", subtitle = "ssGSEA scores, z-scored across patients",
                  x = paste(gene, "group"), y = "Score (z)") +
    theme_pub + ggplot2::theme(legend.position = "none")
}

plot_km_by_subtype <- function(df, gene) {
  parts <- lapply(levels(droplevels(df$subtype)), function(s) {
    d <- df[df$subtype %in% s, ]
    if (nrow(d) < 6 || length(unique(d$group)) < 2) return(NULL)
    st <- km_steps(survival::survfit(Surv(time, event) ~ group, data = d))
    st$panel <- sprintf("%s (n = %d)\n%s", s, nrow(d), fmt_pe(logrank_p(d$time, d$event, d$group)))
    st
  })
  st <- do.call(rbind, parts)
  if (is.null(st)) return(NULL)
  st$panel <- factor(st$panel, levels = unique(st$panel))
  ggplot2::ggplot(st, ggplot2::aes(time, surv, colour = strata)) +
    ggplot2::geom_step(linewidth = 0.8) +
    ggplot2::facet_wrap(~ panel, nrow = 1) +
    ggplot2::scale_colour_manual(values = grp_cols, labels = group_labels(gene), name = NULL) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::labs(x = "Time (months)", y = "Overall survival") +
    theme_pub + ggplot2::theme(legend.position = "top")
}