# ============================================================
# Methylation + miRNA figures (publication style, white)
# Every subtitle carries the modality's group sizes.
# ============================================================
lab_layer <- function(p, lab, size = 2.8) {
  if (!nrow(lab)) return(p)
  rep <- "ggrepel"
  if (requireNamespace(rep, quietly = TRUE))
    p + getExportedValue(rep, "geom_text_repel")(data = lab, ggplot2::aes(label = label),
                                                 colour = "black", size = size, max.overlaps = 30, box.padding = 0.4, segment.color = "grey60")
  else p + ggplot2::geom_text(data = lab, ggplot2::aes(label = label), colour = "black",
                              size = size * 0.95, vjust = -0.8, check_overlap = TRUE)
}

# ---------- methylation ----------
plot_meth_violin <- function(df, gene, bal) {
  p <- tryCatch(stats::wilcox.test(beta ~ group, data = df, exact = FALSE)$p.value, error = function(e) NA)
  ggplot2::ggplot(df, ggplot2::aes(group, beta, fill = group)) +
    ggplot2::geom_violin(trim = TRUE, alpha = 0.75, colour = NA, scale = "width") +
    ggplot2::geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
    ggplot2::scale_fill_manual(values = grp_cols) +
    ggplot2::scale_x_discrete(labels = group_labels(gene)) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::labs(title = paste(gene, "promoter methylation"),
                  subtitle = paste0(n_label(bal), "  |  Wilcoxon ", fmt_pe(p)),
                  x = NULL, y = expression(bold("Promoter methylation ("*beta*")"))) +
    theme_pub + ggplot2::theme(legend.position = "none")
}

plot_meth_scatter <- function(df, gene, bal) {
  ct <- tryCatch(stats::cor.test(df$beta, df$expr, method = "spearman", exact = FALSE),
                 error = function(e) NULL)
  sub <- if (is.null(ct)) n_label(bal) else
    sprintf("%s  |  Spearman rho = %.2f, %s", n_label(bal), ct$estimate, fmt_pe(ct$p.value))
  ggplot2::ggplot(df, ggplot2::aes(beta, expr)) +
    ggplot2::geom_point(ggplot2::aes(fill = group), shape = 21, size = 2.3, colour = "grey30", stroke = 0.3) +
    ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "black", linewidth = 0.6) +
    ggplot2::scale_fill_manual(values = grp_cols, labels = group_labels(gene), name = NULL) +
    ggplot2::labs(title = paste(gene, "methylation vs expression"), subtitle = sub,
                  x = expression(bold("Promoter methylation ("*beta*")")),
                  y = bquote(bold(.(gene)~"expression ("*log[2]*"(TPM+1))"))) +
    theme_pub + ggplot2::theme(legend.position = "top")
}

plot_meth_volcano <- function(res, gene, bal) {
  res$cls <- classify_meth(res); res <- res[!is.na(res$FDR), ]
  res$y <- -log10(pmax(res$FDR, 1e-300))
  top <- rbind(utils::head(res[res$cls == "Hyper", ][order(res$FDR[res$cls == "Hyper"]), ], 10),
               utils::head(res[res$cls == "Hypo", ][order(res$FDR[res$cls == "Hypo"]), ], 10))
  q <- res[res$gene == gene, ]
  lab <- rbind(top, q[!q$gene %in% top$gene, ]); lab$label <- lab$gene
  p <- ggplot2::ggplot(res, ggplot2::aes(delta_beta, y, colour = cls)) +
    ggplot2::geom_point(size = 1.2, alpha = 0.6) +
    ggplot2::geom_vline(xintercept = c(-METH_DB, METH_DB), linetype = "dashed", colour = "grey55") +
    ggplot2::geom_hline(yintercept = -log10(METH_FDR), linetype = "dashed", colour = "grey55") +
    ggplot2::scale_colour_manual(values = c(Hyper = col_high, Hypo = col_low, NS = "grey78")) +
    ggplot2::labs(title = paste("Promoter methylation, high vs low", gene),
                  subtitle = sprintf("%s  |  Hyper: %d  Hypo: %d  (FDR < %.2f, |delta beta| >= %.2f)",
                                     n_label(bal), sum(res$cls == "Hyper"), sum(res$cls == "Hypo"),
                                     METH_FDR, METH_DB),
                  x = expression(bold(Delta*beta*" (High - Low)")), y = expression(bold(-log[10]~"FDR"))) +
    theme_pub + ggplot2::theme(legend.position = "none")
  if (nrow(q)) p <- p + ggplot2::geom_point(data = q, shape = 21, size = 3.6, stroke = 1.1,
                                            colour = "black", fill = NA)
  lab_layer(p, lab)
}

plot_meth_heatmap <- function(B, g, expr, res, gene, bal, n_each = 20) {
  r <- res[!is.na(res$p), ]
  up <- utils::head(r$gene[order(-r$t)], n_each); dn <- utils::head(r$gene[order(r$t)], n_each)
  genes <- c(up, dn)
  ord <- order(g, expr)
  z <- t(scale(t(B[genes, ord, drop = FALSE]))); z[!is.finite(z)] <- 0; z <- pmax(pmin(z, 2.5), -2.5)
  G <- length(genes); S <- ncol(z)
  hm <- data.frame(x = rep(seq_len(S), each = G), y = rep(rev(seq_len(G)), times = S), z = as.vector(z))
  trk <- data.frame(x = seq_len(S), y = G + 1.4, hex = unname(grp_cols[as.character(g[ord])]))
  ggplot2::ggplot() +
    ggplot2::geom_tile(data = hm, ggplot2::aes(x, y, fill = z)) +
    ggplot2::geom_tile(data = trk, ggplot2::aes(x, y), fill = trk$hex, height = 0.85) +
    ggplot2::geom_vline(xintercept = sum(g == "Low") + 0.5, colour = "black", linewidth = 0.6) +
    ggplot2::geom_hline(yintercept = length(dn) + 0.5, colour = "white", linewidth = 0.8) +
    ggplot2::scale_fill_gradient2(low = col_low, mid = "white", high = col_high, midpoint = 0,
                                  limits = c(-2.5, 2.5), name = "Row z-score") +
    ggplot2::scale_y_continuous(breaks = c(rev(seq_len(G)), G + 1.4), labels = c(genes, "Group"), expand = c(0, 0)) +
    ggplot2::scale_x_continuous(expand = c(0, 0)) +
    ggplot2::labs(title = paste("Most differentially methylated promoters, high vs low", gene),
                  subtitle = n_label(bal), x = paste("Patients ordered by group, then", gene, "expression"), y = NULL) +
    theme_pub +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
                   panel.grid = ggplot2::element_blank(), panel.border = ggplot2::element_blank(),
                   axis.text.y = ggplot2::element_text(size = 7.5))
}

# ---------- miRNA ----------
plot_mirna_volcano <- function(res, gene, bal, method) {
  res$cls <- classify_mirna(res); res <- res[!is.na(res$FDR), ]
  res$y <- -log10(pmax(res$FDR, 1e-300))
  sig <- res[res$cls != "NS", ]
  lab <- utils::head(sig[order(sig$FDR), ], 15); lab$label <- sub("^hsa-", "", lab$mirna)
  p <- ggplot2::ggplot(res, ggplot2::aes(logFC, y, colour = cls)) +
    ggplot2::geom_point(size = 1.8, alpha = 0.7) +
    ggplot2::geom_vline(xintercept = c(-MIR_LFC, MIR_LFC), linetype = "dashed", colour = "grey55") +
    ggplot2::geom_hline(yintercept = -log10(MIR_FDR), linetype = "dashed", colour = "grey55") +
    ggplot2::scale_colour_manual(values = c(Up = col_high, Down = col_low, NS = "grey78")) +
    ggplot2::labs(title = paste("miRNA expression, high vs low", gene),
                  subtitle = sprintf("%s  |  Up: %d  Down: %d  |  %s", n_label(bal),
                                     sum(res$cls == "Up"), sum(res$cls == "Down"), method),
                  x = expression(bold(log[2]~"fold change")), y = expression(bold(-log[10]~"FDR"))) +
    theme_pub + ggplot2::theme(legend.position = "none")
  lab_layer(p, lab)
}

plot_mirna_cor <- function(cr, gene, n_pat, n = 15) {
  top <- utils::head(cr[order(cr$rho), ], n)
  top$name <- factor(sub("^hsa-", "", top$mirna), levels = rev(sub("^hsa-", "", top$mirna)))
  top$sig <- ifelse(top$FDR < 0.05, "FDR < 0.05", "not significant")
  ggplot2::ggplot(top, ggplot2::aes(rho, name, colour = sig)) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey40") +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = rho, y = name, yend = name), linewidth = 1.2) +
    ggplot2::geom_point(size = 3.2) +
    ggplot2::scale_colour_manual(values = c(`FDR < 0.05` = col_low, `not significant` = "grey65"), name = NULL) +
    ggplot2::labs(title = paste("miRNAs most negatively correlated with", gene),
                  subtitle = sprintf("Spearman, %d patients with both measurements (candidate regulators)", n_pat),
                  x = paste("Spearman rho with", gene, "mRNA"), y = NULL) +
    theme_pub + ggplot2::theme(legend.position = "top", panel.grid.major.y = ggplot2::element_blank())
}

plot_mirna_heatmap <- function(L, g, expr, res, gene, bal, n_each = 15) {
  r <- res[!is.na(res$p), ]
  up <- utils::head(r$mirna[order(-r$t)], n_each); dn <- utils::head(r$mirna[order(r$t)], n_each)
  ms <- c(up, dn); ord <- order(g, expr)
  z <- t(scale(t(L[ms, ord, drop = FALSE]))); z[!is.finite(z)] <- 0; z <- pmax(pmin(z, 2.5), -2.5)
  G <- length(ms); S <- ncol(z)
  hm <- data.frame(x = rep(seq_len(S), each = G), y = rep(rev(seq_len(G)), times = S), z = as.vector(z))
  trk <- data.frame(x = seq_len(S), y = G + 1.4, hex = unname(grp_cols[as.character(g[ord])]))
  ggplot2::ggplot() +
    ggplot2::geom_tile(data = hm, ggplot2::aes(x, y, fill = z)) +
    ggplot2::geom_tile(data = trk, ggplot2::aes(x, y), fill = trk$hex, height = 0.85) +
    ggplot2::geom_vline(xintercept = sum(g == "Low") + 0.5, colour = "black", linewidth = 0.6) +
    ggplot2::geom_hline(yintercept = length(dn) + 0.5, colour = "white", linewidth = 0.8) +
    ggplot2::scale_fill_gradient2(low = col_low, mid = "white", high = col_high, midpoint = 0,
                                  limits = c(-2.5, 2.5), name = "Row z-score") +
    ggplot2::scale_y_continuous(breaks = c(rev(seq_len(G)), G + 1.4),
                                labels = c(sub("^hsa-", "", ms), "Group"), expand = c(0, 0)) +
    ggplot2::scale_x_continuous(expand = c(0, 0)) +
    ggplot2::labs(title = paste("Most differentially expressed miRNAs, high vs low", gene),
                  subtitle = n_label(bal), x = paste("Patients ordered by group, then", gene, "expression"), y = NULL) +
    theme_pub +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
                   panel.grid = ggplot2::element_blank(), panel.border = ggplot2::element_blank(),
                   axis.text.y = ggplot2::element_text(size = 8))
}