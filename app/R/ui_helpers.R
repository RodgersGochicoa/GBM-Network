# ============================================================
# UI building blocks
# ============================================================
pl_card <- function(title, ..., subtitle = NULL, class = NULL) {
  div(class = paste(c("pl-card", class), collapse = " "),
      div(class = "pl-card-head",
          div(h4(title), if (!is.null(subtitle)) p(class = "pl-card-sub", subtitle))),
      div(class = "pl-card-body", ...))
}

plate <- function(id, height) {
  tagList(div(class = "plate", plotOutput(id, height = height)),
          div(class = "fig-tools", downloadLink(paste0("dl_", id), "Download PNG")))
}

coming_soon <- function(title, body) {
  div(class = "coming-soon",
      tags$img(src = "emblem.png", alt = ""),
      h2(title), p(body),
      span(class = "soon-chip", "Planned for a later release"))
}

# tbl: data.frame of display strings. sig: named list of p-value vectors to highlight.
result_table <- function(tbl, row_class = NULL, sig = NULL, num_cols = NULL) {
  cols <- names(tbl)
  if (is.null(num_cols)) num_cols <- cols[-1]
  head <- tags$thead(tags$tr(lapply(cols, function(cn)
    tags$th(class = if (cn %in% num_cols) "num", cn))))
  body <- tags$tbody(lapply(seq_len(nrow(tbl)), function(i) {
    tags$tr(class = if (!is.null(row_class) && nzchar(row_class[i])) row_class[i],
            lapply(cols, function(cn) {
              pv  <- sig[[cn]]
              cls <- c(if (cn %in% num_cols) "num",
                       if (!is.null(pv) && !is.na(pv[i]) && pv[i] < 0.05) "sig")
              tags$td(class = if (length(cls)) paste(cls, collapse = " "), as.character(tbl[[cn]][i]))
            }))
  }))
  div(class = "table-wrap", tags$table(class = "result-table", head, body))
}

legend_chips <- function(tracks) {
  div(class = "legend-chips", lapply(names(tracks), function(nm) {
    tr <- tracks[[nm]]
    present <- intersect(names(tr$cols), unique(tr$v))
    div(class = "legend-group", tags$strong(nm),
        lapply(present, function(lv) span(class = "chip",
                                          tags$i(style = paste0("background:", tr$cols[[lv]])),
                                          if (!is.null(tr$labels)) tr$labels[[lv]] else lv)))
  }))
}