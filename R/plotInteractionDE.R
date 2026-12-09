#'@include All-classes.R
NULL

#' plotInteractionDE
#'
#' Visualizes contact-induced differential expression results returned by
#' \code{\link{calculateInteractionDE}} as either a volcano plot or an
#' observed-vs.-expected expression scatter plot.
#'
#' @name plotInteractionDE
#' @rdname plotInteractionDE
#' @aliases plotInteractionDE
#' @param de data.frame; Output tibble from \code{\link{calculateInteractionDE}}.
#' @param type character; Plot type: "volcano" or "scatter".
#' @param alpha numeric; Adjusted p-value threshold for highlighting genes.
#' @param log2fc.cut numeric; Absolute log2 fold-change threshold for highlighting genes.
#' @param n.label integer; Number of top significant genes to label.
#' @param colours character; Named or length-3 vector of colours for c("up", "down", "ns").
#' @param ... additional arguments to pass on.
#' @return A ggplot2 object.
#' @author Jason T. Serviss
#' @export
setGeneric("plotInteractionDE", function(de, ...) {
  standardGeneric("plotInteractionDE")
})

#' @rdname plotInteractionDE
#' @export
#' @import ggplot2
#' @importFrom dplyr arrange case_when filter mutate slice_head
#' @importFrom ggthemes theme_few
#' @importFrom rlang .data
#' 
setMethod("plotInteractionDE", "data.frame", function(
  de,
  type = c("volcano", "scatter"),
  alpha = 0.05,
  log2fc.cut = 1,
  n.label = 10L,
  colours = c(up = "#f63b32", down = "#1c54a8", ns = "grey75"),
  ...
){
  type <- match.arg(type)

  req_cols <- c("gene", "from", "to", "mean.obs", "mean.exp", "log2FC", "padj")
  if (!all(req_cols %in% colnames(de))) {
    missing_cols <- paste(req_cols[!req_cols %in% colnames(de)], collapse = ", ")
    stop(paste0("Missing required columns in 'de': ", missing_cols))
  }

  plot_df <- de %>%
    dplyr::mutate(
      status = dplyr::case_when(
        .data$padj < alpha & .data$log2FC >= log2fc.cut ~ "up",
        .data$padj < alpha & .data$log2FC <= -log2fc.cut ~ "down",
        TRUE ~ "ns"
      ),
      status = factor(.data$status, levels = c("up", "down", "ns")),
      neg_log10_padj = -log10(pmax(.data$padj, .Machine$double.xmin))
    )

  label_df <- plot_df %>%
    dplyr::filter(.data$status != "ns") %>%
    dplyr::arrange(.data$padj, dplyr::desc(abs(.data$log2FC))) %>%
    dplyr::slice_head(n = n.label)

  pair_title <- paste0(unique(plot_df$from), " -- ", unique(plot_df$to))

  if (type == "volcano") {
    p <- ggplot(plot_df, aes(x = .data$log2FC, y = .data$neg_log10_padj, colour = .data$status)) +
      geom_point(alpha = 0.8, shape = 16) +
      geom_vline(xintercept = c(-log2fc.cut, log2fc.cut), linetype = "dashed", colour = "grey40") +
      geom_hline(yintercept = -log10(alpha), linetype = "dashed", colour = "grey40") +
      labs(
        title = pair_title,
        x = "log2 fold-change (Obs. / Exp.)",
        y = "-log10(adjusted p-value)",
        colour = "Status"
      )
  } else {
    p <- ggplot(plot_df, aes(x = log2(.data$mean.exp + 1), y = log2(.data$mean.obs + 1), colour = .data$status)) +
      geom_point(alpha = 0.8, shape = 16) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey40") +
      labs(
        title = pair_title,
        x = "log2(Expected CPM + 1)",
        y = "log2(Observed CPM + 1)",
        colour = "Status"
      )
  }

  if (nrow(label_df) > 0) {
    if (requireNamespace("ggrepel", quietly = TRUE)) {
      p <- p + ggrepel::geom_text_repel(data = label_df, aes(label = .data$gene), size = 3.5, show.legend = FALSE)
    } else {
      p <- p + geom_text(data = label_df, aes(label = .data$gene), vjust = -0.5, size = 3.5, show.legend = FALSE)
    }
  }

  p +
    scale_colour_manual(values = colours) +
    ggthemes::theme_few() +
    theme(legend.position = "top")
})
