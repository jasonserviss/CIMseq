#'@include All-classes.R
NULL

#' plotSwarmGraph
#'
#' Description.
#'
#' Details.
#'
#' @name plotSwarmGraph
#' @rdname plotSwarmGraph
#' @aliases plotSwarmGraph
#' @param swarm CIMseqSwarm; A CIMseqSwarm object.
#' @param singlets CIMseqSinglets; A CIMseqSinglets object.
#' @param multiplets CIMseqMultiplets; A CIMseqMultiplets object.
#' @param ... additional arguments to pass on.
#' @return The spPlot function returns an object of class spCounts.
#' @author Jason T. Serviss
#' @keywords plotSwarmGraph
#' @examples
#'
#' p <- plotSwarmGraph(
#' CIMseqSwarm_test, CIMseqSinglets_test, CIMseqMultiplets_test
#' )
#'
NULL

#' @rdname plotSwarmGraph
#' @export

setGeneric("plotSwarmGraph", function(
  swarm, singlets, multiplets, ...
){
    standardGeneric("plotSwarmGraph")
})

#' @rdname plotSwarmGraph
#' @export

setMethod(
  "plotSwarmGraph", c("CIMseqSwarm", "CIMseqSinglets", "CIMseqMultiplets"), 
  function(
    swarm, singlets, multiplets, ...
){
  tsneMeans <- means.dim.red(
    getData(singlets, "dim.red"), 
    getData(singlets, "classification")
  )
  p <- calculateEdgeStats(swarm, singlets, multiplets) |>
    dplyr::filter(.data$from < .data$to) |>
    tidyr::unite(
      "connection", dplyr::all_of(c("from", "to")), sep = "-", remove = FALSE
    ) |>
    dplyr::select(dplyr::all_of(c("from", "to", "connection", "weight", "pval"))) |>
    igraph::graph_from_data_frame(directed = FALSE) |>
    tidygraph::as_tbl_graph() |> #better if this could be done directly; avoids importing igraph
    tidygraph::activate(nodes) |>
    dplyr::rename(Class = dplyr::all_of("name")) |>
    #remove edges with 0 weight
    tidygraph::activate(edges) |>
    dplyr::filter(.data[["weight"]] > 0) |>
    #plot base plot with custom layout according to tsne
    ggraph(layout = tsneMeans) +
    #plot edges
    geom_edge_link(
      edge_colour = "black", aes(edge_width = .data[['weight']]), 
      edge_alpha = 0.3, lineend = "round"
    ) +
    # add all cells
    geom_node_point(
      data = tidySinglets(singlets),
      aes(
        x = .data$`dim.red dim 1`, 
        y = .data$`dim.red dim 2`, 
        colour = .data$classification
      ),
      alpha = 0.3
    ) +
    #add mean point for each class
    geom_node_point(
      data = tsneMeans, aes(colour = .data[['classification']]), size = 5
    ) +
    #change the color scale
    scale_colour_manual(name = "classification", values = col40()) +
    ggthemes::theme_few() +
    theme(legend.position = "top", legend.title = element_text(hjust = 0.5)) +
    guides(
      colour = guide_legend(title = "Classification", title.position = "top"),
      edge_width = guide_legend(title = "Weight", title.position = "top")
    )
    
    p
    return(p)
})

#' plotSwarmCircos
#'
#'
#' @name plotSwarmCircos
#' @rdname plotSwarmCircos
#' @param swarm CIMseqSwarm; A CIMseqSwarm object.
#' @param singlets CIMseqSinglets; A CIMseqSinglets object.
#' @param multiplets CIMseqMultiplets; A CIMseqMultiplets object.
#' @param classOrder character; Order of the cell types / classes on the circos.
#' @param connectionClass character; Vector of length 1 specifying the class /
#' cell type to plot or NULL to plot all classes / cell types.
#' @param alpha numeric; Vector of length 1 specifying which p-values are
#' considered significant.
#' @param weightCut integer; Vector of length 1 specifying weights below which 
#' the p-value should not be calculated.
#' @param label.cex numeric; Vector of length 1 between [0, 1] indicating the
#'  size of the cell type labels.
#' @param legend logical; indicates if the legends should be plotted.
#' @param theoretical.max integer; See \code{\link{estimateCells}}.
#' @param h.ratio numeric; See \code{\link[circlize]{circos.link}}.
#' @param pal character; A vector including the colour palette for the score
#' colours.
#' @param nonSigCol character; Vector of length 1 indicating the colours for 
#' non-significant connections.
#' @param classColour character; Colours for the classes. Order should 
#'  correspond to classOrder argument.
#' @param gap.degree numeric; Controls the amount of space between the classes.
#'  See \code{\link[circlize]{circos.par}}.
#' @param clear logical; Should \code{\link[circlize]{circos.clear}} be called
#'   when finished plotting?
#' @param ... additional arguments to pass on.
#' @return A ggplot object.
#' @author Jason T. Serviss
NULL

#' @rdname plotSwarmCircos

setGeneric("plotSwarmCircos", function(
  swarm, ...
){
  standardGeneric("plotSwarmCircos")
})

#' @rdname plotSwarmCircos
#' @export

setMethod("plotSwarmCircos", "CIMseqSwarm", function(
  swarm, singlets, multiplets, classOrder = NULL, connectionClass = NULL, 
  alpha = 0.05, weightCut = 0, label.cex = 1, legend = TRUE, 
  theoretical.max = NULL, h.ratio = 0.5,
  pal = NULL, nonSigCol = "grey90", classColour = NULL, gap.degree = NULL, 
  clear = TRUE, ...
){
  pval <- weight <- significant <- score <- idx <- p.col <- from <- to <- NULL
  frac <- connectionID <- super <- connectionName <- position <- nr <- NULL
  colour <- NULL
  if(is.null(pal)) {
    a <- "grey90"
    b <- grDevices::hcl.colors(1, "Viridis")
    pal <- grDevices::colorRampPalette(c(a, b))(120)[20:110]
  }
  if(!is.null(classOrder)) {
    # Check that supplied classOrder is conformant
    sngClass <- unique(getData(singlets, "classification"))
    if(!identical(sort(sngClass), sort(classOrder))) {
      stop("classOrder and singlet classification do not match!")
    }
  } else {
    classOrder <- unique(getData(singlets, "classification"))
  }
  
  fractions <- getData(swarm, "fractions")
  if(is.null(classOrder)) classOrder <- unique(getData(singlets, "classification"))
  if(is.null(classColour)) classColour <- col40()[1:length(classOrder)]
  colours <- tibble::tibble(
    class = classOrder, 
    colour = classColour,
    nr = 1:length(classOrder),
    combined = paste0("(", nr, ") ", class)
  )
  
  #calculate statitistics and connection colors
  ps <- calculateEdgeStats(
    swarm, singlets, multiplets, theoretical.max = theoretical.max
  ) |>
    dplyr::mutate(significant = dplyr::if_else(
      pval < alpha & weight > weightCut, TRUE, FALSE
    )) |>
    dplyr::group_by(significant) |>
    dplyr::mutate(idx = dplyr::ntile(score, length(pal))) |>
    dplyr::ungroup() |>
    dplyr::mutate(p.col = pal[idx]) |>
    dplyr::mutate(p.col = dplyr::if_else(!significant, nonSigCol, p.col)) |>
    dplyr::arrange(idx)
  
  #calculate edge data and add fraction colours
  edges <- longFormConnections(
    swarm, singlets, multiplets, theoretical.max = theoretical.max
  ) |>
    dplyr::arrange(match(from, classOrder), match(to, classOrder)) |>
    dplyr::mutate(idx = rank(frac)) |>
    dplyr::mutate(f.col =  grDevices::hcl.colors(max(idx), "Viridis")[idx]) |>
    dplyr::select(-idx)
  
  if(is.null(connectionClass)) {
    filtered <- edges
  } else {
    filtered <- dplyr::filter(edges, from == connectionClass | to == connectionClass)
  }
  
  if(nrow(filtered) == 0) return(invisible(NULL))
  
  #join all data, select directional connections, arrange and add positions
  data <- filtered |>
    dplyr::inner_join(ps, by = c("from", "to")) |>
    tidyr::separate(connectionID, into = c("super", "sub"), sep = "\\.", remove = FALSE) |>
    dplyr::group_by(sub) |> 
    dplyr::filter(pval == min(pval)) |>
    dplyr::ungroup() |>
    dplyr::select(-sub, -super) |>
    dplyr::group_by(class) |>
    #arrange(.closestCircle(
    #  match(from, classOrder), match(to, classOrder),
    #  match(class, classOrder), 12
    #), .by_group=TRUE) |>
    dplyr::arrange(.closestCircle(
      match(from, classOrder), match(to, classOrder),
      match(class, classOrder), length(classOrder)
    ), .by_group=TRUE) |>
    dplyr::mutate(position = 1:dplyr::n()) |>
    dplyr::ungroup() |>
    dplyr::arrange(significant, to, frac) |>
    as.data.frame()
  
  #add legend
  if(legend) {
    #layout
    op <- graphics::par(mar = graphics::par("mar")/2)
    graphics::layout(
      matrix(c(1, 2, 3, 5, 5, 5, 4, 4, 4), nrow = 3, byrow = TRUE), 
      widths = c(1, 1, 1, 1, 1), heights = c(1, 8, 2)
    )
    
    #create
    l1 <- .ns_legend(data, nonSigCol)
    l2 <- .obsexp_legend(data, pal, alpha)
    l3 <- .frac_legend(data)
    l4 <- .class_legend(colours)
  }
  
  #base circos plot
  posdat <- data |> 
    dplyr::group_by(class) |> 
    dplyr::summarize(start = min(position), end = max(position)) |> 
    dplyr::arrange(match(class, colours$class)) |>
    dplyr::full_join(tibble::tibble(class = classOrder), by = "class") |>
    tidyr::replace_na(list(start = 1, end = 2)) |>
    as.data.frame() |>
    tibble::column_to_rownames("class")
  
  if(is.null(gap.degree)) gap.degree <- 200.0 / length(classOrder)
  
  #initialize circos
  circos.par(gap.degree = gap.degree, cell.padding = c(0, 0))
  circos.initialize(factors = as.character(classOrder), xlim = posdat)
  
  #add labels
  circos.track(ylim = c(0, 1), bg.border = NA, track.height = 0.05,
               panel.fun = function(x, y) {
                 sector.index = get.cell.meta.data("sector.index")
                 xcenter = get.cell.meta.data("xcenter")
                 ycenter = get.cell.meta.data("ycenter")
                 circos.text(
                   x = xcenter, y = ycenter, 
                   labels = dplyr::filter(colours, class == sector.index)$nr, 
                   sector.index = sector.index, col = "grey45", facing = "downward", 
                   cex = label.cex
                 )
               })
  
  #add colour panels
  circos.trackPlotRegion(
    ylim = c(0, 1), bg.col = dplyr::pull(colours, colour),
    bg.border = NA, track.height = 0.1
  )
  
  #add fractions
  circos.track(
    ylim = c(0, 1), bg.border = "darkgrey", track.height = 0.05, 
    track.margin = c(0.0001, 0.0001), bg.lwd = 0.3,
    panel.fun = function(x, y) {
      sector.index <- CELL_META$sector.index
      m <- dplyr::filter(data, class == sector.index) |>
        dplyr::group_by(to) |>
        dplyr::mutate(frac.pos = sort(position)) |>
        dplyr::ungroup()
      if(nrow(m) == 0) return(NA)
      for(i in 1:nrow(m)) {
        circos.rect(
          xleft = m$frac.pos[i], ybottom = 0,
          xright = m$frac.pos[i], ytop = 1,
          sector.index = sector.index,
          border = m$f.col[i], col = m$f.col[i]
        )
      }
    })
  
  #add links
  for(i in 1:length(unique(data$connectionID))) {
    conn <- dplyr::filter(data, connectionID == unique(data$connectionID)[i])
    if(nrow(conn) != 2) stop("error")
    circos.link(
      dplyr::pull(conn, class)[1], dplyr::pull(conn, position)[1],
      dplyr::pull(conn, class)[2], dplyr::pull(conn, position)[2],
      col = unique(dplyr::pull(conn, p.col)),
      lwd = 200 / length(unique(data$connectionID)),
      h.ratio = h.ratio
    )
  }
  if(clear) circos.clear()
  if(legend) graphics::par(op)
  return(invisible(data))
})

.closestCircle <- function(from, to, class, max) {
  o <- class == to
  to[o] <- from[o]
  from[o] <- class[o]
  if(any(is.na(from))) {
    cat(paste("NA pos: ", from))
  }
  mid <- as.integer(max/2)
  adj <- mid-from
  from <- (from+adj) %% max
  to <- (to+adj) %% max
  pos <- to-from
  pos[pos < 0] <- -mid-pos[pos < 0]
  pos[pos > 0] <- mid-pos[pos > 0]
  return(pos)
}

.ns_legend <- function(data, nonSigCol) {
  connectionID <- NULL
  p <- data |>
    ggplot() +
    geom_bar(aes(connectionID, fill = "n.s.")) +
    guides(fill = guide_legend(
      label.position = "bottom", title.position = "top",
      frame.colour = "black"
    )) +
    scale_fill_manual(values = nonSigCol) +
    theme(
      legend.position = "top",
      legend.margin = margin(t = 0, b = 0, unit = 'cm'),
      legend.key = element_blank(),
      legend.title = element_blank(),
      legend.box.background = element_rect(colour = "grey20"),
      legend.box.margin = margin(t = 3, r = 3, b = 1, l = 3, unit = "pt")
    )
  l <- g_legend(p)
  draw_legend(l)
}

.obsexp_legend <- function(data, pal, alpha) {
  pval <- score <- NULL
  p <- data |>
    dplyr::filter(pval < alpha) |>
    ggplot() + 
    geom_point(aes(pval, score, colour = score)) + 
    scale_colour_gradientn(colours = c(pal[1], pal[length(pal)])) +
    guides(colour = guide_colorbar(
      title = "Obs. / Exp.", title.position = "top", title.hjust = 0.5
    )) +
    theme(
      legend.position = "top",
      legend.margin = margin(t = 0, b = 0, unit='cm'),
      legend.key = element_blank(),
      legend.box.background = element_blank()
    )
  l <- g_legend(p)
  draw_legend(l)
}

.frac_legend <- function(data) {
  pval <- score <- frac <- NULL
  p <- data |>
    ggplot() + 
    geom_point(aes(pval, score, colour = frac)) + 
    scale_colour_viridis_c() +
    guides(colour = guide_colorbar(
      title = "Fractions", title.position = "top", title.hjust = 0.5
    )) +
    theme(
      legend.position = "top",
      legend.margin = margin(b = 0, unit='cm')
    )
  l <- g_legend(p)
  draw_legend(l)
}

.class_legend <- function(colours) {
  combined <- colour <- NULL
  p <- colours |>
    dplyr::mutate(combined = readr::parse_factor(combined, levels = combined)) |>
    ggplot() + 
    geom_bar(aes(combined, fill = colour)) + 
    scale_fill_identity(
      guide = "legend", 
      labels = dplyr::pull(colours, combined), 
      breaks = dplyr::pull(colours, colour)
    ) +
    guides(fill = guide_legend(title = NULL)) +
    theme(
      legend.position = "bottom", 
      legend.margin = margin(t = 10, r = 0, b = 50, l = 0, unit = "pt")
    )
  l <- g_legend(p)
  draw_legend(l)
}

#' plotSwarmGenes
#'
#'
#' @name plotSwarmGenes
#' @rdname plotSwarmGenes
#' @aliases plotSwarmGenes
#' @param swarm CIMseqSwarm; A CIMseqSwarm object.
#' @param singlets CIMseqSinglets; A CIMseqSinglets object.
#' @param multiplets CIMseqMultiplets; A CIMseqMultiplets object.
#' @param genes Character; Genes to be plotted. Cannot exceed 10.
#' @param multipletsToPlot Character; Multiplets to be plotted.
#' @param freq Numeric, Length 1 vector indicating the frequency the cost should
#'  be calculated along x.
#' @param ... additional arguments to pass on.
#' @return A ggplot object.
#' @author Jason T. Serviss
#' @keywords plotSwarmGenes
NULL

#' @rdname plotSwarmGenes

setGeneric("plotSwarmGenes", function(
  swarm, ...
){
  standardGeneric("plotSwarmGenes")
})

#' @rdname plotSwarmGenes
#' @export

setMethod("plotSwarmGenes", "CIMseqSwarm", function(
  swarm, singlets, multiplets, genes, multipletsToPlot, freq = 10, ...
){
  gene <- syntheticMultipletID <- syntheticValues <- pos <- count <- NULL
  ind.dpois.norm <- dpois.x <- cost.norm <- cost.real <- NULL
  
  # Validate genes first against rownames(getData(singlets, "counts.cpm"))
  sngNames <- rownames(getData(singlets, "counts.cpm"))
  if (!all(genes %in% sngNames)) {
    notFound <- paste(genes[!genes %in% sngNames], collapse = ", ")
    stop(paste0(notFound, " not found in the data"))
  }
  
  geneIdx <- which(sngNames %in% genes)
  sm <- appropriateSinglets(singlets, getData(swarm, "singlet.idx"), geneIdx)
  rownames(sm) <- sub("(.*)\\.[0-9]*", "\\1", rownames(sm))
  
  cpm <- getData(multiplets, "counts.cpm")
  nSyntheticMultiplets <- getData(swarm, "arguments")$nSyntheticMultiplets
  #selectInd <- getData(multiplets, "features")
  fractions <- getData(swarm, "fractions")
  
  if(length(genes) > 10) {
    stop("Plotting more than 10 genes at a time is not possible.")
  }
  
  #process synthetic data
  synthetic <- purrr::map(multipletsToPlot, function(m) {
    f <- as.numeric(fractions[m, ])
    gNames <- unique(rownames(sm))
    
    #.buildSyntheticMultiplets is in post.processing.R
    .buildSyntheticMultiplets(f, sm, length(geneIdx), nSyntheticMultiplets) |>
    matrix_to_tibble(drop = TRUE) |>
    tibble::add_column(gene = gNames, .before = 1) |>
    dplyr::filter(gene %in% genes) |>
    tidyr::pivot_longer(
      cols = -"gene",
      names_to = "syntheticMultipletID",
      values_to = "syntheticValues"
    ) |>
    dplyr::mutate(
      syntheticMultipletID = sub("...(.*)", "\\1", syntheticMultipletID)
    ) |>
    tibble::add_column(sample = m)
  }) |>
  dplyr::bind_rows()
  
  #process real data and bind synthetic
  if(length(multipletsToPlot) == 1) {
    data <- cpm[rownames(cpm) %in% genes, multipletsToPlot, drop = FALSE] |>
      as.data.frame() |>
      stats::setNames(multipletsToPlot) |>
      tibble::rownames_to_column("gene") |>
      tibble::as_tibble() |>
      tidyr::pivot_longer(
        cols = -"gene",
        names_to = "sample",
        values_to = "count"
      ) |>
      dplyr::inner_join(synthetic, by = c("sample", "gene")) |>
      tidyr::nest(syntheticData = c(syntheticMultipletID, syntheticValues))
  } else {
    data <- cpm[rownames(cpm) %in% genes, multipletsToPlot, drop = FALSE] |>
      matrix_to_tibble("gene") |>
      tidyr::pivot_longer(
        cols = -"gene", 
        names_to = "sample", 
        values_to = "count"
      ) |>
      dplyr::inner_join(synthetic, by = c("sample", "gene")) |>
      tidyr::nest(syntheticData = c(syntheticMultipletID, syntheticValues))
  }
  
  
  #poisson distribution of each synthetic multiplet value
  poissonDistSM <- .pd(data, freq)
  realCost <- .rc(data)
  
  #isolate the real multiplet value
  realMultiplet <- data |>
    dplyr::select(gene, count, sample) |>
    dplyr::distinct()
  
  #calculate the entire cost space (blue line)
  entireCost <- .ec(data, freq)
  max.cost <- max(entireCost$cost)
  
  p <- data |>
    tidyr::unnest(cols = "syntheticData") |>
    #plot
    ggplot() +
    #synthetic multiplet values
    geom_rug(aes(syntheticValues)) +
    facet_grid(gene ~ sample, scales = "free") +
    #this just facilitates the histogram legend
    geom_line(
      data = data.frame(x = c(0, 0), y = c(0, 0)),
      aes(.data[["x"]], .data[["y"]], linetype = "Synthetic multiplet values  ")
    ) +
    #poisson distribution of individual synthetic multiplets
    geom_line(
      data = poissonDistSM,
      aes(
        pos, ind.dpois.norm,
        group = interaction(gene, sample, syntheticValues),
        linetype = "Distribution  "
      ),
      linewidth = 0.1, colour = "lightgrey"
    ) +
    #costs
    geom_line(
      data = entireCost,
      aes(dpois.x, cost.norm, linetype = "Costs  "),
      colour = "#3366FF"
    ) +
    #real multiplet value
    geom_segment(
      data = realMultiplet,
      aes(
        x = count, xend = count, y = 0, yend = 1.05,
        linetype = "Real multiplet values  "
      ),
      linewidth = 0.5, colour = "red"
    ) +
    #adds mean cost
    geom_text(
      data = realCost,
      aes(
        x = 0, y = 1.1,
        label = paste0("Mean cost: ", round(cost.real, digits = 2)
      )
      ), colour = "gray13", hjust = 0, size = 3.5
    ) +
    ggthemes::theme_few() +
    labs(y = "Density", x = "CPM") +
    scale_y_continuous(
      breaks = seq(0, 1, 0.2),
      sec.axis = sec_axis(~. * max.cost, name = "Cost")
    ) +
    scale_linetype_manual(values = c(1, 1, 2, 1)) +
    guides(linetype = guide_legend(
        title = "",
        override.aes = list(
          fill = rep("white", 4),
          colour = c("#3366FF", "lightgrey", "red", "black")
        )
    )) +
    theme(
      legend.position = "top",
      legend.key = element_blank(),
      legend.title = element_blank()
    )
  
  p
  
  return(p)
})

#poisson distribution of each synthetic multiplet value
.pd <- function(data, freq) {
  ind.pois <- NULL
  syntheticValues <- syntheticValues <- pos <- gene <- NULL
  m <- max(purrr::map_dbl(data$syntheticData, function(x) max(x$syntheticValues)))
  
  data |>
    tidyr::unnest(cols = "syntheticData") |>
    #mutate(pos = list(seq(-10, m + 200, freq))) |>
    dplyr::mutate(pos = list(seq(0, m + 200, freq))) |>
    tidyr::unnest(cols = "pos") |>
    dplyr::mutate(ind.pois = purrr::map2(syntheticValues, pos, function(sv, p) {
      stats::dpois(round(p), round(sv))
    })) |>
    tidyr::unnest(cols = "ind.pois") |>
    dplyr::group_by(sample, gene) |>
    dplyr::mutate(ind.dpois.norm = if (all(ind.pois == 0)) {
      ind.pois
    } else {
      normalizeVec(ind.pois)
    }) |>
    dplyr::ungroup()
}

#calculate dpois only for the real synthetic multiplet values to be able to
#show the real mean cost per gene.

.rc <- function(data) {
  syntheticData <- count <- NULL
  data |>
    dplyr::mutate(cost.real = purrr::map2_dbl(count, syntheticData,
      ~.costCalculationR(
        round(.x),
        matrix(unlist(.y$syntheticValues), nrow = 1),
        roundLambda = TRUE
      )
    ))
}

#calculate the entire cost space (blue line)
.ec <- function(data, freq) {
  dpois.x <- syntheticValues <- gene <- dpois <- mean.log <- cost <- NULL
  m <- max(purrr::map_dbl(data$syntheticData, function(x) max(x$syntheticValues)))
  
  data |>
    tidyr::unnest(cols = "syntheticData") |>
    dplyr::mutate(dpois.x = list(round(seq(0, m + 200, freq)))) |>
    tidyr::unnest(cols = "dpois.x") |>
    dplyr::mutate(dpois = stats::dpois(dpois.x, round(syntheticValues))) |>
    dplyr::group_by(gene, sample, dpois.x) |>
    dplyr::summarize(mean = mean(dpois), .groups = "drop_last") |>
    dplyr::mutate(mean.log = log10(mean)) |>
    dplyr::mutate(cost = dplyr::if_else(is.infinite(mean.log), 323.005, mean.log * (-1))) |>
    dplyr::ungroup() |>
    dplyr::mutate(cost.norm = normalizeVec(cost))
}
