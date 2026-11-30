#' Count data quality check
#'
#' @param dat A data frame or matrix of count data.
#' @param nci Numeric constant indicating the column index boundary for metadata.
#' @param S1 Numeric constant indicating column index for sample 1 (required for method="plot").
#' @param S2 Numeric constant indicating column index for sample 2 (required for method="plot").
#' @param method Character string specifying analysis method ("plot", "pair", "heatmap", or "PCA").
#' @param colBarColor Character vector specifying colors for heatmap tracks. Defaults to NULL.
#' @param colrs Character string for heatmap color palettes.
#' @param rwcex Numeric scaling factor for heatmap row labels.
#' @param clcex Numeric scaling factor for heatmap column labels.
#' @param x Numeric offset parameter.
#' @param tree Character specifying dendrogram tree type ("both", "row", "column", "none").
#' @param log Character specifying log-transformation strategy ("none", "log").
#' @param col Character color string for plot points.
#' @param pch Numeric plotting character identifier.
#' @param labsize Numeric label size scaling factor.
#' @param axis Numeric axis font scaling factor.
#' @param clustering Grouping vector for stat_ellipse boundary calculations.
#' @param label Logical value indicating whether to render text labels over plot data points.
#' @param g_level Replicate group mapping factor/vector matching data conditions.
#'
#' @return A plot or a ggplot object depending on the specified method.
#' @export
QC <- function(dat, nci, S1=NULL, S2=NULL, method="plot", colBarColor=NULL, colrs="greenred", rwcex=2.0, 
               clcex=2.0, x=10, tree="both", log="none", col="blue", pch=19, labsize=2.5,
               axis=2.5, clustering = NULL, label = TRUE, g_level) {

  # Suppress R CMD check visible binding notes for ggplot2 variables
  PC1 <- PC2 <- T_level <- sampleID <- Cluster <- NULL
  
  # Inner helper function for matrix pair plots
  pairs_w_abline <- function(dataframe, legend = FALSE, pch = ".", ...) {
    pairs(
      dataframe, panel = function(x, y) {
        graphics::points(x, y, pch = pch)
        reg_model <- stats::lm(y ~ x)
        a <- stats::coefficients(reg_model)[1] # intercept
        b <- stats::coefficients(reg_model)[2] # slope
        graphics::abline(a = a, b = b, col = "red")

        if (legend) {
          cR2 <- stats::cor(x, y, use = "pairwise.complete.obs") ^ 2
          graphics::legend("topleft", legend = paste("R^2=", round(cR2, digits = 4), sep = ""), 
                           bty = "n", text.col = 4, cex = 3)
        }
      }, 
      lower.panel = NULL, cex.labels = 4, main = "multiple twoway log2 scatter plots ", 
      cex.main = 4, line.main = 3.5, oma = c(4, 4, 12, 4)
    )
  }

  dat <- as.data.frame(dat)	
  nc <- ncol(dat)
  X <- as.data.frame(dat[, -seq(nci)])
  
  # Set default column block colors if none supplied by user
  if (is.null(colBarColor)) {
    colBarColor <- rep("black", ncol(X))
  }
  
  # ==========================================
  # METHOD 1: Single Pair Plot Comparisons
  # ==========================================
  if (method == "plot") {
    if (is.null(S1) || is.null(S2)) {
      stop("S1 and S2 must be numeric constants for plot")	
    } else if ((S1 > ncol(dat) || S1 < nci) || (S2 > ncol(dat) || S2 < nci)) {
      stop("S1 or S2 is out of data")	
    }	
    X1 <- dat[, S1]
    X2 <- dat[, S2]
    sn1 <- colnames(dat)[S1]
    sn2 <- colnames(dat)[S2]
    
    if (log == "log") {
      graphics::plot(log2(X1 + 1), log2(X2 + 1), col = col, pch = pch, xlab = sn1,
                     ylab = sn2, cex.lab = labsize, cex.axis = axis)
      graphics::abline(stats::lm(log2(X1 + 1) ~ log2(X2 + 1)), col = "red", lwd = 3)
      y <- max(log2(X2 + 1))
      x <- min(log2(X1 + 1)) + 3
      graphics::text(x, y, paste("Pearson r =", round(stats::cor(log2(X1 + 1), log2(X2 + 1)), 4)), cex = 3.5)
      graphics::box(lwd = 3)
    } else {
      graphics::plot(X1, X2, col = col, pch = pch, xlab = sn1, ylab = sn2, cex.lab = labsize, cex.axis = axis)	
      graphics::abline(stats::lm(X1 ~ X2), col = "red", lwd = 3)	
      graphics::box(lwd = 3)
      y <- max(X2)
      x <- max(X1) / 10
      graphics::text(x, y, paste("Pearson r =", round(stats::cor(X1, X2), 4)), cex = 3.5)	
    }
    
  # ==========================================
  # METHOD 2: Multiple Pair Correlation Matrices
  # ==========================================
  } else if (method == "pair") {
    opar <- graphics::par(mar = c(5, 5, 1.7, 1.6), oma = c(3, 4, 10, 10), lwd = 3)
    on.exit(graphics::par(opar))
    if (log == "none") {
      pairs_w_abline(dataframe = X, log = "xy", main = "multiple twoway scatter plots ", legend = TRUE)
    } else if (log == "log") {
      pairs_w_abline(dataframe = log2(X + 1), log = "xy", legend = TRUE)
    }
    
  # ==========================================
  # METHOD 3: Visual Cluster Heatmaps
  # ==========================================
  } else if (method == "heatmap") {
    if (log == "log") { z <- stats::cor(log2(X + 1)) } else { z <- stats::cor(X) }
    
    pltt <- switch(colrs,
                   "redgreen" = gplots::redgreen(75),
                   "greenred" = gplots::greenred(75),
                   "bluered"  = gplots::bluered(75),
                   "heat.colors" = grDevices::heat.colors(75),
                   "topo.colors" = grDevices::topo.colors(75),
                   "cm.colors" = grDevices::cm.colors(75),
                   gplots::bluered(75))
       
    Rowv <- TRUE
    Colv <- TRUE	

    gplots::heatmap.2(z,
                      Rowv = Rowv, 
                      Colv = Colv, 
                      col = pltt, 
                      distfun = function(z) { stats::dist(z, method = "euclidean") },
                      trace = "none",
                      key.title = NA, 
                      key.xlab = NA, 
                      key.ylab = NA,
                      lhei = c(1, 7),
                      margins = c(5, 15),
                      ColSideColors = colBarColor,
                      RowSideColors = colBarColor,
                      colCol = colBarColor,
                      colRow = colBarColor,
                      cexRow = rwcex, 
                      cexCol = clcex, 
                      scale = "none",
                      dendrogram = tree, 
                      keysize = 1.5, 
                      srtRow = 0, 
                      srtCol = 0, 
                      adjRow = c(0, 0.5),
                      adjCol = c(0.5, 1),
                      offsetRow = 1.50, 
                      offsetCol = 0)	
              
  # ==========================================
  # METHOD 4: Dimensional PCA Component Clusters
  # ==========================================
  } else if (method == "PCA") {
    if (!exists("size")) size <- 8 

    percent <- function(x) {
      y <- x * 100
      y <- paste0(round(y, 1), "%")
      return(y)
    }

    SX <- rowSums(X)
    jj <- which(SX > 0)
    XX <- X[jj, ]
    
    colData <- data.frame(condition = factor(as.character(g_level)), 
                          row.names = colnames(XX))
    XX_integers <- round(as.matrix(XX))
    
    dds <- DESeq2::DESeqDataSetFromMatrix(countData = XX_integers,
                                          colData = colData,
                                          design = ~ condition)
    
    vsd <- DESeq2::varianceStabilizingTransformation(dds, blind = FALSE)
    Data.vsd <- assay(vsd)
    
    tmp.pca <- stats::prcomp(t(Data.vsd), center = TRUE, scale. = FALSE)
    Tmp_1 <- summary(tmp.pca)
    var.pc1 <- percent(Tmp_1$importance[2, "PC1"])
    var.pc2 <- percent(Tmp_1$importance[2, "PC2"])
    
    TEMP <- factor(as.character(g_level))
    uniq_label <- levels(TEMP)
    
    if (length(uniq_label) <= 8) {
      pal_values <- RColorBrewer::brewer.pal(8, "Dark2")[1:length(uniq_label)]
    } else {
      pal_values <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(8, "Dark2"))(length(uniq_label))
    }
    
    TEMP.PCA <- data.frame(tmp.pca$x, 
                           T_level = factor(g_level), 
                           sampleID = colnames(XX))

    GG <- ggplot2::ggplot(data = TEMP.PCA, ggplot2::aes(x = PC1, y = PC2)) +
      ggplot2::geom_point(ggplot2::aes(colour = T_level), size = size) + 
      ggplot2::scale_color_manual(name = "Condition", values = pal_values) + 
      ggplot2::theme_bw() + 
      ggplot2::theme(panel.grid.major = ggplot2::element_blank(), 
                     panel.grid.minor = ggplot2::element_blank(), 
                     panel.border = ggplot2::element_rect(colour = "black", fill = NA, linewidth = 1), 
                     legend.position = "right") +
      ggplot2::xlab(paste0("PC1 (", var.pc1, ")")) + 
      ggplot2::ylab(paste0("PC2 (", var.pc2, ")"))
    
    if (exists("label") && label == TRUE) {
      GG <- GG + ggplot2::geom_text(ggplot2::aes(label = sampleID), size = 5, vjust = -1.5)
    }
    
    if (exists("clustering") && !is.null(clustering)) {
      TEMP.PCA$Cluster <- clustering 
      GG <- GG + ggplot2::stat_ellipse(ggplot2::aes(group = Cluster), color = "black", linetype = 2)
    }
    
    # Apply modern font scaling configurations cleanly
    GG <- GG + ggplot2::theme(
      axis.title.x = ggplot2::element_text(size = 16, face = "bold"), 
      axis.title.y = ggplot2::element_text(size = 16, face = "bold"), 
      axis.text.x  = ggplot2::element_text(size = 15),                 
      axis.text.y  = ggplot2::element_text(size = 15),                  
      axis.ticks   = ggplot2::element_line(linewidth = 1.2),
      legend.title = ggplot2::element_text(size = 15), 
      legend.text  = ggplot2::element_text(size = 12),  
      legend.key.size = ggplot2::unit(1, "cm")         
    ) + 
    ggplot2::guides(color = ggplot2::guide_legend(override.aes = list(size = 5)))
    
    print(GG)
    return(GG)
  }
}