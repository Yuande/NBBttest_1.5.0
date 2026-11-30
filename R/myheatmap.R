myheatmap <-
    function(dat,
             IDcol,
             nci,
             r,
             r1,
             r2,
             colrs = "greenred",
             rwcex = 2.0,
             clcex = 2.0,
             x = 10,
             tree = "both",
             method = "euclidean",
             ky = 1.5,
             rowBarColor = NULL,
             colBarColor = NULL,
             labrow = "yes",
             labcol = "yes",
             rsort = "yes",
             adjrow = c(0.3, 0.0),
             adjcol = c(1, 1) ,
             rwangle = 30,
             clangle = 30,
             maptitle
             ) {

        dat <- as.data.frame(dat)
        #dat<-GRanges(dat)

        try (if (is.null(dim(dat)))
            stop("No data to make heatmap"))
        colname <- colnames(dat)
        tname <- c("tv", "tvalue", "statistic", "t_value", "t.value","gtvalue")
        signame <- c("signi","significant","signif","significance","select","selection")
        indt <- is.element(colname, tname)
        jt <- which(indt == TRUE)
        
        indp <- is.element(colname, signame)
        jp <- which(indp == TRUE)
   
        sig <- dat[, jp]
        # tvalue <- dat$tvalue
        if (length(sig) == 0) {
            dat1 <- dat
            #dat2<-dat1[, c((nci+1):(nci+r))]
        } else {
            dat1 <- subset(dat, sig ==1)
            rowBarColor<-subset(rowBarColor,sig==1)
            try (if (is.null(dim(dat1)))
                stop("No differential data for making heatmap")
                )
            if (rsort == "yes") {
                if (length(jt) == 0) {
                    stop("t-value column in data required for sorting data")
                } else{
                    dat1 <- dat1[order(dat1[, jt]),]
                }
            }
        }
        dat2 <- dat1[, (nci+1):(nci+r)]

        row.names(dat2) <- row.names(dat1)
        if (r == (r1 + r2)) {
            z <- t(apply(dat2, 1, scale))
        } else{
            z <- cbind(t(apply(dat2[, seq(r1 + r2)], 1, scale,na.rm=TRUE)),
                       t(apply(dat2[, (1 + r1 + r2):r], 1, scale,na.rm=TRUE)))
        }

        colnames(z) <- colnames(dat2)
       
        if (is.null(IDcol)) {
            row.names(z) <- row.names(dat1)
        } else{
            row.names(z) <- dat1[, IDcol]
        }

        rc <- redgreen(nrow(z))
        if (colrs == "redgreen") {
            #cc <- redgreen(ncol(z))
            pltt <- redgreen
        } else if (colrs == "heat.colors") {
            #cc <- heat.colors(ncol(z))
            pltt <- heat.colors
        } else if (colrs == "redblue") {
            #cc <- redblue(ncol(z))
            pltt <- redblue
        } else if (colrs == "greenred") {
            # cc <- greenred(ncol(z))
            pltt <- greenred
        } else if (colrs == "bluered") {
            #cc <- bluered(ncol(z))
            pltt <- bluered
        } else if (colrs == "cm.colors") {
            pltt <- cm.colors(x)
        } else if (colrs == "terrain.colors") {
            pltt <- terrain.colors(x)
        } else if (colrs == "topo.colors") {
            pltt <- topo.colors(x)
        } else if (colrs == "cyanred") {
            pltt = colorpanel(256,
                              low = "cyan",
                              mid = "black",
                              high = "red")
        }



        if (tree != "none") {
            if (method == "pearson") {
                hr <-
                    hclust(as.dist(1 - cor(t(z), method = "pearson")),
                           method = "complete")
                hc <-
                    hclust(as.dist(1 - cor(z,
                                           method = "pearson")),
                           method = "complete")
            } else if (method == "spearman") {
                hr <-
                    hclust(as.dist(1 - cor(t(z),
                                           method = "spearman")),
                           method = "complete")
                hc <-
                    hclust(as.dist(1 - cor(z,
                                           method = "spearman")),
                           method = "complete")
            } else if (method == "kendall") {
                hr <-
                    hclust(as.dist(1 - cor(t(z),
                                           method = "kendall")),
                           method = "complete")
                hc <-
                    hclust(as.dist(1 - cor(z,
                                           method = "kendall")),
                           method = "complete")
            } else if (method == "euclidean") {
                hr <- hclust(dist(t(z), method = "euclidean"))
                hc <- hclust(dist(z, method = "euclidean"))
            }
            if (tree == "row") {
                if (method == "euclidean") {
                    Rowv = TRUE
                }
                else{
                    Rowv = as.dendrogram(hr)
                }
                Colv = FALSE
            } else if (tree == "column") {
                Rowv = FALSE
                if (method == "euclidean") {
                    Colv = TRUE
                } else{
                    Colv = as.dendrogram(hc)
                }
            } else if (tree == "both") {
                if (method == "euclidean") {
                    Rowv = TRUE
                    Colv = TRUE
                } else{
                    Rowv = as.dendrogram(hr)
                    Colv = as.dendrogram(hc)
                }
            }
        }
       
        if (labrow == "yes") {
            rwnames = rownames(z)
        } else{
            rwnames = ""
        }
        
        if (labcol == "yes") {
            clnames = colnames(z)
        } else{
            clnames = ""
        }
        #print(clnames)
        
        if (colrs == "cm.colors" |
            colrs == "terrain.colors" | colrs == "topo.colors") {
            brks <- NULL
        } else{
            brks <- seq(-2, 2, 4 / 256)
        }
            #tmpbreaks <- sort(breaks)
  #      print(rowBarColor)
        if(length(rowBarColor)==0){
          cols_branches <- c("darkred", "blue")
          distance= dist(z, method =method)    
          hcluster = hclust(distance, method ="ward.D")
          dend1 <- as.dendrogram(hcluster)
          dend1 <- color_branches(dend1, k =2, col = cols_branches)
          Rowv<-dend1
          col_labels <- get_leaves_branches_col(dend1)  
          rowBarColor <- col_labels[order(order.dendrogram(dend1))]
 #         }else{
  #        cols_branches <-unique(rowBarColor)
  #        k=length(cols_branches)
  #        distance= dist(z, method =method)    
  #        hcluster = hclust(distance, method ="ward.D")
  #        dend1 <- as.dendrogram(hcluster)
  #        dend1 <- color_branches(dend1, k =k, col = cols_branches)
  #        Rowv<-dend1
  #        col_labels <- get_leaves_branches_col(dend1)  
  #        rowBarColor <- col_labels[order(order.dendrogram(dend1))]

        
         }  

              par(cex.main=2.5)

                 heatmap.2(
                    x=z,
                    Rowv = Rowv,
                    Colv = colBarColor,
                    col = pltt,
                    trace = "none",
                    distfun = function(z)
                    {
                        if (method == "euclidean") {
                   dist(z <-
                    ifelse(!is.na(z), z, 0), method = "euclidean")
                        } else if (method == "pearson") {
                            as.dist(1 - cor(t(z), method = "pearson"))
                        } else if (method == "spearman") {
                            as.dist(1 - cor(z, method = "spearman"))
                        } else if (method == "kendall") {
                            as.dist(1 - cor(z, method = "kendall"))
                        }
                    },
                    scale = "none",
                    dendrogram = tree,
                    keysize = ky,
                    key.title = NA,
                    key.xlab = "z score",
                    key.ylab = NA,
                    key.par = list(cex=1.5),
                    key.ytickfun=function() {
                    cex <- par("cex")*par("cex.axis")
                    side <- 1
                    line <- 0
                    col <- par("col.axis")
                    font <- par("font.axis")
                     mtext("low", side=side, at=0, adj=0,
                     line=line, cex=cex, col=col, font=font)
                     mtext("high", side=side, at=1, adj=1,
                     line=line, cex=cex, col=col, font=font)
                    return(list(labels=FALSE, tick=FALSE))
                      },
                    lhei = c(1,7),
                    ColSideColors = colBarColor,
                    RowSideColors = rowBarColor,
                    colCol = colBarColor,
                    colRow = rowBarColor,
                    main = maptitle,
                    cex.main = 10.0,
                    adjRow = adjrow,
                    adjCol = adjcol,
                    labRow = rwnames,
                    labCol = clnames,
                    cexRow = rwcex,
                    cexCol = clcex,
                    srtRow = rwangle,
                    srtCol = clangle,
                    offsetRow = 1.5,
                    offsetCol = 0
                   )
            
  #   colBarColor,
 #      legend(par('usr')[2], par('usr')[4], xpd=NA,legend=legend,fill=fill, 
 #      border=TRUE, bty="n", y.intersp = 0.7, cex=1.8,title=title)
         #heatmap.2(dat, srtCol=NULL)
    }
