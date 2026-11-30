\name{nbbttest}
\alias{nbbttest}
\title{nbbttest: Main function execution of package NBBttest}
\description{
  nbbttest is the main function used to perform differential expression analysis 
  in one or multiple count datasets from one or multiple types of high-throughput 
  sequencing arrays at the gene or sub-gene (isoform) level. Differences between 
  two conditions are maximized while within-condition variations are minimized 
  across all genes or all isoforms (including alternative splicing sites, 
  alternative polyadenylation sites, peaks in ATAC-seq or ChIP-seq, CRISPR 
  screening genes, and genes in nanoString or GeoMxNGS).
}
\usage{
nbbttest(seq_count, nci, sample1, sample2, colors = "bluered", pcolor, sides = 
"both", comparison, tree = "both", trmethod = "euclidean", colclass = NULL, 
rowclass = NULL, annotation_row, annotation_col, padjust_methods = "fdr", 
fdr = 0.05, heatmap, normal, levels, path, filename, wth = 40, 
hth = 15, ctrw = 2, ctrc = 2)
}
\arguments{
  \item{seq_count}{
    A list of five count data frames or matrices.
  }
  \item{nci}{
    A vector or list of integers specifying the number of metadata information 
    columns (such as gene ID, gene name, transcript ID, etc.) present before 
    the count data columns.
  }
  \item{sample1}{
    A vector or list of sample sizes (replicate counts) under condition 1. 
  }
  \item{sample2}{
    A vector or list of sample sizes (replicate counts) under condition 2. 
  }
  \item{colors}{
    Character string specifying the color palette for myheatmap and myheatmap2. 
    There are 8 palettes available for selection. Default is "bluered".
  }
  \item{pcolor}{
    Character vector specifying colors for pheatmap and ComplexHeatmap layouts. 
    For example: \code{pcolor = c("blue", "white", "red")}.
  }
  \item{sides}{
    Character string or list specifying t-test tails. Default is "both".
  }
  \item{comparison}{
    A list containing the contrast groups to be evaluated across the datasets.
  }
  \item{tree}{
    Character string or list configuring dendrogram structural trees in heatmaps. 
    Default is "both".
  }
  \item{trmethod}{
    Character string or list specifying the distance metric methods used for 
    building hierarchical 
    dendrogram trees on the row and/or column sides of heatmaps.
  }
  \item{colclass}{
    A list of classes or factors specifying column annotations in myheatmap or 
    myheatmap2.
  }
  \item{rowclass}{
    A list of classes or factors specifying row annotations in myheatmap or 
    myheatmap2.
  }
  \item{annotation_row}{
    A list of data frames containing row annotation features.
  }
  \item{annotation_col}{
    A list of data frames containing column annotation features.
  }
  \item{padjust_methods}{
    Character string indicating the method used to adjust raw p-values for 
    multiple testing. There are 9 options: \code{c("TX" (Tan and Xue method), 
    "holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none")}. 
    Default method is "fdr".
  }
  \item{fdr}{
    A numeric cutoff value indicating the false discovery rate threshold for 
    significance testing. Default value is 0.05.
  }
  \item{heatmap}{
    A character vector or list specifying the package engines used to generate 
    cluster heatmaps for visualizing the differential expression profiles of 
    selected genes. Options include: 
    \code{c("myheatmap", "myheatmap2", "pheatmap", "complexheatmap")}. 
    "myheatmap" displays expression values using row z-scores. 
    "myheatmap2" displays expression values using row n-scores. 
    "pheatmap" displays row z-scores alongside multi-track annotations. 
    "complexheatmap" displays multi-panel heatmaps with extensive 
    multi-dimensional annotations.
  }

  \item{normal}{
    A character vector or list specifying normalization strategies. There are 
    three options: 
    \code{c("yes", "DESeq2", "log2")}. If "yes", data are normalized by:
    \eqn{y_{ij} = x_{ij} \frac{\overline{S}}{S_{j}}} where \eqn{S_{j} = 
    \sum_{i=1}^{n} x_{ij}} 
    and \eqn{\overline{S} = \frac{1}{m} \sum_{j=1}^{m} S_{j}}. If "DESeq2", 
    data are normalized using the counts infrastructure inside the \code{DESeq2} 
    framework. If "log2", counts undergo 
    a standard log2 transformation.
  }
  \item{levels}{
    A list of character vectors detailing structural levels across datasets, 
    mapping classifications such as \code{c("RNA", "atac.gene", "polya.gene", 
    "sgRNA.gene", "RNA")}.
  }
  \item{path}{
    Character string defining the directory path where output results and 
    graphics will be saved.
  }
  \item{filename}{
    A list of character strings specifying the filenames used for saving tracking 
    result tables and plots.
  }
  \item{wth}{
    Numeric value specifying the output width dimension for generated PDF 
    graphics. Default is 40.
  }
  \item{hth}{
    Numeric value specifying the output height dimension for generated PDF 
    graphics. Default is 15.
  }
  \item{ctrw}{
    Integer specifying the number of row cluster splits in pheatmap. Default 
    value is 2.
  }
  \item{ctrc}{
    Integer specifying the number of column cluster splits in pheatmap. Default 
    value is 2.
  }
}
\details{
  \code{nbbttest} is the wrapper function designed to integrate various 
  normalization methodologies (including native ratio sizing, \code{DESeq2}, or 
  log2 transformations) and run the underlying \code{\link{mbetattest}} function 
  concurrently across multiple distinct types of high-throughput sequencing 
  datasets (such as standard RNA-seq, ATAC-seq/ChIP-seq, alternative 
  polyadenylation, CRISPR screens, and nanoString/GeoMxNGS platforms). If users 
  prefer to run downstream modeling independently without utilizing the built-in 
  automated heatmap graphing pipelines, they can call 
  \code{\link{mbetattest}} directly.
}
\value{
  Generates automated quality control plots (including sample correlation 
  heatmaps and multi-track scatter plots). Outputs results directly to 
  structured CSV spreadsheets containing baseline metadata, normalized tracks, 
  calculated t-values, shrinkage rho parameters, statistical p-values, and 
  adjusted FDR variants alongside expression cluster plots.
}
\references{
  Tan, YD., Guda, C. NBBt-test: a versatile method for differential analysis of 
  multiple types of RNA-seq data. \emph{Sci Rep}, \bold{12}, 12833 (2022). 
  \url{https://doi.org/10.1038/s41598-022-15762-x}
  \cr
  Love, M.I., Huber, W. & Anders, S. Moderated estimation of fold change and 
  dispersion for RNA-seq data with DESeq2. \emph{Genome Biol}, \emph{15}, 
  550 (2014). \url{https://doi.org/10.1186/s13059-014-0550-8}
  \cr
  Gu, Z. Complex Heatmap Visualization. \emph{iMeta}, 2022.
  \cr 
  Gu, Z. Complex heatmaps reveal patterns and correlations in multidimensional
  genomic data. \emph{Bioinformatics}, 2016.
}
\author{
  Yuan-De Tan
  \cr
  Maintainer: Yuan-De Tan \email{tanyuande@gmail.com}
}
\note{
  Lists for normal, heatmap, levels, nci, tree, sample1, and sample2 default to
  \code{c(NA,NA,NA,NA,NA)}. Lists for colclass, rowclass, ann_col, ann_row, and 
  comparison default to \code{list(NULL,NULL,NULL,NULL,NULL)}. 
  At least one element across these lists must be explicitly defined.
}
\seealso{
  \code{\link{mbetattest}}
}
\examples{

library(ComplexHeatmap)
data(RNA_data)
comp1=c("miRaPDL1","EaPDL1")
comp2=NULL
comp3=NULL
comp4=NULL
comp5=NULL

comparison<-list(comp1,comp2,comp3,comp4,comp5)
RNA_sub <- RNA_data[1:30, ]
seq_count<-list(RNA_sub,NA,NA,NA,NA)
nci<-c(2, NA, NA, NA, NA)
s1<-c(4,NA, NA, NA, NA)
s2<-c(4,NA, NA, NA, NA)

clclass1=rep(c("blue","red"),c(4,4))
clclass2=rep(c("blue","red"),c(3,3))
clclass3=rep(c("blue","red"),c(3,3))
clclass4=rep(c("blue","red"),c(4,4))
clclass5=rep(c("blue","red"),c(3,3))

colclass<-list(clclass1,clclass2,clclass3,clclass4,clclass5)

rwclass1=NULL
rwclass2=NULL
rwclass3=NULL
rwclass4=NULL
rwclass5=NULL
rowclass<-list(rwclass1,rwclass2,rwclass3,rwclass4,rwclass5)


pcol_ann1<-data.frame(condition=rep(c("miRaPDL1","EaPDL1"),c(4,4)),
                   phenotype=rep(c("trement","normal"),c(4,4))
                   )                   


pcol_ann2<-NULL  
pcol_ann3<-NULL 
pcol_ann4<-NULL 
pcol_ann5<-NULL   

pann_col<-list(pcol_ann1,pcol_ann2,pcol_ann3,pcol_ann4,pcol_ann5)



xcol_ann1 = HeatmapAnnotation(sample=rep(c("RNA_miRaPDL1","RNA_EaPDL1"),c(4,4)), 
        phenotype=rep(c("trement","normal"),c(4,4)),
        col = list(sample = c("RNA_miRaPDL1"="red", "RNA_EaPDL1" = "royalblue"),
        phenotype=c("trement"="green","normal"="blue")),    
        annotation_name_side = "left"
                              )


xcol_ann2 = NULL
xcol_ann3 = NULL
xcol_ann4 = NULL
xcol_ann5 = NULL
xann_col<-list(xcol_ann1,xcol_ann2,xcol_ann3,xcol_ann4,xcol_ann5)

prow_ann1=NULL
prow_ann2<-NULL
prow_ann3=NULL
prow_ann4<-NULL
prow_ann5=NULL
pann_row=list(prow_ann1,prow_ann2,prow_ann3,prow_ann4,prow_ann5)

xrow_ann1=NULL
xrow_ann2=NULL
xrow_ann3=NULL
xrow_ann4=NULL
xrow_ann5=NULL

xann_row=list(xrow_ann1,xrow_ann2,xrow_ann3,xrow_ann4,xrow_ann5)
lv<-c("RNA",NA,NA,NA,NA)

Normal<-rep("deseq2",5)

f1le1<-"RNA_seq"
f1le2<-NA
f1le3<-NA
f1le4<-NA
f1le5<-NA

file<-list(f1le1,f1le2,f1le3,f1le4,f1le5)

myHeatmap<-rep("myheatmap",5)
myHeatmap2<-rep("myheatmap2",5) 
pHeatmap<-rep("pheatmap",5)
xHeatmap<-rep("complexheatmap",5)

pcolr=c("blue","white","red")
colr="bluered"

Path <- tempdir()


nbbttest(seq_count=seq_count,
nci=nci,
sample1=s1,
sample2=s2,
colors=colr,
pcolor=pcolr,
sides="both",
comparison=comparison,
tree="both",
colclass=colclass,
rowclass=rowclass, 
annotation_row=pann_row, 
annotation_col=pann_col,
padjust_methods="fdr",
heatmap=pHeatmap,
normal=Normal,
levels=lv,
path=Path,
filename=file,
wth= c(25,30),
hth=c(30,45)
)

\donttest{
data(atac_data)
data(jkttcell)
data(sgRNA)
data(NanoString)

jkttcell2 <- jkttcell[1:100, ]
Path <- tempdir()

comp1 <- c("miRaPDL1", "EaPDL1")
comp2 <- c("Eiso", "miRaPDL1")
comp3 <- c("Jurk_NS", "Jurk_48h")
comp4 <- c("Low", "High")
comp5 <- c("control", "combination")
comparison <- list(comp1, comp2, comp3, comp4, comp5)

seq_count <- list(RNA_data, atac_data, jkttcell2, sgRNA, NanoString)
nci <- c(2, 17, 7, 3, 3)
sample1 <- c(4, 3, 3, 4, 3)
sample2 <- c(4, 3, 3, 4, 3)

clclass1 <- rep(c("blue", "red"), c(4, 4))
clclass2 <- rep(c("blue", "red"), c(3, 3))
clclass3 <- rep(c("blue", "red"), c(3, 3))
clclass4 <- rep(c("blue", "red"), c(4, 4))
clclass5 <- rep(c("blue", "red"), c(3, 3))
colclass <- list(clclass1, clclass2, clclass3, clclass4, clclass5)

rwclass1 <- NULL
rwclass2 <- "Annotation"
rwclass3 <- "anno"
rwclass4 <- "class"
rwclass5 <- NULL
rowclass <- list(rwclass1, rwclass2, rwclass3, rwclass4, rwclass5)

pcol_ann1 <- data.frame(condition = rep(c("miRaPDL1", "EaPDL1"), c(4, 4)),
                        phenotype = rep(c("treatment", "normal"), c(4, 4)))                   
pcol_ann2 <- data.frame(condition = rep(c("Eiso", "miRaPDL1"), c(3, 3)),
                        phenotype = rep(c("treatment", "normal"), c(3, 3)))   
pcol_ann3 <- data.frame(condition = rep(c("Jurk.NS", "Jurk.48h"), c(3, 3)),
                        phenotype = rep(c("normal", "treatment"), c(3, 3)))  
pcol_ann4 <- data.frame(group = rep(c("Low", "High"), c(4, 4)),
                        phenotype = rep(c("treatment", "normal"), c(4, 4))) 
pcol_ann5 <- data.frame(sample = rep(c("NS_control", "NS_combination"), c(3,3)),
                        phenotype = rep(c("normal", "treatment"), c(3, 3)))
annotation_col <- list(pcol_ann1, pcol_ann2, pcol_ann3, pcol_ann4, pcol_ann5)

# Setup empty/NULL row annotations for the 5 datasets
ann_row <- list(NULL, NULL, NULL, NULL, NULL)

Path <- tempdir() # Safe path for package example testing execution

lv <- c("RNA", "atac.gene", "polya.gene", "sgRNA.gene", "RNA")

myHeatmap  <- rep("myheatmap", 5)
myHeatmap2 <- rep("myheatmap2", 5)
pHeatmap   <- rep("pheatmap", 5)
xHeatmap   <- rep("complexheatmap", 5)

file1 <- "RNA_seq"
file2 <- "atac_seq_gene"
file3 <- "RNA_seq_gene"
file4 <- "CRISPR_seq_gene"
file5 <- "NanoString"
fname <- list(file1, file2, file3, file4, file5)

Normal <- rep("DESeq2", 5)
pcolor <- c("blue", "white", "red")

# Main wrapper function execution showcase
nbbttest(
  seq_count = seq_count,
  nci = nci,
  sample1 = sample1,
  sample2 = sample2,
  colors = "bluered",
  pcolor = pcolor,
  sides = "both",
  comparison = comparison,
  tree = "both",
  colclass = colclass,
  rowclass = rowclass, 
  annotation_row = ann_row, 
  annotation_col = annotation_col,
  padjust_methods = "fdr",
  heatmap = pHeatmap,
  normal = Normal,
  levels = lv,
  path = Path,
  filename = fname,
  wth = 25,
  hth = 30
)
}
}
\keyword{methods}
\keyword{differential}

\concept{negative binomial distribution}
\concept{multiple types of RNA-seq count data}
\concept{multiple new t-tests for multiple types of RNA-seq counts}
\concept{performance of differential expressions of genes at different levels}           