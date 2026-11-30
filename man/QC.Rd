\name{QC}
\alias{QC}
\title{Count data quality check}
\description{
QC is used to check quality of count data in 
two ways: scatter plot of two replicated samples 
and correlation heatmap of all samples.
}
\usage{
QC(dat, nci, S1=NULL, S2=NULL, method="plot", 
colBarColor=NULL, colrs="greenred", rwcex=2.0, 
   clcex=2.0, x=10, tree="both", log="none", 
   col="blue", pch=19, labsize=2.5,
   axis=2.5, clustering = NULL, label = TRUE, g_level)
}
\arguments{
  \item{dat}{
    Count matrix dataset.
  }
  \item{nci}{
    Number of columns containing data metadata such 
    as gene id, library id, target id, gene name, 
    strand etc.
  }
  \item{S1}{
    Numeric integer value, indicating which column in data 
    matrix is specified in x-axis. S1 > nci. 
  }
  \item{S2}{
    Numeric integer value, indicating which column in data 
    matrix is specified in y-axis. S2 > nci. 
  }
  \item{method}{
    String. Four options are given for choice: 
    "plot", "pair", "heatmap", and "PCA". Default is "plot". 
  }
  \item{colBarColor}{
    Character vector specifying colors for heatmap tracks. Default is NULL.
  }
  \item{colrs}{
    String. Color sets are given for choice in this 
    function: "redgreen", "heat.colors", "bluered", 
    "greenred", "cm.colors", and "topo.colors". The default color set is "greenred".
  }
  \item{rwcex}{
    Positive number, used as cex.axis for the row axis 
    labeling. The default value is 2.0. 
  }
  \item{clcex}{
    Positive number, used as cex.axis for the column 
    axis labeling. The default value is 2.0. 
  }
  \item{x}{
    Numeric argument: positive number, used as argument 
    of cm.colors(x), terrain.colors(x) and topo.colors(x), 
    the default value is 10.	
  }
  \item{tree}{
    Tree(s) drawn on row or column or both. User has 
    four options: "both" for drawing trees on both row 
    and column, "row" for drawing tree only on row, "column" 
    for drawing tree on only column, and "none" for no 
    tree specified. Default is "both".
  }
  \item{log}{
    String. Options are given for choice: "none" and 
    "log". log="log" indicates that data value would be 
    transformed with log2. Default is "none". 
  }
  \item{col}{
    String, used to specify scatter plot dot color. 
  }
  \item{pch}{
    Numeric value, used to specify dot type.
  }
  \item{labsize}{
    Numeric value for size of xlabel and ylabel.	
  }
  \item{axis}{
    Numeric value for axis scale.	
  }
  \item{clustering}{
    Group assignment vector used to configure structural stat_ellipse groupings.	
  }
  \item{label}{
    Logical scalar specifying if overlay point labels should be printed.	
  }
  \item{g_level}{
    Mapping condition vector representing distinct replicate condition boundaries.	
  }
}
\details{
S1, S2 and nci must be given numeric integer values for 
plot. However, when method is chosen to 
be "heatmap", then S1 and S2 are not specified.  
Columns of metadata information should be left of matrix and 
count data should be after columns of information. 
}
\value{
Does not return values but creates scatter plots, heatmaps, or a PCA plot object.
}
\author{
Yuan-De Tan
\email{tanyuande@gmail.com} 
}
\note{
Requires gplots, ggplot2, DESeq2, and SummarizedExperiment.
}
\seealso{
\code{\link[gplots]{heatmap.2}}
}
\examples{
data(jkttcell)
colclass=rep(c("blue","red"),c(3,3))
comp1=c("Jurk.NS","Jurk.48h")
r1=3
r2=3
g_level=rep(comp1,c(r1,r2))
QC(dat=jkttcell, nci=7, S1=8, S2=9, method = "plot", colBarColor=colclass,
   log = "log", col = "blue", pch = 19, g_level=g_level)
QC(dat=jkttcell, nci=7, S1=8, S2=9, method = "plot", colBarColor=colclass,
   log = "log", col = "blue", pch = 19, g_level=g_level)
QC(dat=jkttcell, nci=7, method = "heatmap", colBarColor=colclass, log = "log", g_level=g_level)
}
\keyword{QC}
\keyword{scatter}
