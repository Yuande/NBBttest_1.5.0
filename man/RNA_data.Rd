\name{RNA_data}
\alias{RNA_data}
\docType{data}
\title{
RNA-seq data
}
\description{
RNA-seq dataset contains 5000 rows and 22 columns with gene id, gene name and 
20 samples. This is the first type of RNA-seq count data.
}
\usage{data(RNA_data)}
\format{
  A data frame with 5000 observations on the following 10 variables.
  \describe{
    \item{\code{gene_id}}{a character vector}
    \item{\code{gene_name}}{a character vector}
    \item{\code{RNA_001}}{a character vector}
    \item{\code{RNA_002}}{a character vector}
    \item{\code{RNA_003}}{a char acter vector}
    \item{\code{RNA_004}}{a character vector}
    \item{\code{RNA_005}}{a character vector}
    \item{\code{RNA_006}}{a character vector}
    \item{\code{RNA_007}}{a character vector}
    \item{\code{RNA_008}}{a character vector}
  }
}
\details{
RNA-seq dataset contains 5000 rows and 10 columns. Each row contains expression 
value of gene and 22 columns are composed of gene id, gene name and 8 samples. 
This is the first type of RNA-seq count data, each gene does not have sub-genes,
or isoforms. These 8 samples are divided into two groups:"miRaPDL1" and "EaPDL1".
RNA_001,RNA_002, RNA_003,RNA_004 are included in miRaPDL1 and RNA_005, RNA_006,
RNA_007 and RNA_008 are included in EaPDL1.
}
\examples{
data(RNA_data)
}
\keyword{datasets}
