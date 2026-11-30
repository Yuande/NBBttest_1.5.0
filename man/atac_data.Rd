\name{atac_data}
\alias{atac_data}
\docType{data}
\title{
atac-seq data
}
\description{
atac-seq data consists of 5000 rows and 23 columns.
}
\usage{data(atac_data)}
\format{
  A data frame with 5000 observations on the following 23 variables.
  \describe{
    \item{\code{PeakID}}{a character vector}
    \item{\code{Chr}}{a character vector}
    \item{\code{Start}}{a numeric vector}
    \item{\code{End}}{a numeric vector}
    \item{\code{Strand}}{a character vector}
    \item{\code{Peak.Score}}{a numeric vector}
    \item{\code{Annotation}}{a character vector}
    \item{\code{Annotation2}}{a character vector}
    \item{\code{DetaileAnnotation}}{a character vector}
    \item{\code{X}}{a character vector}
    \item{\code{Distance_to_TSS}}{a numeric vector}
    \item{\code{Nearest.PromoterID}}{a character vector}
    \item{\code{Entrez.ID}}{a character vector}
    \item{\code{Nearest.Unigene}}{a character vector}
    \item{\code{Gene}}{a character vector}
    \item{\code{GeneType}}{a character vector}
    \item{\code{Length}}{a numeric vector}
    \item{\code{Eiso2}}{a numeric vector}
    \item{\code{Eiso3}}{a numeric vector}
    \item{\code{Eiso1}}{a numeric vector}
    \item{\code{miRaPDL1_1}}{a numeric vector}
    \item{\code{miRaPDL1_3}}{a numeric vector}
    \item{\code{miRaPDL1_2}}{a numeric vector}
  }
}
\details{
atac-seq data consists of 5000 rows and 23 columns. Each row shows counts of peak
bound by proteins. 23 columns are separated into 17 annotation columns and 6 
sample columns. Annotation clumns are composed of peak ID, chromosome, start and
end of positions of peaks, annotation, Distance_to_TSS, nearest.promoterID,
entrez.ID, gene, genetype and length.
}

\examples{
data(atac_data)
}
\keyword{datasets}
