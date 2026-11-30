\name{NanoString}
\alias{NanoString}
\docType{data}
\title{
NanoString data
}
\description{
NanoString is GeoMx-NGS mRNA expression data.
}
\usage{data("NanoString")}
\format{
  A data frame with 794 observations on the following 9 variables.
  \describe{
    \item{\code{Code.Class}}{a character vector}
    \item{\code{Name}}{a character vector}
    \item{\code{Accession}}{a character vector}
    \item{\code{Chavez.13337.001}}{a numeric vector}
    \item{\code{Chavez.13337.002}}{a numeric vector}
    \item{\code{Chavez.13337.003}}{a numeric vector}
    \item{\code{Chavez.13337.010}}{a numeric vector}
    \item{\code{Chavez.13337.011}}{a numeric vector}
    \item{\code{Chavez.13337.012}}{a numeric vector}
  }
}
\details{
NanoString is GeoMx-NGS mRNA expression data. In this NonString data There are 
three nanostring columns: Code.Class or Code_Class, Name or gene name, and 
Accession. Code.Class has three classes: Positive, negative, and Endogenous. 
Name is symbols of genes. Accession is Accession id of data. The data has 4 
samples that consist of two groups or conditions: control and combination.
}

\examples{
data(NanoString)
}
\keyword{NanoString}
