\name{DESeq2_datanormalized}
\alias{DESeq2_datanormalized}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
Datanormalization of raw count data of RNA-seq
}
\description{
Using DESEq2 to normalize count data of RNA-seq for NBBttest
}
\usage{
DESeq2_datanormalized(countdata, nci, r1, r2, group)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{countdata}{
raw dataset
}
  \item{nci}{
column number for data information such as gene, ID, isoform, exome,etc. 
}
  \item{r1}{
sample number of the first group
}
  \item{r2}{
sample number of the second group
}
  \item{group}{
list of group names:c("A","B")
}
}
\details{
Normalize counts at sample level using DESEq countdata function.
}
\value{
output normalized data
}
\references{
Love, M.I., Huber, W., Anders, S. (2014) Moderated estimation of fold change 
and dispersion for RNA-seq data with DESeq2. \emph{Genome Biology}, 15, 550. 
\doi{10.1186/s13059-014-0550-8}
}
\author{
Yuan-De Tan
\email{tanyuande@gmail.com}
}

\seealso{
\code{\link[DESeq2:DESeq2-package]{DESeq2}}
}


