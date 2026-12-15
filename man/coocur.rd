\name{coocur}
\alias{coocur}
\title{
Coocurrence matrix.
}
\description{
A coocurrence object consists of a matrix with the number of ocurrences in its main diagonal and the number of coocurrences outside this diagonal.
Besides, this object has three attributes: 1) rows is the number of rows (cases) of the data. 2) n is the number of rows with at least one ocurrence (in any column, as in \code{coin} with \code{subsample = TRUE}). 3) o is the total sum of the ocurrences of the selected columns.
}
\usage{
coocur(ocurrences, minimum = 1, maximum = Inf,
       sort = FALSE, decreasing = TRUE)
}
\arguments{
  \item{ocurrences}{an ocurrence matrix or data frame}
  \item{minimum}{minimum frequency to be considered}
  \item{maximum}{maximum frequency to be considered}
  \item{sort}{sort the coincidence matrix according to frequency of events}
  \item{decreasing}{decreasing or increasing sort of the matrix}
}
\details{
Produce a matrix of coocurrences from a matrix of occurences.
}
\value{
An object of \code{cooc} class with a coocurrence matrix. It has three attributes:
\item{rows}{Number of rows of the ocurrence matrix}
\item{n}{Number of rows with at least one occurence (in any column)}
\item{o}{Total sum of occurences of the selected columns}
}
\author{
Modesto Escobar, Department of Sociology and Communication, University of Salamanca.
}
\examples{
## Tossing two coins five times.
D<-data.frame(Head=c(2,1,1,0,2),Tail=c(0,1,1,2,0))
coocur(D)
}
