\name{guessNumCores}
\title{Guess Number of Cores}
\alias{guessNumCores}
\description{
  Attempts to guess the number of CPU \sQuote{cores}, both physical and logical.
}
\usage{
guessNumCores(logical = FALSE)
}
\arguments{
  \item{logical}{
    A logical value. When \code{FALSE}, an estimate of the number of physical cores is returned. When \code{TRUE}, so-called \dQuote{logical} cores are also included.
  }
}
\details{
  Because of different definitions of cores used by different manufacturers, the distinction between logical and physical cores is not universally recognized. This function will attempt to use operating system definitions when available, which should usually match the CPU itself.
}
\value{
  An integer, or \code{NA} if no clear answer was obtained. The fitting functions take their default \code{n.threads} from this value, and where it is \code{NA} the default is one thread, with no message; an \code{n.threads} that is stated as \code{NA} is refused. See \code{n.threads} in \code{\link{bart}} for what else limits the default.
}
\author{
  Vincent Dorie: \email{vdorie@gmail.com}.
}
\examples{
## physical cores
guessNumCores()

## including hyperthreads
guessNumCores(logical = TRUE)
}
\keyword{parallel}
