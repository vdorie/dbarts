\name{dbartsAugmentation}
\alias{dbartsAugmentation}
\alias{dbartsDrawLatents}
\alias{dbartsWorkingResponse}
\title{Augmentation Draws For A Composed Sampler}
\description{
  The per-observation data augmentation a non-gaussian \code{\linkS4class{dbartsSampler}} runs
  inside each sweep, callable from R under R's own random number stream.
  \code{dbartsDrawLatents} draws the augmentation variable at a supplied fit - the quantity
  \code{\link[=dbartsSampler-class]{getLatents}} reports for that family - and
  \code{dbartsWorkingResponse} turns a drawn latent into the response the outer sampler regresses on. Neither
  touches a sampler: an outer sampler writing its own Gibbs step around BART, or around anything else, need
  not reimplement the family's augmentation.
}
\usage{
dbartsDrawLatents(family, fit, y, weights = NULL, offset = NULL, sigma = NULL,
                  shape = NULL, thresholds = NULL, df = NULL)

dbartsWorkingResponse(family, latent, y, weights = NULL, offset = NULL,
                      shape = NULL)
}
\arguments{
  \item{family}{
    One of \code{"probit"}, \code{"logistic"}, \code{"ordinal"}, \code{"aft"}, \code{"nbinom"} or
    \code{"student"}, matched by \code{\link{match.arg}}; there is no default. \code{"student"} is
    the Student-t residual distribution (\code{family = student()} in \code{\link{dbarts}}), a
    gaussian response under a scale mixture.
  }
  \item{fit}{
    A numeric vector of each observation's location \emph{without} the offset -
    \eqn{f(x_i)}{f(x_i)}, what \code{\link[=dbartsSampler-class]{getFitsWithoutOffset}} reports, or
    however the outer sampler computes it. Its length sets \eqn{n}{n}.
  }
  \item{latent}{
    A numeric vector of length \eqn{n}{n} of drawn latents, as \code{dbartsDrawLatents} returns;
    positive for \code{"logistic"} and \code{"nbinom"}, whose latents are precisions, or 0 at a row of weight 0.
  }
  \item{y}{
    The response, of length \eqn{n}{n}, constrained exactly as the sampler constrains it: 0 or 1 for
    \code{"probit"} and \code{"logistic"}, an integer category index in \eqn{[1, K]}{[1, K]} for
    \code{"ordinal"}, a non-negative integer count for \code{"nbinom"}. For \code{"aft"} it is the
    log observed (censoring) time, the bound the drawn log survival time is truncated below at;
    \code{"student"} constrains nothing.
  }
  \item{weights}{
    \code{"logistic"} only, refused by name elsewhere: observation counts, not negative and no larger than \eqn{10^6}{1e6}.
    They may be fractional, as a logistic sampler's may: a row of weight \eqn{w}{w} draws its latent from
    \eqn{PG(w, \psi)}{PG(w, psi)}. A weight of 0 takes the row out. \code{dbartsDrawLatents} gives it a latent
    of 0 and uses no random number for it. \code{dbartsWorkingResponse} gives it minus its offset, or 0 without one.
  }
  \item{offset}{
    A numeric vector of length \eqn{n}{n} added to \code{fit} to form the linear predictor, or
    \code{NULL} for none. It, and every other value for each row, may be a matrix of one column or one row.
  }
  \item{sigma}{
    \code{"aft"} and \code{"student"} only: the residual standard deviation, in response units.
  }
  \item{shape}{
    \code{"nbinom"} only, and required there: the current shape \eqn{r}{r}, a positive whole
    number no larger than \eqn{10^6}{1e6}, as \code{\link[=dbartsSampler-class]{getShape}} reports it. An \code{"nbinom"}
    location is a log mean, so the Polya-Gamma draw reads the log-odds
    \eqn{\psi_i = f_i + o_i - \log r}{psi_i = f_i + o_i - log r}.
  }
  \item{thresholds}{
    \code{"ordinal"} only, and required there: the \eqn{K - 1}{K - 1} strictly increasing category
    boundaries in force.
  }
  \item{df}{
    \code{"student"} only, and required there: the degrees of freedom \eqn{\nu}{nu}.
  }
}
\details{
  \strong{The offset convention.} \code{fit} is the location \emph{without} the offset, the engine's
  own convention at every augmentation site, and the linear predictor is formed internally as
  \code{fit + offset}. The two arguments are therefore not interchangeable, and the pair of
  functions is what tells them apart: \code{dbartsDrawLatents(fit = f, offset = o)} and
  \code{dbartsDrawLatents(fit = f + o, offset = NULL)} draw from the same distribution and agree, while
  \code{dbartsWorkingResponse} \emph{differs} between the two, the working response being stated in
  units the offset has been taken out of. Pass the offset as \code{offset} to both.

  \strong{Why two functions.} For \code{"probit"}, \code{"ordinal"} and \code{"aft"} the latent is a
  LOCATION and the working response is that location less the offset. For \code{"logistic"} and
  \code{"nbinom"} it is a PRECISION - the Polya-Gamma \eqn{\omega_i}{omega_i} - and what the outer sampler
  regresses on is \eqn{w_i (y_i - 1/2) / \omega_i - o_i}{w_i (y_i - 1/2) / omega_i - o_i} and
  \eqn{(y_i - r) / (2 \omega_i) + \log r - o_i}{(y_i - r) / (2 omega_i) + log r - o_i} respectively, under per-row
  precision weights \eqn{\omega_i}{omega_i}. For \code{"student"} the latent is the scale-mixing
  \eqn{\lambda_i}{lambda_i}, which weights the row rather than entering the response, so the working
  response is the gaussian one. An outer sampler that regresses on the latent itself is fitting a different
  model, which is the composition defect these functions exist to prevent.

  \strong{Random numbers.} The draws come from R's own stream, through a generator created and
  destroyed within the call: \code{\link{set.seed}} reproduces them, they advance the stream, and
  they compose with any other R draw. \code{"logistic"} and \code{"nbinom"} take one number from the stream,
  whatever its \code{\link{RNGkind}}, as the seed of a generator of their own, and draw each latent as a sampler
  draws one afresh. In rare cases rounding error leaves such a draw undecided; it is then made again, and
  a warning gives the number of these. The draws never touch a sampler's chain generator, which is seeded
  separately and never advances R's stream. That stream is \emph{not} thread safe, so these
  functions must not be called from a worker thread; call them on the main thread and hand the
  result to the workers.
}
\value{
  A numeric vector of length \eqn{n}{n}. \code{dbartsDrawLatents} carries a \code{"quantity"}
  attribute of \code{"location"} (\code{"probit"}, \code{"ordinal"}, \code{"aft"}) or
  \code{"precision"} (\code{"logistic"}, \code{"nbinom"}, \code{"student"}), matching what
  \code{\link[=dbartsSampler-class]{getLatents}} reports for that family. For \code{"logistic"} and
  \code{"nbinom"}, a row whose Polya-Gamma log-odds is not finite, as when \code{fit + offset}
  overflows, gets a latent of \code{NaN}, or 0 where its weight is 0.
}
\seealso{
  \code{\link[=dbartsSampler-class]{dbartsSampler}}, whose \code{getLatents},
  \code{getFitsWithoutOffset} and \code{getShape} methods report the same quantities from
  inside a running sampler.
}
\examples{
set.seed(99)
f <- rnorm(50L)
o <- rep(0.25, 50L)
y <- rbinom(50L, 1L, pnorm(f + o))

# one Albert-Chib step: the truncated-normal latent at the current fit, then
# the response the outer sampler regresses on
z <- dbartsDrawLatents("probit", fit = f, y = y, offset = o)
attr(z, "quantity")
head(dbartsWorkingResponse("probit", latent = z, y = y, offset = o))

# logistic draws a PRECISION, so its working response is a quotient, not the
# latent shifted
w <- dbartsDrawLatents("logistic", fit = f, y = y, offset = o)
head(dbartsWorkingResponse("logistic", latent = w, y = y, offset = o))
}
\keyword{models}
