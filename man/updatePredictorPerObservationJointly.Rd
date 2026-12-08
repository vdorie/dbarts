\name{updatePredictorPerObservationJointly}
\alias{updatePredictorPerObservationJointly}
\title{Jointly Update a Shared Predictor per Observation Across Samplers}
\description{
  Applies a \dQuote{partial} (per-observation) update of a single shared column to several
  \code{\linkS4class{dbartsSampler}} objects at once, installing an observation's new value only when
  it keeps every leaf node non-empty in every tree of every sampler.
}
\usage{
updatePredictorPerObservationJointly(samplers, x, column, updateState = NULL)
}
\arguments{
  \item{samplers}{
    A \code{\linkS4class{dbartsSampler}}, or a list of \code{dbartsSampler} objects, that share the
    same (index-aligned) observations. The samplers are treated as peers; none is privileged.
  }
  \item{x}{
    The new values for the shared column, one per observation. For a numeric column, numbers; a
    factor, or text that is not numerals, is refused for it. For a column the samplers hold as a
    factor or an ordered factor, its labels: a factor, a character vector or a \code{sparseFactor},
    matched to the column's levels by name, as \code{\link[=dbartsSampler-class]{setPredictor}} takes
    them for a named column. The order of the levels of the factor given does not matter; a label the
    column does not have is refused by name. A missing label is a missing value, taken whether or not
    the column has held one.
    Numbers are refused for such a column, as \code{setPredictor} refuses them for a named column,
    even where the labels are numerals. One value is one level in every sampler only if they hold the
    column with the same levels in the same order, so samplers that hold it as a factor with different
    levels are refused; create them with the same levels in the same order, since separate calls give up
    the joint acceptance of each row. Labels are also refused when one sampler holds
    the column as a number.
  }
  \item{column}{
    A single integer or character string identifying the shared column; it cannot be missing. The
    column is matched \emph{by name} across all samplers, so the shared variable may sit at different
    column positions in each. When given as an integer, it indexes the columns of the first sampler
    and the corresponding name is used to locate the column in the rest.
  }
  \item{updateState}{
    A logical determining if the local cache of each sampler's state should be updated after the
    update completes. If \code{NULL} (the default), each sampler's own \code{\link[=dbartsControl]{control}} default
    is used; \code{TRUE} or \code{FALSE} overrides it and anything else is an error. An explicit
    \code{NA} reads as \code{NULL} for one release, with a once-per-session warning.
  }
}
\details{
  This is the multi-sampler analog of the \code{forceUpdate = "partial"} mode of
  \code{\link[=dbartsSampler-class]{setPredictor}}. A single sequential sweep installs each
  observation in every sampler at once, and only if its new value keeps every leaf non-empty in every
  tree of every \emph{forest} of every chain of every sampler; otherwise that observation is rolled back to
  its previous value in all of them. Under a \code{\link{monotone}} constraint a row that brings an
  unordered factor column its first missing value is declined, in every sampler, where the sides drawn
  for the column's rules would leave a tree's leaf values out of order in any of them; a numeric
  column's first missing value breaks no order. A hazard fit's period column, its expansion of each
  subject's time at risk, set with the response, is taken only unchanged, and refused otherwise before
  anything moves; \code{setData} replaces it.
  Any of the samplers may itself carry more than one forest - a
  Bayesian causal forest, a multinomial sampler, or a heteroscedastic (\code{variance}) sampler - and
  each of its forests is checked on the same terms as an ordinary single-forest sampler's mean forest
  (see \sQuote{Multi-forest and heteroscedastic predictor mutation} in
  \code{\link[=dbartsSampler-class]{dbartsSampler}}). Like the single-sampler partial mode, the update
  never changes tree structure -- it only re-routes observations.

  This supports embedding several BART components that condition on a common latent predictor (for
  example, a shared ability or trait in an item-response model) within a larger Gibbs/Metropolis
  sampler.

  A whole-matrix \code{setPredictor} call on one of the samplers, made earlier in the same script,
  keeps that sampler's column names (see \sQuote{Multi-forest and heteroscedastic predictor
  mutation}, \code{\link[=dbartsSampler-class]{dbartsSampler}}), so this function's by-name
  \code{column} matching continues to resolve against it afterward.
}
\value{
  A logical vector of length equal to the number of observations, \code{TRUE} where the observation's
  new value was installed and \code{FALSE} where it was rolled back to keep every tree valid. The
  same accept/reject decision is applied to every sampler, so an installed observation takes the new
  value in all of them; a rejected observation reverts to each sampler's own previous value. When the
  samplers agreed on the shared column before the call, they therefore continue to agree afterward.
}
\seealso{
  \code{\link{dbarts}}, \code{\linkS4class{dbartsSampler}}
}
\examples{
## two BART components conditioning on a common latent predictor 'theta',
## as an item-response model would: both must accept an observation's new
## value, or neither does
set.seed(5)
n <- 80L
theta <- rnorm(n)
w <- runif(n)

df1 <- data.frame(theta = theta, w = w)
df1$y <- theta + rnorm(n, 0, 0.2)
df2 <- data.frame(v = runif(n), theta = theta)
df2$y <- 0.5 * theta + rnorm(n, 0, 0.2)

control <- dbartsControl(n.chains = 1L, n.threads = 1L, n.burn = 0L,
                         n.samples = 1L, updateState = FALSE)
s1 <- dbarts(y ~ theta + w, df1, control = control, n.trees = 25L)
s2 <- dbarts(y ~ v + theta, df2, control = control, n.trees = 25L)
invisible(s1$run())
invisible(s2$run())

## 'theta' sits in a different column of each sampler; it is matched by name
proposal <- theta + rnorm(n, 0, 0.1)
installed <- updatePredictorPerObservationJointly(
  list(s1, s2), proposal, column = "theta")
table(installed)
}
