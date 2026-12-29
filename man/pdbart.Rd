\name{pdbart}
\title{Partial Dependence Plots for BART}
\alias{pdbart}
\alias{plot.pdbart}
\alias{pd2bart}
\alias{plot.pd2bart}
\description{
   Fit a model with \code{\link{bart}}, or take a fit or sampler, and average its predictions over a set of rows with one variable (\code{pdbart}) or a pair of variables (\code{pd2bart}) set to each of a grid of values, so that a plot can display that variable's effect. By default the averages are on the scale of the model's linear predictor: if \eqn{y} is binary with \eqn{P(Y=1 | x) = F(f(x))}, \eqn{F} the standard normal cdf, then the plots are on the \eqn{f} scale; \code{type} chooses another.
}
\usage{
pdbart(
    formula, data,
    xind = NULL,
    levs = NULL, levquants = c(0.05, seq(0.1, 0.9, 0.1), 0.95),
    pl = TRUE, plquants = c(0.05, 0.95),
    type = "auto", newdata = NULL,
    n.average.rows = NULL, average.weights = NULL,
    times = NULL,
    \dots)

\method{plot}{pdbart}(
    x,
    xind = seq_along(x$fd),
    plquants = c(0.05, 0.95), cols = c('blue', 'black'),
    plot.type = c("dependence", "curves"),
    \dots)

pd2bart(
    formula, data,
    xind = NULL,
    levs = NULL, levquants = c(0.05, seq(0.1, 0.9, 0.1), 0.95),
    pl = TRUE, plquants = c(0.05, 0.95),
    type = "auto", newdata = NULL,
    n.average.rows = NULL, average.weights = NULL,
    times = NULL,
    \dots)

\method{plot}{pd2bart}(
    x,
    plquants = c(0.05, 0.95), contour.color = 'white',
    justmedian = TRUE,
    plot.type = c("dependence", "curves"),
    \dots)
}
\arguments{
  \item{formula}{
    The data to fit, as \code{\link{bart}}'s own \code{formula}: a matrix, data frame or formula. Also accepted are a fitted \code{bart} model kept with \code{keepTrees = TRUE}, or a \code{\link[=dbartsSampler-class]{dbartsSampler}}, passed first. A \code{bart} model kept without its trees or sampler is refit from its stored call by the function that made it, with a warning of class \code{dbartsFallbackWarning}, and is refused if no call was kept; a sampler with \code{keepTrees} is read at the draws it has kept, and one without is run, generating fresh samples and changing its state, with the same warning. With a variance forest the curve is that of the mean.
  }
  \item{data}{
    As \code{\link{bart}}'s \code{data}: the response when \code{formula} is a matrix, or the data frame in which to evaluate a formula. Not used with a fit or sampler.
  }
  \item{xind}{
    Integer, character vector, or the right-hand side of a formula indicating which variables are to be plotted. In a formula fit, these are variables of the data, named, and every term built from one - \code{log(a)}, \code{poly(a, 2)} - moves with it; a column number is refused, and so is a variable that is a matrix of several columns. Otherwise, in \code{pdbart}, corresponds to the variables (columns of the predictor matrix) for which a plot is to be constructed. In \code{plot.pdbart}, the positions in the list returned by \code{pdbart}, or the names of its variables, for which plots are to be constructed. In \code{pd2bart}, the indices of a pair of variables (columns of the predictor matrix) to plot. If \code{NULL} a default of all columns is used for \code{pdbart} and the first two columns is used for \code{pd2bart}.
  }
   \item{levs}{
     Gives the values of a variable at which the plot is to be constructed. Must be a list, where the \eqn{i}th component gives the values for the \eqn{i}th variable. In \code{pdbart}, it should have same length as \code{xind}. In \code{pd2bart}, it should have length 2. The values of a factor predictor are level names. See also argument \code{levquants}.
   }
  \item{levquants}{
    If \code{levs} is \code{NULL}, the values of each variable used in the plot are set to the quantiles indicated by levquants of its values in the training data, or in \code{newdata} when given, missing values left out; a factor predictor takes every level the fit knows. Must be a vector of numeric type.
  }
  \item{pl}{
    For \code{pdbart} and \code{pd2bart}, if \code{TRUE}, plot is subsequently made (by calling \code{plot.*}).
  }
  \item{plquants}{
    In the plots, beliefs about \eqn{f(x)} are indicated by plotting the posterior median and a lower and upper quantile. \code{plquants} is a double vector of length two giving the lower and upper quantiles.
  }
  \item{type}{
    The scale averaged on, one of \code{predict}'s types for the fit (see \code{\link{predict.bart}}), each row's prediction transformed and then averaged. \code{"auto"} is the link scale, \code{"bart"} (also spelled \code{"link"}), on every family but the hurdle, where it is the mean response, \code{"ev"}. A gaussian or Student-t fit also takes \code{"ev"}, \code{"ppd"} and, with a variance forest, \code{"sigma"}; a probit or logistic fit \code{"ev"}, the probability, and \code{"ppd"}; a negative binomial fit \code{"ev"}, the mean count, and \code{"ppd"}; a hurdle fit \code{"prob"}, the probability of a positive response, \code{"bart"} (also \code{"log"}), the positive part's log scale, and \code{"ppd"}. On an accelerated failure time or hazard fit, \code{"auto"} is \code{"survival"}, the survival probability \eqn{S(t)} at each of \code{times}; \code{"event"} is \eqn{1 - S(t)} and \code{"cumhaz"} the cumulative hazard \eqn{-\log S(t)}{-log S(t)}, each computed per subject and averaged last, so that each is the posterior mean of the quantity asked for. A hazard fit takes these three only; an accelerated failure time fit also takes \code{"bart"}, the log-time scale, and its other \code{predict} types, which have no times. A type the family does not take is refused before anything is fit when the family is named. \code{"forest"} is refused. A sampler passed in takes only \code{"bart"}, and a hazard sampler is refused.

    \code{type} chooses what is computed; the plot methods' \code{plot.type} chooses how it is drawn.
  }
  \item{times}{
    On a survival \code{type}, the times at which survival is read. The usual reason to give them is a fixed horizon, such as 5-year survival. By default, the training data's Kaplan-Meier median survival time, or, when the Kaplan-Meier curve does not reach one half, the median of the observed event times; on a hazard fit the times are read on its period grid. Refused on any other \code{type}.
  }
  \item{plot.type}{
    On a result with times, \code{"dependence"}, the partial dependence plot, puts the varied variable on the horizontal axis with one line (\code{plot.pd2bart}: one image) per time; \code{"curves"}, adjusted survival curves or direct adjustment, puts time on the axis with one median curve per grid value and needs at least three times. The dependence view draws the median and the \code{plquants} interval at each time, in \code{cols}, the times told apart by line type.
  }
  \item{newdata}{
    Rows to average over in place of the fit's own, coded as \code{\link[=predict.bart]{predict}} codes them, a data frame or a plain list of columns in a formula fit. The fit's offset is evaluated on them as \code{predict} evaluates it; an offset given as a vector that is not a column of the data has no values for them, and is refused: write it as a column of the data. The default grid is taken from these rows.
  }
  \item{n.average.rows}{
    A number of the fit's rows to average over, drawn at random without replacement from those with a positive \code{average.weights} (all rows when none are given); \code{set.seed} beforehand reproduces it. Refused with \code{newdata}.
  }
  \item{average.weights}{
    One finite, non-negative weight per row averaged over - per row of the fit, before any it gives a weight of 0 are left out, or per row of \code{newdata} - not all zero, for a weighted average; normalized. With \code{n.average.rows}, the sampled rows keep their weights, renormalized. Not \code{bart}'s \code{weights}, which go to the fit.
  }
  \item{\dots}{
    In \code{pdbart} and \code{pd2bart}, arguments of \code{\link{bart}}, under its names and with its defaults; an argument \code{bart} does not take is an error. \code{pdbart} sets \code{keepTrees} and \code{samplerOnly} itself and has no test rows, so \code{keepTrees = FALSE}, \code{samplerOnly}, \code{test} and \code{offset.test} are refused; \code{keepSampler = FALSE} drops the sampler from the result. With a fit or sampler passed in, only \code{keepSampler} is taken, and a sampler takes no \code{newdata}, \code{n.average.rows} or \code{average.weights}. BayesTree's spellings, as \code{\link{bartBT}} takes them (\code{x.train}, \code{y.train}, \code{ntree}, \code{ndpost}, \code{nskip}, \code{keepevery}, \code{binaryOffset} and the rest), are translated to \code{bart}'s with a once-per-session warning until dbarts 1.1-0, when they are refused; \code{splitprobs} becomes \code{split.probs}, and \code{proposalprobs} the control's \code{proposal.probs}. A setting given under both spellings is refused. \code{power} and \code{base} are \code{bart}'s own names and are passed through as they are.

    In \code{plot.pdbart}, arguments are passed on to \code{\link{plot}}, except \code{type}, which is passed to the lines drawn, and \code{xlab} and \code{ylab}, which replace the method's own labels, the vertical one naming the scale. In \code{plot.pd2bart}, they are passed on to \code{\link{image}}, and a \code{main} replaces the panel titles.
  }
  \item{x}{
    For \code{plot.*}, object returned from \code{pdbart} or \code{pd2bart}.
  }
  \item{cols}{
    Vector of two colors. The first color is for the median of \eqn{f}, while the second color is for the upper and lower quantiles.
  }
  \item{contour.color}{
    Color for contours plotted on top of the image.
  }
  \item{justmedian}{
    A logical where if \code{TRUE} just one plot is created for the median of \eqn{f(x)} draws. If \code{FALSE}, three plots are created one for the median and two additional ones for the lower and upper quantiles. In this case, \code{\link[=par]{mfrow}} is set to \code{c(1,3)}.
  }
}
\details{
   We divide the predictor vector \eqn{x} into a subgroup of interest, \eqn{x_s} and the complement \eqn{x_c = x \setminus x_s}{x_c = x - x_s}. A prediction \eqn{f(x)} can then be written as \eqn{f(x_s, x_c)}. To estimate the effect of \eqn{x_s} on the prediction, Friedman suggests the partial dependence function \deqn{f_s(x_s) = \frac{1}{n}\sum_{i=1}^n f(x_s,x_{ic})}{f_s(x_s) = (1/n) \sum_{i=1}\^n f(x_s,x_{ic})} where \eqn{x_{ic}} is the \eqn{i}th observation of \eqn{x_c} in the data. Note that \eqn{(x_s, x_{ic})} will generally not be one of the observed data points. Using BART it is straightforward to then estimate and even obtain uncertainty bounds for \eqn{f_s(x_s)}. A draw of \eqn{f^*_s(x_s)}{f*_s(x_s)} from the induced BART posterior on \eqn{f_s(x_s)} is obtained by simply computing \eqn{f^*_s(x_s)}{f*_s(x_s)} as a byproduct of each MCMC draw \eqn{f^*}{f*}. The median (or average) of these MCMC draws \eqn{f^*_s(x_s)}{f*_s(x_s)} then yields an estimate of \eqn{f_s(x_s)}, and lower and upper quantiles can be used to obtain intervals for \eqn{f_s(x_s)}.

   In \code{pdbart} \eqn{x_s} consists of a single variable in \eqn{x} and in \code{pd2bart} it is a pair of variables.

   The rows averaged over are the fit's own unless \code{newdata} is given: those it was fit to, less any it gives a weight of 0, which for a binary response masks a row out, and less any dropped for a missing response. In a formula fit too they are the values the fit holds, whatever has become of its data since. A variable that the fit holds only in a computed column, such as \code{x} in \code{log(x)}, is looked up again in the data the fit's call names when it is needed: for the default grid of \code{x}, and to vary \code{z} in a term such as \code{I(x * z)}. If those data cannot be found, or no longer give the values that the fit has, that is an error; give \code{newdata} then. Each row's offset is added to its prediction once: the fit's offset expression or \code{offset()} term evaluated on the row with the variable set, or, for an offset given as a plain vector, the row's own value. A value is therefore the (weighted) row mean of \code{\link[=predict.bart]{predict}(fit, rows, type = type)} with the variable set.

   On a hurdle fit the rows averaged over leave out the rows the fit gave a weight of 0, and each part adds its own offset: the zero part's to \code{"prob"}, the positive part's to \code{"bart"}, and both to \code{"ev"} and \code{"ppd"}. A part's offset, a plain one entering the positive part, is evaluated on the rows as \code{predict} evaluates it; one given as a plain vector cannot be evaluated on \code{newdata} of another length, and the refusal names the part.

   In \code{pd2bart}, when the fit has two predictors and one offset for every row, each grid point is a single row and is predicted once; \code{newdata} then gives only the default grid, and \code{n.average.rows} and \code{average.weights} have no effect, with a warning. \code{type = "ppd"}, which draws noise for each row, always averages over the rows.

   A data call fits through \code{\link{bart}} at its defaults, keeping trees and sampler, and predicts each grid value from the saved trees, so \code{pdbart(x, y, seed = s)} and \code{pdbart(bart(x, y, seed = s, keepTrees = TRUE))} agree. \code{pdbart(bartBT(x, y, keeptrees = TRUE))} gives the model dbarts 0.9-34 fit. The first data call in a session prints a message saying so; a call from package code does not.

   A fit whose forest has had its basis replaced by \code{$setForestBasis} is refused, since the basis at the grid's rows is not known; set the variable in rows of your own and call \code{predict} with \code{bases}. So is one whose basis was put back while its sampler keeps draws made with other values; run the sampler again for as many draws as it keeps.

   \code{pdbart} and \code{pd2bart} serve gaussian, Student-t, probit, logistic, negative binomial and hurdle fits. Multinomial and ordinal fits, whose prediction is a probability per category, are refused; \code{predict} on rows with the variable set gives each category's. On accelerated failure time and hazard fits they average survival, the event probability or the cumulative hazard per subject at chosen times; on a hazard fit each subject's rows are expanded to the periods up to the largest time and replayed in chunks, so memory stays bounded. The work is the number of predictions, one being one person-period row under one draw at one grid value: subjects x periods up to the largest time x draws x grid values. It grows with that count (about ten minutes at \code{5e9}) and no call refuses on it; to shrink it, use a coarser period grid (\code{hazard(breaks = )}), fewer subjects (\code{newdata} or \code{n.average.rows}), fewer grid values (\code{levs} or \code{levquants}), or an earlier largest time (\code{times}). \code{newdata} and \code{n.average.rows} there are subject rows, and the default time stays the training data's. In a formula hazard fit the subjects are the fit's own rows, as in any formula fit, and are coded with their offset at each grid value; the period is never a predictor. Each refusal comes before anything is fit, whether the family is named, resolved by \code{family = "auto"} from the response, or that of a fit or sampler passed in.

   This is a computationally intensive procedure. For example, in \code{pdbart}, to compute the partial dependence plot for 5 \eqn{x_s} values, we need to compute \eqn{f(x_s, x_c)} for all possible \eqn{(x_s, x_{ic})} and there would be \eqn{5n} of these where \eqn{n} is the sample size. All of that computation would be done for each kept BART draw. For this reason thinning the draws with \code{n.thin} larger than 1 (eg. 10) makes the procedure much faster.
}
\value{
  The plot methods produce the plots and don't return anything.

  \code{pdbart} and \code{pd2bart} return lists with components given below. The list returned by \code{pdbart} is assigned class \code{pdbart} and the list returned by \code{pd2bart} is assigned class \code{pd2bart}. The class carries a \code{plot} method only; it is not a fit, so \code{predict}, \code{extract}, \code{fitted}, and \code{residuals} are not defined for it (\code{fitted} and \code{residuals} fall through to \pkg{stats}' defaults and return \code{NULL}).

  \item{fd}{
    A matrix whose \eqn{(i, j)} value is the \eqn{i}th draw of \eqn{f_s(x_s)} for the \eqn{j}th value of \eqn{x_s}. \dQuote{fd} is for \dQuote{function draws}.

    For \code{pdbart} \code{fd} is actually a list whose \eqn{k}th component is the matrix described above corresponding to the \eqn{k}th variable chosen by argument \code{xind}. The number of columns in each matrix will equal the number of values given in the corresponding component of argument \code{levs} (or number of values in \code{levquants}).

    For \code{pd2bart}, \code{fd} is a single matrix. The columns correspond to all possible pairs of values for the pair of variables indicated by \code{xind}. That is, all possible \eqn{(x_i, x_j)} where \eqn{x_i} is a value in the levs component corresponding to the first \eqn{x} and \eqn{x_j} is a value in the levs components corresponding to the second one. The first \eqn{x} changes first.

    On a survival \code{type}, each matrix is instead an array of draws x times x values, the times margin kept at length one and named by the times.

    The draws of every chain are merged, each chain's in turn. When the fit keeps its chains apart (\code{combineChains = FALSE} with more than one chain), each matrix gains a leading chain margin, chains x draws x values, as the fit's own components do.
  }
  \item{levs}{
    The list of levels used, each component corresponding to a variable. If argument \code{levs} was supplied it is unchanged. Otherwise, the levels in \code{levs} are as constructed using argument \code{levquants}, or a factor predictor's level names. A factor predictor is plotted with one point and interval per level, and without contours in \code{plot.pd2bart}.
  }
  \item{xlbs}{
    A vector of character strings which are the plotting labels used for the variables.
  }
  \item{n.chains}{
    The number of chains.
  }
  \item{type}{
    The scale averaged on, as resolved: \code{"bart"} for \code{"link"}, and for \code{"auto"} the link scale, the mean response \code{"ev"} on a hurdle fit, or \code{"survival"} on an accelerated failure time or hazard fit.
  }
  \item{family}{
    The fit's family, which with \code{type} sets the plot labels.
  }
  \item{times}{
    On a survival \code{type}, the times survival was read at; \code{NULL} otherwise.
  }
   
  The remaining components are passed on from the fit, under \code{\link{bart}}'s own names (see its \sQuote{Value} section) with one rename and several omissions - the fit's call is under \code{bartcall} rather than \code{call}, and not every \code{bart} component is carried over. For a continuous response the remaining components are \code{bartcall}, \code{yhat.train}, \code{first.sigma}, \code{sigma}, \code{yhat.train.mean}, \code{sigest}, \code{y}, and \code{fit}, the sampler, which \code{keepSampler = FALSE} leaves out. For a binary response only \code{bartcall}, \code{yhat.train}, \code{y}, and \code{fit} are present. For a hurdle fit, \code{fit} is a list of the two parts' samplers, \code{zero} and \code{positive}, and no draws are carried over. \code{pd2bart} follows the same rules. The function \code{\link{plot.bart}} can be applied to the object returned by \code{pdbart} or \code{pd2bart} to examine the BART run.
}
\references{
Chipman, H., George, E., and McCulloch, R. (2010)
   BART: Bayesian additive regression trees.
        \emph{The Annals of Applied Statistics}, \bold{4}(1), 266--298.
        \doi{10.1214/09-AOAS285}.

Chipman, H., George, E., and McCulloch R. (2006)
   Bayesian Ensemble Learning.
   Advances in Neural Information Processing Systems 19,
   Scholkopf, Platt and Hoffman, Eds., MIT Press, Cambridge, MA, 265-272.
   \url{https://www.rob-mcculloch.org/}

Friedman, J.H. (2001)
   Greedy function approximation: A gradient boosting machine.
     \emph{The Annals of Statistics}, \bold{29}, 1189--1232.
}
\author{
Hugh Chipman: \email{hugh.chipman@gmail.com}.\cr
Robert McCulloch: \email{robert.mcculloch1@gmail.com}.
}
\examples{
## simulate data
f <- function(x)
    return(0.5 * x[,1] + 2 * x[,2] * x[,3])

sigma <- 0.2
n     <- 100

set.seed(27)
x <- matrix(2 * runif(n * 3) - 1, ncol = 3)
colnames(x) <- c('rob', 'hugh', 'ed')

Ey <- f(x)
y  <- rnorm(n, Ey, sigma)

\donttest{
## pdbart: one dimensional partial dependence plot
pdb1 <- pdbart(
    x, y, xind = c(1, 2),
    levs = list(seq(-1, 1, 0.2), seq(-1, 1, 0.2)),
    pl = FALSE, n.thin = 10, n.trees = 100, n.chains = 2, n.threads = 1,
    seed = 99, verbose = FALSE
)

## pd2bart: two dimensional partial dependence plot
pdb2 <- pd2bart(
    x, y, xind = c(2, 3),
    levquants = c(0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95),
    pl = FALSE, n.thin = 10, n.trees = 100, n.chains = 2, n.threads = 1,
    seed = 99, verbose = FALSE)

## the plot methods draw into the current device, so set up the layout and
## put the caller's graphical parameters back afterwards. The first two plot
## regions are for pdbart, the third for pd2bart.
oldpar <- par(no.readonly = TRUE)
par(mfrow = c(1, 3))
plot(pdb1, ylim = c(-0.6, 0.6))
plot(pdb2)
par(oldpar)

## compare BART fit to linear model and truth = Ey
lmFit  <- lm(y ~ ., data.frame(x, y))
fitmat <- cbind(y, Ey, lmFit$fitted, pdb1$yhat.train.mean)
colnames(fitmat) <- c('y', 'Ey', 'lm', 'bart')
print(cor(fitmat))
}

\donttest{
## example showing the use of a pre-fitted model
df <- data.frame(y, x)
bartFit <- bart(
    y ~ rob + hugh + ed, df,
    n.thin = 10, n.trees = 100, n.chains = 2, n.threads = 1, seed = 99,
    keepTrees = TRUE, verbose = FALSE)
pdb3 <- pdbart(bartFit, xind = rob + ed, pl = FALSE)

## averaged over a subgroup's rows, with the grid from them
pdb4 <- pdbart(bartFit, xind = "rob", newdata = df[df$hugh > 0, ], pl = FALSE)
}

\donttest{
## survival at three times on a discrete-time hazard fit, drawn both ways
if (requireNamespace("survival", quietly = TRUE)) {
  time <- rexp(n, exp(x[, "rob"]))
  status <- rbinom(n, 1, 0.8)
  hazardFit <- bart(
      x, survival::Surv(time, status),
      family = hazard(breaks = c(0, quantile(time, seq(0.1, 1, 0.1)))),
      n.chains = 2, n.threads = 1, keepTrees = TRUE, verbose = FALSE)
  pdb5 <- pdbart(hazardFit, xind = "rob",
                 times = quantile(time, c(0.25, 0.5, 0.75)), pl = FALSE)
  plot(pdb5)
  plot(pdb5, plot.type = "curves")
}
}}
\keyword{nonparametric}
\keyword{tree}
\keyword{regression}
\keyword{nonlinear}
\keyword{dplot}
