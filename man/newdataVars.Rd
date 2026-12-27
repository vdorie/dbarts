\name{newdataVars}
\alias{newdataVars}
\title{The Columns New Rows Need For A Formula}
\description{
  A formula can use variables that are not columns of the data. \code{newdataVars} says which
  columns new rows need before each of its terms can be evaluated on them. It is for the authors
  of a \code{predict} method.
}
\usage{
newdataVars(formula, data = NULL, env = environment(formula))
}
\arguments{
  \item{formula}{
    A formula, or the \code{\link{terms}} of a model frame. Its variables are read as
    \code{\link{model.frame}} reads them, and the response is left out. Or a named list of
    expressions, such as \code{list(offset = quote(log(n)))}, for arguments that are not part of
    the formula.
  }
  \item{data}{
    The data of the fit: a data frame, a list, an environment, or \code{NULL} for none.
  }
  \item{env}{
    The environment for what is not in \code{data}. It must be given with a list of expressions.
  }
}
\details{
  One number, or a table that a column looks up, is kept from the fit, and new rows do not need
  it. A variable with a value for each training row is asked for: new rows need a column of its
  name. So is one that the code reads without naming it, as \code{get("v")} does.

  Some values belong to the training rows and to no variable that a column could replace, as those
  of \code{rates$v} and \code{x + rep(0:1, each = 50)} do. Such a term is \code{held}: it cannot
  be evaluated on new rows.

  A term can also name a value of the global environment or an option, as \code{globalenv()$k} and
  \code{getOption("digits")} do. Such a term is held only if that value has a value for each
  training row. One that uses them in another way, such as \code{with(globalenv(), k)}, is always
  held.

  Check \code{columns} against the names of the new rows before evaluating a term. A column that
  is missing could otherwise be found in \code{env}, with the training rows' values. A column of
  the new rows is read before a value kept from the fit, as it is by \code{\link{predict.lm}}.

  A term is judged by what it does on the training rows. In \code{ifelse(is.na(x), v, x)} a
  \code{v} from outside \code{data} is never used if no training row has a missing \code{x}. If
  \code{v} is one number or a table, its value is kept. If it has a value for each training row, it
  is not in \code{columns} but in \code{unread}, and new rows that use it get an error that asks for
  a column \code{v}. The same holds for a list, an environment or another object with a value for
  each training row anywhere in it, even if the term uses something else of it, as
  \code{coef(fit)[1]} does of a model fit. Make what you use a variable of its own:
  \code{slope <- coef(fit)[1]}.

  Some cases cannot be told apart from a table, and new rows can then get the training rows' values
  without an error. They are terms that no training row makes use such values, for example:
  \itemize{
    \item a vector longer than the training data that has their values in it, as
      \code{vv[seq_along(x)]} with \code{vv <- c(v, v)};
    \item their values split or put in another shape, as \code{split(v, g)} and
      \code{matrix(v, 30)} do;
    \item a variable that a function you wrote uses only on some rows. Make it an argument of the
      function.
  }

  To judge a term it is evaluated several times: on all the training rows but one, on the training
  rows in another order, and with half of the values from outside \code{data} set to \code{NA}.
  The random number stream is put back each time. A function that you wrote is called too, so it
  must allow this, and anything else it does, such as counting its calls, is done again.

  A saved \code{env} takes the variables of the function that called \code{newdataVars} with it,
  because its parent does, and they can be large. To leave them out, use
  \code{parent.env(needs$env) <- topenv()} on the result \code{needs}, unless the terms call
  functions defined there.
}
\value{
  A list:
  \item{columns}{
    A list with an element for each variable, named as \code{\link{model.frame}} names its
    columns: the names of the columns that new rows need for it. For a held variable, its own
    name.
  }
  \item{outside}{
    The names in \code{columns} that are not in \code{data}, without those of held variables. It
    is empty if \code{data} is \code{NULL}.
  }
  \item{held}{
    The names of the variables whose values belong to the training rows, or that could not be
    evaluated.
  }
  \item{unread}{
    The names of variables with a value for each training row that no training row used, if a column
    could replace them. Some new rows may need them, so pass on those that are columns of the new
    rows.
  }
  \item{env}{
    The environment to evaluate the terms in on new rows. It holds the values kept from the fit,
    and its parent is \code{env}.
  }
}
\seealso{
  \code{\link{model.frame}}, \code{\link{all.vars}}, \code{\link{makepredictcall}}
}
\examples{
data <- data.frame(y = rnorm(6), x = 1:6, g = rep(1:3, 2))
v <- rnorm(6)
k <- 2
sizes <- c(10, 20, 40)

needs <- newdataVars(y ~ I(x * k) + sizes[g] + log(abs(v)), data)
needs$columns
needs$outside

# evaluate a term on new rows, once they have its columns
newdata <- data.frame(x = 7:8, g = c(3, 1))
term <- quote(sizes[g])
setdiff(needs$columns[["sizes[g]"]], names(newdata))
eval(term, newdata, needs$env)

# a predict method passes on the columns that all new rows need, and those that some may
needs <- newdataVars(~ ifelse(is.na(x), v, x), data)
newdata <- data.frame(x = c(7, NA), v = 1:2, other = 0)
used <- c(unlist(needs$columns), needs$unread)
newdata[intersect(names(newdata), used)]

# an offset given as an expression
newdataVars(list(offset = quote(v / 2)), data, environment())$columns
}
\keyword{models}
