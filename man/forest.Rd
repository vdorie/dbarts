\name{forest}
\alias{forest}
\title{Forest Specification for Multi-Forest Models}
\description{
  One forest of a model of several forests. Such a model fits the mean as a
  sum of forests, each multiplied by columns of the data:
  \code{y ~ forest(x1 + x2) + forest(x1 + x2, basis = dose)} is
  \eqn{a_1 f_1(x) + a_2 \cdot \mathrm{dose} \cdot f_2(x)}{a1 f1(x) + a2 * dose * f2(x)},
  where each \eqn{f}{f} is a forest and each \eqn{a}{a} a coefficient the
  sampler draws. A forest is written as a term of a \code{\link{bart}} or
  \code{\link{dbarts}} formula, as in that example, or as an element of the
  \code{forests} list of \code{\link{dbarts}} or \code{\link{dbartsSpec}}:
  \code{forests = list(forest(), forest(basis = dose))}. Either way
  \code{vars} is the predictors the forest splits on and \code{basis} is what
  it is multiplied by. Every setting is per forest and stated on the forest.

  The constructor is not exported: it resolves by bare name inside the
  arguments that take it, and elsewhere is written
  \code{dbartsForests$forest(...)}; see \code{\link{dbartsForests}}.
}
\usage{
forest(
    vars = NULL, basis = NULL, sd = NULL,
    n.trees = NULL, base = NULL, power = NULL, amplitude = NULL,
    interactions = NULL, blocks = NULL,
    proposal.probs = NULL, n.perturb.cuts = NULL, treeShift = NULL)
}
\arguments{
  \item{vars}{
    The predictors this forest splits on. In short:
    \itemize{
      \item It is the one argument given without its name:
        \code{forest(x1 + x2)}. Every other argument is given by name.
      \item Left out, the forest splits on every predictor the formula names
        elsewhere; \code{forest(.)} is every column of \code{data}.
      \item In a formula it is terms joined by \code{+}, as on the right of
        any model formula: \code{forest(x1 + x2)},
        \code{forest(log(x1) + factor(g))}, \code{forest(. - z)}.
      \item In a \code{forests} list the same terms select among the fit's
        predictors, \code{forest(x1 + x3)}, \code{forest(. - x2)}; names or
        positions do too, \code{forest(c("x1", "x3"))},
        \code{forest(c(1, 3))}.
      \item A one-sided formula is its right-hand side, the tilde accepted
        and never required: \code{forest(~ x1 + x2)}, or a formula held in a
        variable, \code{f <- ~ x1 + x2} and then \code{forest(f)}. A formula
        with a left-hand side is refused.
      \item A name of a predictor is that predictor. Anything else is read
        where \code{forest()} is called, at that moment.
    }
    The rest of this item is the detail of each.

    In a formula given to \code{\link{bart}} or \code{\link{dbarts}} it is
    written as the right-hand side of a model formula of the forest's own:
    \code{forest(x1 + x2)}, \code{forest(log(x1) + factor(g))},
    \code{forest(. - z)}, where \code{.} is every column of \code{data} but the
    response and \code{-} removes a term. The fit's predictors are the terms
    of all of its forests, each once, and a forest splits on the columns of its
    own terms; a term that gives several columns, such as \code{poly(x1, 2)} or
    a factor under \code{factors = "indicators"}, is all of them. Predictors
    may also be named, as \code{forest(c("x1", "x2"))}: a name of a column of
    \code{data} is the term that name written out is, and any other name is a
    column of the predictors as the fit builds them, one of a factor's
    indicator columns for instance. A position is not taken in a formula. An
    \code{offset()} and an intercept term (\code{1}, \code{0} or \code{- 1})
    belong to the fit and are written beside the forests, not inside one. A
    removal written beside the forests takes its term from the forest with no
    \code{basis} and from no forest that names predictors of its own: the
    forest with no \code{basis} has the terms of the formula with its
    \code{forest()} replaced by what is inside it and every forest with a
    \code{basis} left out. So
    \code{y ~ forest(.) - x3 + forest(x3, basis = z)} and
    \code{y ~ . - x3 + forest(x3, basis = z)} are one model, in which the
    second forest alone splits on \code{x3}; a removal that leaves the first
    forest no predictor is refused. Written with no first argument, that
    forest is every predictor the other forests name, less what is removed
    beside it. A removal of a term the forest with no \code{basis} does not
    have is passed by, as R passes it by in a plain formula:
    \code{y ~ x1 + x2 + forest(x3, basis = z) - x3} is the model without the
    removal. \code{\link[stats]{update}} cannot take a term out of a
    \code{forest()}: \code{update(f, . ~ . - x3)} returns \code{f} unchanged
    when \code{x3} stands inside one.

    In a \code{forests} list it selects among the fit's predictors, in one of
    two ways. When a name in it is a predictor of the fit, it is read as terms
    in the same way: \code{forest(x1 + x3)}, \code{forest(. - x2)},
    \code{forest(. - log(x1))}. There \code{.} is every column of the fit's
    predictors, and a term names a predictor as the fit holds it, by its term
    label when the fit has a formula and by its column name when it has a
    matrix, written as code or as a backticked name; a term that names no
    predictor is refused, a removed one too. Anything else is a value: it is
    evaluated once, where \code{forest()} is called and at that moment, and
    gives the predictors' names or their positions among the fit's columns:
    \code{forest(c("x1", "x3"))}, \code{forest(c(1, 3))}, or a variable
    holding either. A warning that evaluation raises is kept and raised when a
    fit uses the value. A name or a position given twice is refused, and so
    are a logical, a factor and a formula: the multiplier of a forest is its
    \code{basis}, by name. A column with no name is selected by position or
    by \code{.} only, and a name that two columns share is refused. A number
    is a position only as the whole argument: among terms, as in
    \code{forest(. - 2)}, it is refused, and a column named \code{2} is
    written backticked. With a factor expanded to indicator columns, removing
    one of them, as \code{forest(. - g.u)}, leaves the forest able to separate
    that level through the others; remove the factor, \code{forest(. - g)}, to
    keep it out.

    A name of a predictor is that predictor, and anything else is
    read where \code{forest()} is called, at that moment. A forest built in a
    loop, by \code{lapply(names, forest, basis = z)} or by \code{Map()}
    therefore keeps the selection each call was given, whatever its variables
    hold by the time the model is fitted, and a forest saved to a file carries
    its selection with it. A variable that does not exist yet when
    \code{forest()} is called is not looked for later. One case needs care: a
    predictor hides a variable of yours with the same name, so in
    \code{forest(x1)} with a predictor \code{x1} and a variable \code{x1}
    that holds names, the predictor is meant. Where the two could meet, hand
    the value over: \code{do.call(forest, list(vars = nms))}.

    Any forest may be restricted, a single declared forest included: given the
    same residual scale estimate, that fit is the fit on the named columns
    alone, and its other columns report no splits. The estimate is taken from
    every column unless \code{sigest} states it, so the two fits agree draw
    for draw when it does. On a single forest \code{split.probs = dart()} beside \code{vars}
    lays its Dirichlet over the named columns, every other column reporting
    probability 0, and \code{split.probs} keeps its ratios among the named
    columns and must give one of them a positive probability (see
    \code{\link{dbartsPriors}}). On every forest of a hazard fit the
    \code{period} column the fit appends is always allowed, named or not:
    \code{vars} restricts the columns the caller supplied. The restriction
    holds for the sampler's
    life; \code{$setModel} refuses a model that states another, or none.
  }
  \item{basis}{
    What the forest is multiplied by. In short:
    \itemize{
      \item A name of a column of \code{data} is that column:
        \code{basis = dose}.
      \item A basis is one numeric column, or a factor, a character column or
        a logical column of two levels, with a coefficient for each level. A
        number is one column, whatever its values: \code{basis = z} for a
        \code{z} of 0s and 1s is one coefficient, and
        \code{basis = factor(z)} is the two levels.
      \item \code{I(dose + age)} is one column, their sum. Several columns,
        \code{dose + age}, and three or more levels are refused: give each
        column, or each level but the first, a forest of its own.
      \item Anything that is not a column of \code{data} is read where
        \code{forest()} is called, at that moment, with or without a tilde
        written in place: \code{forest(basis = w)}, \code{forest(basis = ~ w)}.
      \item A formula held in a variable, \code{b <- ~ w} and then
        \code{forest(basis = b)}, is read the same way, when \code{forest()}
        is called, and is left as you made it.
      \item \code{cbind()} is refused: write its one column alone, or give
        each column a forest of its own.
    }
    The rest of this item is the detail of each.

    \strong{What it does.} With a basis of columns
    \eqn{B_1, \ldots, B_K}{B_1, ..., B_K} the forest \eqn{f}{f} enters the fit
    as \eqn{(\sum_k a_k B_k(x_i)) f(x_i)}{(sum_k a_k B_k(x_i)) f(x_i)}, each
    column with a coefficient \eqn{a_k}{a_k} of its own, called its
    amplitude: \eqn{K = 1}{K = 1} for a numeric column, and the two columns
    of a factor's levels, \eqn{K = 2}{K = 2}. A forest with no basis is
    multiplied by a single coefficient.
    A model may have several forests with no basis, which then share one
    prior size (see Details), or none; a model whose only forest has a basis
    is refused.

    \strong{Writing it.} A basis is the right-hand side of a model formula,
    without the tilde, and means what it means in \code{\link{lm}}:
    \itemize{
      \item a name is a column: \code{basis = dose};
      \item \code{+} separates columns: \code{dose + age} is two columns,
        which this version refuses (below);
      \item arithmetic is written inside \code{I()}: \code{I(dose + age)} is
        one column, the sum, and \code{I(dose / 30)} is \code{dose}
        rescaled;
      \item a function of columns is a term, as in \code{lm}:
        \code{log(dose)}, \code{scale(age)} and \code{poly(dose, 1)};
      \item a factor, a character column or a logical column of two levels
        gives one column for each, none left out: \code{factor(z)} for a
        \code{z} of 0 and 1 is the two columns whose coefficients are
        \eqn{(b_0, b_1)}{(b0, b1)}, in the order of the levels;
      \item \code{dose:age} is one column, the product;
      \item there is no constant column unless \code{1} asks for one, and
        \code{1 + dose}, a column of ones beside \code{dose}, is refused,
        while \code{0 + dose} and \code{dose - 1} are \code{dose}.
    }
    A basis is either one factor (or character or logical column) or numeric
    columns; the two are not mixed in one forest. The forest does not center
    or scale a basis, so a multiplier that should be standardized is written
    so: \code{basis = scale(age)}. A numeric column constant over the
    observations in the likelihood when the sampler is created is refused,
    \code{sd} stated or not: a forest multiplied by a constant is a forest
    with no basis, written \code{forest(x2)} or, for an \code{sd} per unit
    of the column, with the column's size times it:
    \code{forest(x2, sd = 6)} for \code{sd = 2} on a column of 3. A factor,
    a character or a logical column left with one level on those observations
    is refused likewise. A later \code{$setForestBasis} to such a column is
    taken.

    \strong{One size.} In this version a basis is one numeric column, or a
    factor, a character or a logical vector of two levels, counted on the
    rows the fit keeps once a level they leave empty is dropped. Three or more
    levels are refused, with the form to write, a forest for each level but
    the first: \code{forest(x1, basis = arm == "b") + forest(x1, basis = arm
    == "c")}. Several numeric columns are refused however they are written,
    \code{dose + age}, \code{poly(dose, 2)}, \code{splines::ns(dose, 3)}, a
    matrix, or a factor's indicator columns handed over as numbers, with the
    form to write, a forest for each column:
    \code{forest(x1, basis = dose) + forest(x1, basis = age)}; indicator
    columns are handed over as the factor itself. \code{1 + dose} is refused
    for its constant column: write \code{basis = dose}. Each is refused drawn
    or held, at every place a basis is given, and a basis handed over as a
    value is told the form in words.

    \strong{Which kind it is.} The class of the basis decides whether the
    forest multiplies levels or numbers, the same way at every place a basis
    is given: \code{forest()} written as code or with a value,
    \code{$setForestBasis} and \code{predict}'s \code{bases}. A factor, ordered or not, a character
    vector and a logical vector are levels, with a coefficient for each: in
    the order of a factor's levels, in sorted order for a character vector,
    \code{FALSE} then \code{TRUE} for a logical vector. An integer or a
    double is numbers, whatever its values, and a numeric matrix is its
    columns. The values are never looked at to decide: a column of 0s and 1s
    is one column with one coefficient, and is two levels only when written
    \code{factor(z)} or as a logical vector. A matrix of characters or of
    logicals, and a factor matrix, is refused, one of a single column
    included, since a vector is levels and a matrix is numbers: hand over its
    column as a vector, \code{cm[, 1]}. An array of one dimension is its
    vector. A data frame and any other
    class are refused too. Handed over as a value, the refusal names the
    class; written as code, a class a model frame does not take, a data frame
    or a list, is refused in R's own words.

    The kind is fixed when the forest is created. A forest created with no
    basis cannot be given one, and a forest of levels keeps the same levels,
    in the same order, for as long as the sampler lives, so that coefficient
    \eqn{j}{j} multiplies level \eqn{j}{j}'s rows after any replacement. See
    \code{$setForestBasis} in \code{\linkS4class{dbartsSampler}} and the
    \code{bases} argument of \code{predict} in \code{\link{bartBT}} for what
    a replacement takes.

    A level that no row the fit keeps has gives no column and no message,
    written as code or handed over as a value: \code{factor(z, levels = 0:2)}
    of a \code{z} with no 2, or a factor of three levels under a
    \code{subset} that leaves two of them, is the two columns of the levels
    that remain. The count is made after the rows are cut, and fewer than two
    levels left is refused. A row of weight zero is a row the fit keeps, but
    a factor whose rows of positive weight all hold one level is refused at
    creation, as a numeric column constant over them is: that forest would be
    multiplied by a constant.

    A missing value is looked for on the rows the fit keeps, after
    \code{subset} and the \code{na.action}, as \code{lm} looks for one in its
    variables. On a kept row it is refused. On a row the fit drops it is not
    looked at, so a basis fits the same way written as code or handed over as
    a value. \code{NA} is not a level: a factor made with \code{addNA()} or
    \code{exclude = NULL} that has a kept row at \code{NA} is refused, and
    the remedy is to give that level a name, as in
    \code{levels(f)[is.na(levels(f))] <- "none"}. With no kept row at it the
    \code{NA} level is dropped like any other level no row has.

    Some forms a model formula would take are refused, each by name and with
    what to write instead: \code{*} between terms (write \code{I(dose * age)}
    for the product, or give \code{dose}, \code{age} and
    \code{I(dose * age)} a forest each for all three); a term multiplied or divided by a number (write
    \code{I(dose / 30)}); \code{-} between terms, other than \code{- 1};
    \code{^}, \code{/}, \code{\%in\%} and \code{|} between terms; \code{.};
    an \code{offset()}; \code{cbind()} (write its one column alone, or give
    each column a forest of its own); and a term that
    calls one of \code{normal}, \code{fixed}, \code{student}, \code{cauchy},
    \code{linear}, \code{cgm}, \code{dart}, \code{chisq},
    \code{chi}, \code{invchi}, \code{forest} or \code{varianceForest}, since
    a prior is not stated on a term of a basis.

    \strong{Names of the columns.} They are named as
    \code{coef(lm(y ~ 0 + <basis>))} names them: \code{dose};
    \code{factor(z)0}, \code{factor(z)1}; and, for a basis of several
    columns, which is read and named before it is refused and whose refusal
    quotes the names, \code{dose}, \code{age}, \code{poly(dose, 2)1},
    \code{poly(dose, 2)2} and \code{(Intercept)} for the column of ones. They
    name the basis's coefficients, in the order of its columns, and a forest's
    basis is held in \code{model.frame(sampler$data)} as the column
    \code{(basis.<label>)}. A forest's label,
    where its place in a \code{forests} list has no name, is the text of its
    basis, \code{"scale(age)"}, or \code{forest<i>} for a forest with no basis
    or with one given as a value; see \code{\link{dbarts}}. Wherever a method
    or an \code{extract} or \code{predict} takes a \code{forest}, a string is
    a forest's label (failing an exact match, the label that is the same code,
    so \code{"I(dose / 30)"} finds \code{I(dose/30)}), a number is its
    position as base R reads a list element by number, and \code{forest<i>} names position
    \emph{i}, though a per-forest margin of a fit is named by the forests'
    labels. A string is never a
    position: \code{"2"} is a forest labeled \code{"2"} or none. A string
    that is one forest's label and another position's name, or the same code
    as two labels, is refused. A refusal that names a forest names it by its
    label, as the fit's results do, at creation and at \code{$setForest}
    alike, and by position (\code{forest 2}) where it has no name and no
    basis text.

    \strong{Rows.} A basis has a value for every row of \code{data}, and is
    cut to the rows the fit keeps: \code{data} and \code{subset} are each
    evaluated once, for the fit, and the basis is given the same rows in the
    same order, less those the \code{na.action} drops. So with
    \code{data = d[sample(nrow(d)), ]} or \code{subset = sample(n, 100)} the
    basis has the rows the fit has. What \code{scale()}, \code{poly()},
    \code{ns()} and \code{bs()} compute across rows is computed on every row of
    \code{data}, as in \code{lm}, whatever \code{subset} keeps. Any other basis
    whose value in a row depends on the other rows, such as
    \code{I(age - mean(age))} or \code{factor(dose > median(dose))}, is an error,
    since \code{predict} would give new rows other values than the fitted rows
    had: add it to \code{data} as a column. To find such a basis, each is
    computed again on two parts of the rows; that finds most of them, not
    every one. A level of a factor that no kept row has gives no
    column. Refused are a missing value in a row the fit keeps, where
    \code{lm} would drop the row; a factor, a character column or a logical
    column with one level on the rows kept; and a numeric column that is zero
    on all of them.

    \strong{New rows.} \code{predict} builds the basis again from the new
    rows, as \code{predict} does for \code{lm}. Taken from the fitted rows
    are the center, scale and knots of \code{scale()}, \code{poly()},
    \code{ns()} and \code{bs()}, and the levels of a factor. A variable outside
    \code{data} that holds one number, \code{k} in \code{I(dose * k)}, keeps
    its value from the fit, and so do a table that a column looks up,
    \code{rate[g]}, and a function of your own, which is run on the new rows and
    what it returns is used, unless that is one value for each fitted row
    whatever rows it is given, which is an error. An option, and a variable that
    your function finds outside itself, are read when \code{predict} is
    called. Every column of \code{data} the basis
    names must be among the new rows, and so must a variable that is not a
    column of \code{data} and had a value for each fitted row. A factor's
    columns keep the order of the fit's levels, and a level the fit did not have is refused. A basis given
    as a value cannot be built again: give it at the new rows through
    \code{predict}'s \code{bases} argument.

    \strong{Where a name is found.} It depends on who wrote the code.

    In a call of \code{forest()} that you write, as in a \code{forests} list
    or for a forest built ahead of the fit, a name of a column of \code{data}
    is that column. Every other variable of yours that the code uses is
    copied when \code{forest()} is called. This is so whether or not a tilde
    is written in place: \code{forest(basis = ~ I(dose + age))} is
    \code{forest(basis = I(dose + age))}. A forest built in a loop therefore
    keeps what each call was given,
    \preformatted{
    fs <- list(forest())
    for (k in c(10, 30))
      fs[[length(fs) + 1]] <- forest(x1, basis = I(dose / k))
    }
    is one forest multiplied by \code{dose / 10} and one by \code{dose / 30},
    at the fit and at \code{predict}, whatever \code{k} holds later, and a
    saved forest carries its numbers with it. A variable that does not exist
    when \code{forest()} is called is not looked for later, and is refused.
    What R or an attached package supplies, a function such as \code{scale}
    or a constant such as \code{pi}, is not copied: a basis that names a
    column of \code{data} looks it up when the model is fitted. With no data
    frame, as with the matrix interface and
    \code{\link{dbartsSpec}}, there is no column to name and every variable is
    yours.

    One case needs care: a column of \code{data} hides a variable of yours
    with the same name, whether that variable holds a column, a set of names
    or a one-sided formula. Where the two could meet, hand the value over:
    \code{do.call(forest, list(basis = w))} for a column you hold,
    \code{list(basis = as.name(nm))} for a column of \code{data} by its name,
    \code{list(basis = f)} for a one-sided formula, and
    \code{list(vars = nms)} for predictors by name.

    A formula made elsewhere, held in a variable or handed over as above, is
    read in the same way and at the same moment, when \code{forest()} is
    called: a name of a column of \code{data} is that column, and every other
    variable the formula uses is copied, as it is then, from where the
    formula was made. What counts is when \code{forest()} is called, not when
    the formula was made. In
    \preformatted{
    fs <- list(forest())
    for (k in c(10, 30)) {
      f <- ~ I(dose / k)
      fs[[length(fs) + 1]] <- forest(x1, basis = f)
    }
    }
    each forest has its own \code{k}, because \code{forest()} is called
    inside the loop. Formulas made in a loop and given to \code{forest()}
    only after it all see the last \code{k}: a formula holds its environment
    and no value, as everywhere in R. A variable changed after
    \code{forest()} is called changes neither the fit nor a prediction. The
    formula itself is not touched: it is the formula you made, in its
    environment, and nothing is assigned there.

    A \code{forest()} term inside the formula of \code{\link{bart}} or
    \code{\link{dbarts}} is part of that formula and is read with it, as R
    reads a formula, with a tilde or without: in \code{data} and then where
    the formula was written, when the model is fitted and again by
    \code{predict}. Change a number such a term uses between the fit and
    the prediction and the prediction changes, with no message.

    An argument that \code{lapply()}, \code{Map()} or another function of
    base R writes for you, as in \code{lapply(columns, forest, vars = "x1")},
    is a value handed over, whatever the data's columns are called. A name
    or a call that such a function is handed and passes on, as in
    \code{Map(forest, nms, MoreArgs = list(basis = quote(dose)))}, is code,
    as it is through \code{do.call()}.

    Code or a single string passed on to \code{forest()} through the
    \code{\dots} of a function of your own is read where that function's
    caller wrote it: with \code{myForest <- function(...) forest(n.trees =
    50, ...)}, \code{myForest(basis = "w")} written in a function reads that
    function's \code{w}, as \code{myForest(basis = w)} does. A function that
    takes the basis as an argument of its own and calls
    \code{forest(basis = name)} hands over what the argument holds, read
    where it calls \code{forest()}, as is a string passed on through the
    \code{\dots} of a call that has returned.

    \strong{A value.} What is handed over as an object, through
    \code{do.call()} or in a call built by a program, is used as it is: a
    numeric vector or matrix is its columns, and a factor, a character vector
    or a logical vector is its levels, as written as code. Its column keeps
    the name it has. Its forest's label is \code{forest<i>}. It has one
    row for every row of \code{data} and is cut to the rows the fit keeps; a
    value already cut to those rows is refused by name. A level that no row
    the fit keeps has gives no column, whether \code{data}, \code{subset} or
    the \code{na.action} is what empties it. Beside a data object it has one
    row for each row the object was handed, before its \code{subset} and
    \code{na.action}. A value that the rows kept leave with one level, or one numeric column
    that is zero on all of them, is refused as the same basis written as code
    is.
    A single number is refused. A single string, written in place or held in
    a variable, names a column: \code{basis = "dose"} and
    \code{nm <- "dose"; forest(basis = nm)} are \code{basis = dose}, at
    every place a basis is given and in \code{predict}'s \code{bases}, which
    reads it from \code{newdata}; a character vector of one value per row
    stays a basis of its levels.

    \strong{Where a name is read.} A name is read from the data first and
    then where \code{forest()} was called, at every place a basis is given:
    a column of the data frame or list a formula fit is given; a column of
    the matrix the matrix interface is given; beside a
    \code{\link{dbartsData}} object, a column of the frame it keeps, or,
    where it keeps none (a sampler's data, \code{keep.data = FALSE}), a
    column it holds, its predictors and response, and a basis a sampler's
    data hold, named by the text it was written as:
    \code{forest(basis = factor(z))} beside the data of a sampler created
    with that basis reads the held columns, while \code{forest(basis = z)}
    there is refused, naming the written form. A name of the data such an
    object was built from that it does not hold is refused, naming the data
    object built with its frame. Beside a data object built from a formula
    with no data, a name is read where \code{forest()} was called, as beside
    that formula. Beside any data, a sampler's data
    included, a \code{forests} list states the forests in full: a forest
    declaring no basis has none, and no list gives one forest. A forest that
    keeps a held basis keeps the scale recorded for it when the sampler was
    first created, wherever it stands in the list (see \code{sd}); a basis
    given as a new value takes its scale from that value. After creation a
    basis is replaced by \code{$setForestBasis}, whose formula is read at
    once, a name first in the sampler's data and then where the formula was
    made. The sampler then predicts at new rows with the new basis, and the
    draws it had saved predict there no longer; see
    \code{\linkS4class{dbartsSampler}}.

    \strong{A hazard fit.} Under \code{family = "hazard"} a basis has one
    value per subject, cut by \code{subset} and the \code{na.action} and
    repeated over the subject's periods, as weights and offsets are; a
    vector of one value per person-period row is refused, naming the number
    of subjects.

    A lone forest carrying a \code{basis} is refused, the coefficients being
    what distinguish a forest from another. For varying coefficients declare
    an intercept forest plus one basis forest per covariate,
    \code{forests = list(forest(), forest(basis = z1), forest(basis = z2))},
    or use one forest with \code{linear()} leaves.
  }
  \item{n.trees, base, power}{
    This forest's tree count and tree-structure prior. Each one stated here
    governs this forest, and each one left out takes the default of the
    forest's kind, whatever the forest's place. A forest with a \code{basis}
    has 50 trees at \code{base = 0.25}, \code{power = 3} - shallower and
    fewer than a prognostic forest's, the modulating surface normally being
    the smoother of the two. The forest with no \code{basis} has the fitting
    function's: the \code{n.trees} of \code{\link{dbarts}} or \code{\link{bart}},
    and its \code{power} and \code{base}. The fitting function and the forest with no
    \code{basis} state one setting between them: \code{\link{bart}} refuses
    its own \code{n.trees}, \code{power} or \code{base} beside one stated
    here, the default's own value included, the two being the same setting,
    and a count written on a control beside one stated here is refused, since
    a control holds run settings only. Where every forest has a \code{basis} the fitting function's
    tree count and tree prior have no forest to belong to, and one that is
    stated is refused, the default's own value included: state it on a forest.
    The count at the fitting function's level is the model's and not the
    control's: a sampler's \code{control@n.trees} is a copy of it, the count of the
    forest with no \code{basis}, or of the first forest where every forest has
    a \code{basis}. Its \code{model@tree.prior} holds
    the first forest's.
  }
  \item{sd}{
    The size of what this forest contributes, in the response's units: the
    units of \eqn{y}{y} for a continuous response, and of the latent index
    under \code{"probit"}, \code{"logistic"} and the hazard families, where the link's own error
    has standard deviation 1 and \eqn{\pi/\sqrt{3}}{pi/sqrt(3)}. One number;
    a name on it is ignored. What it is the size of depends on what
    multiplies the forest. It is a number, not a prior: a function of your own
    named \code{normal}, \code{fixed}, \code{student} or \code{invchi} that
    you have defined is called there, as in \code{sd = normal(0.5)}, and
    where you have defined none the call is refused, those names meaning
    dbarts's priors only in \code{amplitude} (and in \code{leaf.prior} at the
    fitting function). The same holds for the other arguments that take a
    number.

    \strong{No basis.} The forest enters as \eqn{a\,f(x)}{a f(x)}, and
    \code{sd} is the size of \eqn{a\,f(x)}{a f(x)}.

    \strong{A factor} (a factor, a character vector or a logical vector, of
    two levels). The forest enters with one coefficient for each level, and
    \code{sd} is the size of the difference between the two: the treatment
    effect where the levels are control and treated.

    \strong{A number} \eqn{w}{w}. A column that is an ordinary covariate
    should be centered: \code{basis = scale(w)}, or
    \code{basis = I(w - c)} for a reference value \eqn{c}{c}. The other
    forests describe the response where \eqn{w}{w} is 0, and a column that
    never comes near 0, an age or a year, makes them an extrapolation and the
    fit poor, with nothing in the chain to show it. A dose or an exposure,
    where 0 means none, is left as it is. The forest enters as
    \eqn{w\,(a\,f(x))}{w (a f(x))}, and \code{sd} is the size of
    \eqn{a\,f(x)}{a f(x)}, the change in the response for one unit of
    \eqn{w}{w}; the term at an observation has size \eqn{|w|}{|w|}
    \code{sd}. The column is used as given: it is never centered and never
    divided, so a stated \code{sd} is per unit of \eqn{w}{w}, and the same
    \code{sd} with \eqn{w}{w} in grams and in milligrams states two priors a
    thousand times apart.

    Where the coefficient is held, by \code{amplitude = fixed()} or on a forest
    with no basis that states no prior, it is 1, what it multiplies is the
    basis, and "size" is the prior standard deviation, exactly. Where it is
    drawn it is a multiplier whose prior median size is 1 (on a factor, the
    difference between two levels' coefficients, a level's own being 0.71): the
    forest's size is the coefficient times \code{sd}, uncertain, and a
    coefficient of size 1 means the size stated.

    Not stated, \code{sd} for a forest with no basis is the size the fitting
    function's leaf prior gives the one forest of a fit, beside whatever other
    forests the model has: by default a quarter of the response's range under a
    continuous response and, under \code{"probit"} and \code{"logistic"}, the
    size \code{k} gives, \code{k} being drawn under \code{chi(1.5, 2)}.
    It is \eqn{\mathrm{sd}(y)}{sd(y)}, or one unit of the link's error under
    \code{"probit"} and \code{"logistic"}, for a factor; and for a number
    that same size for one standard deviation of the column,
    \eqn{\mathrm{sd}(y) / \mathrm{sd}(w)}{sd(y) / sd(w)} per unit, held or
    drawn. None of these depends on how many forests the model has, save that
    two or more forests with no basis share the leaf prior's total (see
    \sQuote{Details}). A default
    fit is then the same fit whatever units \eqn{w}{w} is in.
    \eqn{\mathrm{sd}(y)}{sd(y)} and \eqn{\mathrm{sd}(w)}{sd(w)} are taken
    once, over the observations in the likelihood when the sampler is created
    (those \code{subset} and the missing-value handling keep, with a positive
    weight, and not masked out), and kept: replacing the column, the weights
    or the mask later does not move the prior, unless the column is replaced
    with \code{$setForestBasis(updateBasisScale = TRUE)}, and a copy, a saved
    and reloaded sampler and a sampler made again from its own control, model
    and data keep it. Where those observations hold fewer than two distinct
    values of the response, both are taken over every observation, under one
    warning (two by the route of \code{\link{dbartsSpec}} and \code{new()},
    see its \code{active}). \code{"probit"} and \code{"logistic"} read no
    \eqn{\mathrm{sd}(y)}{sd(y)}, and where fewer than two observations are
    in, \eqn{\mathrm{sd}(w)}{sd(w)} is taken over every one, under one
    warning; two or more that hold one value of \eqn{w}{w} are refused. \eqn{\mathrm{sd}(y)}{sd(y)} is of the response net of its
    offset; on a gaussian response that does not vary over those observations
    it is a quarter of the window of width one the response is then scaled
    by. \eqn{\mathrm{sd}(w)}{sd(w)} is kept with the data, in its
    \code{basis.scale} slot (see \code{\link{dbartsData}}), and
    \code{$getLeafPrior(f)$basis.scale} reports it. A caller who replaces a
    column during burn-in and wants the default of the new one replaces it
    with \code{$setForestBasis(f, w.new, updateBasisScale = TRUE)}, which takes
    \eqn{\mathrm{sd}(w)}{sd(w)} again over the observations in the
    likelihood then (see \code{\linkS4class{dbartsSampler}}). At creation a
    column constant over those observations is refused. A later swap to one
    is taken and, with \code{updateBasisScale = TRUE}, keeps the scale it had.

    A treatment belongs in a factor or a logical vector, where \code{sd} is
    the treatment effect. Written as a 0/1 number it is scaled as any number:
    \eqn{\mathrm{sd}(z)}{sd(z)} is 0.5, 0.4 and 0.22 at 50, 20 and 5 percent
    treated, so the default effect is 2, 2.5 and 4.6 times the one
    \code{factor(z)} gets; \code{sd = sd(y)} on the number states the
    factor's. The same holds for a coding written as a number and held,
    \code{basis = z - 0.5} with \code{amplitude = fixed()}.

    A held coefficient cannot adapt to an \code{sd} that is too small. At the
    default it is sized for a slope of about one \eqn{\mathrm{sd}(y)}{sd(y)}
    per \eqn{\mathrm{sd}(w)}{sd(w)}; where the effect may be larger, under
    \code{"probit"} and \code{"logistic"} above all, state \code{sd} or let
    the coefficient be drawn.

    A default is not a stated number: \code{$getLeafPrior(f)$sd} reports the
    number of the response's units it comes to, a numeric forest's named by
    its column, and \code{$getLeafPrior(f)$sd.stated} is \code{FALSE}. A
    stated number is kept as written and divided by the unit once, at each
    creation. A control or a \code{forests} list taken to other data states
    the same numbers in that data's units, and the sampler made from it
    derives its own. It is one number, positive and finite. A vector of any
    other length and anything that is not a number are refused. The one
    forest of a model of one forest takes it as the fitting function's
    \code{leaf.prior = normal(sd = )}, in the same units, and stating the size
    at both places is refused.

    A live sampler restates it through \code{$setForest(forest, sd = )}, as
    it does \code{power}, \code{base} and the move settings; it states it
    from then on, unless it is the number in force, which changes nothing,
    and leaves the recorded
    \eqn{\mathrm{sd}(w)}{sd(w)}. \code{$getLeafPrior(f)$leaf.prior} returns
    the statement, \code{forest(sd = )} where one was stated and
    \code{forest()} where none was, and \code{forest()} written back leaves
    its forest as it is (see \code{\link{dbartsSampler}}). A forest's kind is
    fixed at creation: \code{$setForestBasis} refuses to give a basis to a
    forest created without one, and moves no forest's prior.

    \code{print} of a fit and \code{show} of a sampler give a short block of
    one line for each forest of a model of several: its label, what it
    multiplies, for a numeric column the mean and sd it has over the
    observations in the likelihood as they stand, and the sd the forest
    resolved to. For a numeric column that is its sd per sd of the column as
    it now stands, named by the forest's label, the size of the forest's term
    over one sd of the column in the response's units: for a default it is
    \eqn{\mathrm{sd}(y)}{sd(y)} (the link's error sd under \code{"probit"},
    \code{"logistic"} and the hazard families) wherever the column, and the observations it is read
    over, are those the default was taken from, and for a stated \code{sd} it
    is that \code{sd} times the column's sd. Where a swap left the column
    constant it is the \code{sd} per unit. For a factor it is the sd between the two levels. The sd per unit
    of a numeric column, which is what \code{forest(sd = )} states, is in the
    full block and in the reader. The last line of the short block says where
    each forest's prior is to be had in full: \code{summary()} of a fit,
    which prints the full block, or \code{$getLeafPrior()} of a sampler,
    which returns it. The
    \code{summary} of a fit and the creation of a sampler with
    \code{verbose = TRUE} give the full block. Its header gives the unit the
    sds are in: \eqn{\mathrm{sd}(y)}{sd(y)}, as taken above, or the link's
    error sd. A numeric line gives the sd per unit and per sd of the column
    and adds the column's range; every line adds whether the sd was stated or
    is the default, and whether the coefficient is held. A default whose
    column has another sd over the observations now in the likelihood than
    the one it was taken from (the column replaced, the weights or the active
    rows changed, or, under \code{"gaussian"}, every observation read because
    those in the likelihood held fewer than two values of the response) says
    so. A fit that kept no per-forest fits at its training rows (one of
    \code{keepFits}, \code{keepTrainingFits} and \code{keepForestFits} was
    \code{FALSE}) keeps its labels, tree counts
    and unit, and in place of each basis the few numbers the block reads (a
    numeric column's mean, sd, range and whether it is constant over the rows
    in the likelihood, a factor's levels), so it gives the same block.
    Two things to look for. The mean of a numeric column, in either block, and
    its range, in the full one: a mean far from 0 is a column that never comes
    near 0, an age or a year, and should be centered, unless 0 means none, as
    for a dose; and one wild value shows in the range, and moves the mean and
    sd. And the figure per sd of the column, in either block, the size of the
    forest's term over one sd of the column (\code{sd} times the column's
    sd): for a default it is \eqn{\mathrm{sd}(y)}{sd(y)} on every numeric line
    whose column, and the observations it is read over, are those the default
    was taken from, so a line that differs has had its column or its
    observations changed, and for a stated \code{sd} it is where a number in
    the wrong units shows. Nothing in the fit warns of either.
  }
  \item{interactions, blocks}{
    Optional \code{\link{interactions}} and \code{\link{blocks}} constraints on
    this forest. The arguments of the same names on \code{\link{dbarts}} are
    those of the forest with no \code{basis}, wherever it stands, so one
    stated there and on that forest is refused as one constraint given
    twice. A forest with a \code{basis} states its own here, and where every
    forest has one those arguments of the fitting function are refused.
    Holding the two forests to different structures is the
    calibrated-additivity idiom - an additive or low-order modulating forest
    beside a free prognostic one. A \code{blocks} partition covers the columns
    the forest may split on, i.e. the \code{vars} subset when one is given,
    and the forest's own tree count.
  }
  \item{amplitude}{
    The prior on this forest's coefficient: the one a forest with no
    \code{basis} carries, or one for each level of its \code{basis}. Left out,
    it is drawn each sweep under a normal prior on a forest with a
    \code{basis}, and a forest with none is held at 1, its size the
    \code{sd} it states or its leaf prior's. \code{normal()} draws it under a
    normal prior, on a forest with no basis too, and takes no \code{k} or
    \code{sd} of its own. \code{student(df)} draws it under a Student-t
    prior with \code{df} degrees of freedom, finite and at least 1;
    \code{student()} is \code{student(1)}, the half-Cauchy. On every kind a
    drawn coefficient's prior median size is 1, under \code{normal()} and
    \code{student(df)}, so only the tails move (on a factor it is the
    difference between two levels' coefficients that has median size 1, a
    level's own having 0.71): a coefficient ten times its
    median size has prior probability 0.06 under \code{student(1)}, 0.005 under
    \code{student(3)} and about \eqn{10^{-11}}{1e-11} under the normal. That
    tail lets the coefficient follow a multiplier whose scale is far from what
    the \code{sd} states, at the cost of slower mixing along the ridge the
    coefficient shares with the forest's leaves. At one \code{sd}, a drawn
    normal's contribution has about 1.48 times the standard deviation of a
    \code{fixed()} forest's, since the coefficient and the trees are both
    random, and thinner tails than \code{student(df)}'s. With no basis
    \code{sd} is the size of the trees or, where none is stated, the size the
    fitting function's leaf prior gives, its prior median where \code{k} has a \code{chi()} prior or the \code{sd} an
    \code{invchi()} prior, and refused where that prior or \code{k} is flat and
    gives no size. Bayesian causal forests'
    prognostic prior is written \code{amplitude = student(1), sd = 2 * sd(y)},
    with \code{sd = 1} under \code{"probit"} and \code{sd = pi / sqrt(3)} under
    \code{"logistic"}.
    The draw is exact: under \code{student(df)} a normal coefficient given a
    variance drawn from its inverse-gamma conditional, under \code{normal()}
    a normal coefficient alone. A forest on a factor, a character or a logical
    vector has two coefficients, and under \code{student(df)} they share one
    scale, one variance drawn for the pair, so that their difference is itself
    a Student-t with the median size of the normal's. \code{fixed()} holds it
    at 1 until \code{$setForest(f, amplitude = )} changes it; a held
    coefficient is 1, or 0 at a factor's first level and 1 at its second, and
    what it multiplies is the basis, so a forest with no
    \code{basis} enters at 1, a forest on a numeric column at the column as
    given, and a forest on a factor, a character or a logical vector of two
    levels at 0 for the first level and 1 for the second. The forest is then held out of the first level and enters at full
    size for the second, so it is the second level's difference from the
    first. Another coding is another basis, and another size is \code{sd},
    which a held coefficient makes exact: the forest's contribution then has
    prior standard deviation \code{sd}. A held forest with no basis that states
    no \code{sd} takes the leaf prior \code{\link{bart}} gives the one forest of
    an ordinary fit, so \code{fixed()} restates what such a forest has with no
    prior stated. A numeric column held enters as given, its forest at
    full size wherever the column is 1: \code{basis = z - 0.5} held is the
    forest times -0.5 and 0.5. A held coefficient cannot adapt to an
    \code{sd} that is too small; where the effect may be larger, state
    \code{sd} or let the coefficient be drawn. \code{fixed} alone is taken as
    \code{fixed()}, \code{normal} alone as \code{normal()} and \code{student}
    alone as \code{student()}; no other value is, a response family among them.
    Outside the argument that takes them the constructors are
    \code{dbartsPriors$fixed()}, \code{dbartsPriors$normal()} and
    \code{dbartsPriors$student()}. The prior is stated for a forest of a model
    of several, at creation; a model of one forest has no coefficient to give
    a prior, so there \code{fixed()} restates the default and \code{normal()}
    and \code{student()} are refused, its size being drawn through the fitting function's leaf prior,
    as \code{leaf.prior = normal(k = chi(1.5, 2))} or
    \code{normal(sd = invchi(1.5, s))}.
    \code{$getLeafPrior(f)$amplitude} reads it back, and a live sampler
    changes it through \code{$setForest(f, amplitude = )}, between held and
    drawn and between \code{normal()} and \code{student(df)} (see
    \code{\linkS4class{dbartsSampler}}).
  }
  \item{proposal.probs, n.perturb.cuts, treeShift}{
    This forest's tree moves - its proposal mixture, perturb window and
    level-shifting step - as \code{\link{dbartsControl}} describes each. Each
    one stated here governs this forest and each one left out takes the
    control's: \code{$setControl} changes a forest's setting only where the
    forest states none, and one stated here is changed by
    \code{$setForest(forest, proposal.probs = )} and its siblings, not by
    \code{$setControl}, which refuses a mixture, window or \code{treeShift} no
    forest would take. Creation refuses it too: a \code{dbartsControl} that
    states one where every forest that takes it states its own is refused,
    whatever its value, the default's included, as nothing would read it.
    A stated \code{proposal.probs} is a whole mixture, filled against the
    package defaults as \code{dbartsControl()}'s is and not edits to the
    control's, so an omitted \code{birth} is 0.5. A forest frozen by its own
    mixture is still grown by \code{n.grow.sweeps} and replaced by
    \code{warm.start}, as under the control's, and \code{treeShift} acts on
    the constant leaves of two or more trees, as the control's does.
    \code{n =} and \code{p =} each abbreviate more than one argument, so
    write \code{n.trees} and \code{power} in full.
  }
}
\details{
  With two forests, the second carrying a two-level factor basis, this is the
  shape of the Bayesian causal forest
  \eqn{y = a\,\mu(x) + b_z\,\tau(x) + \epsilon}{y = a mu(x) + b_z tau(x) +
  eps}: a prognostic forest \eqn{\mu}{mu} over every predictor, a modulating
  forest \eqn{\tau}{tau} over the columns \code{vars} allows, and the
  amplitudes \eqn{(a, b_0, b_1)}{(a, b0, b1)} joining them, read back with
  \code{$getForestAmplitudes}; \eqn{a}{a} is 1 unless the prognostic forest
  states \code{amplitude = student(1)}, as Bayesian causal forests' prior does, or
  \code{normal()}. Gaussian, \code{"probit"} and \code{"logistic"}
  responses; under a latent family the combination is the index rather than
  the mean, on the link's own fixed scale, and \code{"aft"}, \code{"ordinal"}
  and \code{"nbinom"} are refused at creation naming what each is missing.

  What the defaults put on the combined location, since under a latent family
  that location IS the index and no drawn \eqn{\sigma}{sigma} stands between it
  and the fitted probabilities. At two forests of the shipped shape - one
  carrying no basis - a probit model's prior puts
  \eqn{P(p < 0.01 \mathrm{~or~} p > 0.99)}{P(p < 0.01 or p > 0.99)} at 0.29,
  the forest with no basis alone having the shipped single-forest binary
  default's own 0.238. A forest's default does not depend on how many forests
  the model has, so each forest added widens the prior on the combined
  location. When every forest carries
  a factor the induced prior standard deviation of the index is
  \eqn{1.049\sqrt{K}}{1.049 sqrt(K)} latent units, 1.484 at
  \eqn{K = 2}{K = 2}, which is 0.989 of the classic \eqn{k = 2}{k = 2} binary
  leaf-scale budget; a numeric column at its default contributes 1.484 for
  each standard deviation of the column the row is from 0. When one forest
  carries none, its prior is the fitting function's leaf prior, whose
  \code{k} is drawn and has no variance to enter that budget with, and the
  others contribute
  \eqn{1.049\sqrt{K - 1}}{1.049 sqrt(K - 1)}, 0.699 of the budget at
  \eqn{K = 2}{K = 2}. Where many forests share one index, state their
  \code{sd}. Read the values in force off
  \code{$getLeafPrior(f)}'s \code{sd} entry, in the response's units.

  \strong{Forests with no basis.} One beside any other forests takes the
  fitting function's leaf prior as its one forest does, whole: its \code{k},
  a \code{chi()} prior on \code{k} or \code{normal(sd = )}, held at 1 and with
  \code{$getLeafPrior(f)} and \code{$getK(f)} reading as one forest's, so the
  forest is what \code{\link{bart}} would fit, the other forests added. It
  leaves that prior by stating \code{sd}, held at it, or
  \code{amplitude = normal()} or \code{student()}, drawn. A model may hold any number, as
  \code{y ~ forest(x1) + forest(x2) + forest(x3)} or a \code{forests} list. Two or more
  of them that state no \code{sd} and no \code{amplitude = normal()} or \code{student()} share
  one prior total, the size the fitting function gives its one forest: its
  \code{k} or \code{leaf.prior}, \code{k = 2} by default under a continuous
  response and \code{k} drawn under \code{chi(1.5, 2)} under
  \code{"probit"} and \code{"logistic"}. Each of the \eqn{K}{K} forests
  that share is held at 1 and takes an equal part, \eqn{1/K}{1/K}, of the
  total's variance whatever its number of trees, so the sum has the one
  forest's prior at every point and each forest 0.71 of its sd at two, 0.58
  at three; a drawn \code{k} is one \code{k} for the group, and a named
  \code{leaf.prior = normal(sd = )} is the total's size. The model is the
  one forest with its trees in \code{\link{blocks}}, a block for each
  forest. The forests with no basis split the fitting function's
  \code{n.trees} as \code{blocks()} splits a forest's trees, the first
  ones taking one more: 38 and 37 of 75. A forest stating \code{n.trees}
  keeps its own, outside the split, and its count says how finely it divides
  its part, not how large the part is. The fitting function's
  \code{n.trees}, \code{power} and \code{base} reach each such forest that
  states none, and are refused only where every one states its own; its
  \code{interactions} and \code{blocks}, a constraint on one forest, are
  refused and stated on the forest they constrain. A forest that states
  \code{sd} has that size and leaves the share, its coefficient held unless
  it states \code{amplitude = normal()} or \code{student()}.
  \code{amplitude = fixed()} on a forest that shares is taken and changes
  nothing; \code{normal()} and \code{student()} are refused there, since such a forest has no
  coefficient of its own. \code{$getLeafPrior(f)} on it gives the fitting
  function's leaf prior as \code{leaf.prior}, its part in force as
  \code{sd} (\code{NA} where \code{k} is drawn) and \code{prior.sd.of}
  \code{"forest, shared"}, and \code{$getK(f)} the group's \code{k}.
  The part of a group is set once, at creation. A forest of a group leaves
  it by \code{$setForest(forest, sd = )}, at that size with its \code{k}
  pinned at 1, and the forests still sharing keep their parts and sizes;
  nothing puts it back but a new sampler. A total stated later, by
  \code{$setLeafPrior(leaf.prior)} or \code{$setModel}, reaches the forests
  still sharing, each at its creation part, so their sizes no longer add up
  to it. One forest alone leaves the leaf prior by
  \code{$setForest(forest, sd = )} as by stating \code{sd} at creation, its
  \code{k} then pinned at 1. Printed, a line after the forests' own gives
  each forest's tree count and their total, and another which forests share,
  or which one is left of a group.

  The leaf scales of a forest with a basis and of one stating \code{sd} come
  from the model's own calibration map rather than from the leaf prior, so a
  \code{k} hyperprior, a non-default \code{k} and a named leaf-prior
  \code{sd} are refused where every forest with no basis states its size, as
  \code{forest(x1 + x2, sd = 2)}, in the response's units as
  \code{normal(sd = )} is, and a linear leaf prior
  wherever a second forest is declared. In a model of several forests this \code{sd}
  states one forest's share of the combined location's prior, per unit of a
  numeric basis, where \code{normal(sd = )} states a single forest's whole
  spread. Every value here is validated at fit time, and
  anything today's engine cannot honor is refused there by name rather than
  dropped.

  In a \code{\link{bart}} or \code{\link{dbarts}} formula each
  \code{forest()} term is one forest of the model, without a separate
  \code{forests =} list:
  \code{y ~ forest(x1 + x2) + forest(x1 + x2, basis = z)}. A term stands at
  the top of the formula's right-hand side, joined to the others by \code{+};
  a \code{forest()} crossed with another term, as \code{z:forest(x1 + x2)} or
  \code{z * forest(x1 + x2)}, is refused with the \code{forest()} to write in
  its place. The first forest with no \code{basis} is the model's first, wherever it
  is written; a forest's default tree
  count and tree prior go by whether it has a \code{basis} and not by where
  it is written. A forest with no \code{basis} may be left as plain
  terms, \code{y ~ x1 + x2 + forest(x1 + x2, basis = z)}, which is the same
  model, but a formula's plain predictor terms beside a \code{forest()} with
  no \code{basis} are refused, as two readings of one model.
  Alone, \code{y ~ forest(x1 + x2)} is the single-forest fit
  \code{y ~ x1 + x2}, in every family that takes a formula. The other forests
  keep the order they are written in. \code{forest()} may also be written
  there as \code{dbartsForests$forest()}. A term's predictors and its basis
  are read as code; every other argument is evaluated where the formula was
  written. The same basis written in a formula's term and in a \code{forests}
  list is the same columns on the same rows, and so the same model.
}
\value{
  A \code{dbartsForest} specification object, resolved when a sampler is built.
}
\seealso{
  \code{\link{dbartsForests}},
  \code{\link{dbarts}}, \code{\link{bart}}, \code{\link{dbartsSpec}},
  \code{\link{interactions}}, \code{\link{blocks}}

  \code{\link{bart}}'s \sQuote{Formula Terms} section is the full term
  grammar - the forests of a formula, a forest's predictors, and the refusal
  list - of which the \sQuote{Details} paragraph above is the
  constructor-side summary.
}
\examples{
set.seed(0)
n <- 100L
x <- matrix(runif(n * 3), n, 3, dimnames = list(NULL, c("x1", "x2", "x3")))
z <- rbinom(n, 1L, 0.5)
y <- 2 * x[, 1] + z * (1 + 2 * x[, 3]) + rnorm(n, 0, 0.2)

sampler <- dbarts(x, y,
                  forests = list(forest(),
                                 forest(x1 + x3, basis = factor(z),
                                        n.trees = 25L, sd = 1.5)),
                  control = dbartsControl(n.chains = 1L,
                                          n.samples = 20L, n.burn = 20L),
                  n.trees = 25L)
samples <- sampler$run(20L, 20L)
amplitudes <- sampler$getForestAmplitudes()

# the induced prior sd of the combined location, read off the sampler rather
# than recomputed from the call: forest 2 is the one carrying a basis
calibration <- sampler$getLeafPrior(2L)
basis <- model.matrix(~ 0 + model.frame(sampler$data)[["(basis.factor(z))"]])
# its coefficients' prior variance is 1/2 over 0.674^2
indexSd <- sqrt((calibration$k.scale / 0.674)^2 * 0.5 * rowSums(basis^2))

# the same model written in a formula, the first forest written out; a basis
# is a column of the sampler's data, named by its forest's label
d <- data.frame(y = y, x1 = x[, 1], x2 = x[, 2], x3 = x[, 3], z = z,
                w = 50 + 10 * rnorm(n))
written <- dbarts(y ~ forest(x1 + x2 + x3) +
                    forest(x1 + x3, basis = factor(z), n.trees = 25L, sd = 1.5),
                  d, control = dbartsControl(n.chains = 1L), n.trees = 25L)
names(model.frame(written$data))

# a standardized multiplier: predict centers and scales the new rows by the
# training rows' mean and sd of w
fit <- bart(y ~ forest(x1 + x3) +
              forest(x1 + x3, basis = scale(w), n.trees = 10L),
            d, n.trees = 10L, n.samples = 10L, n.burn = 10L,
            n.chains = 1L, n.threads = 1L, keepTrees = TRUE)
predict(fit, d[1:3, ])

# forests built in a loop: each keeps the number its own call was given
forest <- dbartsForests$forest
forests <- list(forest())
for (k in c(25, 100))
  forests[[length(forests) + 1L]] <- forest(x1, basis = I(w / k))
looped <- dbarts(y ~ x1 + x3, d, forests = forests,
                 control = dbartsControl(n.chains = 1L), n.trees = 10L)
loopedFrame <- model.frame(looped$data)
vapply(loopedFrame[startsWith(names(loopedFrame), "(basis.")],
       function(basis) basis[1L], 0) * c(25, 100)

# two columns are a forest each, with a coefficient each; I() holds arithmetic
perColumn <- dbarts(y ~ forest(x1 + x3) + forest(x1, basis = z) +
                      forest(x1, basis = I(w / 50)),
                    d, control = dbartsControl(n.chains = 1L), n.trees = 10L)
names(model.frame(perColumn$data))
}
\keyword{models}
