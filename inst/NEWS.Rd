\name{NEWS}
\title{dbarts News}
\encoding{UTF-8}
\section{CHANGES IN VERSION 1.0-0}{
  \subsection{UPGRADING}{
    What can stop code written for 0.9-34 from running, and what to do
    about it. Changes that alter results are under USER-VISIBLE CHANGES.
    \itemize{
      \item R 4.2.0 or newer is required (0.9-34 needed 3.1.0), as is a
            compiler supporting C++20.
      \item \code{bart} is now the formula-first interface that 0.9-34
            called \code{bart2}, with its argument names and defaults (75
            trees, four chains, 500 draws after 500 burn-in). 0.9-34's
            \code{bart}, with BayesTree's argument names and defaults
            (200 trees, one chain, factors expanded to indicator columns,
            incomplete rows dropped), is now \code{\link{bartBT}}; it
            returns an ordinary \code{"bart"} fit. For this release a
            \code{bart} call that uses a name only \code{bartBT} has
            (\code{x.train}, \code{ntree}, \code{ndpost}, and so on) is
            forwarded to \code{bartBT} with a warning. A call that uses no
            such name, such as \code{bart(x, y, x.test)}, runs under the new
            \code{bart}'s defaults and prints a one-time message; rename it
            to \code{bartBT} to keep 0.9-34's defaults. A fourth or later
            positional argument to \code{bart} is an error, since 0.9-34
            read it as \code{sigest}.
      \item \code{bart} defaults to \code{combineChains = TRUE}, where
            \code{bart2} defaulted to \code{FALSE}, so the draws of a
            multi-chain fit come back with the chains merged. Pass
            \code{combineChains = FALSE} for the previous shape. The
            \code{bart2} alias keeps the default \code{FALSE}.
      \item \code{pdbart} and \code{pd2bart} fit through \code{bart}, with
            its names and defaults (75 trees, four chains merged, so
            \code{fd} has 2000 rows by default; a factor is one predictor).
            Their data arguments are \code{formula} and \code{data};
            positional calls are unchanged. A BayesTree name
            (\code{ntree}, \code{keepevery}, \code{x.train}, ...) is
            translated with a warning until 1.1-0, and an argument neither
            takes is an error where it was ignored. The 0.9-34 model is
            \code{pdbart(bartBT(x, y, keeptrees = TRUE))}, its results still
            subject to the changes below. In a formula fit \code{xind}
            names variables of the data, where it named model-matrix
            columns. Multinomial and ordinal fits are refused, pointing at
            \code{predict}.
      \item Every name and argument kept reachable for one release past its
            removal or rename (a tombstone) warns once per session, names
            its successor, and is removed in dbarts 1.1-0; the list is on
            \code{\link{dbarts-deprecated}}. \code{bart2} forwards to
            \code{bart}. \code{rbart_vi} and its methods
            (\code{predict.rbart}, \code{extract.rbart},
            \code{fitted.rbart}, \code{residuals.rbart}, \code{plot.rbart},
            \code{print.rbart}) are deprecated; see the next item. On
            \code{dbarts}, \code{tree.prior} becomes \code{power},
            \code{base} and \code{split.probs}, as on \code{bart};
            \code{tree.prior = cgm(power, base, split.probs)}, or a tree
            prior saved by 0.9-34, is still accepted with a warning, once
            a session, and its value used, and is refused from 1.1-0. On
            \code{bart}, \code{sigdf} and \code{sigquant} become
            \code{family = gaussian(sigma = chisq(df, quant))}; on
            \code{bart}, \code{dbarts} and \code{xbart},
            \code{resid.prior} becomes \code{family = gaussian(sigma = )};
            on \code{bart} and \code{dbarts}, \code{proposal.probs} becomes
            \code{control = dbartsControl(proposal.probs = )}. On
            \code{dbartsControl}, \code{n.trees} moves to \code{dbarts},
            \code{dbartsSpec} and \code{forest}, and \code{n.cuts} and
            \code{useQuantiles} to \code{dbarts} and \code{dbartsData}.
            \code{rngSeed} (\code{bart}, \code{dbartsControl}) is now
            \code{seed}, \code{sigma} (\code{dbarts}, \code{xbart}) is now
            \code{sigest}, \code{node.prior} (\code{dbarts}) is now
            \code{leaf.prior}, and \code{chi()}'s \code{degreesOfFreedom} is
            now \code{df}. On the sampler,
            \code{$sampleNodeParametersFromPrior} is now
            \code{$sampleLeafParametersFromPrior}, \code{$startThreads} does
            nothing, a thread count passed to \code{$run} is ignored (use
            \code{$setControl}), and a logical \code{updateCutPoints} given
            to \code{$setPredictor} is read as \code{"position"} or
            \code{"none"}. \code{NULL}
            rather than \code{NA} now means \dQuote{not given}; where
            0.9-34's default was \code{NA}, an explicit \code{NA} is still
            read as \code{NULL} with a warning.
      \item An \code{n.cuts} with more values than there are predictor
            columns is an error; 0.9-34 dropped the extra values silently.
      \item A package that forwards arguments to dbarts by filtering them
            against \code{formals(dbartsControl)} will now silently drop
            \code{rngSeed} and fit unseeded; accept \code{seed} instead.
      \item A call giving both \code{rngSeed} and \code{seed} to
            \code{bart}, \code{bart2} or \code{dbartsControl} is an error;
            0.9-34's \code{bart2} used \code{seed}. An \code{NA} for either
            name reads as no seed, as it did there, so
            \code{bart(rngSeed = 3, seed = NA)} runs with seed 3, with a
            warning for each name; \code{dbartsControl} reads only an
            \code{rngSeed = NA} so.
      \item \code{rbart_vi} still runs for this release, with the fixes
            listed under BUG FIXES, but multilevel models belong to
            \code{stan4bart::stan4bart}, which fits the same random
            intercepts and slopes, and more, through an lmer-style formula.
            Its prior on the group spread differs, so results move. A
            binary \code{rbart_vi} fit now refuses weights other than 0 and
            1, and takes 1.0-0's defaults for \code{k} and the tree moves.
      \item Removed without replacement: \code{dbartsControl}'s
            \code{rngKind} and \code{rngNormalKind} (every chain now runs
            its own generator), and the \code{configure} options
            \code{--enable-match-bayes-tree},
            \code{--enable-thread-safe-unload} and \code{--with-xint-size},
            which stop the build naming the removal.
      \item Sampler states saved by 0.9-34, including those inside saved
            fits, cannot be restored, so such a fit cannot \code{predict}
            on new rows or give its trees, and says so; refit it. A
            sampler saved by 0.9-34 (or a fit's \code{$fit}) refuses every
            method call, each saying to refit; \code{print} of such a fit shows its
            call and says the same as a note; \code{fitted}, \code{residuals}, \code{summary} and
            \code{extract} of the saved draws still work. A
            \code{dbartsData} or \code{dbartsControl} object saved by
            0.9-34 is refused, at \code{bart}, \code{dbarts}, \code{xbart},
            \code{bartBT}, \code{dbartsData}, \code{dbartsSpec},
            \code{$setData}, \code{$setControl}, \code{model.frame} and
            \code{print}, with a message to rebuild it from the original
            formula and data (\code{\link{dbartsData}},
            \code{\link{dbartsControl}}).
      \item A data object made by \code{dbartsData()} from a formula and a
            data frame keeps the frame and the positions of the rows it
            keeps; its \code{x}, \code{y}, \code{weights} and
            \code{offset} slots, which held the model matrix and the
            response in 0.9-34, no longer hold them:
            \code{model.frame(object)} returns the model's variables,
            factors as factors, and \code{nobs(object)} counts the rows with
            a positive weight.
            A forest given to \code{dbarts()} or \code{dbartsSpec()}
            beside a data object finds its basis in the frame.
            \code{keep.data = FALSE} keeps the matrix and the response in
            the object instead, as before, and so does a build whose
            formula, weights or offset draw random numbers.
            A sampler's data hold the model frame, which its setters
            write; its \code{x}, \code{y}, \code{weights} and
            \code{offset} slots no longer hold the matrix and the
            response: \code{model.frame(sampler$data)} returns them.
      \item Writing a sampler's \code{data} field
            (\code{sampler$data <- newData}) is an error naming
            \code{$setData}: in 0.9-34 the write changed only the R-side
            copy, which the running sampler ignored and a copy then failed
            on. Call \code{sampler$setData(newData)}.
      \item Weights. A \code{probit} fit refuses case weights: 0.9-34 fit a
            weighted probit, which was incorrect. Weights that are all 1
            are ignored, and weights of 0 and 1 mark which rows enter the
            likelihood; count weights belong on
            \code{family = "logistic"}. On the \code{x}/\code{y} interface
            a \code{weights} vector of the wrong length is an error rather
            than recycled, and negative or non-finite weights are refused
            everywhere. A weight of 0 draws no warning.
      \item Posterior predictive draws follow the case weights on gaussian
            and Student-t fits, and on an \code{aft} fit given
            \code{predict(weights =)}, which takes no case weights at fit
            time: a row's noise sd is sigma over the square root of its
            weight. 0.9-34 applied the weights to a test sample and to
            \code{predict(weights =)}, and used sigma at every training
            row. A row at weight 0 has \code{NA} draws, in \code{extract},
            \code{fitted} and \code{predict} alike, with no warning
            (0.9-34 gave \code{NA} with the warning "NAs produced" for a
            test-sample row and for \code{predict(weights = 0)}, and drew
            a training row at sigma): a weight of 0 holds a row out of the
            fit and gives it no noise scale. To draw such a row as a new
            observation, state its weight, as in
            \code{predict(fit, type = "ppd", weights = 1)}. A fit whose
            weights were a column of its data (\code{weights = w}), or an
            expression of columns, reads them from the \code{newdata} given
            to \code{predict}, when it holds the columns and no
            \code{weights} are stated, with the
            fit's meaning, as a test sample does: on a gaussian or Student-t
            fit \code{predict(fit, d)} on the training frame \code{d} draws
            as \code{predict(fit, d, weights = d$w)}, and on every family a
            row of weight 0 has \code{NA} draws.
            On a probit fit a
            row of weight 0, training or test, likewise has \code{NA} draws
            and every other row draws one 0/1 observation, where 0.9-34 gave
            \code{NA} at every row of a fit with any weight of 0 and drew a
            test row as its weight times a 0/1 draw.
      \item A test sample's rows that hold no weights, on a weighted fit,
            no longer draw a warning at the fit. 0.9-34 warned at fit time
            "weights specified but not found in test data - ignoring" (and
            on the matrix interface "'weights' are ignored for test data")
            whenever the test frame lacked the weights, whether or not a
            posterior predictive draw was ever asked there. The test rows
            still read weight 1, and now the warning comes with the draws:
            \code{extract} and \code{fitted} at \code{sample = "test"}, and
            \code{predict} at \code{newdata} given no \code{weights}, warn
            once per call, for \code{type = "ppd"} only, "predictive draws
            at rows with no weights assume weight 1". Where the weights were
            a column of the data, or a variable outside them, it ends "; add the column 'w' to 'test'"
            (or 'newdata'). Weights that are the training rows'
            alone, as \code{weights = d$w} are, are not used for the rows of
            \code{test}; 0.9-34 took them where there were as many. A fit whose test rows are never drawn as
            \code{"ppd"} is no longer told. A fit whose draw does not
            read a row's weight as a precision never warns: probit,
            logistic, ordinal, nbinom, multinomial, binary
            \code{rbart_vi} and hurdle fits, and a gaussian fit with
            \code{weights.type = "frequency"}.
      \item A weighted continuous \code{rbart_vi} fit's \code{"ppd"} draws
            now use its weights at every route, as \code{bart}'s do:
            at the training rows the fit's (\code{NA} at 0), at test rows
            the test frame's, and in \code{predict} the weights column of
            \code{newdata} or the new argument \code{weights}. They drew at
            weight 1 before, without a word at the training rows.
      \item New predictors for a fit with a factor column come as a data
            frame, coded by label: \code{setPredictor(x)} with no
            \code{column} takes one (0.9-34 stopped on it), as do
            \code{setTestPredictor} and \code{predict}. All read it one
            way: the variables by name, other columns ignored, and terms
            such as \code{log(z)} computed. \code{setPredictor} warns once
            for a sampler of the columns that it ignores. A date-time given
            for a column of dates is read as its date in UTC; 0.9-34 read it
            as seconds. A numeric matrix
            is taken only where every predictor column is numeric, and is
            refused by name on a fit with a factor column; \code{predict}
            had read the codes of such a matrix as levels.
            \code{setData} reads its data the same way, a factor by label
            against the sampler's levels and the columns by name: fewer
            levels, another order and declared levels no row has are
            taken, as is text for an ordered factor, and a label the sampler
            never had is refused by name,
            as is a column name that is not the sampler's. A matrix with no column names is read by
            position, as before. 0.9-34 refused another count of levels
            with rows and read reordered, renamed or replaced levels, and
            columns under other names, by position, so that the kept draws
            no longer predicted what they did.
      \item Split probabilities. \code{split.probs} with a negative or
            non-finite entry, or with no positive entry, is refused, as
            \code{sample(prob = )} refuses such weights; 0.9-34 turned a
            negative weight into a probability by dividing by a negative
            sum.
            A named vector of one value, such as
            \code{split.probs = c(x2 = 0.9)}, is refused for the columns it
            leaves out, as any named vector is; 0.9-34 fit it with equal
            probabilities and no message.
      \item Predictors that cannot split. \code{bart}, \code{bartBT},
            \code{xbart} and \code{rbart_vi} refuse a fit in which every predictor holds one
            value on the rows kept, those of weight 0 left out, and no
            forest has a basis, naming the columns; \code{dbarts} still creates such a sampler. 0.9-34's
            \code{bart} fit a matrix call silently, as an intercept-only model.
      \item Test data frames. A data frame given as test data
            (\code{test}, \code{predict}'s \code{newdata},
            \code{$setTestPredictor}) to a fit made from a matrix is read
            by name,
            as a formula fit reads one, and columns beyond the training
            predictors are ignored; 0.9-34 refused the extra columns on
            such a fit. A matrix keeps its exact width.
      \item Offsets. An offset that is not numeric, a logical or a factor,
            is refused when fitting and by \code{predict}; 0.9-34 coerced
            it, a factor to its level codes. An offset that is all
            \code{NA} is read as missing.
      \item An \code{offset} vector with a test set. A vector that is not a
            column of the data, \code{d$o} included, has one value for each
            training row and none for the test rows, as does an expression
            whose value in a row depends on the other rows, such as
            \code{x - mean(x)}, and any offset but one number given with a
            matrix or a data frame of predictors, so the call stops and
            asks for \code{offset.test}. 0.9-34 used the same values for a
            test set of as many rows, whichever rows those were. Give
            \code{offset.test} the test rows' values, or write
            \code{offset.test = offset} where they are the training rows.
            \code{bartBT} has no such argument, so a \code{binaryOffset}
            vector with \code{x.test} stops; use \code{bart}. One number
            still applies to every row.
      \item New data given to \code{predict}. Test column names that do not
            cover the training columns are an error (0.9-34 warned and
            matched by position). A factor level that training never saw is
            an error (0.9-34 silently predicted it as another level); under
            \code{factors = "indicators"} and in \code{bartBT} that includes
            a level declared but with no training rows. There, a test factor
            is now matched to the training levels by label, as in
            \code{lm}, so one declaring only some of the levels predicts as
            the full-level factor would, where 0.9-34 failed. A
            missing value in a column that had none in training is an error
            by default, naming the column (0.9-34 sent it down an arbitrary
            branch); the new \code{na.action} argument of every
            \code{predict} method chooses otherwise, \code{na.pass} returning
            \code{NA} for such rows, and a function of your own may fill in
            the values to predict from. 0.9-34 also dropped a data frame's
            incomplete rows, returning fewer rows than given; see
            \code{\link{na.keepPredictors}}.
      \item A named vector given as \code{newdata} is one row matched by
            name, as a named one-row matrix is; 0.9-34 read it by position,
            whatever its names.
      \item Argument checking is stricter. A fractional value for a count
            (\code{n.trees = 100.5}, say) is an error rather than truncated.
            \code{predict}, \code{extract}, \code{fitted} and
            \code{residuals} warn about, or refuse, arguments they do not
            use instead of ignoring them. On \code{predict.bart},
            \code{type} now comes before \code{offset} and \code{weights},
            and \code{n.threads} is last; pass them by name.
            \code{dbartsControl}'s \code{proposal.probs} must name every
            entry from its moves; an unnamed vector or an unknown name is
            an error listing them, where 0.9-34 dropped such entries and ran
            the default mixture. New arguments make two shortened names
            ambiguous, so they are errors: \code{u =} on \code{bart}
            (0.9-34's \code{bart2} read it as \code{useQuantiles}) and
            \code{n.th =} on \code{xbart} (read as \code{n.threads});
            write the name in full.
      \item The sampler's \code{$setResponse} gains \code{updateScale} as its
            second argument, pushing \code{updateState} to third, so pass
            \code{updateState} by name. It defaults to \code{FALSE}: the
            response's scaling stays as set at creation when the response
            is swapped, as a conditional update inside a larger sampler
            needs. 0.9-34 re-derived it from each new continuous response;
            \code{updateScale = TRUE} restores that. \code{$setData} given a
            data object from \code{dbartsData()} keeps it too (see
            USER-VISIBLE CHANGES).
            \code{$getSumsOfSquaredResiduals} returns the sum of squares
            itself rather than that sum divided by the response range.
      \item \code{names(fit)} no longer lists \code{yhat.test}, or, on a
            binary \code{bart} fit without an offset, \code{binaryOffset},
            when the fit has none; test with \code{is.null} rather than \code{names}.
      \item A fit stores its formula's terms and \code{offset} expression
            with the constants and functions that they use and without
            their environment, so it carries no frame of the function it
            was made in. After a reload it predicts the same, if what a
            function of yours reads from elsewhere, such as a variable of
            the workspace, is there again.
      \item A term of the formula whose value in a row depends on the other
            rows, such as \code{cut(age, 4)}, \code{rank(x)} or
            \code{I(x - mean(x))}, still fits, but \code{predict} and
            \code{test} now stop for it; to predict, add it to \code{data}
            as a column. \code{bart} warns of it before a fit that keeps
            its trees, and of a term such as \code{rates$v}. 0.9-34 worked
            \code{cut(age, 4)} out again from the new rows alone, so its
            predictions were wrong. \code{scale()}, \code{poly()},
            \code{ns()} and \code{bs()} do predict.
      \item A formula may use a variable that is not a column of the data,
            as \code{v} in \code{bart(y ~ x + v, data)}. If it has a value
            for each training row and the new rows have no column of its
            name, \code{predict}, \code{test}, the sampler's
            \code{$predict} and \code{$setTestPredictor}, and
            \code{model.frame} and \code{model.matrix} with \code{data} now
            stop and name it, however many new rows there are: add it to
            them as a column, or use \code{fitted} for the training rows. The
            fit keeps the training rows' values for \code{pdbart},
            \code{at} and \code{model.frame} alone. 0.9-34 gave as many
            new rows as training rows the training rows' values, with no
            message. A variable with one value for all rows, such as
            \code{k} in \code{I(x * k)}, still keeps its value from the
            fit.
      \item A fit made with \code{keepCall = FALSE} stores \code{call =
            NULL}, as base R fits without a call do, so \code{update}
            refuses it as it refuses such an \code{lm} fit; 0.9-34 stored
            the placeholder call \code{NULL()}.
      \item The sampler's \code{$setControl} keeps the sampler's tree
            count; 0.9-34 resized the sampler in place. A control that names
            another count is refused, and one that carries another, as a
            control taken from a fit does, is taken with a warning and the
            sampler's count kept. Create a new sampler with the count wanted.
      \item A control taken from a fit carries that fit's run settings and
            nothing else, and can be given to any function that takes a
            control, \code{bart} and \code{xbart} among them. It sets no
            tree count, cut count or quantile rule for the next fit,
            and one it carries that differs from what the call takes draws a
            warning, on every call, saying it is not used. The same holds of
            the control handed to \code{new("dbartsSampler", ...)}.
      \item \code{control@n.cuts} is \code{NULL} on a control that no one
            wrote a cut count to and on a sampler's control; the cut count is
            the data object's. \code{control@useQuantiles} and
            \code{@binary} read what the sampler runs, and
            \code{control@n.trees} the \code{n.trees} the call gave, which the
            forests that state no count split, \code{NA} where it reaches no
            forest.
      \item A per-column \code{n.cuts} reads as \code{split.probs} reads, at
            every function that takes it: by column or term name with
            \code{.default} for the rest, or unnamed, one value or one per
            column. In 0.9-34 it was read by position, names ignored, and
            shorter vectors recycled, so \code{c(x2 = 10)} and \code{c(25, 10)}
            on three columns, taken then, are now refused, and
            \code{c(x3 = 5, x1 = 25, x2 = 10)} gives each column its own.
      \item A sampler assembled by hand, \code{new("dbartsSampler", control,
            model, data)}, takes its tree count from the model and its
            quantile rule from the data object where the control's are fresh
            or copied from a fit, with a warning where a copied value differs;
            0.9-34 read the control's. A count or rule written on the control
            is used where the model or the data object states none and refused
            where it states another.
      \item The sampler's \code{$setModel} refuses a residual prior other
            than the sampler's own on a binary response, which has no
            residual scale; 0.9-34 stored it and held sigma at 1.
      \item A split probability of zero in \code{cgm(split.probs = )}
            excludes its column on every path, as a forest's \code{vars}
            does. 0.9-34 split on such a column below a node where the
            columns of positive probability were used up, so results of a
            fit stating a zero change where that happens. A stored state
            that splits on such a column is declined by \code{$setState}
            unless forced, and \code{$setModel} refuses a zero on a column
            the sampler's trees split on.
      \item On a fit of one named predictor, a named \code{newdata},
            \code{test} or \code{$setTestPredictor} value whose column has
            another name is an error, as it is with several predictors;
            0.9-34 read it by position. An unnamed column is still taken.
      \item \code{$setPredictor} and \code{$setTestPredictor} given
            several columns match those of a data frame or a named matrix by
            name. A data frame may hold other columns too; a matrix may not.
      \item An offset given as a matrix is read as its vector where it has
            one column, or one row of a value for each row of the data, and
            is an error otherwise. A matrix of the \pkg{Matrix} package, as
            \code{Z \%*\% b} is for a sparse \code{Z}, is read as the ordinary matrix is, here and
            as a response or a multinomial offset. So are \code{weights}, in every fitting
            function, and what \code{$setResponse} and \code{$setWeights}
            take. 0.9-34's sampler methods, and \code{weights} given with a
            matrix of predictors, took any matrix that held as many values as
            rows, column after column.
      \item \code{newdata} and \code{test} may be a plain list of columns,
            read as the data frame it holds. There and in a data frame, what
            the fit refuses as weights or as an offset is refused, not
            drawn at weight 1 or coded as numbers.
      \item \code{$setPredictor}, \code{$setTestPredictor} and
            \code{$setCutPoints} refuse a logical \code{column} and a column
            given twice; 0.9-34 read \code{TRUE} as column 1 and installed
            the last of a repeated column's values.
      \item \code{$setCutPoints} refuses an infinite cut point, which
            0.9-34 took. To separate values at \code{-Inf}, use a cut at
            \code{-.Machine$double.xmax}.
      \item \code{pdbart}, \code{pd2bart} and \code{plot} of a
            \code{pdbart} result refuse an \code{xind} that is not whole
            column numbers in range or known names, is empty, names a
            variable twice, or for \code{pd2bart} is not a pair; 0.9-34 read
            \code{-1} and \code{1.5} as other columns and \code{pd2bart}
            dropped a third variable. \code{plot} also takes the result's
            variable names.
    }
  }
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item Printing a sampler's data, control or model object gives a
            short summary; 0.9-34 listed every slot, hundreds of lines
            for a data object. \code{str} still lists them.
      \item A response of two character values to \code{bart},
            \code{dbarts}, \code{xbart} or \code{rbart_vi} is refused,
            with a message that writes the two \code{factor()} calls and
            0/1 from its values. Which value was the success had been
            taken from the sort order, which depends on the locale, with
            no message; 0.9-34 stopped on such a response. A factor (its
            second level the success, as \code{glm}), a logical and 0/1
            fit as before. \code{family = "ordinal"} refuses a character
            response of any number of values, as text has no order, with
            a message that writes the \code{factor()} call from its
            values; \code{sampler$setData} refuses such data too.
      \item \code{dbartsControl()} puts an attribute on each of
            \code{verbose}, \code{keepFits}, \code{keepTrees},
            \code{n.burn} and \code{n.threads} that its call leaves out,
            the settings whose default in \code{bart} differs, so that
            \code{bart} keeps its own default there and uses a slot
            assigned afterwards whatever its value. Such a slot is no
            longer \code{identical} or \code{all.equal} to its bare
            value, as in \code{identical(dbartsControl()@n.burn, 200L)};
            a sampler's own control carries none.
      \item A \code{bart} fit that keeps its trees stores its sampler's
            state at the end of the fit, so it reloads whole after
            \code{saveRDS} or \code{save}: 0.9-34's fit with
            \code{keeptrees = TRUE} needed \code{fit$fit$storeState()}
            before saving. A hazard fit at the defaults adds about
            4 MB of file (compressed, as \code{saveRDS} writes it) and about
            50 MB of memory plus a copy of the training data, growing with
            draws and trees.
      \item A \code{TRUE}/\code{FALSE} argument takes a single logical or
            number, read as \code{as.logical} reads it (0 is \code{FALSE}),
            and refuses \code{NA}, a string or another length by name.
            0.9-34 took such an argument unchecked, or failed on it with an
            error that did not name it, in places such as \code{bartBT}'s
            \code{keepcall} and \code{keeptrees}, \code{rbart_vi}'s
            \code{keepTestFits}, a sampler's \code{$copy(shallow)} and
            \code{$getTrees(current)}, and \code{makeind}'s \code{all};
            and \code{drop = 1} to \code{makeModelMatrixFromDataFrame}
            failed. A sampler method's
            \code{updateState} also takes \code{NULL}, the control's
            setting, and still takes 0.9-34's default, \code{NA}, read as
            \code{NULL} with a deprecation warning rather than refused.
      \item An observation of weight zero no longer takes part in the
            response's scale, which the leaf prior is stated against, so a
            fit with zero weights has the leaf prior of the fit on the
            remaining rows; 0.9-34 took the scale over every row. The
            observation is still in the design. Where the rows of positive
            weight hold fewer than two distinct values of the response, the
            scale is still taken over every row, now with a warning of class
            \code{dbartsScaleFallbackWarning}.
            \code{xbart} counts, under \code{verbose}, the folds that took
            the scale over every training row because the rows of positive
            weight held fewer than two distinct values of the response.
      \item With no family named, a fit is binary where the observations of
            positive weight have a response of 0s and 1s. A response such as
            999 where the weight is zero made the fit continuous in 0.9-34;
            it is now taken as 0, as in \code{glm}, and \code{dbarts}, whose
            weights can change later, refuses it.
      \item A probit or logistic fit whose response holds one class is
            fitted, with one warning saying so; 0.9-34 stopped on it with
            an unrelated message.
      \item A residual prior with infinite degrees of freedom, as in
            \code{bart(sigdf = Inf)}, is refused, naming \code{fixed()},
            which holds \eqn{\sigma}{sigma} at a value; 0.9-34 returned
            \code{NaN}.
      \item A \code{chi()} hyperprior on \code{k} with infinite degrees of
            freedom, which puts all of its mass at \code{k = Inf}, is refused,
            naming a fixed \code{k}; 0.9-34 returned \code{NaN}.
      \item Results differ from 0.9-34, including seeded ones. The new
            engine draws a different random stream, and the corrections
            under BUG FIXES change the posterior itself. Every chain now
            runs its own generator: seeded results do not depend on the
            thread count, \code{set.seed} alone makes any run reproducible,
            and sampling no longer advances R's random stream, so R-level
            draws made after a fit also change.
      \item The default tree-move mixture drops the swap move:
            \code{proposal.probs} defaults to \code{c(birth_death = 0.6,
            swap = 0, change = 0.4, perturb = 0, rule_gibbs = 0, birth =
            0.5)} rather than \code{c(birth_death = 0.5, swap = 0.1, change
            = 0.4, birth = 0.5)}. On five simulated designs and on four
            benchmark datasets and two designs after Tan, Ronen, Saarinen
            and Yu (2024), with forests of 75 and 200 trees, dropping swap
            changed the coverage of 95 percent intervals by less than 0.011
            and RMSE by less than 9 percent in every setting, and on
            average by less than about 0.001 and 0.6 percent. Averaged over
            settings it cost nothing in R-hat or effective sample size
            (within 3 percent for the latter); one setting lost 15 percent
            of effective sample size. A single-tree fit
            (\code{n.trees = 1}) should still set it positive.
            \code{bartBT} keeps 0.9-34's mixture.
      \item The default prior on \code{k} for a binary response, on
            \code{bart}, \code{dbarts} and \code{xbart}, is the proper
            \code{chi(1.5, 2)}, where 0.9-34 used the improper
            \code{chi(1.25, Inf)}. It centers \code{k} near the usual fixed
            value of 2 while still adapting to the data. \code{chi()}'s own
            \code{scale} now defaults to 2 rather than \code{Inf}. Pass
            \code{k = chi(1.5, Inf)} for the prior 0.9-34 actually sampled
            (see the \code{chi} fix under BUG FIXES).
      \item A column with one value in every row is never chosen for a
            split. In a matrix, 0.9-34 chose it as often as any other column
            and then refused the split, so trees came out smaller; from a
            data frame it dropped the column. Fits on a matrix with such a
            column change.
      \item Unordered factor predictors are split on subsets of their
            levels, and an ordered factor is one ordinal predictor split
            between its levels, where 0.9-34 expanded both into indicator
            columns. The design matrix, the \code{varcount} column names and
            the draws change for any fit with a factor predictor. Pass
            \code{factors = "indicators"} (\code{bart}, \code{dbarts},
            \code{dbartsData}, \code{xbart}) for the previous expansion;
            \code{bartBT} expands as before.
      \item A \code{dbartsData} object made from a formula with
            \code{keep.data = FALSE}, or from a data frame of predictors,
            now holds in its \code{x} slot a container that keeps each
            factor as one column, not a numeric matrix. \code{as.data.frame}
            gives the predictors as the model sees them, factors as factors
            over their declared levels, with the model matrix's column
            names; \code{predict} and \code{setTestPredictor} take it as new
            data for a formula of plain variables, but not for one that
            transforms or expands a variable (\code{I(z^2)},
            \code{factor(i)}, \code{poly(z, 2)}, a matrix term).
            \code{as.matrix} gives a numeric matrix with a factor as its
            codes. Base functions that do not dispatch on the class, such
            as \code{cbind}, do not see it as a matrix.
      \item Rows with missing predictors are kept and their missingness
            modeled, where 0.9-34 dropped them. The new \code{na.action}
            of \code{bart}, \code{dbarts}, \code{dbartsData} and
            \code{xbart} defaults to
            \code{\link{na.keepPredictors}}, which drops only rows missing
            the response; \code{na.action = na.omit} restores the old rule.
            A function of your own may fill in missing values, and the fit
            uses them, with a formula and with \code{x} and \code{y}.
            \code{bartBT} drops them as before. Hence \code{fitted},
            \code{residuals}, \code{yhat.train.mean} and \code{predict}
            give one value per row passed in, rows with missing
            predictors included, where 0.9-34 gave fewer; a row dropped
            for a missing response is
            \code{NA} in \code{fitted}, \code{residuals} and
            \code{yhat.train.mean}, and \code{yhat.train} and
            \code{extract} hold the kept rows only. Code that fills only the
            complete rows by position must index every row.
      \item A predictor column that is first given a missing value after
            the sampler was created (\code{$setPredictor},
            \code{$setData}, \code{updatePredictorPerObservationJointly})
            has the side its existing split rules send missing values to
            drawn at random, in the current trees and in the saved draws,
            and keeps routing them whatever it holds afterwards; 0.9-34
            sent them down an arbitrary branch. A state stored before that
            first missing value and installed after it has those sides
            drawn at the install.
      \item \code{$setState} installs a state only where it fits the
            sampler as it stands, and says whether it did: it returns
            \code{TRUE}, or \code{FALSE} with the sampler left as it was
            when a tree of the state would have to be changed, as when a
            leaf is reached by no row after a \code{$setPredictor}. The new
            \code{forceUpdate = TRUE} installs such a state, merging what
            does not fit as a forced \code{$setPredictor} does, and returns
            \code{NULL} invisibly, the sampler's stored state then being
            the chain as installed, repairs included. 0.9-34 installed
            whatever state it was given and returned \code{NULL}.
      \item \code{$setState} no longer brings back the cut points a state
            was stored on, which 0.9-34's did: the cut points, like the
            predictors, stay the sampler's. A state with a split on a
            value the sampler's cut points do not hold is declined
            (\code{FALSE}), and with \code{forceUpdate = TRUE} has that
            split moved to the nearest cut point its tree allows, or
            merged. To restore the cut points as well, hold the state in a
            variable and set them first:
            \code{sampler$setCutPoints(attr(state, "cutPoints"))}, then
            \code{sampler$setState(state)}. A copy and a reloaded sampler
            keep the cut points the sampler's data object records, below.
      \item What a sampler derives from its data - its cut points and their
            weights, the response range its leaf prior is scaled by, a
            linear leaf's covariate standardization and, with several
            forests, their calibration - is recorded on the data object it
            holds, \code{sampler$data}, in the new slots
            \code{cutPoints}, \code{response.range},
            \code{standardization} and \code{forest.calibration} (see
            \code{\link{dbartsData}}). A
            sampler created from a data object uses what it records and
            derives the rest, so \code{new("dbartsSampler", ...,
            sampler$data)} and \code{sampler$samplePriorPredictive()} are made
            on the sampler's cut points and response range, where 0.9-34
            derived them again from the data. A new fit, \code{dbarts(sampler$data)},
            \code{bart(sampler$data)} or \code{dbartsSpec(sampler$data)},
            takes the cut points and standardization the data record and
            derives the response range and sigma's starting estimate from the
            data's response, unless \code{sigest} states one, as 0.9-34 did;
            \code{sampler$copy()} makes the same model again. A data object
            made afresh derives them all, as before. \code{xbart(sampler$data)} takes the
            cut points in every fold and derives the rest there. A copy and a
            reloaded sampler are made
            on the record: a copy of a sampler takes its current chain, where
            0.9-34 installed the last stored state, and a sampler saved after
            \code{$setCutPoints} with no \code{$storeState()} since reloads
            on the new cut points, the stored splits moved onto them by
            value, where 0.9-34 brought back the stored cut points. A sampler
            saved with no stored state refuses to be copied or run, where
            0.9-34 made the copy afresh and ran from a fresh start.
      \item \code{$setData} uses what the data object it is handed
            records in the same way: the sampler's own data object, handed back
            whole (\code{sampler$setData(sampler$data)}), keeps the
            sampler's cut points and response range, as does
            \code{sampler$setPredictor(newValues, 1, forceUpdate = TRUE)} for
            one column, where 0.9-34 derived them again from the new
            data, while a data object made by \code{dbartsData()} records
            none and derives the cut points, as before. Such an object no
            longer moves the response's scale: the sampler keeps its own, as
            \code{$setResponse} does, where 0.9-34 derived it again from the
            new response; pass \code{updateScale = TRUE} for that. A cut count or quantile rule
            the object states wins and the sampler derives by it from then
            on, where 0.9-34 kept the sampler's, and an object carrying cut
            points brings the count and rule that made them. Its new arguments
            \code{updateCutPoints}, \code{updateScale} and
            \code{updateStandardization}, after \code{updateState}, derive a
            value (\code{"position"}, \code{"value"} or \code{TRUE}) or keep
            the sampler's (\code{"none"} or \code{FALSE}) whatever the object
            records. \code{$setPredictor(updateStandardization = TRUE)}
            derives a linear leaf's standardization again for the columns
            it replaces, over their new values at the rows in the likelihood,
            keeping a covariate those rows hold at one value, with a warning.
      \item A state whose saved draws (\code{keepTrees}) number more or
            fewer than the sampler keeps is installed with the newest that
            fit, the sampler's \code{n.samples} unchanged. 0.9-34 took a
            larger or smaller store as it was and crashed R on a state
            with none where the sampler kept some.
      \item \code{family = "auto"} recognizes more responses. A two-level
            factor, logical or character response fits as probit. A factor
            with three or more levels fits as \code{"multinomial"} on
            \code{bart} if unordered and as \code{"ordinal"} on \code{bart}
            and \code{dbarts} if ordered, and is an error naming the family
            elsewhere; a matrix of three or more count columns fits as
            multinomial, as does a \code{dbartsData} object holding either
            response, on \code{bart}. 0.9-34 fit a factor's level codes as a
            continuous response, or failed on the formula interface, and
            did so for a \code{dbartsData} object. A one-column
            character matrix given as \code{y} is read as its vector of
            labels, where 0.9-34 refused any text there. A one-line
            message reports the family chosen; \code{bart} prints it by
            default, and \code{verbose = FALSE} silences it.
      \item \code{n.threads} keeps its meaning as a total thread budget, but
            each chain samples on one thread, and \code{dbartsControl}'s
            default is now \code{min(guessNumCores(), n.chains)}, or one
            where \code{guessNumCores()} is \code{NA}, where \code{dbartsControl},
            \code{bart} (0.9-x's \code{bart2}), \code{rbart_vi} and \code{xbart}
            used to refuse to run.
            \code{bart} and \code{dbarts} warn when \code{n.threads} exceeds
            \code{n.chains}; the extra threads serve test fits and
            \code{predict} only. A sampler keeps its threads from one
            \code{run} to the next, until \code{$stopThreads()} ends them
            or it is garbage collected.
      \item \code{xbart}. With \code{k} not given it scores the default a
            \code{bart} fit would use: fixed 2 for a continuous response and
            \code{chi(1.5, 2)} for a binary one, where 0.9-34 used
            \code{chi(1.25, Inf)}; with \code{drop = FALSE} the result
            then has a labeled \code{k} dimension. \code{n.burn} takes two
            values; a third is an error. A chain is no longer carried from
            one fold or replication to the next (0.9-34 could score a
            setting on rows it had effectively been trained on), the
            default \code{sigest} is estimated from each fold's training
            rows rather than from all rows, held-out responses included,
            and every fold uses the full data's cut points, so results
            change. Seeded
            runs are reproducible at any \code{n.threads} and leave
            \code{.Random.seed} as they found it, and warnings from the
            workers are now reported.
      \item A predictor holding \code{Inf} or \code{-Inf} has its cut points
            placed over its finite values, the infinite ones falling past the
            end cut points; 0.9-34 stretched the cut points to infinity,
            leaving the column unused, or under \code{useQuantiles = TRUE}
            placed an infinite cut point.
            When the starting \code{sigest} cannot be estimated because of
            such a value, the error names the column.
      \item \code{pdbart} and \code{pd2bart} evaluate a factor predictor
            at every level by default, take and report its levels by name
            in \code{levs}, and plot one point per level.
      \item \code{pdbart}'s and \code{pd2bart}'s \code{fd} includes the
            fit's offset, as BayesTree's included \code{binaryOffset},
            worked out at each value of a variable it uses; rows
            a fit gives a 0 weight are left out of the average. The result
            carries \code{n.chains} and its \code{type}, and
            \code{combineChains = FALSE} gives \code{fd} a chain margin.
      \item Output shapes. Per-observation results carry the data's row
            names. Under \code{combineChains = FALSE}, \code{extract} and
            \code{predict} keep the chain dimension on a one-chain fit, so a scalar such as \code{sigma}
            is a 1 x samples matrix rather than a vector.
            \code{extract(type = "trees")} always has a \code{chain}
            column.
      \item \code{predict} applies a formula fit's \code{offset} argument at
            \code{newdata}, as \code{predict.lm} does: the expression it was
            given as, such as \code{offset = log(exposure)}, is evaluated on
            \code{newdata}, and an \code{offset} given to \code{predict}
            adds to it. One given as a vector that is not a column of the
            data, or with a matrix or a data frame of predictors, has no
            values for other rows, so \code{predict} stops
            unless given an \code{offset} for the new rows. One number
            applies to every row.
            0.9-34 predicted without the fit's offset. The default
            \code{offset.test} is formed the same way on \code{test}.
      \item A sampler's \code{$setOffset} changes the offset of the training
            rows only. In 0.9-34 it changed the test rows' too where that
            offset had been taken from \code{offset}, by default or as
            \code{offset.test = offset}. Change it with
            \code{$setTestOffset}. The first call of a session that leaves
            such a test offset behind warns. Test rows made by
            \code{\link{at}} from the training rows do follow.
      \item A sampler with an offset warns, once, at the next \code{$run}
            after new test rows were set with no offset, by
            \code{$setTestPredictor} or \code{$setTestPredictorAndOffset}:
            their draws leave the offset out, as in 0.9-34, which did not say
            so. Give it with \code{$setTestOffset}, or \code{NULL} for none.
            \code{$predict} of such a sampler warns the same where
            \code{offset.test} is left out; \code{offset.test = NULL} says
            that the rows have none.
      \item An \code{offset()} term in a formula is used, as in \code{lm}:
            it is added to any \code{offset} argument at fit time and
            evaluated on \code{test} and on \code{predict}'s
            \code{newdata}, which must then be data frames carrying its
            variables. 0.9-34 ignored it unless an \code{offset} vector was
            also given. An explicit
            \code{offset.test} is one value or one per test row, where
            0.9-34 recycled or cut it, and a bare name given as
            \code{offset.test} is looked up in \code{test} before
            \code{data}.
      \item The warnings a caller has a reason to catch apart from the rest
            carry a class inheriting from \code{dbartsWarning}, so they can
            be caught or muted without matching their text: deprecations
            (\code{dbartsDeprecatedWarning}, also a base R
            \code{deprecatedWarning}), the slow-count warning of a monotone
            fit (\code{dbartsSlowCountWarning}), and warnings that a supplied
            input was replaced by another (\code{dbartsFallbackWarning}),
            among others that \code{\link{bart}}'s help lists. A fixed
            residual scale, \code{sigma = fixed(value)}, is new; a
            \code{sigest} (or \code{sigma}) beside it is refused when it differs
            from the square root of \code{value}, and accepted with a
            message when it equals it, until 1.1-0. No starting estimate is
            made under one: the fit reports the square root of
            \code{value} as its \code{sigest}, and a predictor holding
            \code{Inf} no longer stops the fit there.
      \item \code{sigest} also takes \code{"auto"} (the default),
            \code{"dense"} or \code{"sparse"}, naming the routine that
            makes the starting estimate; \code{?dbarts} says what each
            costs and what to pass in place of an expensive one. A sparse
            \code{x} takes the sparse routine by default.
      \item Where the linear regression behind the starting \code{sigest}
            leaves no residual degrees of freedom, as with more columns
            than rows (each row counted once under frequency weights, not
            as often as its weight), the fit starts from the standard
            deviation of the response, weighted as the regression is
            (\code{sd(y)} at unit weights, and over the rows of positive
            weight where frequency weights total at most 1, up to the
            rounding of their sum), saying so in a line under
            \code{verbose} and in its \code{summary}; 0.9-34 stopped.
      \item \code{xbart}'s \code{sigest} may be a function, called on
            each fold's training rows.
      \item Draws a sampler has saved (\code{keepTrees}) keep their
            values when the response scale is re-derived: after
            \code{setResponse} or \code{setOffset} with
            \code{updateScale = TRUE}, or \code{setData} with
            \code{updateScale = TRUE}, \code{predict}
            returns for them what it returned before the call. 0.9-34
            replayed saved trees on the scale in force, so they came back
            in the new response's units.
      \item A fit on a constant response is centered on it: the response is
            mapped from the window half a unit either side of its value,
            where 0.9-34 mapped it from the value to one unit above, so the
            leaf prior sat half a unit above the data.
      \item A sampler draws its augmentation variables (the probit and
            ordinal latents, the Polya-Gamma precisions, the Student-t
            scales and aft's imputed times) at the start of each sweep,
            before its trees, and no setter draws them. A larger sampler
            that changes the offset, predictors or sigma between sweeps is
            exact whether its own step reads \code{$getLatents()} or
            integrates the latents out; in 0.9-34 the second was not, the
            next sweep's trees fitting latents drawn before the change. One
            that does both between two sweeps reads the latents first.
            \code{$setResponse} on a probit sampler no longer redraws the
            latents, as it did in 0.9-34; \code{$getLatents()} returns the
            earlier values until the next sweep draws them.
      \item A sampler's \code{$printTrees()} counts the split variable from
            1, as \code{$getTrees()}' \code{var} does, and a live tree's
            cut number from 1, its place in the variable's cut points, and
            prints a split on an ordered factor with the value
            \code{$getTrees()} gives. 0.9-34 printed the variable and cut
            from 0.
      \item A split on an ordered factor in \code{getTrees()} and
            \code{extract(fit, "trees")} is read by level name, as one on an
            unordered factor is: \code{directions} has one letter a level,
            and \code{value} counts the levels from 1, so
            \code{as.integer(x) <= value} sends the rows left.
            \code{plotTree} labels it with the level, as in
            \code{size <= medium}. In 0.9-34 a factor was expanded to
            indicator columns and no level code reached a user.
      \item A fit stops with an error, of class
            \code{dbartsNonFiniteSweepError}, when a sweep leaves the
            fitted values, \code{sigma} or the fitted variances no longer
            finite, or the leaf values too large for \code{k} to be drawn.
            The error names the chain and the sweep. 0.9-34 went on silently: a probit or logistic fit with an
            offset of about 1e154 or more returned a \code{k} of 0, a
            gaussian fit whose \code{sigma} overflowed returned an infinite
            \code{sigma}, and fitted values that overflowed only once the
            offset was added came back infinite.
            A response whose largest value less its smallest, after the
            offset, is not a finite number is refused when it or the offset
            is given.
      \item Under a \code{k} prior with an infinite scale, such as
            \code{chi(1.5, Inf)}, a fit whose \code{k} grows without bound
            warns once, with class \code{dbartsKDivergenceWarning}, naming
            the chains.
    }
  }
  \subsection{NEW FEATURES}{
    \itemize{
      \item The default \code{n.threads} of \code{bart},
            \code{dbartsControl}, \code{rbart_vi} and \code{xbart} is no more
            than two under \command{R CMD check} (the cap follows
            \env{_R_CHECK_LIMIT_CORES_}). A stated \code{n.threads} is never
            capped.
      \item Every fit answers \code{sigma()}, the posterior mean of its
            residual sd (1 on a family with none), and \code{nobs()}, the
            rows in its likelihood, as an \code{lm} or \code{glm} fit does;
            0.9-34 returned an empty vector with a warning and an error.
      \item \code{model.frame()}, \code{terms()} and \code{model.matrix()}
            work on every fit, as on an \code{lm} fit, and so does
            \code{formula()}: the data are those of the sampler the fit kept,
            or are read again from its call. In 0.9-34 the first three
            stopped, and \code{formula()} stopped on a \code{bart()} fit
            (now \code{bartBT()}) and returned the predictors of a
            \code{bart2()} fit made from a matrix. \code{update()} takes a
            new formula for a \code{bartBT()} fit and for one whose formula
            has a \code{.}. Given other \code{data}, \code{model.frame()}
            and \code{model.matrix()} treat missing values as the fit did.
      \item \code{dbarts} and \code{dbartsSpec} take \code{n.trees}, the
            tree count of the forest with no \code{basis}, and \code{dbarts}
            and \code{dbartsData} take \code{n.cuts} and
            \code{useQuantiles}, so a control holds run settings only
            (given a data object, \code{dbartsData} returns a copy with them
            stated, its cut grid derived again). The
            three arguments of \code{dbartsControl} still work, with a
            warning once per session, and are removed in dbarts 1.1-0.
            \code{forests = forest()} takes a single forest without
            \code{list()}.
      \item The sampler's \code{$setWeights} takes \code{updateScale}, after
            \code{updateState}: with \code{TRUE} it takes the response's
            scale, and a negative binomial fit's center, again from the rows
            the new weights leave in, as \code{$setOffset} does, where
            0.9-34 held the scale set at creation. It defaults to
            \code{FALSE}.
      \item \code{predict} with no \code{newdata} returns each \code{type}
            at the training rows from the draws the fit stored, on every
            family and without saved trees (0.9-34 stopped); an
            \code{offset} given there replaces the fit's own. On a hazard fit
            \code{type = "survival"} gives one curve for each subject there
            and needs the trees.
      \item \code{\link{at}} gives results at a fit's own rows with some
            variables changed, without building those rows:
            \code{predict(fit, at(z = list(0, 1)))}, or
            \code{test = at(z = 1 - z)} when the model is fit. The result
            has one more dimension, labeled by the values set. In a sampler
            made by \code{dbarts}, such test rows follow the training rows
            when \code{$setPredictor} changes those, and take the training
            rows' new offset when \code{$setOffset} changes it.
      \item \code{pdbart} and \code{pd2bart} take \code{type}
            (\code{"auto"}: the link scale, 0.9-34's, except the mean
            response on hurdle fits and survival at the median survival
            time on accelerated failure time and hazard fits, with
            \code{"event"}, \code{"cumhaz"} and \code{times}),
            \code{newdata}, \code{n.average.rows} and \code{average.weights};
            they serve negative binomial,
            hurdle, accelerated failure time and hazard fits, and their
            plots label the scale and take \code{plot.type}.
      \item Sampling is faster. Against 0.9-34 on a four-core x86-64
            machine, fitting through the BayesTree-style interface with 200
            trees and 1000 draws after 500, with defaults that changed
            pinned to 0.9-34's: 1.7 times faster at 1,000 observations, 2.6
            times at 10,000, 1.7 times for four chains on four threads, and
            1.6 times for a probit fit. The gap widens with the number of
            observations. \code{storage = "single"} (a
            \code{\link{dbartsControl}}, \code{bart} and \code{xbart}
            argument) does the arithmetic of the trees in single precision.
            On an Intel processor it made a fit to a continuous response 1.3
            to 1.5 times faster from 5,000 to a million observations, and
            1.8 times at a million with four chains running at the same
            time. Other models gain as much or less, a negative binomial one
            1.1 times at 100,000. On Apple silicon, when last timed, one
            chain was no faster. It is opt-in, for every model but a
            multinomial one and one with linear leaves.
      \item A step of a user's own sampling loop, \code{$run(0, 1)} and the
            calls that set the offset, the response or the weights, takes
            six to nine tenths of its 0.9-34 time at 200 observations and
            75 trees, on an x86-64 machine.
      \item Large fits use less memory: a fit holds its training and test
            draws once as it is made, where it held them three times, which
            lowers peak memory by 3.2 GB on a 100,000-observation,
            four-chain, 500-draw fit. The sampler itself takes about 340 MB
            at 1,000,000 observations, 10 predictors, 200 trees and one
            chain, where it took 3.3 GB. Setting a fit up no longer copies a
            predictor matrix because it has column names, and the regression
            that estimates the starting sigma makes no copy of it.
            \code{predict} on a fit of one forest to a continuous response
            holds its draws once, where it held them twice.
            \code{\link{dbarts-package}} has a \sQuote{Memory} section
            giving a fit's footprint and the options that control it.
      \item \code{bart} and a sampler's \code{$run} take a compiled
            \code{callback}: a C++ function, built with
            \code{RcppXPtrUtils::cppXPtr()} or in compiled code against
            \file{dbarts/dbarts.h}, that is called at every kept draw and
            writes a few numbers of its own, which the fit returns as
            \code{callback}. So a fit can summarize each draw as it is made
            without storing the fitted values: with a callback,
            \code{keepFits} defaults to \code{FALSE}. See \code{bart}'s
            \code{callback}.
      \item Response families. \code{bart}, \code{dbarts} and \code{xbart}
            take a \code{family}, as a name or as a family object with its
            own settings (not every family on every function);
            \code{\link{dbartsFamilies}} lists them, and base
            R's \code{gaussian()} and \code{binomial()} are accepted as
            \code{glm} takes them. New are \code{"logistic"} (Polya-Gamma
            augmentation, accepting integer count weights),
            \code{student()} (robust Student-t errors),
            \code{"multinomial"}, \code{"ordinal"} (cumulative probit),
            \code{"nbinom"} (negative-binomial counts on a log link, with
            the shape held or estimated), \code{"aft"}
            (log-normal accelerated failure time for a right-censored
            \code{Surv} response), \code{"hazard"} and
            \code{"hazard.logistic"} (discrete-time survival), and
            \code{"hurdle.lognormal"} (a non-negative response with exact
            zeros, \code{bart} only). On a survival fit
            \code{type = "survival"} gives draws of the probability of
            surviving past each of \code{times}: \code{predict} at
            \code{newdata}, and \code{extract} at the training subjects or,
            with \code{sample = "test"}, at the test subjects the fit stored. A hazard sampler's
            \code{$setData} takes data built from a \code{Surv} response and
            spreads it onto the sampler's own periods as \code{dbarts}
            does, a time past the last period leaving its subject censored
            there. A hazard sampler refuses a hand-built
            person-period matrix whose last column is not named
            \code{period}. Each new fit
            class has \code{fitted}, \code{predict}, \code{extract},
            \code{residuals}, \code{summary} and \code{plot} methods, and
            \code{family()} returns the family of any fit. See
            \code{\link{bart}}. Counts, numbers of trials and count
            weights may be of any size, one cell of a matrix of counts up
            to 2147483647. A fit takes no longer for large ones, and its
            draws are exact.
      \item Frequency weights. \code{bart}, \code{dbarts},
            \code{dbartsSpec} and \code{xbart} take \code{weights.type}:
            \code{"frequency"} reads a gaussian or Student-t fit's weight
            as a count of identical observations, real values taken, so
            the starting sigma, the residual scale's posterior and the
            log-likelihood count them, where \code{NULL}, the default,
            keeps 0.9-34's precision; such a fit records the reading as
            \code{weights.type}. Every other family reads its weights
            as counts or, at 0 and 1, as the rows in: \code{"nbinom"} and
            \code{"multinomial"} take whole-number counts, a 0/1 vector
            on \code{"probit"} and \code{"ordinal"} is kept on the data
            object as the rows in, and a weight of 0 takes a row out of
            the likelihood on every family. A test sample's weights mean
            what the fit's do, and \code{predict}'s weights on a count
            family are new trials, a 0 drawing none. Where the weights name
            a column of the data that \code{test} lacks, as 0.9-34 did, the
            fit warns that the weights are not found in \code{test}, now
            naming the column to add, and draws the test rows at weight 1,
            as \code{predict} does; a variable of that name outside
            \code{test} is not read in its place.
      \item A binomial response. Under \code{family = binomial} or
            \code{"logistic"}, \code{bart}, \code{dbarts} and \code{xbart}
            take \code{cbind(successes, failures)} on a formula, or an
            n x 2 matrix on the matrix interface, as \code{glm} does, where
            0.9-34 stopped on it. Fits report probabilities, and
            predictive draws and the log-likelihood are binomial at a
            training row's trials; at new rows the trials are
            \code{predict}'s weights, or, where none are given, the total
            the response's columns give in \code{newdata}, read wherever
            it does not depend on a count the row lacks
            (\code{cbind(k, n - k)} draws at \code{n} without \code{k}), at
            a \code{test} frame the same, its weights only holding rows
            out, and one trial otherwise; a row whose trials are unknown
            is refused by default, \code{predict}'s
            \code{na.action = na.pass} giving it \code{NA} draws and
            \code{na.omit} dropping it, and trials unknown in every row
            are read as absent. A multinomial count response,
            \code{cbind(c1, ..., cK)}, reads its new rows' trials the
            same way.
            A row of
            no trials is fitted and enters no likelihood. \code{xbart}'s
            \code{"log"} and \code{"mcr"} losses score the rows as their
            trials written out one each.
      \item A \code{"hurdle.lognormal"} fit takes a formula and
            \code{data}, or a data object; a \code{test} set, read by
            \code{extract} and \code{fitted} with
            \code{sample = "test"}; \code{subset}; \code{weights} of 0
            and 1, a 0 row being out of both parts' likelihoods with
            \code{NA} predictive draws; and \code{offset}. A plain
            \code{offset} or \code{offset()} term enters the positive
            part, which models \eqn{\log y}, and
            \code{offset = list(zero = , positive = )} gives each part its
            own. \code{predict} takes \code{offset} and \code{weights}, and
            \code{pdbart} and \code{pd2bart} carry each part's offset.
      \item Leaf models. \code{leaf.prior = linear(columns)} fits a linear
            function of chosen predictors in each leaf, columns of a sparse
            matrix among them. The covariates are centered and scaled over
            the rows in the likelihood when the sampler is created, over
            every row where fewer than two are in (subjects, in a hazard
            fit), and in each fold of \code{xbart} over that fold's; a
            covariate the rows read hold at one value, a
            constant column among them, is refused. The sampler keeps its
            standardization: a restored state and a warm start put the
            slopes in as stored under it, and \code{$setWeights} and
            \code{$setActiveRows} take it again from the rows then in
            only with their \code{updateStandardization = TRUE}, for a
            loop whose rows in change during burn-in.
            \code{normal(sd = )} states the leaf prior's spread directly on
            the response (or latent) scale instead of through \code{k}, as a
            number or under the new \code{invchi()} hyperprior. Available on
            \code{bart}, \code{dbarts} and \code{xbart}; see
            \code{\link{dbartsPriors}}. \code{halfcauchy()}, on \code{k} or
            \code{sd}, is a prior for data whose predictors may explain
            nothing; \code{halft()}, on \code{sd}, has lighter tails.
      \item Tree priors. \code{split.probs = dart()} runs DART (Linero
            2018), a sparsity-inducing prior on which predictors the trees
            split on, on \code{bart}, \code{dbarts}, \code{dbartsSpec} and
            \code{xbart}; \code{split.probs} also takes a vector of fixed,
            unequal split probabilities. \code{bart} gains
            \code{leaf.prior}, taking the same prior objects as
            \code{dbarts}, which are listed in \code{\link{dbartsPriors}}.
      \item Multi-forest models. \code{dbarts(forests = )} takes a list of
            \code{\link{forest}} specifications, each with its own trees,
            priors and predictors, and fits the mean as their sum, a forest
            given a \code{basis} entering multiplied by it. The Bayesian
            causal forest has the shape of the two-forest case with a
            treatment factor of two levels as the basis, its prognostic
            forest stating \code{amplitude = student(1)}. In a \code{bart} or
            \code{dbarts} formula, each forest is a term:
            \code{y ~ forest(x1 + x2) + forest(x1 + x2, basis = factor(z))}
            declares the same thing. A basis names a column of the data,
            or of the matrix the matrix interface is given, before a
            variable where \code{forest()} was called; a single string,
            \code{basis = "z"}, names column \code{z}. Several forests
            with no basis,
            \code{y ~ forest(x1) + forest(x2) + forest(x3)}, share one
            prior total, the fitting function's leaf prior and its
            \code{k}, each an equal part, and split its \code{n.trees} as
            \code{blocks()} splits a forest's trees, so the model is one
            forest with its trees in blocks; one with no basis beside
            others takes that leaf prior whole, held at 1, as \code{bart}'s
            one forest does; and one with no basis stating its
            \code{sd} has its own size, drawn only under
            \code{amplitude = normal()} or \code{student()}. A basis is
            one numeric column, with one coefficient, or a factor, a
            character vector or a logical vector of two levels, with a
            coefficient for each level; its
            class decides which, whatever its values, so a 0/1 number is
            one column and \code{factor(z)} is two levels. A larger basis,
            three or more levels or several numeric columns, is refused
            with the form to write: a forest of its own for each level but
            the first, or for each column. A leaf prior (\code{k},
            \code{leaf.prior}) that reaches no forest, every forest with
            no basis stating its \code{sd} or every forest having a basis,
            is refused by name at creation whatever its value, the
            default's included, as \code{n.trees} and \code{power} are.
            The same basis is the same fit however it is handed over, in
            a formula, in \code{forests}, to \code{$setForestBasis} or
            to \code{predict(bases = )}:
            a level no kept row has gives no column, and a missing value
            matters only on a row the fit keeps. A forest keeps its kind
            for life, and a replacement basis must be of its class, a
            factor being matched to the forest's levels by name. A fit's
            \code{bases} holds the factor for a forest of levels, which
            \code{predict(bases = )} takes back. \code{summary} gives each
            basis forest's average effect per unit of its basis over the
            training rows, each row at its count under frequency weights, and
            its spread across them, each a posterior median with an interval;
            on a binary, binomial or hazard response a second line gives the
            change in probability (a factor's second level against its
            first) or the slope of the probability per unit.
            Gaussian, probit, logistic and discrete-time hazard responses;
            \code{predict} and \code{extract} report each forest separately
            (\code{type = "forest"}) or combined, at the rows of
            \code{test} too, where each basis written as code is worked out;
            for one given as numbers, a sampler's \code{$setTestPredictor}
            takes \code{bases} and \code{$setForestBasis} \code{basis.test}.
            \code{keepForestFits = FALSE}, in \code{bart} and
            \code{dbartsControl}, keeps the combined fits alone. A forest's
            size is its
            \code{sd}, \code{forest(sd = )}, a number of the response's
            units (those of the latent index under probit, logistic and the hazards),
            which \code{$setForest} restates and
            \code{$getLeafPrior()} returns, with whether it was stated; the
            one forest of a single-forest model states its size as
            \code{leaf.prior = normal(sd = )}. A numeric forest that
            states none takes its size per standard deviation of its
            column, read when the sampler is created, which
            \code{$setForestBasis(updateBasisScale = TRUE)} reads again
            from the replacement column, for burn-in. That \code{sd} is
            the scale of the forest's trees, so its size where the
            coefficient is held; a drawn coefficient is a multiplier with
            prior median size 1 (on a factor, the difference between two
            levels' coefficients), under a normal prior, or a heavy-tailed
            one as \code{amplitude = student(df)}.
      \item Heteroscedastic BART (Pratola et al. 2020): \code{variance = ~ x1
            + x2}, \code{variance = TRUE} or a
            \code{\link{varianceForest}} in \code{bart} and \code{dbarts}
            adds a forest for the residual variance, reported as
            \code{s.train} and \code{s.test}, and returned by
            \code{extract} and \code{predict} as \code{type = "sigma"}
            in place of a scalar sigma. For gaussian and \code{"aft"}
            responses.
      \item A live sampler changes one forest through
            \code{$setForest(forest, sd = , power = , base = , amplitude = ,
            proposal.probs = , n.perturb.cuts = , treeShift = )}, by label or
            position, in \code{forest()}'s names, leaving the trees as they
            are, and \code{$getForest(forest)} gives every value in force as
            a list that goes back with no change. A forest sharing one prior
            total that states its \code{sd} there leaves the group, and the
            others keep their parts, set at creation. \code{amplitude} there
            holds a forest's coefficient or releases it, and switches it
            between \code{normal()} and \code{student(df)}.
            \code{$setVarianceForest} and \code{$getVarianceForest} do the
            same for the variance forest.
            \code{$setTreePrior(power = , base = , split.probs = )} changes
            the fitting function's tree prior; it, \code{$setModel} and
            \code{$setLeafPrior} reach, on a sampler of several forests, the
            forests that state none of their own, and the one forest with no
            basis whatever it states. \code{$setModel} records a forest's
            own \code{sd}, \code{power} or \code{base}, and the variance
            forest's \code{power} or \code{base}, and a forest's
            coefficient prior, as a statement wherever the model's record
            states one, and installs those as those methods write them; it
            leaves what the record does not state and the parts of a
            shared total, saying once per session where one so kept
            differs from what a sampler created from the model would run,
            and refuses, by name and before storing anything, a model that
            differs in structure.
      \item Constraints. \code{monotone = c(x1 = "increasing", x2 =
            "decreasing")}, or \code{1}, \code{-1} and \code{0} by name
            or position, makes the fit monotone in those predictors
            (Chipman et al. 2022). \code{\link{monotone}(directions,
            prior = )} also chooses the prior: \code{"joint"}, the
            default, conditions the trees and their leaf values on
            monotonicity together; \code{"leaf"} keeps the ordinary tree
            prior and restricts only the leaf values, at a cost in run
            time with very few trees.
            \code{interactions = \link{interactions}(max.order = , forbid =
            , groups = )} limits which predictors may interact, and
            \code{blocks = \link{blocks}(...)} makes the fit an exact sum
            of functions of separate predictor groups, each group taking an
            equal part of the forest's prior whatever its number of trees.
            All three on
            \code{bart} and \code{dbarts}; \code{interactions} and
            \code{blocks} also hold on each category forest of a
            multinomial fit. \code{xbart} takes \code{monotone}, so that
            \code{n.trees} and \code{k} can be chosen for a fit with the
            constraint.
      \item Predictors. Factors split on level subsets, with up to 65535
            levels; missing predictor values are modeled in place, each
            split learning which way they go (Twala et al. 2008). Sparse
            \code{Matrix::dgCMatrix} predictors are used without being
            expanded, and a data frame may mix
            ordinary columns with sparse ones, including the new
            \code{\link{sparseFactor}} column. Any other
            \code{Matrix} class, dense or sparse, and a \code{sparseVector}
            are converted, and integer and logical
            matrices are taken as numbers, in fitting and in
            \code{predict}; 0.9-34 refused an integer matrix. A sampler's
            \code{$setData} takes sparse predictors as well, whether the
            sampler held dense or sparse ones.
      \item Starting points. \code{bart}'s \code{warm.start} starts the
            chains from a previous fit's trees, taking all of the earlier
            fit that the new one can hold, and with \code{verbose = TRUE}
            says in one line how many trees were taken, moved and cut
            back; \code{n.grow.sweeps} builds the starting trees by
            XBART-style grow-from-root sweeps (He et al. 2019); the sampler
            offers both as \code{$installTrees} and \code{$growFromRoot};
            \code{installTrees(donor)} returns \code{TRUE} for a donor
            taken as stored and \code{FALSE}, the sampler untouched, for
            one that would have to be changed, which
            \code{forceUpdate = TRUE} installs. Neither changes the
            posterior, only where the chains start. A previous fit with
            fewer trees than the new one is taken whole, the rest of the
            trees starting as single leaves, and one with more gives the
            trees whose fitted values vary most over the new fit's rows.
            A previous fit's columns are matched to the new fit's by name,
            its factors by their labels and its linear leaves' covariates by
            their columns' names: a split on a column the new fit lacks, or
            between labels it orders otherwise, is pruned, and a level the
            earlier fit never had takes a side at random; one sharing no
            column name with the new fit is an error. Every family's
            \code{bart} fit takes \code{n.grow.sweeps}, and every one but
            multinomial, whose forests are one a category, takes
            \code{warm.start}.
            Under \code{blocks()} each block takes the trees it can hold as
            they stand, so a fit with the same blocks is taken whole, and
            where not all go in so, the trees that vary most within it.
            A previous fit with constant where the new fit has linear
            leaves or the reverse, or with DART or a variance forest on one
            side only, is taken in part.
      \item Tree moves. \code{proposal.probs} gains two optional moves,
            \code{"perturb"} (shift one split point, by at most
            \code{dbartsControl(n.perturb.cuts = )} cut positions) and
            \code{"rule_gibbs"} (redraw a split rule from its conditional
            distribution), both off by default, and accepts all-zero
            structural probabilities, holding the trees' shapes fixed while
            everything else is sampled. \code{dbartsControl(treeShift = )}
            adds a step that improves mixing of the leaf values when the
            shapes are fixed. \code{\link{forest}} and
            \code{\link{varianceForest}} take \code{proposal.probs} and
            \code{n.perturb.cuts}, and \code{forest} \code{treeShift}, of
            their own, defaulting to the control's, and a sampler's
            \code{$setControl} changes them on the forests that state none.
            Binary fits under the probit link that draw
            \code{k} - the default for \code{bart}, \code{dbarts},
            \code{xbart} and the hazard fit - take a further step each
            iteration that rescales the latent variables, the leaf values
            and \code{k} together, drawn from its exact conditional
            distribution. \code{k} and the fit's overall scale mix far
            faster, most where the response is nearly separated, where a
            chain could otherwise hold \code{k} for tens of thousands of
            iterations; the posterior is unchanged. Logistic and negative
            binomial fits that draw \code{k} take a like step in a quarter
            of their iterations, the leaf values and \code{k} rescaled
            together. \code{dbartsControl(rescaleTrees = FALSE)} turns off
            the step in all of them.
            \code{bart} gains a \code{control} argument for
            \code{treeShift} and the other
            \code{\link{dbartsControl}} settings.
      \item Prediction and summaries. \code{fitted} and \code{predict} take
            \code{ci.level} to return credible or prediction intervals.
            \code{predict}'s \code{n.threads} splits the work across draws,
            so single-chain fits parallelize too, with identical results.
            \code{\link{summary.bart}} tabulates the parameters a fit
            sampled, \code{sigma} and the leaf scale (\code{k}, or
            \code{leaf.prior.sd} on a fit whose leaf prior was named by
            \code{sd}), with split R-hat and effective sample sizes, and
            names every one it held fixed, a Student-t df included, on a line
            under the table.
            \code{\link{rhat}} returns the rank-normalized split R-hat of one
            quantity's draws, a matrix of iterations by chains, as
            \code{posterior::rhat} does; call it as \code{dbarts::rhat}.
            \code{extract(type = "loglik")} returns the pointwise
            log-likelihood, for use with WAIC or PSIS-LOO (for example
            \pkg{loo}), and \code{extract} also reads \code{"sigma"},
            \code{"k"}, \code{"leaf.prior.sd"} and \code{"varcount"}:
            draws for a parameter the fit sampled and one number for one it
            held fixed, \code{"sigma"} being 1 on a family with no residual
            scale, and on a fit with several forests \code{"k"} is one
            number per forest and \code{"leaf.prior.sd"} a list of each
            forest's \code{sd}, named by the forests' labels. A fit stores the \code{k} its
            sampler recorded, the \code{leaf.prior} it ran under and the
            scalars it held \code{fixed}. The sampler's
            \code{$\link{samplePriorPredictive}()}
            draws from a model's prior before fitting it, by default at
            the training rows in full, their offset and, on a binomial or
            multinomial count sampler, their trials, and at one trial a
            row at an \code{x.test}; on a multinomial sampler its
            \code{"ppd"} draws a category for a response written as a
            factor and a count vector for one written as a count matrix.
            Runs, predictions and the draws from the prior can be
            interrupted with Ctrl-C.
      \item \code{xbart} runs over the same sampler as \code{bart}, so it
            takes \code{family}, \code{factors}, \code{split.probs}
            (a vector or \code{dart()}), \code{leaf.prior} and sparse
            predictors. Its \code{k} may mix fixed values and hyperpriors
            (\code{k = list(1, 2, chi())}), \code{sd} crossvalidates the
            leaf spread, and \code{parallel} and \code{cl} choose forked,
            socket or caller-supplied workers.
      \item Using dbarts inside a larger sampler. New sampler methods include
            \code{$setActiveRows} (drop rows from the likelihood between
            draws), \code{$setResponseRange} (scale the leaf prior by a range
            you give, not by the response's own),
            \code{$getFitsWithoutOffset}, \code{$getLeafPrior},
            \code{$setLeafPrior}, \code{$getK}, \code{$getVariance}, and per-forest
            readers and setters; an \code{"aft"} sampler's censoring can be
            changed through \code{$setResponse(y, status = )}.
            \code{\link{dbartsDrawLatents}} and \code{dbartsWorkingResponse}
            expose a family's augmentation draws to R. \code{\link{dbartsSpec}}
            resolves a model specification without building a sampler, for
            packages supplying their own design.
            \code{\link{dbartsValidateComposition}} checks by
            simulation-based calibration that a composed sampler targets the
            posterior it claims. The vignette
            \code{vignette("dbarts-as-a-component")} and the help page
            \code{\link{dbarts-embedding}} show worked compositions.
    }
  }
  \subsection{C API}{
    \itemize{
      \item The C++ headers (\code{dbarts/R_C_interface.hpp} and those
            beside it) are removed with the engine they exposed. A package
            compiling against dbarts uses the flat C header
            \code{dbarts/dbarts.h}, whose entry points are reached through
            \code{R_GetCCallable} (or the stubs enabled by defining
            \code{DBARTS_USE_STUBS}) and versioned by
            \code{DBARTS_C_API_MAJOR} and \code{DBARTS_C_API_MINOR}, with
            \code{dbarts_apiHash()} as an opt-in exact-ABI check. The header
            declares no R type and no longer defines \code{USE_FC_LEN_T} or
            includes \code{Rversion.h}; a consumer that needs them includes
            them itself.
      \item A sampler of one forest with constant leaves can be made in C,
            by \code{dbarts_sampler_create} from a
            \code{dbarts_sampler_spec}. For any other, build it in R
            (\code{\link{dbarts}} or \code{\link{dbartsSpec}}) and read its
            handle out of the object's external pointer with
            \code{R_ExternalPtrAddr}. Every function that takes a sampler
            returns a status:
            \code{dbarts_lastErrorMessage} gives the reason for a failure,
            and \code{DBARTS_R_CHECK} raises it in R. The compiler warns
            where a stub's status is not looked at, that of
            \code{dbarts_sampler_destroy} excepted.
            \code{dbarts_sampler_getInfo} reports a sampler's sizes and
            family in one struct. The C entries run the sampler into a
            caller-owned \code{dbarts_results} (initialize it with
            \code{DBARTS_RESULTS_INIT}), swap its response, offset, test
            offset and residual scale (copying them), read its latents and
            residual standard deviations, predict, store
            and print trees, and register a per-draw callback, which names
            the draw's values it reads so that no other is computed, and a
            per-sweep hook, which sets each chain's offset and residual
            scale on the thread running that chain and can draw the level
            the forest shares with group intercepts the caller holds,
            trading one against the other; saving state,
            reading trees and changing predictors or weights go through the
            R methods. See \code{\link{dbarts-embedding}}.
    }
  }
  \subsection{BUG FIXES}{
    \itemize{
      \item \code{bartBT} with \code{keepcall = FALSE} used equal split
            probabilities whatever \code{splitprobs} was given; 0.9-34 did
            the same. It now fits the probabilities it is given.
      \item After \code{fit$fit$run()}, \code{predict(fit, newdata, type =
            "ppd")} drew the noise of the new draws with the sigma of the
            old ones. Each draw now uses its own.
      \item A sampler returned unrun by \code{bart(samplerOnly = TRUE,
            keepTrees = TRUE)} or \code{bartBT(sampleronly = TRUE,
            keeptrees = TRUE)} keeps its trees whatever the burn-in; 0.9-34
            kept them only with no burn-in, and dropped the setting without
            a message otherwise.
      \item The tree change move now satisfies detailed balance. It omitted
            a proposal-density ratio, which biased the trees toward
            predictors with fewer cut points whenever predictors differed in
            their number of cut points, so variable selection in mixed
            continuous and categorical designs, and under DART, is now
            correct.
      \item With \code{useQuantiles = TRUE} (\code{usequants} on
            \code{bartBT}), a predictor with more distinct values than its
            cut points can separate has them spread evenly over the whole
            column. They had been taken at a fixed stride from the bottom,
            which could stop well short of the top, where no tree could
            then split: at the default 100 cut points, a third of the
            distinct values lay above the highest one at 150 distinct
            values, half at 199 and a tenth at 999. Results change for
            nearly every such fit, \code{bartBT}'s included, and likewise
            for a \code{$setPredictor} that updates cut points onto more
            distinct values than the column's cut points could separate,
            which had kept only the lowest ones, with a warning, and now
            derives up to \code{n.cuts} of them. A predictor with no
            more than \code{n.cuts + 1} distinct values, and the default
            \code{useQuantiles = FALSE}, are unaffected.
      \item A predictor's cut points are distinct. A column whose range
            cannot hold \code{n.cuts} distinct equally spaced points gets
            fewer, where 0.9-34 repeated them, and a constant column gets
            one; fits on a column that narrow, or on one with a single
            value beside missing ones, change. A
            \code{$setPredictor} that updates cut points derives up to
            \code{n.cuts} of them from the new values whatever number the
            column held, and no longer stops when they induce fewer.
      \item Under the default \code{useQuantiles = FALSE}, a predictor with
            fewer distinct values than \code{n.cuts} (a 0/1 column, a small
            count, a sparse column, any column on fewer rows than
            \code{n.cuts}) gets one cut point halfway between each pair of
            neighboring values, each chosen in proportion to the width of
            its gap, where 0.9-34 placed \code{n.cuts} equally spaced
            points. A 0/1 column has one cut point where it had 100, no
            proposal moves among cut points that split the same rows, and
            fits with such a column change, \code{bartBT}'s included. Where
            two neighboring values are so close that their halfway point
            rounds onto one of them, the cut point is the lower value, under
            either rule.
      \item \code{$setPredictor}'s \code{updateCutPoints} is one of
            \code{"none"}, \code{"position"} and \code{"value"}: the last
            two derive the cut points again, each split keeping its
            position, as \code{TRUE} did, or moving to the cut point
            nearest its threshold. A logical is taken until dbarts 1.1-0
            with a warning once per session. \code{$setCutPoints} takes
            the same choice as \code{splits}; by position, the default, a
            split's position is rescaled when the number of cut points
            changes, where 0.9-34 kept its index.
      \item The \code{chi(df)} hyperprior on \code{k} samples the degrees of
            freedom asked for; it had sampled \code{chi(2 * df - 1)}.
      \item Observations of weight zero no longer count in the residual
            variance's degrees of freedom, which had biased \code{sigma}
            low. Such an observation is still in the design, as before: it
            occupies a leaf and receives a fitted value.
      \item The starting forest, and trees drawn from the prior by
            \code{$sampleTreesFromPrior}, now follow the sampler's tree
            prior, which excludes empty leaves; they had been drawn without
            that restriction and pruned afterward.
      \item A fixed residual scale, \code{fixed(value)}, given when a
            sampler is created is now held; it had been ignored, and one
            installed through \code{$setModel} had been read as a standard
            deviation.
      \item Prior arguments no longer see internal variables named
            \code{control} and \code{data}, which had shadowed the caller's
            own (as in \code{split.probs = data}).
      \item \code{test} beside a formula is an ordinary argument: a name in it
            is a variable where the call is made, and is looked for in
            \code{data} and beside the formula only where there is none.
            0.9-34 looked there first, so a function that passed on its own
            argument \code{test} predicted at the rows of a variable
            \code{test} of the workspace, where there was one. An
            \code{offset.test} expression is evaluated in \code{test}, then
            in \code{data}, and a name that is no column is a variable where
            the call is made, or failing that beside the formula. A formula
            fit's \code{weights} are evaluated in \code{data} with the
            formula's environment, and otherwise taken as given. They had
            seen internal variables such as \code{x}, and then the global
            environment ahead of the caller's own objects, so
            \code{offset.test = d$o} inside a function could read a global
            \code{d}.
      \item An \code{offset.test} passed through a wrapper's \code{...} is
            read as the wrapper's caller wrote it, as \code{offset} is: a
            name, an expression in \code{offset} or a column of
            \code{test}. 0.9-34 stopped with \dQuote{cannot find test
            offset '..1'}.
      \item An argument written as an expression has one value for the rows of
            a fit, also where it draws random numbers. In 0.9-34
            \code{data = d[sample(nrow(d)), ]} was evaluated two or three
            times, so an \code{offset}, or \code{rbart_vi}'s
            \code{group.by}, that names a column was read from other rows
            than the response was. The rows of \code{test} are others: there
            a \code{weights} or \code{offset} expression is evaluated again.
      \item \code{subset}, \code{weights} and \code{offset} can name columns
            of \code{data} when a wrapper passes them through its \code{...}
            to a formula fit. 0.9-34 stopped, saying \dQuote{..1 used in an
            incorrect context}, or that the column was not found where the
            wrapper wrote the formula.
      \item A name in an \code{offset} expression that is no column of
            \code{data} is looked for beside the formula and then at the
            place of the call, as \code{weights} and \code{subset} were.
            For a call inside a function 0.9-34 took a global variable of
            that name or, with none, could silently leave the offset out.
      \item A text column of a data frame of predictors brings only the
            values of the rows \code{subset} and \code{na.action} keep, as
            on a formula, and so do the indicator columns of a factor.
            0.9-34 made columns for the values of the dropped rows too. The
            draws change where a value is lost, and test data that hold a
            lost value are refused.
      \item An expression given as \code{rbart_vi}'s \code{group.by} or
            \code{group.by.test}, such as \code{g + 1}, is read in
            \code{data} or \code{test} first, as a name is. 0.9-34 looked for
            its variables only outside them. Where a variable outside has the
            name of a column, the column is now used, so the groups and the
            fit change.
      \item \code{xbart}'s RMSE loss on a binary response compares the
            response with the predicted probability (the link applied to
            each posterior draw, then averaged); 0.9-34 compared it with the
            latent scale.
      \item \code{xbart}'s weighted RMSE loss is on the scale of the
            response, and \code{loss = "log"} on a continuous response is an
            error rather than silently computing RMSE.
      \item \code{bartBT} (0.9-34's \code{bart}) keeps its \code{weights}
            on the fit, so \code{extract(type = "ppd")} on a weighted fit is
            no longer computed unweighted.
      \item \code{update} works on a fit made through a wrapper that passes
            its \code{\dots} on to \code{bart}, \code{bartBT}, \code{dbarts}
            or \code{xbart}; it failed with \dQuote{..1 used in an incorrect
            context}.
      \item A data-dependent formula term, such as \code{poly()},
            \code{ns()} or \code{scale()}, is rebuilt on \code{test} and on
            \code{predict}'s \code{newdata} from the training data, as
            \code{predict.lm} rebuilds it; 0.9-34 recomputed it from the new
            rows, so a prediction depended on the other rows given with it.
      \item A formula with no response is refused by \code{bart} and
            \code{xbart}; 0.9-34 failed, or silently fit an all-zero
            response when \code{sigest} was given.
      \item Several inputs that failed with an unrelated low-level error now
            get a clear one: a non-finite response, zero rows, a multi-column
            response to \code{dbartsData}, a sample count that thins to
            zero, a \code{:} or \code{*} term in a formula, heavy thinning
            that drove \code{printEvery} to zero, and \code{predict} on a
            multi-chain fit, or \code{predict(type = "ppd")} on any fit,
            kept without \code{keepTrees}.
      \item The starting estimate of \code{sigma} no longer depends on the
            machine's linear algebra library: an exactly fit response could
            give an estimate of 0, which the sampler then refused. Such an
            estimate is now raised to a floor of \eqn{2^{16}}{2^16} times
            the machine epsilon (about 1.5e-11) times the largest absolute
            response less its offset (under precision weights, each times
            the square root of its weight), below which only rounding
            noise falls; an estimate above the floor, including that of a
            mean far above its spread, is 0.9-34's.
      \item \code{plot.bart}, \code{plot.pd2bart} and tree plots restore the
            caller's graphical parameters.
      \item Sampler methods. \code{$setResponse} and \code{$setData} check
            that a probit response is 0 or 1. A whole-matrix
            \code{$setPredictor} keeps column names, so later by-name column
            updates work. A sampler run more than once with
            \code{keepTrees} replays its saved trees in the order they were
            drawn; they had been rotated against the other results.
      \item \code{pd2bart} on a model with exactly two predictors returns
            one column per grid point, where it averaged over the whole
            grid and \code{plot} then failed.
      \item \code{plot} on a \code{pdbart} result accepts \code{type},
            \code{xlab} and \code{ylab}, which collided with its own.
      \item Arguments given beside a \code{dbartsData} object, which it
            already fixes, such as \code{subset} and \code{weights}, are
            reported in a warning rather than ignored silently.
      \item \code{$setCutPoints} refuses a \code{NaN} cut point.
      \item A predictor whose range is wider than the largest double, such
            as one running from \code{-1e308} to \code{1e308}, gets finite cut
            points and is split on; 0.9-34 never split it under the default
            (uniform) rule.
      \item \code{rbart_vi}'s \code{prior} may name the caller's own
            function, or be passed on by a wrapper, and an unknown name is
            refused by name; only the built-in names worked.
            \code{predict} takes a character or numeric \code{group.by},
            as the fit does; random effects came back empty and unseen
            groups failed.
      \item An \code{n.cuts} above 65533, the most a predictor's grid can
            hold, is an error; 0.9-34 accepted it and could hang.
      \item \code{predict} on a fit kept with \code{keepSampler = TRUE}
            and \code{keepTrees = FALSE} is an error when the fit has more
            than one chain, asking for \code{keepTrees = TRUE}; 0.9-34
            returned the first chain's values and arbitrary numbers for
            the others. A one-chain fit still predicts from its current
            trees.
      \item \code{rbart_vi}: the intercepts are drawn with precision weights
            and start from a sweep of the trees, where a start from prior
            trees could inflate the posterior of \code{tau} many times over
            on a skewed response; with an offset and a test set of the same
            size, a group's intercept is no longer counted twice in the test
            fits; a fit saved and reloaded predicts as before;
            \code{predict} with several chains handles groups the fit did
            not see; a one-chain \code{extract(type = "trees")} works;
            a \code{group.by} naming a variable that is not a column of
            \code{data} is found in the calling environment, as documented,
            where 0.9-34 grouped by the first column of \code{data} without
            a warning; a seeded call leaves
            the random stream as it found it; \code{set.seed}
            reproduces a multithreaded run at the same \code{n.threads};
            a chain that stops with an error on another thread raises
            that error, where 0.9-34 warned and ran every chain again on
            one thread; and the worker processes load the dbarts the
            session loaded, not the first one on their own library paths.
      \item A posterior predictive draw of an \code{rbart_vi} fit, in a
            session with no random seed yet, no longer leaves the session
            on the fit's random numbers.
      \item \code{makeModelMatrixFromDataFrame} keeps the missing value of
            an integer or logical column, or of an integer or logical
            matrix column, as \code{NA}. 0.9-34 turned it into
            -2147483648 in the model matrix, where a double column's
            stayed \code{NA}. A call to the function met it directly, and
            \code{factors = "indicators"} with missing predictors kept
            (\code{na.keepPredictors}) reaches it through a data frame
            that has an integer column holding \code{NA}.
      \item A \code{weights} bound to \code{NULL} draws no warning about
            \code{test}, though none were supplied. 0.9-34 warned that
            weights were not found in \code{test} when \code{test} had no
            response column or a vector \code{offset} was given, and, in
            the matrix interface, that weights are ignored for \code{test}.
            An \code{offset.test} bound to \code{NULL} is no test offset
            in the matrix interface, as with a formula; 0.9-34 refused it
            there as not found.
      \item An integer \code{k}, \code{sigdf} or \code{offset}, as in
            \code{bart(x, y, k = 2L)}, \code{normal(k = 2L)} or
            \code{chisq(3L)}, is the same number as a double, where 0.9-34
            stopped with an error such as \dQuote{k must be of real type if
            NA is not allowable and no default is specified}.
      \item Weights given as a column of \code{test} are read whether or not
            \code{test} has the response column, and whether or not a
            vector \code{offset} was given. 0.9-34 dropped them, with a
            warning that they were not found.
      \item A data frame given as \code{newdata} or \code{test}, or to
            \code{$setTestPredictor}, on a fit made from a numeric matrix
            keeps every column, so a one-row frame, or one with a column
            held at a single value, predicts as the matrix of the same
            values does. 0.9-34 dropped a column constant on those rows and
            stopped with \dQuote{number of columns in 'test' must be equal
            to that of 'x'}.
      \item A data-frame column that is a matrix of characters is an error
            naming the column, at the fit and at predict. 0.9-34 kept its
            first column as a factor and dropped the others, with only R's
            warning that a replacement element had too many rows. A logical
            or numeric matrix column is one predictor per column, as before.
      \item A formula reads a column whose name is not syntactic, such as
            \code{1x}, \code{x-y}, \code{x:y} or \code{if} in a frame
            read with \code{check.names = FALSE}, through \code{y ~ .} or
            written in backticks. 0.9-34 stopped with \dQuote{undefined
            columns selected} unless the name held a space. A name holding a
            backtick or a backslash stopped it whatever else it held.
      \item \code{predict} and \code{test} read such a column by its name. On
            a fit made from a data frame, 0.9-34 read the name as R code and
            stopped, or asked for other variables. So a column named
            \code{log(v)} is read as that column: give \code{newdata} the
            column under that name; its source is no longer used.
            \code{pdbart} and \code{pd2bart} now find a predictor given
            unquoted, also one whose name is a function's, such as \code{t} or
            \code{c}, and \code{model.frame} works on a fit whose response has
            such a name.
      \item New rows are read by place where a data frame \code{x} has
            column names that are empty, missing or repeated and the new rows
            have the same names; 0.9-34 stopped on them there.
      \item Two variables of a formula with one name, such as \code{log(x)}
            beside a column \code{`log(x)`}, and a response named
            \code{(weights)} are refused at the fit, with a message that says
            why, as is a response named \code{(offset)} given beside an
            offset.
      \item \code{predict} on an \code{rbart_vi} fit warns that \code{ci.level}
            and any other argument it does not take are disregarded, as
            \code{fitted} does. 0.9-34 dropped them without a word.
      \item \code{dbarts} takes a control of a class that extends
            \code{dbartsControl}, made from one with \code{new}. 0.9-34
            stopped with \dQuote{cannot replicate NULL to a non-zero length}.
      \item A sampler recovers, within 100 iterations, from an offset or a
            response far larger than its fits. After one iteration with an
            offset near \code{1e16}, 0.9-34 went on reporting fits, and
            drawing \code{sigma} from them, that differed from the sum of its
            trees, also once the offset was back to an ordinary size.
    }
  }
}
\section{CHANGES IN VERSION 0.9-34}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item `setPredictor` accepts `forceUpdate = "partial"`, installing a column
            one observation at a time and rolling back only those that would empty
            a node.
      \item `updatePredictorPerObservationJointly` applies a `"partial"`-style update across several
            samplers at once, installing an observation only when it keeps every
            sampler's nodes non-empty.
      \item The `getTrees` method of a sampler accepts `current = TRUE` to return
            the live working trees (the current sampler position) even when
            `keepTrees` is `TRUE`, rather than the saved samples.
      \item `getTrees` and `extract(., "trees")` accept a `newdata` matrix, routing
            those observations through each tree so the `n` column counts them
            instead of the training data.
    }
  }
  \subsection{C API}{
    \itemize{
      \item Added `dbarts_getTreesCountingData`, which routes a supplied matrix
            through the trees for the `newdata` feature above.
      \item `dbarts_getTrees` gained a trailing `useLiveTrees` argument (for the
            `current = TRUE` feature); callers linking to dbarts must update.
    }
  }
  \subsection{BUG FIXES}{
    \itemize{
      \item `copy` now works for samplers with a stored state.
      \item Fixed reading a saved tree back from binary IO, which recursed with
            the writing routine instead of the reading one.
      \item Fixed installation under R-devel, where \code{RNGkind} gained an
            additional \code{binom.kind} argument and the code that parsed
            its body via \code{deparse} produced invalid R once the
            deparsed header spanned two lines. Fix thanks to Brian King
            (PR #81).
      \item Replaced a \code{std::bit_cast} cast used when registering the
            \code{.Call} interface with a plain \code{DL_FUNC} cast; Apple
            clang 14.0.3 on Intel macOS accepts \code{-std=gnu++20} but its
            libc++ lacks \code{std::bit_cast}, so compilation failed. Fix
            thanks to Brian King (PR #81).
      \item Fixed multi-chain and multi-threaded runs under R-devel, which
            warned that \code{.Random.seed} was not a valid integer and fell
            back to seeding from the clock, so that \code{set.seed} no longer
            controlled their results. R's new \code{binom.kind} field pushed
            the encoded value past the bound used to validate it; the uniform
            and standard normal kinds that dbarts uses are now validated
            individually and any further fields R encodes are ignored.
      \item The fallback used to validate \code{rngKind} when the arguments of
            \code{RNGkind} cannot be read no longer fails in a session that has
            yet to use the random number generator, and now restores the
            generator's state and all of its kinds afterwards.
      \item Slot and attribute temporaries in the \code{.Call} interface are now
            protected across the calls that can allocate, as reported by
            \code{rchk}'s static analysis of the protection stack.
    }
  }
}
\section{CHANGES IN VERSION 0.9-31}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item \code{predict} now accepts a \code{n.threads} argument and will use native
            threads to parallelize the saved-tree replay, one task per chain.
            (The chain axis is the 0.9-x one; 1.0-0 partitions per chain and
            posterior draw instead, and the argument's spelling is unchanged.)
    }
  }
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item When running with multiple threads, threads no longer persist after
            \code{run}ing or \code{predict}ing and will be re-created on the next call.
            Prior to this, threads were initialized at object creation and
            would run in the background for the life-cycle of the sampler
            object, waiting for work. To prevent frequent stopping/starting of
            threads, new sampler-object functions \code{startThreads()} and
            \code{stopThreads()} have been added that can bookend sampling or
            prediction loops. 
    }
  }
  \subsection{BUG FIXES}{
    \itemize{
      \item \code{rbart_vi} no longer fails when there are multiple out-of-sample
            grouping factors in test data. Bug report thanks to github user
            drcthal.
      \item Should now correctly install on non-Mac OS arm64 systems. Bug
            report thanks to Bob Dröge.
      \item \code{rbart_vi} now works when \code{k} is a variable. Bug report thanks
            to Bruno Tancredi.
    }
  }
}
\section{CHANGES IN VERSION 0.9-29}{
  \subsection{BUG FIXES}{
    \itemize{
      \item \code{dbarts} now works to initialize a sampler for binary outcomes when
            \code{resid.prior} is left at its default. Bug report thanks to github
            user LennMass.
      \item Installs correctly on Alpine Linux. Bug report thanks to Sebastian
            Meyer.
    }
  }
}
\section{CHANGES IN VERSION 0.9-27}{
  \subsection{BUG FIXES}{
    \itemize{
      \item Fixed an error in sampler when setting test offsets when there
            was only a single test observation.
    }
  }
}
\section{CHANGES IN VERSION 0.9-24}{
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item Issues a warning instead of failing when weights are present in
            training data but not present in test. Suggestion thanks to
            github user Pentaonia (Loubert).
    }
  }
}
\section{CHANGES IN VERSION 0.9-23}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item No longer depends on gfortran.
      \item Uses SIMD instructions on M1 Macs.
      \item Added experimental \code{callback} functionality to
            \code{rbart_vi}.
    }
  }
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item Custom loss functiosn for \code{xbart} now require an additional
            weights argument.
    }
  }
  \subsection{BUG FIXES}{
    \itemize{
      \item Fixed a multithreaded issue leading to inconsistent results
            with \code{xbart}.
      \item \code{rbart_vi} should now correctly use default arguments.
      \item \code{rbart_vi} now works with \code{keepTrainingFits} as false.
      \item Weighted binary responses sample latent variables from the
            correct distribution.
      \item Extracting the values from the posterior predictive distribution
            for models with weights now incorporates them into the variance.
      \item Weighted values are considered in loss functions for
            crossvalidation.
    }
  }
}
\section{CHANGES IN VERSION 0.9-21}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item \code{extract} now accepts as a type \code{"trees"}, which
            allows for easier inspection of models fit with
            \code{"keepTrees"} as \code{TRUE}.
      \item \code{print} generics now exist for \code{bart} and \code{rbart}
            fits; implementation thanks to Emil Hvitfeldt.
      \item \code{xbart} now accepts a \code{seed} argument to enhance
            reproducibility.
      \item \code{bart}/\code{bart2} (and \code{dbarts} through its
            \code{tree.prior} argument) accept \code{splitprobs}/
            \code{split.probs} which controls the prior probability that any
            variable is used when splitting observations.
    }
  }
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item \code{fitted} for \code{rbart_vi} models now uses a C++
            implementation for the expected value that uses less memory
            and is faster.
    }
  }
  \subsection{BUG FIXES}{
    \itemize{
      \item \code{xbart} for binary outcomes with log loss no longer returns
            NaN when some subset of the response is perfectly predicted by the
            covariates. Bug report thanks to Marcela Veselkova.
    }
  }
}
\section{CHANGES IN VERSION 0.9-20}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item \code{dbarts} now exposes access to the underlying proposal
             rules and their probabilities through its \code{proposal.probs}
             argument. \code{bart2} response to the same argument, while
             \code{bart} uses \code{proposalprobs}.
      \item \code{bart}, \code{bart2}, and \code{rbart_vi} accept a
             \code{seed} argument that will yield reproducible results, even
             when running with multiple threads and multiple chains.
    }
  }
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
       \item The interface registered under \code{R_RegisterCCallable} has
             changed to reflect proper fixed hyperpriors for \code{k}.
       \item Samples of the end-node sensitivity parameter, \code{k},
             are returned by \code{rbart_vi} when it modeled.
       \item Burn-in samples of the end-node sensitivity parameter,
             \code{k}, are included in the results of \code{bart},
             \code{bart2}, and \code{rbart_vi}.
       \item \code{rbart_vi} will now look for \code{group.by} and
             \code{group.by.test} in the \code{data} and \code{test} arguments
             before looking in the \code{formula} or calling environments.
     }
  }
  \subsection{BUG FIXES}{
    \itemize{
      \item Fix for \code{k} mixing across chains when running multithreaded
            and with \code{k} being modeled. Bug report thanks to Noah
            Greifer.
      \item Fix for \code{xbart} with \code{method = "k-fold"} when data
            not evenly divided by number of folds. Rug report thanks to Jesse
            (@ALEXLANGLANG on Github).
      \item Sampler method \code{getLatents} and corresponding C function now
            add user supplied offset to result.
      \item Saved, flattened trees now correctly partition observations on
            left and right.
    }
  }
}
\section{CHANGES IN VERSION 0.9-19}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item Samplers now have method \code{sampleNodeParametersFromPrior}.
            When used in conjunction with \code{sampleTreesFromPrior} allow
            the model to fully make predictions from the prior distribution.
      \item \code{dbartsControl} (and now \code{bart}/\code{bart2} through
            \code{...}) now accept \code{rngSeed} argument. This can be used
            to generate reproducible results with multiple threads. It should
            only be used for testing, as the thread-specific pRNGs are seeded
            using sequential draws from a pRNG created with the user-supplied
            seed.
      \item C interface supports \code{dbarts_createStateExpression} and 
            \code{dbarts_initializeState} which can be used to re-create
            samplers that were allocated using forked multithreading.
      \item C interface also supports \code{dbarts_predict},
            \code{dbarts_setControl}, and \code{dbarts_printTrees}.
      \item Exports \code{makeTestModelMatrix} to allow package authors to
            create test data at a later point from training data.
    }
  }
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item \code{varcount} for \code{bart} fits now has dimnames set.
      \item \code{residuals} generic added to \code{bart} and \code{rbart_vi}.
    }
  }
  \subsection{BUG FIXES}{
    \itemize{
      \item Parallelization for \code{rbart} now creates the correct
            number of chains.
      \item Should now compile on non-x86 architectures. Report thanks to
            Lars Viklund.
      \item Fixed hang when \code{verbose = TRUE} for multiple threads and
            multiple chains. Report thanks to Noah Greifer.
      \item Fixed potential memory access errors when recreating sample from
            saved state.
      \item Correctly de-serializes saved tree structure.
    }
  }
}
\section{CHANGES IN VERSION 0.9-18}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item Sampler now explicitly supports \code{setSigma} for use in 
            hierarchical models.
      \item Sampler function \code{setOffset} has an additional argument
            of \code{updateScale}. When the response is continuous and
            \code{updateScale} is \code{TRUE}, the implicit scaling,
            effecting the node parameters' variance, is adjusted to match
            the range of the new data. This optionally reverts the change
            of version 0.9-13 with the intention of being used only during
            warmup when using an offset that is itself being sampled.
    }
  }
  \subsection{BUG-FIXES}{
    \itemize{
      \item Extraneous print line from debugging 0.9-17.
      \item Eliminated two race conditions from multithreaded crossvalidation.
            Report thanks to Ignacio Martinez.
      \item Eliminated garbage read on construction of crossvalidation sampler,
            removing inconsistencies across multiple runs with the same starting
            seed.
      \item \code{makeModelMatrixFromDataFrame} now converts character vectors
            to factors instead of dropping them. Report thanks to Colin Carlson.
    }
  }
}
\section{CHANGES IN VERSION 0.9-17}{
  \subsection{BUG-FIXES}{
    \itemize{
      \item Memory leak for \code{predict} when \code{keepTrees} is \code{FALSE}.
    }
  }
}
\section{CHANGES IN VERSION 0.9-16}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item Added \code{extract} and \code{fitted} generics for \code{bart}
            models. Respects \code{"train"} and \code{"test"} sets of
            observations while returning \code{"ev"} - samples from the
            posterior of the individual level expected value, \code{"bart"}
            - the sum of trees component; same as \code{"ev"} for linear
            models but on the probit scale for binary ones, and \code{"ppd"}
            - samples from the posterior predictive distribution. To synergize
            with \code{fitted.glm}, \code{"response"} can be used as a synonym
            for \code{"ev"} and \code{"link"} can be used as a synonym for
            \code{"bart"}.
    }
  }
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item \code{predict} for \code{bart} models with binary outcomes returns
            a result on the probability scale, not probit. The argument
            \code{value} is deprecated - use \code{type} instead.
      \item \code{predict} further conforms to the same system of arguments as
            \code{extract} and \code{fitted}.
    }
  }
  \subsection{BUG-FIXES}{
    \itemize{
      \item \code{xbart} with a k-hyperprior should no longer crash. Report thanks
             to Colin Carlson.
    }
  }
}
\section{CHANGES IN VERSION 0.9-14}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item Fits from \code{rbart_vi} now work with generics \code{fitted},
            \code{extract}, and \code{predict}. \code{extract} retrieves
            samples from the posterior distribution for the training and test
            samples, \code{fitted} applies averages across those samples,
            while \code{predict} can be used to obtain values for completely
            new observations.
    }
  }
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item \code{predict} for \code{rbart_vi} takes value "ev" instead of "post-mean"
            to clarify what is being returned, i.e. samples from the posterior 
            distribution of the observation-level expected values.

    }
  }
  \subsection{BUG-FIXES}{
    \itemize{
      \item \code{save}/\code{load} should work correctly. Report thanks to Jeremy Coyle.
    }
  }
}
\section{CHANGES IN VERSION 0.9-13}{
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item \code{predict} now works when trees aren't saved, for use in testing
            Metropolis-Hasting proposals.
      \item The \code{offset} slot no longer changes the relative scaling of the
            response. This stabilizes predictions across iterations. For a semantic
            where the scaling does change, use \code{setResponse} instead.
    }
  }
}
\section{CHANGES IN VERSION 0.9-12}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item Varying intercepts model for probit regression.
    }
  }
}
\section{CHANGES IN VERSION 0.9-10}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item A hyperpriors for \code{k} has now been implemented. Passing
            \code{k = chi(degreesOfFreedom, scale)} now penalizes small values of
            \code{k}, encouraging more shrinkage.
    }
  }
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item Hyperprior of \code{chi(1.25, Inf)} is now default for \code{bart2}
            with binary outcomes. The default accuracy should improve substantially.
    }
  }
  \subsection{BUG-FIXES}{
    \itemize{
      \item \code{xbart} divides data correctly with random subsampling.
    }
  }
}
\section{CHANGES IN VERSION 0.9-9}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item More control over cut points has been added. It is now possible to specify
            the cut points for a variable once and subsequently change that predictor
            without also modifying the cuts using \code{sampler$setCutPoints} and
            \code{sampler$setPredictor}.
      \item \code{sampler$getTrees} implemented to get a flattened, depth-first down
            left traversal of the trees.
    }
  }
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item For \code{sampler$setPredictor}, an argument specifies whether or not to
            rollback or force the change if the new data would result in a leaf
            having 0 observations.
      \item \code{pdbart} and \code{pd2bart} now work with formula/data specifications,
            as well as taking models or samplers that have previously stored trees.
    }
  }
  \subsection{OPTIMIZATIONS}{
    \itemize{
      \item Stores \code{x} as integer matrix of the max of which cut point an observation is
            to the left of, by default using 16 bit integers. Limited to 65535 cut points.
            That can be increased with some special compilation instructions.
      \item Uses CPU dispatch and SIMD instructions for some operations. This and the integer
            \code{x} make BART about 30\% faster on datasets of around 10k observations.
      \item Saved trees are stored using significantly less memory.
    }
  }
}
\section{CHANGES IN VERSION 0.9-8}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item \code{plot} now works for fits from \code{rbart_vi}.
    }
  }
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item \code{rbart_vi} new reports \code{varcount}.
      \item \code{bart2} now defaults to not storing trees due to the memory cost.
      \item \code{bart2} now defaults to using quantile rules to decide splits.
    }
  }
  \subsection{BUG-FIXES}{
    \itemize{
      \item \code{predict} for binary outcomes now correct.
      \item Fix for verbose multithreading on Linux, reported by @ignacio82 on github.
      \item General improvements to slice sampler in \code{rbart_vi} thanks to reports from Yutao Liu.
      \item \code{sampler$plotTree} now handles multiple chains correctly.
      \item Negative log loss for \code{xbart} with binary outcomes should now be computed correctly.
    }
  }
}
\section{CHANGES IN VERSION 0.9-2}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item \code{rbart_vi} fits a simple varying intercept, random effects model.
    }
  }
}
\section{CHANGES IN VERSION 0.9-0}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item Now natively supports multiple chains running in parallel.
      \item Objects fit by \code{bart} can be used with the predict generic
      when instructed to save the trees.
      \item New function \code{bart2} introduced, similar to \code{bart} but with
      more efficient default parameters.
    }
  }
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item \code{dbartsControl} has had two parameters renamed: \code{numSamples}
      is now \code{defaultNumSamples} and \code{numBurnIn} is now
      \code{defaultNumBurnIn}.
      \item \code{dbartsControl} supports parameters \code{runMode},
      \code{n.chains}, \code{rngKind} and \code{rngNormalKind}.
      \item In the C interface, a new function (\code{setRNGState}) has been
      added to specify the states of the random number generators, of which there
      is now one for every chain.
      \item State objects saved by the handles no longer contain the total
      fits, since they can be rebuild from the tree fits. States are also lists
      of objects now, with one corresponding to each chain. Tree fits and strings
      are matrices corresponding to the number of trees and saved samples.
    }
  }
}
\section{CHANGES IN VERSION 0.8-6}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item random subsampling crossvalidation (\code{xbart}) has been implemented
      in C++. Refits model using current set of trees for changes in
      hyperparameters \code{n.trees}, \code{k}, \code{power}, and \code{base}.
      Natively parallelized.
      \item Rudimentary tree plotting added to sampler (\code{sampler$plotTree}).
      \item Exported \code{dbartsData} as a way of constructing data objects
      and setting the data seen by the sampler all at once. Sampler now supports
      \code{sampler$setData()}.
    }
  }
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item \code{keepevery} argument to \code{bart} matches \code{BayesTree}.
      \item \code{bart} now has argument \code{keepcall} to suppress
      storing the call object.
      \item \code{bart} now accepts a \code{weights} argument.
      \item \code{MakeModelMatrixFromDataFrame} now implemented in C, supports
      an argument for tracking/keeping dropped values from factors.
    }
  }
  \subsection{BUG-FIXES}{
    \itemize{
      \item Usage of weights was causing incorrect updates to posterior for
      \eqn{\sigma^2}.
      \item Should now JIT byte compile correctly.
      \item Cuts derived from quantiles should now be valid.
    }
  }
}    
\section{CHANGES IN VERSION 0.8-4}{
  \subsection{NEW FEATURES}{
    \itemize{
      \item Uses a rejection sampler to simulated binary latent variables
      (CP Robert 2009, http://arxiv.org/pdf/0907.4010.pdf). Code thanks to
      Jared Murray.
      \item Now encapsulates its own random number generator, so that the C++
      objects can safely be used in parallel. Shouldn't affect pure-R users 
      unless their RNG has non-exported state (i.e. Box-Muller normal kind).
      \item Includes a \code{offset.test} vector that can be controlled 
      independently of the \code{offset} vector, but in general inherits
      behavior from it. Set at creation with \code{dbarts()} or after
      with \code{setTestOffset} or \code{setTestPredictorAndOffset}.
    }
  }
  \subsection{USER-VISIBLE CHANGES}{
    \itemize{
      \item By default, no longer attempts to obtain identical results as
      BayesTree. To recover this behavior, compile from source with 
      \code{configure.args = "--enable-match-bayes-tree"}.
      \item Changing the entirety of the test matrix using \code{setTestPredictor}
      no longer allowed. Use \code{setTestPredictors} instead.
      \item Changing the predictor can now result in failure if the covariates
      would leave an end-node empty. \code{setPredictor} returns a logical
      as to success.
      \item Saved \code{dbarts} objects may not be compatible and should be
      re-created to be sure of valdity.
      \item Now requires R versions >= 3.1.0.
    }
  }
  \subsection{BUG FIXES}{
    \itemize{
      \item Corrected binary latent variable sampler and no longer multiply
      adds offset (reported by Jared Murray).
      \item Relatively embarassing bug related to loop-unrolling when \code{n mod 5 != 0}
      fixed.
      \item Correct aggregation of results for multithreaded variance calculations.
      \item More equitably distributed tasks across multiple threads.
      \item Makevars tweaked to allow compilation on Ubuntu.
    }
  }
}
\section{CHANGES IN VERSION 0.8-3}{
  \itemize{
  	\item Initial public release.
  }
}
