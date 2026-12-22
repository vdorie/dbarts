# 'subset' on a multinomial fit: the fit on the rows kept is the fit on those
# rows taken by hand, for every shape a response and its companions take.

`%not_in%` <- function(x, table) !(x %in% table)

set.seed(11)
n <- 60L
x <- cbind(x1 = rnorm(n), x2 = runif(n))
labels <- factor(sample(c("a", "b", "c"), n, TRUE))
counts <- cbind(a = rpois(n, 2), b = rpois(n, 1), c = rpois(n, 2) + 1)
offsets <- matrix(rnorm(3L * n, 0, 0.3), n, 3L)
colnames(offsets) <- c("a", "b", "c")
weights <- rep_len(c(1, 2, 0, 3), n)
x.test <- x[1:7, ] + 0.1
offsets.test <- offsets[1:7, ]

# the call is written out as given: 'weights' and 'subset' are read by name
fit <- function(...) {
  call <- match.call(expand.dots = TRUE)
  call[[1L]] <- quote(bart)
  settings <- list(
    family = "multinomial",
    n.trees = 5L,
    n.samples = 6L,
    n.burn = 3L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 5L,
    verbose = FALSE,
    keepTrees = TRUE
  )
  # a setting the call writes itself stands
  for (name in setdiff(names(settings), names(call))) {
    call[[name]] <- settings[[name]]
  }
  eval(call, parent.frame())
}
same <- function(a, b) {
  for (name in c("yhat.train", "yhat.test", "y", "offset", "varcount")) {
    # row names follow the rows taken, so values alone are compared
    expect_identical(unname(a[[name]]), unname(b[[name]]), info = name)
  }
}

# the forms 'subset' takes, against the rows they select
for (rows in list(
  seq_len(n) <= 40L,
  c(1:30, 41:50),
  -(1:15),
  c(40:1, 45L)
)) {
  kept <- seq_len(n)[rows]
  same(
    fit(x, labels, subset = rows, test = x.test),
    fit(x[kept, ], labels[kept], test = x.test)
  )
}
whole <- fit(x, labels, test = x.test)
expect_identical(
  dim(fit(x, labels, subset = 1:40, test = x.test)$yhat.test),
  dim(whole$yhat.test)
)
same(fit(x, labels, subset = NULL, test = x.test), whole)

# factor, counts, offset matrix, offset of the test rows and weights together
kept <- 1:40
for (y in list(labels, counts)) {
  yKept <- if (is.matrix(y)) y[kept, ] else y[kept]
  same(
    fit(
      x,
      y,
      subset = kept,
      offset = offsets,
      weights = weights,
      test = x.test,
      offset.test = offsets.test
    ),
    fit(
      x[kept, ],
      yKept,
      offset = offsets[kept, ],
      weights = weights[kept],
      test = x.test,
      offset.test = offsets.test
    )
  )
}
# 'offset.test = offset' names the training offset of the rows kept
same(
  fit(
    x,
    labels,
    subset = kept,
    offset = offsets,
    test = x[kept, ],
    offset.test = offset
  ),
  fit(
    x[kept, ],
    labels[kept],
    offset = offsets[kept, ],
    test = x[kept, ],
    offset.test = offsets[kept, ]
  )
)

# a row with no label among those kept, and an NA in the subset itself, are
# dropped by na.action, after 'subset'
holes <- labels
holes[c(3L, 9L)] <- NA
indexed <- c(1:30, NA)
taken <- setdiff(1:30, c(3L, 9L))
for (action in list(na.keepPredictors, na.omit)) {
  a <- fit(x, holes, subset = indexed, offset = offsets, na.action = action)
  b <- fit(x[taken, ], labels[taken], offset = offsets[taken, ])
  expect_identical(unname(a$yhat.train), unname(b$yhat.train))
  expect_identical(unname(a$y), unname(b$y))
}

# dbarts() drops the rows with a missing response from those 'subset' took,
# in the order it took them, a binomial's two columns alike
outcomes <- cbind(rpois(n, 2) + 1L, rpois(n, 2))
outcomes[c(3L, 9L), 1L] <- NA
for (case in list(
  list(y = holes, family = "multinomial"),
  list(y = outcomes, family = "logistic")
)) {
  for (rows in list(n:1, 1:20)) {
    sampler <- dbarts(x, case$y, family = case$family, subset = rows)
    left <- rows[rows %not_in% c(3L, 9L)]
    expect_identical(
      unname(dbarts:::dataPredictors(sampler$data)[, 1L]),
      unname(x[left, 1L]),
      info = case$family
    )
  }
}

# the formula route reads 'subset' among the data's columns, as every formula
# fit does, the response, weights and offset cut with the rows
frame <- data.frame(y = labels, x, w = weights)
kept <- which(frame$x1 > -0.3)
for (action in list(na.keepPredictors, na.omit)) {
  same(
    fit(
      y ~ x1 + x2,
      frame,
      subset = x1 > -0.3,
      offset = offsets,
      weights = w,
      na.action = action
    ),
    fit(
      y ~ x1 + x2,
      frame[kept, ],
      offset = offsets[kept, ],
      weights = w,
      na.action = action
    )
  )
}
countFrame <- data.frame(counts, x)
same(
  fit(cbind(a, b, c) ~ x1 + x2, countFrame, subset = 1:40),
  fit(cbind(a, b, c) ~ x1 + x2, countFrame[1:40, ])
)
# names of rows select them, as for every formula fit
rownames(frame) <- paste0("r", seq_len(n))
same(
  fit(y ~ x1 + x2, frame, subset = paste0("r", 1:40)),
  fit(y ~ x1 + x2, frame[1:40, ])
)
# a subset that draws its rows draws them once
set.seed(3)
drawn <- sample(n, 40L)
set.seed(3)
a <- fit(y ~ x1 + x2, frame, subset = sample(n, 40L))
expect_identical(unname(a$y), labels[drawn])
set.seed(3)
a <- fit(x, labels, subset = sample(n, 40L))
expect_identical(unname(a$y), labels[drawn])
# 'weights' and 'subset' forwarded through a wrapper's dots are read where
# they were written, as the gaussian fit reads them
forwarding <- function(...) {
  bart(
    ...,
    family = "multinomial",
    n.trees = 5L,
    n.samples = 6L,
    n.burn = 3L,
    n.chains = 1L,
    n.threads = 1L,
    seed = 5L,
    verbose = FALSE,
    keepTrees = TRUE
  )
}
byHand <- fit(y ~ x1 + x2, frame[1:30, ], weights = w)
local({
  writtenHere <- 1:30
  heldHere <- frame$w
  same(forwarding(y ~ x1 + x2, frame, weights = w, subset = 1:30), byHand)
  same(
    forwarding(y ~ x1 + x2, frame, weights = heldHere, subset = writtenHere),
    byHand
  )
  same(forwarding(y ~ x1 + x2, frame[1:30, ], weights = w), byHand)
  expect_identical(
    length(forwarding(y ~ x1 + x2, frame, subset = writtenHere)$y),
    30L
  )
  same(
    forwarding(x, labels, weights = heldHere, subset = writtenHere),
    fit(x[1:30, ], labels[1:30], weights = frame$w[1:30])
  )
})
# a name only the calling frame holds is not found for a formula written
# elsewhere, as on a gaussian fit and lm()
writtenOutside <- y ~ x1 + x2
local({
  onlyHere <- 1:30
  expect_error(
    fit(writtenOutside, frame, subset = onlyHere),
    "object 'onlyHere' not found"
  )
})

# a category no kept row holds stays a category, as dbarts() keeps it
noC <- which(labels != "c")
a <- fit(x, labels, subset = noC)
expect_identical(a$levels, c("a", "b", "c"))
expect_identical(levels(a$y), c("a", "b", "c"))
same(a, fit(x[noC, ], labels[noC]))
a <- fit(y ~ x1 + x2, frame, subset = y != "c")
expect_identical(a$levels, c("a", "b", "c"))
# text declares no categories, so it has those of the rows kept, and at every
# door the fit is that of those rows taken by hand
text <- as.character(labels)
textFrame <- data.frame(y = text, x)
kept <- which(text != "c")
for (rows in list(kept, text != "c", -which(text == "c"), rev(kept))) {
  taken <- seq_len(n)[rows]
  a <- fit(x, text, subset = rows, test = x.test)
  expect_identical(a$levels, c("a", "b"))
  same(a, fit(x[taken, ], text[taken], test = x.test))
}
# a one-column character matrix, and a factor made of the text by hand
same(fit(x, matrix(text), subset = kept), fit(x[kept, ], text[kept]))
same(
  fit(y ~ x1 + x2, textFrame, subset = y != "c"),
  fit(y ~ x1 + x2, textFrame[kept, ])
)
# family = "auto" judges the response after 'subset'
four <- rep_len(c("a", "b", "c", "d"), n)
a <- fit(x, four, subset = four != "d", family = "auto")
expect_identical(a$levels, c("a", "b", "c"))
same(a, fit(x[four != "d", ], four[four != "d"], family = "auto"))
same(
  fit(y ~ x1 + x2, data.frame(y = four, x), subset = y != "d", family = "auto"),
  a <- fit(y ~ x1 + x2, data.frame(y = four, x)[four != "d", ])
)
# two values of text are then refused as the rows taken by hand are
twoValues <- "a character response does not say which value is the success"
expect_error(fit(x, text, subset = kept, family = "auto"), twoValues)
expect_error(fit(x[kept, ], text[kept], family = "auto"), twoValues)
expect_error(
  fit(y ~ x1 + x2, textFrame, subset = y != "c", family = "auto"),
  twoValues
)
# a matrix that holds counts on the rows kept is read as counts, the rows left
# out not being read; a formula's cbind() alike
fractions <- counts + 0
fractions[41:n, 1L] <- 0.5
a <- fit(x, fractions, subset = 1:40, family = "auto")
same(a, fit(x[1:40, ], fractions[1:40, ], family = "auto"))
same(fit(x, fractions, subset = 1:40), a)
same(
  fit(
    cbind(a, b, c) ~ x1 + x2,
    data.frame(fractions, x),
    subset = 1:40,
    family = "auto"
  ),
  fit(cbind(a, b, c) ~ x1 + x2, data.frame(fractions, x)[1:40, ])
)
# under "auto" too a subset that draws its rows is one draw
set.seed(3)
drawn <- sample(n, 40L)
set.seed(3)
a <- fit(x, four, subset = sample(n, 40L), family = "auto")
expect_identical(as.character(a$y), four[drawn])
set.seed(3)
a <- fit(
  y ~ x1 + x2,
  data.frame(y = four, x),
  subset = sample(n, 40L),
  family = "auto"
)
expect_identical(as.character(a$y), four[drawn])

# dbarts() and dbartsData() alike
control <- dbartsControl(
  n.chains = 1L,
  n.threads = 1L,
  n.trees = 5L,
  updateState = FALSE,
  verbose = FALSE
)
draws <- function(...) {
  set.seed(5)
  dbarts(..., control = control)$run(2L, 3L)$train
}
expect_identical(
  draws(x, text, subset = kept, family = "multinomial"),
  draws(x[kept, ], text[kept], family = "multinomial")
)
expect_identical(
  dim(draws(x, text, subset = kept, family = "multinomial"))[2L],
  2L
)
expect_identical(
  draws(x, fractions, subset = 1:40),
  draws(x[1:40, ], fractions[1:40, ])
)
expect_error(draws(x, text, subset = kept), twoValues)
for (design in list(x, Matrix::Matrix(x, sparse = TRUE))) {
  data <- dbartsData(design, text, subset = kept)
  expect_identical(data@response.levels, c("a", "b"))
  expect_identical(data@response.n.levels, 2L)
  expect_identical(data@y, dbartsData(x[kept, ], text[kept])@y)
}

# the sampler takes the same rows
a <- fit(x, labels, subset = 1:40, samplerOnly = TRUE)
expect_identical(a$data@rows, 1:40)

# refused as the other families refuse it
refused <- "'subset' selects rows outside the data, which has 60 rows"
expect_error(fit(x, labels, subset = 1:70), refused, fixed = TRUE)
# row names select rows through a formula only, and the message says so
rowNamed <- x
rownames(rowNamed) <- paste0("r", seq_len(n))
byName <- paste0(
  "'subset' cannot use row names here; row names work only with a formula. ",
  "Give row numbers or a logical vector"
)
expect_error(fit(x, labels, subset = "1"), byName, fixed = TRUE)
expect_error(fit(rowNamed, labels, subset = "r1"), byName, fixed = TRUE)
expect_error(draws(rowNamed, labels, subset = "r1"), byName, fixed = TRUE)
expect_error(draws(rowNamed, x[, 1L], subset = "r1"), byName, fixed = TRUE)
expect_error(
  dbartsData(rowNamed, x[, 1L], subset = "r1"),
  byName,
  fixed = TRUE
)
expect_error(fit(y ~ x1 + x2, frame, subset = 1:70), refused, fixed = TRUE)
expect_error(
  fit(y ~ x1 + x2, frame, subset = x1 > 100),
  "empty 'subset' specified",
  fixed = TRUE
)
expect_error(
  fit(x, labels, subset = 1:40, offset = offsets[1:40, ]),
  "'offset' must have the same number of rows as 'y' has elements",
  fixed = TRUE
)
