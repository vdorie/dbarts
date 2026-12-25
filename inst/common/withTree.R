# A state with tree 1 of a chain's forest replaced by a hand-built one in
# pre-order: vars holds a column, counted from one, for a split and -1 for a
# leaf, values a threshold or a leaf value, and flags 2 for a split on a
# threshold, plus 1 where it sends a missing value right.
withTree <- function(
  state,
  vars,
  values,
  chain = 1L,
  flags = ifelse(vars > 0, 2L, 0L),
  forest = 1L
) {
  index <- forest
  forest <- state[[chain]]$forests[[index]]
  first <- seq_len(forest$tree.sizes[1L])
  forest$tree.vars <- c(as.integer(vars), forest$tree.vars[-first])
  forest$tree.values <- c(
    writeBin(as.double(values), raw()),
    forest$tree.values[-seq_len(8L * length(first))]
  )
  forest$tree.flags <- c(as.raw(flags), forest$tree.flags[-first])
  forest$tree.sizes[1L] <- length(vars)
  state[[chain]]$forests[[index]] <- forest
  state
}
# Five nested splits on a column at points of the state's grid, the largest at
# the root: more than a grid of four points or fewer can hold.
withStackedTree <- function(state, column) {
  cuts <- attr(state, "cutPoints")[[column]]
  at <- cuts[ceiling(length(cuts) * c(0.62, 0.56, 0.5, 0.44, 0.38))]
  withTree(
    state,
    rep(c(column, -1L), c(5L, 6L)),
    c(at, 0.01, -0.02, 0.03, -0.01, 0.02, -0.03)
  )
}
