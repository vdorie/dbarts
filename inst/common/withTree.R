# Tree 1 of a stored block, whose fields start with prefix ("tree" for a mean
# forest, "variance" for the variance forest), in pre-order: vars holds a
# column, counted from one, for a split and -1 for a leaf, values a threshold or
# a leaf value, and flags 2 for a split on a threshold, plus 1 where it sends a
# missing value right.
firstTree <- function(block, prefix = "tree") {
  size <- block[[paste0(prefix, ".sizes")]][1L]
  list(
    vars = block[[paste0(prefix, ".vars")]][seq_len(size)],
    values = readBin(block[[paste0(prefix, ".values")]], "double", size),
    flags = as.integer(block[[paste0(prefix, ".flags")]][seq_len(size)])
  )
}
# The block with a hand-built tree 1.
withFirstTree <- function(
  block,
  vars,
  values,
  flags = ifelse(vars > 0, 2L, 0L),
  prefix = "tree"
) {
  field <- function(name) paste0(prefix, ".", name)
  old <- seq_len(block[[field("sizes")]][1L])
  block[[field("vars")]] <- c(as.integer(vars), block[[field("vars")]][-old])
  block[[field("values")]] <- c(
    writeBin(as.double(values), raw()),
    block[[field("values")]][-seq_len(8L * length(old))]
  )
  block[[field("flags")]] <- c(as.raw(flags), block[[field("flags")]][-old])
  block[[field("sizes")]][1L] <- length(vars)
  block
}
# A state with a hand-built tree 1 in a chain's forest.
withTree <- function(
  state,
  vars,
  values,
  chain = 1L,
  flags = ifelse(vars > 0, 2L, 0L),
  forest = 1L
) {
  state[[chain]]$forests[[forest]] <- withFirstTree(
    state[[chain]]$forests[[forest]],
    vars,
    values,
    flags
  )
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
