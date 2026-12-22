source(
  system.file("common", "friedmanData.R", package = "dbarts"),
  local = TRUE
)
source(
  system.file("common", "reload.R", package = "dbarts"),
  local = TRUE
)

# The one test file that writes real files: the others reload through a
# buffer, reloadOf(), and the last block here holds the buffer to the file.

# test thanks to Jeremy Coyle
# a keepTrees fit saves/loads for predict once its tree state is captured
# with storeState()
set.seed(99L)
bartFit <- dbarts::bartBT(
  testData$x,
  testData$y,
  ntree = 3L,
  ndpost = 7L,
  nskip = 0L,
  keeptrees = TRUE,
  verbose = FALSE
)

preds.old <- predict(bartFit, testData$x)
bartFit$fit$storeState()

tempFile <- tempfile()
saveRDS(bartFit, file = tempFile)
rm(bartFit)
bartFit <- readRDS(tempFile)
unlink(tempFile)

preds.new <- predict(bartFit, testData$x)
expect_equal(preds.old, preds.new)

# an uncompressed file too
saveRDS(bartFit, file = tempFile, compress = FALSE)
bartFit <- readRDS(tempFile)
unlink(tempFile)
expect_identical(predict(bartFit, testData$x), preds.new)

# a low-level sampler with updateState = FALSE stores no state, so serializing
# it and forcing the promise against the dead pointer must yield the stored-
# state error naming storeState(), not a C-level null-pointer one
control <- dbarts::dbartsControl(
  updateState = FALSE,
  n.burn = 0L,
  n.chains = 1L,
  verbose = FALSE
)
sampler <- dbarts::dbarts(
  testData$x,
  testData$y,
  control = control,
  n.trees = 3L
)
invisible(sampler$run(0L, 7L))

tempFile <- tempfile()
saveRDS(sampler, file = tempFile)
sampler <- readRDS(tempFile)
unlink(tempFile)
expect_error(sampler$predict(testData$x), pattern = "storeState")

# reloadOf() reads the bytes a file holds: the buffer is the uncompressed
# file, and a gzipped file is that buffer compressed. A sampler read from
# either draws what one read from the buffer does
sampler <- dbarts::dbarts(
  testData$x,
  testData$y,
  control = control,
  n.trees = 3L
)
invisible(sampler$run(0L, 7L))
sampler$storeState()
buffer <- serialize(sampler, NULL)
set.seed(3L)
expected <- reloadOf(sampler)$run(0L, 5L)
for (compress in c(FALSE, TRUE)) {
  info <- paste("compress =", compress)
  tempFile <- tempfile()
  saveRDS(sampler, file = tempFile, compress = compress)
  size <- file.size(tempFile)
  # gzfile() reads a plain file as it stands
  connection <- gzfile(tempFile, "rb")
  bytes <- readBin(connection, "raw", 2 * length(buffer))
  close(connection)
  expect_identical(bytes, buffer, info = info)
  expect_identical(size < length(buffer), compress, info = info)
  set.seed(3L)
  expect_identical(readRDS(tempFile)$run(0L, 5L), expected, info = info)
  unlink(tempFile)
}
