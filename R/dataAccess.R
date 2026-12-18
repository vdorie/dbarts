## The one place that reads or writes the x, y, weights and offset slots of a
## data object, and a sparse matrix's or sparse vector's own values. The lint
## rule in .lintr refuses a read or a write of those slots anywhere else in
## R/, so a change in how a data object holds them touches only this file.

## The predictors as the engine reads them: the matrix, mixed matrix or sparse
## matrix the object holds.
dataPredictors <- function(data) data@x

`dataPredictors<-` <- function(data, value) {
  data@x <- value
  data
}

## The predictors as a numeric matrix of codes, a factor as its integer codes:
## the form a tree's split variables index.
dataPredictorMatrix <- function(data) {
  x <- dataPredictors(data)
  if (inherits(x, "dbartsMixedMatrix")) as.matrix(x) else x
}

## What the engine reads as the response, weights and offset; NULL for no
## weights or offset.
dataResponse <- function(data) data@y

`dataResponse<-` <- function(data, value) {
  data@y <- value
  data
}

dataWeights <- function(data) data@weights

`dataWeights<-` <- function(data, value) {
  data@weights <- value
  data
}

dataOffset <- function(data) data@offset

`dataOffset<-` <- function(data, value) {
  data@offset <- value
  data
}

## An attribute of the coding record the predictors carry: "term.labels",
## "terms", "factor.levels" or "varTypes".
predictorAttr <- function(data, which) attr(data@x, which)

`predictorAttr<-` <- function(data, which, value) {
  attr(data@x, which) <- value
  data
}

## The stored values of a dgCMatrix or a sparse vector.
sparseValues <- function(sparse) sparse@x

`sparseValues<-` <- function(sparse, value) {
  sparse@x <- value
  sparse
}
