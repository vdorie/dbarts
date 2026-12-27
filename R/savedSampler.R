## A sampler saved by 0.9-x carries its own method closures, which R reaches
## through `$` on the object, and a method it did not carry is this version's;
## both fail on 0.9-x's missing slots and symbols with errors that do not say
## why. Every method access goes through here, so the refusal sits where any
## use of such a sampler starts. The five fields 0.9-x had read as before. The
## test is one attribute lookup on the data: 0.9-x's has no 'counts'.
savedSamplerFields <- c("pointer", "control", "model", "data", "state")

## The inherited method reads its name argument from the call as written, so
## it is called with the name as a value and not through callNextMethod.
refObjectDollar <- methods::getMethod("$", "envRefClass")

setMethod("$", "dbartsSampler", function(x, name) {
  # every call of a sampling loop comes through here, so what this version's
  # sampler has at hand is given without the test below
  fields <- samplerFields(x)
  value <- fields[[name]]
  if (
    !is.null(value) &&
      !is.null(attr(fields$dataHeld, "counts", exact = TRUE))
  ) {
    return(value)
  }
  if (!(name %in% savedSamplerFields)) {
    # the data as held, so that this test folds nothing pending; a sampler
    # saved by 0.9-x holds its data in the field 'data'
    data <- fields$dataHeld
    if (is.null(data)) {
      data <- fields$data
    }
    if (
      inherits(data, "dbartsData") &&
        !("counts" %in% names(attributes(data)))
    ) {
      # print is the one door that can answer without the engine
      if (identical(name, "show")) {
        return(function() showSavedSampler(x))
      }
      refuseSavedBy09x(x, "sampler")
    }
  }
  do.call(refObjectDollar, list(x, name))
})

## What print shows of a sampler saved by 0.9-x: what 0.9-x showed, its name
## and its call, and the refit sentence as a note.
showSavedSampler <- function(sampler) {
  cat("dbarts sampler\n")
  cat("  call: ")
  writeLines(deparse(sampler$control@call))
  message("Note: ", savedBy09xSentence("sampler"))
  invisible(NULL)
}
