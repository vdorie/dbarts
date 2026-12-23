# Runs a sampler one sweep at a time until reached() is TRUE and returns
# whether it was, so that a case which needs a chain in some state does not
# rest on one seed leading there.
runUntil <- function(sampler, reached, sweeps = 200L) {
  for (i in seq_len(sweeps)) {
    if (reached()) {
      return(TRUE)
    }
    invisible(sampler$run(0L, 1L))
  }
  reached()
}
