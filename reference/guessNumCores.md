# Guess Number of Cores

Attempts to guess the number of CPU ‘cores’, both physical and logical,
and gives the thread count the fitting functions default to.

## Usage

``` r
guessNumCores(logical = FALSE)

defaultNumThreads(n.tasks = Inf)
```

## Arguments

- logical:

  A logical value. When `FALSE`, an estimate of the number of physical
  cores is returned. When `TRUE`, so-called “logical” cores are also
  included.

- n.tasks:

  A positive number, the units of work that can run at once (for
  [`bart`](https://vdorie.github.io/dbarts/reference/bart.md), the
  number of chains); `Inf` for no limit, which is also what a value that
  is no task count is read as, so that the function whose default this
  is can refuse it itself.

## Details

Because of different definitions of cores used by different
manufacturers, the distinction between logical and physical cores is not
universally recognized. This function will attempt to use operating
system definitions when available, which should usually match the CPU
itself.

`defaultNumThreads` returns `guessNumCores()`, or `n.tasks` if that is
smaller. When the environment variable `_R_CHECK_LIMIT_CORES_` is set to
anything but `""` or `"false"` in any case, as `R CMD check` sets it,
the result is at most two. This cap applies to the default alone: an
`n.threads` or `mc.cores` that is stated is never changed.
`guessNumCores` is unaffected by the variable.

## Value

An integer, or `NA` if no clear answer was obtained. The fitting
functions take their default `n.threads` from this value, and where it
is `NA` the default is one thread, with no message; an `n.threads` that
is stated as `NA` is refused. `defaultNumThreads` returns an integer,
`NA` where `guessNumCores()` is.

## Author

Vincent Dorie: <vdorie@gmail.com>.

## Examples

``` r
## physical cores, the default used by dbartsControl(n.threads = )
guessNumCores()
#> [1] 2

## including hyperthreads
guessNumCores(logical = TRUE)
#> [1] 4

## the default n.threads of bart() with four chains
defaultNumThreads(4L)
#> [1] 2
```
