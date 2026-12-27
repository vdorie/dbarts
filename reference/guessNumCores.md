# Guess Number of Cores

Attempts to guess the number of CPU ‘cores’, both physical and logical.

## Usage

``` r
guessNumCores(logical = FALSE)
```

## Arguments

- logical:

  A logical value. When `FALSE`, an estimate of the number of physical
  cores is returned. When `TRUE`, so-called “logical” cores are also
  included.

## Details

Because of different definitions of cores used by different
manufacturers, the distinction between logical and physical cores is not
universally recognized. This function will attempt to use operating
system definitions when available, which should usually match the CPU
itself.

## Value

An integer, or `NA` if no clear answer was obtained. The fitting
functions take their default `n.threads` from this value, and where it
is `NA` the default is one thread, with no message; an `n.threads` that
is stated as `NA` is refused. See `n.threads` in
[`bart`](https://vdorie.github.io/dbarts/reference/bart.md) for what
else limits the default.

## Author

Vincent Dorie: <vdorie@gmail.com>.

## Examples

``` r
## physical cores
guessNumCores()
#> [1] 2

## including hyperthreads
guessNumCores(logical = TRUE)
#> [1] 4
```
