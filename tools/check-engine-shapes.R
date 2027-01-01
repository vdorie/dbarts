#!/usr/bin/env Rscript

# Patterns the engine's sources may hold only in the files named here, each of
# them how a second, slower copy of a loop has started: a branch on the
# precision of the residuals or on how a column is stored, a source file
# compiled into another, and vector code outside the files that hold it, each
# chosen for the processor or written for what every one of its kind has. A copy that uses none of them passes.
#
# Every line under src/ is read, less its comments. The script first
# plants what each rule must catch in a temporary copy of src/, a line at a
# time, and fails if a planted line passes. A file named here that no longer
# holds the pattern fails too, so the lists stay as short as they can be.
#
# Usage: Rscript tools/check-engine-shapes.R [pkg-root]

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1L) args[1L] else ".")

# within: the directory a rule reads. files: the files the pattern may stand in.
# unless: what makes a line right wherever it is. planted: lines that must fail,
# each added to the file of its name.
rules <- list(
  list(
    says = "the residuals' type may be named only in a static_assert",
    pattern = paste0(
      "is_same(_v)?<\\s*(ResidT\\b|[^<>]*,\\s*ResidT\\s*>)|",
      "sizeof\\(ResidT\\)\\s*[=!]=|[=!]=\\s*sizeof\\(ResidT\\)"
    ),
    within = "src/bartcore",
    unless = "static_assert",
    planted = c(
      "src/bartcore/chain.hpp" = "if constexpr (std::is_same_v<ResidT, float>)",
      "src/bartcore/moves.hpp" = "if constexpr (std::is_same_v<float, ResidT>)",
      "src/bartcore/scan.hpp" = "if constexpr (sizeof(ResidT) == 4)",
      "src/bartcore/tree.hpp" = "if (std::is_same<ResidT, double>::value) return;"
    )
  ),
  list(
    says = paste(
      "how a column is stored is asked by withColumnCodes() and",
      "withColumnCells(), and nowhere else"
    ),
    pattern = paste0(
      "columnIsSparse\\(|sparseColumn\\(|\\bcscRank\\b|",
      "codes(\\(\\))?\\s*[!=]=\\s*nullptr"
    ),
    within = "src/bartcore",
    files = c("src/bartcore/data.hpp", "src/bartcore/rowtest.hpp"),
    unless = "\\bassert\\(",
    planted = c(
      "src/bartcore/tree.hpp" = "if (data.columnIsSparse(j)) return;",
      "src/bartcore/moves.hpp" = "return kind == ColumnSourceKind::cscRank;",
      "src/bartcore/scan.hpp" = "const auto& column = data.sparseColumn(j);",
      "src/bartcore/chain.hpp" = "if (x.codes() != nullptr) return;",
      "src/bartcore/sampler.hpp" = "bool isReal = dense.codes == nullptr;"
    )
  ),
  list(
    says = "a source file may not be included in another",
    pattern = "#\\s*include\\s*[<\"][^>\"]*\\.(c|cc|cpp|inc)[>\"]",
    within = "src",
    planted = c(
      "src/misc/moments.c" = "#include \"linearAlgebra.c\"",
      "src/refusal.cpp" = "#  include <captured_error.cpp>",
      "src/bartcore/scan.hpp" = "#include \"loops.inc\""
    )
  ),
  list(
    says = "vector code belongs in the files that hold it, by name",
    pattern = paste0(
      "#\\s*include\\s*[<\"]([a-z0-9]*intrin|arm(64)?_neon|misc/intrinsic)\\.h|",
      "\\b_mm(256|512)?_|",
      "\\bv[a-z0-9]+_([a-z]+_)?[fsup](8|16|32|64)(_[a-z0-9]+)*\\s*\\(|",
      "\\b(float|u?int|poly)(8|16|32|64)x[0-9]+(x[0-9]+)?_t\\b"
    ),
    within = "src",
    files = c(
      "src/misc/simd.c",
      "src/misc/leafLoops_avx2.c",
      "src/misc/linearAlgebra_neon.c",
      "src/misc/byteScan.c"
    ),
    planted = c(
      "src/bartcore/rowtest.hpp" = "#include <immintrin.h>",
      "src/bartcore/scan.hpp" = "#include <arm_neon.h>",
      "src/bartcore/data.hpp" = "#include <misc/intrinsic.h>",
      "src/bartcore/rowpass.hpp" = "__m256d sum = _mm256_setzero_pd();",
      "src/bartcore/tree.hpp" = "__m128i codes = _mm_loadu_si128(p);",
      "src/bartcore/grow.hpp" = "sum = vaddq_f64(sum, x);",
      "src/bartcore/model.hpp" = "auto z = vld1q_f64(x);",
      "src/bartcore/moves.hpp" = "float64x2_t sum;",
      "src/misc/linearAlgebra.c" = "#include <immintrin.h>",
      "src/misc/linearAlgebra_avx.c" = "y = _mm256_add_pd(x, y);",
      "src/misc/moments.c" = "float64x2x4_t sums;"
    )
  )
)

sources <- function(root, within) {
  file.path(
    within,
    list.files(
      file.path(root, within),
      pattern = "\\.(c|cc|cpp|h|hpp|inc)(\\.in|\\.win)?$",
      recursive = TRUE
    )
  )
}

# The lines of a file with its comments blank, each line in its place.
codeOf <- function(path) {
  text <- paste0(readLines(path, warn = FALSE), "\n", collapse = "")
  comments <- gregexpr("(?s)/\\*.*?\\*/|//[^\n]*", text, perl = TRUE)
  regmatches(text, comments) <- lapply(regmatches(text, comments), function(x) {
    gsub("[^\n]", " ", x)
  })
  strsplit(text, "\n", fixed = TRUE)[[1L]]
}

# The lines of a file that break a rule, as "file:line: text".
broken <- function(rule, root, file) {
  lines <- codeOf(file.path(root, file))
  at <- grep(rule$pattern, lines, perl = TRUE)
  if (!is.null(rule$unless)) {
    at <- at[!grepl(rule$unless, lines[at])]
  }
  if (length(at) == 0L) character() else paste0(file, ":", at, ": ", lines[at])
}

failures <- character()

tmp <- tempfile("shapes")
dir.create(tmp)
invisible(file.copy(file.path(root, "src"), tmp, recursive = TRUE))
for (rule in rules) {
  for (i in seq_along(rule$planted)) {
    file <- names(rule$planted)[i]
    path <- file.path(tmp, file)
    original <- readLines(path, warn = FALSE)
    before <- length(broken(rule, tmp, file))
    writeLines(c(original, rule$planted[[i]]), path)
    caught <- !(file %in% rule$files) &&
      length(broken(rule, tmp, file)) == before + 1L
    writeLines(original, path)
    if (!caught) {
      failures <- c(
        failures,
        paste0("not caught in ", file, ": ", rule$planted[[i]])
      )
    }
  }
}

numFiles <- length(sources(root, "src"))
for (rule in rules) {
  found <- lapply(sources(root, rule$within), function(file) {
    broken(rule, root, file)
  })
  names(found) <- sources(root, rule$within)
  for (file in rule$files) {
    if (length(found[[file]]) == 0L) {
      failures <- c(
        failures,
        paste0(file, " holds nothing the rule lets it: ", rule$says)
      )
    }
  }
  for (line in unlist(found[setdiff(names(found), rule$files)])) {
    failures <- c(failures, paste0(line, "\n  ", rule$says))
  }
}

if (length(failures) > 0L) {
  cat(paste0("FAIL: ", failures, "\n"), sep = "")
  quit(status = 1L)
}
cat(
  "check-engine-shapes: OK (",
  sum(lengths(lapply(rules, `[[`, "planted"))),
  " planted lines caught, ",
  numFiles,
  " files read)\n",
  sep = ""
)
