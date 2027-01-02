# Cuts the whole file of the study's fits to what the reading
# (benchmarks/R/evaluation/noise-prior-reading.R) and the report's tables and figures
# use: every fit, fewer columns, and fewer digits.
#
#   Rscript cut.R <the whole file> <the file to write>
#
# The whole file is the one that `run.R run` of the protocol writes.

args <- commandArgs(TRUE)
stopifnot(length(args) == 2L, file.exists(args[1L]), !file.exists(args[2L]))
d <- utils::read.csv(args[1L], na.strings = c("NA", ""))
isReal <- startsWith(d$problem, "real-")

# The fit, its data and its build are kept as they are, and so are these: shares of
# the new rows, and numbers of test rows.
kept <- c("problem", "rep", "data", "status", "length", "n", "tested")
kept <- c(kept, "package", "version", "build", "R", "commit", "platform")
kept <- c(kept, "warnings", "arm", "cover", "sd.cover", "f.missed", "sd.missed")

# The significant digits of the others, processor seconds and the log score aside.
digits <- c(rmse = 6, sd.rmse = 5, new.cover = 5, y.rmse = 7, crps = 7)
digits <- c(digits, seconds = 2, scoring = 2)
digits <- c(digits, f.chain.var = 3, sd.chain.var = 3)

# The report shows these of the simulated settings under three priors alone.
shown <- c("default", "spread37-lm100", "spread26-lm100")
ofShown <- c("width", "sd.width", "new.width", "sd.bias")
ofShown <- c(ofShown, "sd.bias.t01", "sd.bias.t10")
ofShown <- c(ofShown, "new.cover.t01", "new.cover.t10")
digits[ofShown] <- 5

for (column in names(digits)) {
  d[[column]] <- signif(d[[column]], digits[[column]])
}
d$cpu <- round(d$cpu, 2)
d$logScore <- round(d$logScore, ifelse(isReal, 7, 5))
d[isReal | !d$arm %in% shown, ofShown] <- NA
d$new.cover[!isReal & !d$arm %in% shown] <- NA
d[isReal, c("f.chain.var", "sd.chain.var")] <- NA

con <- bzfile(args[2L], "w", compression = 9)
utils::write.csv(
  d[c(kept, "cpu", "logScore", names(digits))],
  con,
  row.names = FALSE,
  na = "",
  quote = FALSE
)
close(con)
cat(file.size(args[2L]), "bytes in place of", file.size(args[1L]), "\n")
