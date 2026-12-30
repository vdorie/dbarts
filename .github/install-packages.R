# Installs those of the packages named on the command line that are not there.
# install.packages() only warns when a download fails, so what is still missing
# is tried from a second CRAN address, and the step stops if any is missing then.
pkgs <- commandArgs(trailingOnly = TRUE)
for (repo in c("https://cloud.r-project.org", "https://cran.r-project.org")) {
  need <- setdiff(pkgs, rownames(installed.packages()))
  if (length(need)) install.packages(need, repos = repo)
}
need <- setdiff(pkgs, rownames(installed.packages()))
if (length(need)) {
  stop("not installed: ", toString(need))
}
