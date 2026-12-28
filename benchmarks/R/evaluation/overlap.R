#!/usr/bin/env Rscript

# How many of the suite's real data sets a held-out list may name. Prints a
# count and nothing else, so that whoever runs it learns no name.
#
#   Rscript overlap.R <path of the list: text or .rds> [counts]
#
# With `counts` the sets are the real ones of the count list, counted by source:
# one that has several outcomes counts once.
#
# A set matches where its name or another it goes by, letters and digits only,
# holds or is held in an entry of the list, or equals it if under five
# characters. Close matches count, so the count can be high and not low.

path <- commandArgs(TRUE)[1L]
dir <- dirname(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(), value = TRUE)
))
asked <- commandArgs(TRUE)[-1L]
if (!all(asked %in% "counts")) {
  stop("after the path only `counts` may stand")
}

others <- list(
  "credit-g" = c("german.data", "german", "statlog german"),
  "blood-transfusion-service-center" = "transfusion",
  diabetes = "pima",
  coil2000_insurance_policies = c("ticdata", "caravan"),
  houses = c("california", "cal_housing"),
  physiochemical_protein = c("casp", "protein tertiary"),
  concrete_compressive_strength = "concrete",
  airfoil_self_noise = "airfoil",
  wine_quality = c("winequality", "wine quality"),
  heloc = "fico",
  healthcare_insurance_expenses = c("insurance.csv", "medical charges"),
  QSAR_fish_toxicity = "fish toxicity",
  online_shoppers_intention = "shoppers",
  polish_companies_bankruptcy = "polish",
  taiwanese_bankruptcy_prediction = "taiwanese",
  "seismic-bumps" = "seismic",
  in_vehicle_coupon_recommendation = "coupon",
  superconductivity = "superconduct",
  Bank_Customer_Churn = "churn",
  Marketing_Campaign = "marketing campaign"
)

sets <- utils::read.csv(file.path(dir, "tabarena.csv"))
groups <- as.list(sets$name[sets$listed])
if (length(asked) > 0L) {
  lines <- utils::read.csv(file.path(dir, "counts-real.csv"), na.strings = "")
  lines <- lines[lines$verdict == "in" & is.na(lines$notRun), ]
  # the names that say what was counted are ours, so no list would hold them
  others <- strsplit(lines$also, ";", fixed = TRUE)
  names(others) <- lines$line
  groups <- split(as.character(lines$line), lines$source)
}

plain <- function(x) gsub("[^a-z0-9]", "", tolower(x))
entries <- if (grepl("[.]rds$", path, ignore.case = TRUE)) {
  object <- readRDS(path)
  unlist(c(
    rapply(as.list(object), as.character, how = "unlist"),
    names(object)
  ))
} else {
  unlist(strsplit(readLines(path, warn = FALSE), "[,;\t\"'`|]"))
}
entries <- unique(plain(entries))
entries <- entries[nzchar(entries)]

matches <- function(name) {
  any(vapply(
    plain(c(if (length(asked) == 0L) name, others[[name]])),
    function(n) {
      long <- entries[nchar(entries) >= 5L]
      n %in%
        entries ||
        nchar(n) >= 5L &&
          (any(grepl(n, long, fixed = TRUE)) ||
            any(vapply(long, grepl, NA, x = n, fixed = TRUE)))
    },
    NA
  ))
}
found <- vapply(groups, function(g) any(vapply(g, matches, NA)), NA)
cat(sum(found), "\n")
