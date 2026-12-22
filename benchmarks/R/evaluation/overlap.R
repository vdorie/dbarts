#!/usr/bin/env Rscript

# How many of the suite's real data sets a held-out list may name. Prints a
# count and nothing else, so that whoever runs it learns no name.
#
#   Rscript overlap.R <path of the list: text or .rds>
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
sets <- utils::read.csv(file.path(dir, "tabarena.csv"))
sets <- sets[sets$listed, ]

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
    plain(c(name, others[[name]])),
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
cat(sum(vapply(sets$name, matches, NA)), "\n")
