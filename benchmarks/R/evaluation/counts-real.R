# The real sets of the count list: the lines that counts-real.csv lets in, how
# each is read from its files, the preparation that is the same for all, and the
# splits. run.R sources this file before counts-problems.R.
#
# counts-real.csv has every line that was judged, by its number, `line`:
#   verdict, clause, reason  in or out, by which clause of the rule and why
#   source      the lowest number among the lines that share rows
#   kept, offset, dropped    in words: what stays on one side of a split, the
#               exposure, and the columns left out
#   marked      "yes" where the rows in the file depend on the count, "open"
#               where that is not known, which counts as yes
#   earlier     whether a study before the list used it
#   notRun      why a line that is in is not run
#   rows, predictors, checksum  what the preparation leaves
#   also        other names it goes by
#
# Nothing here prints an outcome's size, scatter or zeros.

realLines <- function() {
  lines <- utils::read.csv(
    file.path(harnessDir(), "counts-real.csv"),
    colClasses = c(also = "character", notRun = "character"),
    na.strings = ""
  )
  lines$run <- lines$verdict == "in" & is.na(lines$notRun)
  lines$marked <- lines$marked %in% c("yes", "open")
  lines
}

# The sets of sources.csv that hold them.
realSources <- c(
  c("rdatasets", "cran", "casdatasets", "tidytuesday", "inla"),
  c("openml-41021", "geoda", "uci", "cms", "meps", "msha", "airbnb"),
  c("countyhealth", "collisions", "nyc-bicycles", "nys-inspections"),
  "openalex"
)

# Of these, the ones whose address gives another file after a while.
changingSources <- c(
  c("cms", "msha", "nyc-bicycles", "nys-inspections", "openalex", "collisions"),
  c("airbnb", "countyhealth")
)

## ------------------------------------------------------------ the readers

words <- function(text) strsplit(trimws(text), "[[:space:]]+")[[1L]]

readRdatasets <- function(name) {
  d <- utils::read.csv(sourceFile("rdatasets", paste0(name, ".csv")))
  d$rownames <- NULL
  d
}

readRda <- function(set, file) {
  held <- new.env()
  load(sourceFile(set, file), held)
  held[[ls(held)[1L]]]
}

# A file of a zip archive, by a reader of a path.
fromZip <- function(set, archive, file, read) {
  dir <- tempfile("zip")
  on.exit(unlink(dir, recursive = TRUE))
  path <- utils::unzip(sourceFile(set, archive), file, exdir = dir)
  read(path)
}

# What a publisher writes in place of a number, as "Not Available", is missing.
asNumber <- function(x) {
  suppressWarnings(as.numeric(gsub(",", "", x, fixed = TRUE)))
}

# The numbers whose code for missing is below 0.
codesMissing <- function(d, but = character()) {
  for (name in setdiff(names(d), but)) {
    if (is.numeric(d[[name]])) {
      d[[name]][d[[name]] < 0] <- NA
    }
  }
  d
}

## ------------------------------------------------------------ the recipes

# What a line is made of: predictors `x`, outcome `y`, `exposure` where it
# varies, and `unit`, whose rows stay on one side of a split. A row without a
# unit's name is a unit of its own.
realSet <- function(x, y, exposure = NULL, unit = NULL) {
  list(x = x, y = y, exposure = exposure, unit = unit)
}

# Lines that need no more than the names of their columns.
plainSet <- function(name, y, x, exposure = NULL, unit = NULL) {
  force(c(name, y, x, exposure, unit))
  function() {
    d <- readRdatasets(name)
    realSet(
      d[words(x)],
      d[[y]],
      if (!is.null(exposure)) d[[exposure]],
      if (!is.null(unit)) do.call(paste, d[words(unit)])
    )
  }
}

germanHealth <- paste(
  "age outwork female married kids hhninc educ self"
)
elderly <- paste(
  "health chronic adl region age afam gender married school income employed",
  "insurance medicaid"
)
vietnam <- "educ sex age married insurance lnhhexp"

# The violations of a kind that the publisher adds up; the census and police
# columns that every community has.
communitySet <- function(outcome) {
  force(outcome)
  function() {
    d <- fromZip(
      "uci",
      "communities.zip",
      "CommViolPredUnnormalizedData.txt",
      function(path) utils::read.csv(path, header = FALSE, na.strings = "?")
    )
    police <- c(104:120, 124:127, 129L)
    realSet(d[setdiff(6:129, police)], d[[outcome]], d[[6L]])
  }
}

# A measure's count and the years or persons at risk, beside the other measures
# of the county but those of the five outcomes and of other deaths, which count
# some of the same.
countySet <- function(measure) {
  force(measure)
  function() {
    d <- utils::read.csv(
      sourceFile("countyhealth", "analytic_data2024.csv"),
      colClasses = "character"
    )[-1L, ]
    d <- d[as.integer(d$County.FIPS.Code) > 0L, ]
    values <- grep("[.]raw[.]value$", names(d), value = TRUE)
    made <- paste0(
      "^(Homicides|Suicides|Drug[.]Overdose|Motor[.]Vehicle|Sexually|Premature|",
      "Life[.]Exp|Injury[.]Deaths|Firearm|Child[.]Mort|Infant[.]Mort|",
      "Alcohol[.]Impaired)"
    )
    x <- d[values[!grepl(made, values)]]
    names(x) <- sub("[.]raw[.]value$", "", names(x))
    x[] <- lapply(x, asNumber)
    realSet(
      x,
      asNumber(d[[paste0(measure, ".numerator")]]),
      asNumber(d[[paste0(measure, ".denominator")]])
    )
  }
}

# Medicare's table of one row a hospital and measure, joined to its table of
# hospitals.
withHospital <- function(id, columns) {
  h <- utils::read.csv(
    sourceFile("cms", "hospitals.csv"),
    colClasses = "character"
  )
  h[match(sprintf("%06s", id), h$Facility.ID), columns]
}

# Adults of the Medical Expenditure Panel Survey, 2022: places in the file.
mepsPlaces <- c(
  DUID = "1-7",
  AGE22X = "192-193",
  SEX = "202-202",
  RACETHX = "209-209",
  MARRY22X = "218-219",
  REGION22 = "88-89",
  FAMSZE22 = "73-74",
  EDUCYR = "244-245",
  EMPST53 = "1008-1010",
  TTLP22X = "1452-1458",
  POVCAT22 = "1466-1466",
  INSCOV22 = "2235-2235",
  RTHLTH53 = "425-426",
  MNHLTH53 = "431-432",
  ANYLMI22 = "483-485",
  OFTSMK53 = "565-566",
  HIBPDX = "298-299",
  CHDDX = "304-305",
  MIDX = "312-313",
  STRKDX = "322-323",
  EMPHDX = "326-327",
  CHOLDX = "332-333",
  CANCERDX = "336-338",
  DIABDX_M18 = "363-364",
  ARTHDX = "369-370",
  ASTHDX = "376-377",
  HAVEUS42 = "944-945",
  ERTOT22 = "3188-3189",
  OBTOTV22 = "2691-2693",
  RXTOT22 = "3925-3927"
)

mepsSet <- function(outcome) {
  force(outcome)
  function() {
    d <- fromZip("meps", "h243dat.zip", "h243.dat", function(path) {
      lines <- readLines(path)
      ends <- strsplit(mepsPlaces, "-", fixed = TRUE)
      as.data.frame(lapply(ends, function(e) {
        as.numeric(substr(lines, as.integer(e[1L]), as.integer(e[2L])))
      }))
    })
    d <- codesMissing(d[d$AGE22X >= 18, ], "TTLP22X")
    x <- d[setdiff(names(d), c("DUID", "ERTOT22", "OBTOTV22", "RXTOT22"))]
    realSet(x, d[[outcome]], unit = d$DUID)
  }
}

# The first year of the RAND experiment. The file names no family; its numbers
# of persons run on within one, so persons who follow each other under one plan
# are kept together.
randSet <- function(outcome) {
  force(outcome)
  function() {
    d <- readRdatasets("camerondata/randhealth")
    d <- d[d$year == 1L, ]
    d <- d[order(d$zper), ]
    family <- cumsum(c(TRUE, diff(d$zper) != 1 | diff(d$plan) != 0))
    x <- paste(
      "plan site coins idp black income xage female educdec num mhi disea",
      "physlm ghindx"
    )
    realSet(d[words(x)], d[[outcome]], d$time, family)
  }
}

realRecipes <- list(
  `2` = plainSet("vcdExtra/AirCrash", "Fatalities", "Phase Cause date Year"),
  `3` = function() {
    d <- utils::read.csv(sourceFile("airbnb", "listings.csv.gz"))
    x <- paste(
      "host_is_superhost host_listings_count neighbourhood_cleansed latitude",
      "longitude room_type property_type accommodates bathrooms_text bedrooms",
      "minimum_nights"
    )
    realSet(d[words(x)], d$number_of_reviews_ltm, unit = d$host_id)
  },
  `4` = function() {
    d <- readRda("cran", "rstanarm/roaches.rda")
    realSet(d[c("roach1", "treatment", "senior")], d$y, d$exposure2)
  },
  `6` = plainSet(
    "lme4/Arabidopsis",
    "total.fruits",
    "reg popu nutrient amd rack status",
    unit = "gen"
  ),
  `7` = plainSet("COUNT/azcabgptca", "los", "procedure age gender type"),
  `8` = plainSet(
    "COUNT/azpro",
    "los",
    "procedure sex admit age75",
    unit = "hospital"
  ),
  `10` = plainSet("COUNT/azdrg112", "los", "gender type1 age75"),
  `11` = plainSet(
    "COUNT/medpar",
    "los",
    "hmo white died age80 type",
    unit = "provnum"
  ),
  `12` = plainSet(
    "wooldridge/crime1",
    "narr86",
    "pcnv avgsen tottime ptime86 qemp86 inc86 black hispan born60"
  ),
  `13` = plainSet(
    "insuranceData/dataCar",
    "numclaims",
    "veh_value veh_body veh_age gender area agecat",
    exposure = "exposure"
  ),
  `14` = plainSet(
    "AER/DoctorVisits",
    "visits",
    paste(
      "gender age income illness reduced health private freepoor freerepat",
      "nchronic lchronic"
    )
  ),
  `15` = plainSet(
    "ISLR/Hitters",
    "Runs",
    paste(
      "AtBat Hits HmRun RBI Walks Years CAtBat CHits CHmRun CRuns CRBI CWalks",
      "League Division PutOuts Assists Errors Salary NewLeague"
    )
  ),
  `16` = function() {
    d <- readArff(sourceFile("openml-41021", "data.arff"))
    realSet(
      d[setdiff(names(d), c("RS", "Team", "G"))],
      d$RS,
      as.numeric(as.character(d$G)),
      d$Team
    )
  },
  `17` = function() {
    d <- readRda("casdatasets", "beMTPL97.rda")
    made <- c("id", "expo", "claim", "nclaims", "amount", "average")
    realSet(d[setdiff(names(d), made)], d$nclaims, d$expo)
  },
  `18` = function() {
    # the numbers are quoted, which a class of number does not allow
    d <- utils::read.csv(
      sourceFile("nyc-bicycles", "counts.csv"),
      colClasses = c("NULL", rep("character", 4L))
    )
    d[-2L] <- lapply(d[-2L], as.integer)
    at <- utils::read.csv(sourceFile("nyc-bicycles", "counters.csv"))
    at <- at[match(d$id, at$id), ]
    day <- as.integer(as.Date(substr(d$date, 1L, 10L)))
    x <- data.frame(
      day = day,
      # 1970-01-01 was a Thursday; 0 is a Monday
      weekday = (day + 3L) %% 7L,
      hour = as.integer(substr(d$date, 12L, 13L)) +
        as.integer(substr(d$date, 15L, 16L)) / 60,
      latitude = at$latitude,
      longitude = at$longitude,
      status = d$status
    )
    realSet(x, d$counts, unit = d$id)
  },
  `20` = plainSet(
    "AER/PhDPublications",
    "articles",
    "gender married kids prestige mentor"
  ),
  `21` = plainSet(
    "openintro/ncbirths",
    "visits",
    "fage mage weeks marital gained weight gender habit whitemom"
  ),
  `22` = function() {
    d <- utils::read.csv(sourceFile("tidytuesday", "board_games.csv"))
    x <- "min_players max_players min_playtime max_playtime min_age year_published"
    realSet(d[words(x)], d$users_rated, 2019 - d$year_published)
  },
  `23` = plainSet(
    "MASS/Insurance",
    "Claims",
    "District Group Age",
    exposure = "Holders"
  ),
  `25` = function() {
    d <- readRdatasets("modeldata/cells")
    y <- d$spot_fiber_count_ch_3
    d[c("spot_fiber_count_ch_3", "case", "class")] <- NULL
    realSet(d, y)
  },
  `26` = plainSet(
    "wooldridge/fertil2",
    "children",
    "age educ evermarr urban electric radio tv bicycle"
  ),
  `30` = plainSet(
    "rpart/solder",
    "skips",
    "Opening Solder Mask PadType Panel"
  ),
  `31` = communitySet(144L),
  `32` = communitySet(138L),
  `33` = communitySet(130L),
  `34` = function() {
    d <- readRdatasets("dslabs/us_contagious_diseases")
    realSet(
      d[c("disease", "year")],
      d$count,
      d$population * d$weeks_reporting,
      d$state
    )
  },
  `35` = countySet("Sexually.Transmitted.Infections"),
  `36` = countySet("Homicides"),
  `37` = function() {
    d <- readRdatasets("wooldridge/countymurders")
    d <- d[d$year == 1996L, ]
    x <- "density perc1019 perc2029 percblack percmale rpcpersinc"
    realSet(d[words(x)], d$murders, d$popul)
  },
  `38` = countySet("Drug.Overdose.Deaths"),
  `39` = countySet("Motor.Vehicle.Crash.Deaths"),
  `40` = countySet("Suicides"),
  `41` = plainSet(
    "COUNT/fishing",
    "totabund",
    "meandepth year period",
    exposure = "sweptarea"
  ),
  `42` = function() {
    d <- utils::read.csv(sourceFile("cms", "dialysis.csv"))
    x <- paste(
      "Network State Profit.or.Non.Profit Late.Shift X..of.Dialysis.Stations",
      "Offers.in.center.hemodialysis Offers.peritoneal.dialysis",
      "Offers.home.hemodialysis.training Certification.Date"
    )
    y <- "Number.of.patients.included.in.hospitalization.summary"
    chain <- d$Chain.Organization
    chain[tolower(chain) %in% c("", "independent")] <- NA
    realSet(d[words(x)], d[[y]], unit = chain)
  },
  `44` = function() {
    d <- readRdatasets("openintro/email")
    y <- d$exclaim_mess
    d$exclaim_mess <- NULL
    realSet(d, y)
  },
  `45` = plainSet("MASS/epil", "y", "trt base age V4", unit = "subject"),
  `46` = plainSet(
    "AER/EquationCitations",
    "cites",
    "journal pages equations mainequations appequations",
    unit = "authors"
  ),
  `47` = function() {
    d <- fromZip(
      "uci",
      "facebook.zip",
      "dataset_Facebook.csv",
      utils::read.csv2
    )
    realSet(d[1:7], d$comment)
  },
  `50` = plainSet("datasets/quakes", "stations", "lat long depth mag"),
  `51` = plainSet(
    "sandwich/InstInnovation",
    "cites",
    "sales capital employment value institutions competition acompetition",
    unit = "company"
  ),
  `52` = plainSet(
    "camerondata/patentsrd",
    "pat79",
    "scisect logk logr75 logr76 logr77 logr78 logr79"
  ),
  `54` = function() {
    d <- utils::read.csv(sourceFile("nys-inspections", "last.csv"))
    place <- strsplit(gsub("[() ]", "", d$location1), ",", fixed = TRUE)
    x <- d[words(paste(
      "inspection_type date description county municipality",
      "local_health_department permit_expiration_date"
    ))]
    x$latitude <- vapply(place, function(p) asNumber(p[1L]), 0)
    x$longitude <- vapply(place, function(p) asNumber(p[2L]), 0)
    realSet(
      x,
      d$total_critical_violations + d$total_noncritical_violations,
      unit = d$nys_health_operation_id
    )
  },
  `57` = function() {
    d <- utils::read.csv(sourceFile("collisions", "collision-2023.csv"))
    x <- paste(
      "longitude latitude police_force first_road_class road_type speed_limit",
      "junction_detail light_conditions weather_conditions",
      "road_surface_conditions urban_or_rural_area number_of_vehicles"
    )
    realSet(codesMissing(d[words(x)], "longitude"), d$number_of_casualties)
  },
  `59` = plainSet("COUNT/rwm1984", "hospvis", germanHealth),
  `60` = plainSet("COUNT/rwm1984", "docvis", germanHealth),
  `61` = plainSet("COUNT/badhealth", "numvisit", "badh age"),
  `62` = plainSet(
    "COUNT/rwm5yr",
    "docvis",
    paste(
      "hospvis year edlevel edlevel1 edlevel2 edlevel3 edlevel4",
      germanHealth
    ),
    unit = "id"
  ),
  `63` = function() {
    d <- readRdatasets("COUNT/mdvis")
    d <- d[d$reform == 0L, ]
    realSet(d[c("reform", "badh", "age", "educ", "loginc")], d$numvisit)
  },
  `65` = function() {
    d <- readRda("cran", "CARBayesdata/pollutionhealthdata.rda")
    d <- d[d$year == 2011L, ]
    realSet(d[c("pm10", "jsa", "price")], d$observed, d$expected)
  },
  `66` = plainSet("lme4/grouseticks", "TICKS", "YEAR HEIGHT", unit = "BROOD"),
  `68` = function() {
    d <- utils::read.csv(sourceFile("tidytuesday", "expeditions.csv"))
    x <- c("year", "season", "highpoint_metres", "oxygen_used")
    realSet(d[x], d$members, unit = d$peak_id)
  },
  `69` = function() {
    d <- utils::read.csv(
      sourceFile("cms", "infections.csv"),
      colClasses = "character"
    )
    of <- function(id) d[d$Measure.ID == id, ]
    seen <- of("HAI_6_NUMERATOR")
    predicted <- of("HAI_6_ELIGCASES")
    predicted <- predicted$Score[match(seen$Facility.ID, predicted$Facility.ID)]
    x <- withHospital(
      seen$Facility.ID,
      c("State", "Hospital.Type", "Hospital.Ownership", "Emergency.Services")
    )
    realSet(x, asNumber(seen$Score), asNumber(predicted))
  },
  `70` = function() {
    d <- utils::read.csv(
      sourceFile("cms", "readmissions.csv"),
      colClasses = "character"
    )
    d <- d[d$Measure.Name == "READM-30-HF-HRRP", ]
    x <- withHospital(
      d$Facility.ID,
      c("State", "Hospital.Ownership", "Emergency.Services")
    )
    expected <- asNumber(d$Expected.Readmission.Rate) / 100
    realSet(
      x,
      asNumber(d$Number.of.Readmissions),
      expected * asNumber(d$Number.of.Discharges)
    )
  },
  `72` = function() {
    d <- fromZip("uci", "diabetes.zip", "diabetic_data.csv", function(path) {
      utils::read.csv(path, na.strings = "?")
    })
    d <- d[order(d$encounter_id), ]
    d <- d[!duplicated(d$patient_nbr), ]
    drugs <- match("metformin", names(d)):match(
      "metformin.pioglitazone",
      names(d)
    )
    other <- c("encounter_id", "patient_nbr", "num_medications")
    realSet(d[setdiff(names(d), c(names(d)[drugs], other))], d$num_medications)
  },
  `73` = function() {
    d <- utils::read.csv(sourceFile("tidytuesday", "hotels.csv"))
    x <- paste(
      "hotel lead_time arrival_date_month stays_in_weekend_nights",
      "stays_in_week_nights adults children babies meal country market_segment",
      "distribution_channel is_repeated_guest reserved_room_type deposit_type",
      "customer_type adr"
    )
    agent <- d$agent
    agent[agent == "NULL"] <- NA
    realSet(d[words(x)], d$total_of_special_requests, unit = agent)
  },
  `74` = plainSet(
    "AER/RecreationDemand",
    "trips",
    "ski income userfee costC costS costH"
  ),
  `75` = function() {
    d <- readRda("inla", "Germany.rda")
    realSet(d[c("region", "x")], d$Y, d$E)
  },
  `76` = function() {
    d <- readRdatasets("openintro/loans_full_schema")
    out <- paste(
      "accounts_opened_24m total_credit_lines open_credit_lines",
      "current_installment_accounts num_satisfactory_accounts",
      "num_active_debit_accounts num_total_cc_accounts num_open_cc_accounts",
      "num_cc_carrying_balance num_mort_accounts loan_status balance paid_total",
      "paid_principal paid_interest paid_late_fees"
    )
    realSet(d[setdiff(names(d), words(out))], d$accounts_opened_24m)
  },
  `78` = plainSet(
    "AER/Medicaid1986",
    "visits",
    paste(
      "children age income health1 health2 access married gender ethnicity",
      "school enroll program"
    ),
    exposure = "exposure"
  ),
  `79` = plainSet(
    "mlmRev/Mmmec",
    "deaths",
    "nation uvb",
    exposure = "expected",
    unit = "region"
  ),
  `80` = mepsSet("ERTOT22"),
  `81` = mepsSet("OBTOTV22"),
  `82` = mepsSet("RXTOT22"),
  `83` = plainSet(
    "stevedata/mmb_war",
    "sumevents",
    "year dyfatmin dyfatmax mmb",
    unit = "ccode1 ccode2"
  ),
  `84` = function() {
    read <- function(name) {
      fromZip(
        "msha",
        paste0(name, ".zip"),
        paste0(name, ".txt"),
        function(path) {
          # quotes stand inside quoted text, and no field holds the separator
          lines <- readLines(path, encoding = "latin1", warn = FALSE)
          lines <- iconv(lines, "latin1", "ASCII", sub = " ")
          parts <- strsplit(paste0(lines, "|."), "|", fixed = TRUE)
          names <- gsub("\"", "", parts[[1L]], fixed = TRUE)
          parts <- parts[lengths(parts) == length(names)]
          d <- as.data.frame(do.call(rbind, parts[-1L]))
          d[] <- lapply(d, function(v) gsub("^\"|\"$", "", v))
          stats::setNames(d, names)
        }
      )
    }
    worked <- read("MinesProdYearly")
    worked <- worked[worked$CALENDAR_YR == "2024", ]
    hours <- tapply(asNumber(worked$ANNUAL_HRS), worked$MINE_ID, sum)
    hurt <- read("Accidents")
    hurt <- hurt[hurt$CAL_YR == "2024" & hurt$CONTRACTOR_ID == "", ]
    injuries <- tapply(asNumber(hurt$NO_INJURIES), hurt$MINE_ID, sum)
    y <- injuries[names(hours)]
    y[is.na(y)] <- 0
    mines <- read("Mines")
    x <- words(paste(
      "COAL_METAL_IND CURRENT_MINE_TYPE STATE COMPANY_TYPE DISTRICT",
      "PRIMARY_CANVASS PRIMARY_SIC PORTABLE_OPERATION DAYS_PER_WEEK",
      "HOURS_PER_SHIFT PROD_SHIFTS_PER_DAY PART48_TRAINING"
    ))
    x <- mines[match(names(hours), mines$MINE_ID), x]
    numbers <- c("DAYS_PER_WEEK", "HOURS_PER_SHIFT", "PROD_SHIFTS_PER_DAY")
    x[numbers] <- lapply(x[numbers], asNumber)
    realSet(x, as.vector(y), as.vector(hours))
  },
  `85` = function() {
    d <- fromZip("geoda", "natregimes.zip", "natregimes.csv", utils::read.csv)
    x <- "UE90 DV90 MA90 POL90 DNL90 MFIL89 FP89 BLK90 GI89 FH90"
    # a yearly number, the mean of three years
    realSet(d[words(x)], round(3 * d$HC90), 3 * d$PO90)
  },
  `86` = function() {
    d <- utils::read.csv(sourceFile("cms", "nursing.csv"))
    x <- words(paste(
      "State Urban Ownership.Type Number.of.Certified.Beds",
      "Average.Number.of.Residents.per.Day Provider.Type",
      "Provider.Resides.in.Hospital Number.of.Facilities.in.Chain",
      "Date.First.Approved.to.Provide.Medicare.and.Medicaid.Services",
      "Continuing.Care.Retirement.Community",
      "Provider.Changed.Ownership.in.Last.12.Months",
      "With.a.Resident.and.Family.Council",
      "Automatic.Sprinkler.Systems.in.All.Required.Areas"
    ))
    staff <- "Hours[.]per[.]Resident|hours[.]per[.]resident|[Tt]urnover$|"
    staff <- paste0(staff, "administrators|Case[.]Mix[.]Index")
    x <- c(x, grep(staff, names(d), value = TRUE))
    y <- d$Rating.Cycle.1.Number.of.Standard.Health.Deficiencies
    realSet(d[x], y)
  },
  `87` = function() {
    d <- fromZip(
      "uci",
      "news.zip",
      "OnlineNewsPopularity/OnlineNewsPopularity.csv",
      utils::read.csv
    )
    realSet(d[setdiff(names(d), c("url", "timedelta", "shares"))], d$shares)
  },
  `88` = function() {
    works <- lapply(1:5, function(page) {
      file <- sprintf("sample-%d.json", page)
      jsonlite::fromJSON(sourceFile("openalex", file), FALSE)$results
    })
    works <- unlist(works, recursive = FALSE)
    text <- function(v) if (is.null(v)) NA_character_ else v
    x <- data.frame(
      language = vapply(works, function(w) text(w$language), ""),
      field = vapply(
        works,
        function(w) text(w$primary_topic$field$display_name),
        ""
      ),
      access = vapply(works, function(w) text(w$open_access$oa_status), ""),
      authors = vapply(works, function(w) length(w$authorships), 0L),
      countries = vapply(works, function(w) w$countries_distinct_count, 0L),
      institutions = vapply(
        works,
        function(w) w$institutions_distinct_count,
        0L
      ),
      references = vapply(works, function(w) w$referenced_works_count, 0L)
    )
    issued <- as.Date(vapply(works, function(w) w$publication_date, ""))
    realSet(
      x,
      vapply(works, function(w) w$cited_by_count, 0L),
      as.numeric(as.Date("2026-12-28") - issued) / 365.25
    )
  },
  `89` = function() {
    d <- readRda("cran", "glmmTMB/Owls.rda")
    realSet(
      d[c("FoodTreatment", "SexParent", "ArrivalTime")],
      d$SiblingNegotiation,
      d$BroodSize,
      d$Nest
    )
  },
  `92` = function() {
    d <- readRda("casdatasets", "pg15training.rda")
    d <- d[d$CalYear == 2009L, ]
    made <- words("PolNum Exppdays Numtppd Numtpbi Indtppd Indtpbi")
    realSet(
      d[setdiff(names(d), made)],
      d$Numtppd + d$Numtpbi,
      d$Exppdays,
      d$PolNum
    )
  },
  `93` = plainSet(
    "agridat/keen.potatodamage",
    "count",
    "energy weight gen rod damage"
  ),
  `94` = randSet("mdvis"),
  `95` = randSet("totadm"),
  `96` = randSet("mentvis"),
  `97` = plainSet("COUNT/nuts", "cones", "ntrees dbh height cover"),
  `98` = function() {
    d <- readRdatasets("boot/aids")
    d <- d[d$dud == 0L, ]
    realSet(d[c("delay", "time", "quarter")], d$y, unit = d$time)
  },
  `99` = function() {
    d <- readRdatasets("AER/Fatalities")
    y <- d$fatal
    # the parts of the same deaths, by hour, age and kind
    parts <- grep("fatal", names(d), value = TRUE)
    realSet(d[setdiff(names(d), c("state", parts))], y, d$pop, d$state)
  },
  `100` = plainSet(
    "MASS/ships",
    "incidents",
    "type year period",
    exposure = "service"
  ),
  `101` = plainSet(
    "insuranceData/SingaporeAuto",
    "Clm_Count",
    "SexInsured NCD AgeCat PC VAgeCat",
    exposure = "Exp_weights"
  ),
  `102` = function() {
    counts <- readRda("cran", "vegan/mite.rda")
    cores <- readRda("cran", "vegan/mite.env.rda")
    core <- rep(seq_len(nrow(counts)), ncol(counts))
    x <- cores[core, ]
    x$species <- rep(names(counts), each = nrow(counts))
    realSet(x, unlist(counts, use.names = FALSE), unit = core)
  },
  `104` = function() {
    d <- readRda("cran", "glmmTMB/Salamanders.rda")
    x <- c("mined", "cover", "sample", "DOP", "Wtemp", "DOY", "spp")
    realSet(d[x], d$count, unit = d$site)
  },
  `105` = function() {
    d <- fromZip("uci", "student.zip", "student.zip", function(path) {
      file <- utils::unzip(path, "student-por.csv", exdir = dirname(path))
      utils::read.csv2(file)
    })
    realSet(d[setdiff(names(d), "absences")], d$absences)
  },
  `107` = function() {
    d <- readRda("casdatasets", "swmotorcycle.rda")
    x <- "OwnerAge Gender Area RiskClass VehAge BonusClass"
    realSet(d[words(x)], d$ClaimNb, d$Exposure)
  },
  `109` = plainSet("MASS/Traffic", "y", "limit year day", unit = "day"),
  `110` = function() {
    d <- readRda("cran", "AHMbook/MHB2014.rda")
    seen <- apply(d$counts, c(1L, 3L), function(v) {
      if (all(is.na(v))) NA else any(v > 0, na.rm = TRUE)
    })
    realSet(
      d$sites[setdiff(names(d$sites), "siteID")],
      rowSums(seen),
      rowSums(d$dur, na.rm = TRUE)
    )
  },
  `112` = plainSet(
    "ggplot2/txhousing",
    "sales",
    "year month volume median listings inventory date",
    unit = "city"
  ),
  `118` = plainSet("AER/NMES1988", "novisits", elderly),
  `119` = plainSet("AER/NMES1988", "ovisits", elderly),
  `120` = plainSet("AER/NMES1988", "hospital", elderly),
  `121` = plainSet("AER/NMES1988", "visits", elderly),
  `122` = plainSet("AER/NMES1988", "nvisits", elderly),
  `123` = plainSet(
    "camerondata/vietnam_ind",
    "illness",
    vietnam,
    unit = "commune"
  ),
  `124` = plainSet(
    "camerondata/vietnam_ind",
    "pharvis",
    paste(vietnam, "illness injury illdays actdays"),
    unit = "commune"
  ),
  `125` = plainSet("COUNT/loomis", "anvisits", "gender income travel"),
  `126` = function() {
    d <- readRda("cran", "flexCountReg/washington_roads.rda")
    x <- c("AADT", "speed50", "ShouldWidth04", "Year")
    realSet(d[x], d$Total_crashes, d$Length, d$ID)
  },
  `127` = plainSet(
    "agridat/beall.webworms",
    "y",
    "row col trt spray lead",
    unit = "block"
  )
)

## --------------------------------------------------------- the preparation

# The same for every line. Rows without the outcome or without a positive
# exposure go. Dates become days. Text becomes a factor if values recur, else it
# goes, and so does a column of one value. Factor levels are those of the whole
# file. Missing predictors stay missing.
prepareReal <- function(d) {
  keep <- !is.na(d$y)
  if (!is.null(d$exposure)) {
    keep <- keep & !is.na(d$exposure) & d$exposure > 0
  }
  y <- as.numeric(d$y[keep])
  if (any(y < 0 | y != round(y))) {
    stop("an outcome is not a count")
  }
  x <- lapply(as.list(d$x), function(v) preparedColumn(v[keep]))
  x <- x[!vapply(x, is.null, NA)]
  names(x) <- make.names(names(x), unique = TRUE)
  if (length(x) == 0L) {
    stop("no predictor is left")
  }
  list(
    x = as.data.frame(x, stringsAsFactors = FALSE),
    y = y,
    offset = if (!is.null(d$exposure)) log(as.numeric(d$exposure[keep])),
    unit = if (!is.null(d$unit)) unitNumbers(d$unit[keep])
  )
}

preparedColumn <- function(v) {
  if (inherits(v, c("Date", "POSIXt"))) {
    v <- as.numeric(as.Date(v))
  }
  if (is.logical(v)) {
    v <- as.integer(v)
  }
  if (is.factor(v) || is.character(v)) {
    v <- trimws(as.character(v))
    v[!nzchar(v)] <- NA
    known <- v[!is.na(v)]
    days <- asDays(known)
    if (!is.null(days)) {
      number <- rep(NA_real_, length(v))
      number[!is.na(v)] <- days
      v <- number
    } else if (anyDuplicated(known) == 0L) {
      return(NULL)
    } else {
      v <- factor(v, levels = sort(unique(known), method = "radix"))
    }
  }
  if (length(unique(v[!is.na(v)])) < 2L) NULL else v
}

# Days since 1970 where every value is a date, else NULL.
asDays <- function(v) {
  forms <- c(
    "%Y-%m-%d" = "^[0-9]{4}-[0-9]{2}-[0-9]{2}([T ].*)?$",
    "%m/%d/%Y" = "^[0-9]{1,2}/[0-9]{1,2}/[0-9]{4}$",
    "%B %d, %Y" = "^[A-Z][a-z]+ [0-9]{1,2}, [0-9]{4}$"
  )
  for (form in names(forms)) {
    if (length(v) > 0L && all(grepl(forms[[form]], v))) {
      days <- as.numeric(as.Date(v, form))
      return(if (anyNA(days)) NULL else days)
    }
  }
  NULL
}

# Units by number, a row without a name being one of its own.
unitNumbers <- function(unit) {
  unit <- as.character(unit)
  alone <- is.na(unit) | !nzchar(trimws(unit)) | unit == "NA"
  unit[alone] <- paste0("\001", which(alone))
  match(unit, unique(unit))
}

# A line prepared, kept beside the downloads, since some files take minutes to
# read. The copy is made anew when this file, the reader of ARFF files or an
# address changes, and is checked against counts-real.csv.
preparedReal <- function(line) {
  line <- as.character(line)
  held <- realHeld[[line]]
  if (!is.null(held)) {
    return(held)
  }
  files <- c("counts-real.R", "problems.R", "sources.csv")
  key <- unname(tools::md5sum(file.path(harnessDir(), files)))
  path <- file.path(suiteDir(), "data", "counts-real", paste0(line, ".rds"))
  if (file.exists(path)) {
    kept <- readRDS(path)
    if (identical(kept$key, key)) {
      return(kept$set)
    }
  }
  set <- prepareReal(realRecipes[[line]]())
  stated <- realLines()
  stated <- stated[stated$line == line, ]
  if (!identical(preparedAs(set), paste(stated[preparedColumns]))) {
    stop("line ", line, " is not the set that counts-real.csv describes")
  }
  saveAtomic(list(key = key, set = set), path)
  set
}
preparedColumns <- c("rows", "predictors", "checksum")
preparedAs <- function(set) {
  paste(c(length(set$y), ncol(set$x), dataChecksum(set)))
}

# The lines a run needs, read once, so that the processes of its fits share them.
realHeld <- new.env()
holdReal <- function(names) {
  for (name in intersect(names, realNames())) {
    line <- as.character(countProblems[[name]]$line)
    realHeld[[line]] <- preparedReal(line)
  }
}

## -------------------------------------------------------------- the splits

# At most so many rows train and test, drawn anew in each split.
realTraining <- 10000L
realTest <- 2500L

# The rows of one split: a fifth held out at random, or units until they hold a
# fifth of the rows.
splitReal <- function(set, most = realTraining) {
  n <- length(set$y)
  aim <- ceiling(n / 5)
  if (is.null(set$unit)) {
    held <- sample.int(n, aim)
  } else {
    size <- tabulate(set$unit)
    drawn <- sample.int(length(size))
    enough <- match(TRUE, cumsum(size[drawn]) >= aim)
    held <- which(set$unit %in% drawn[seq_len(enough)])
  }
  few <- function(rows, limit) {
    if (length(rows) > limit) rows[sample.int(length(rows), limit)] else rows
  }
  list(train = few(setdiff(seq_len(n), held), most), test = few(held, realTest))
}

# A predictor with no missing value among the training rows has its missing test
# values replaced by the training rows' median or commonest level.
filledTest <- function(train, test) {
  for (name in names(train)) {
    gaps <- is.na(test[[name]])
    if (any(gaps) && !anyNA(train[[name]])) {
      test[[name]][gaps] <- usualValue(train[[name]])
    }
  }
  test
}

usualValue <- function(x) {
  if (is.numeric(x)) {
    return(stats::median(x, na.rm = TRUE))
  }
  counted <- table(x)
  names(counted)[which.max(counted)]
}

# The training and the test rows of one split of a line, at most `most` to train.
makeRealCounts <- function(line, most = realTraining) {
  force(c(line, most))
  function(seed, rep, size) {
    set <- preparedReal(line)
    rows <- withSeed(seed, splitReal(set, most))
    x <- set$x[rows$train, , drop = FALSE]
    list(
      x = x,
      y = set$y[rows$train],
      offset = set$offset[rows$train],
      xNew = filledTest(x, set$x[rows$test, , drop = FALSE]),
      yNew = set$y[rows$test],
      offsetNew = set$offset[rows$test],
      shape = NA_real_
    )
  }
}

# Every split that a run would use is drawn before it fits anything. One whose
# training counts are all 0 stops it: the constant rate that stands in for a
# failed fit has no estimate there.
checkSplits <- function(size, jobs) {
  splits <- unique(jobs[jobs$problem %in% realNames(), c("problem", "rep")])
  holdReal(splits$problem)
  for (i in seq_len(nrow(splits))) {
    name <- splits$problem[i]
    rep <- splits$rep[i]
    p <- countProblems[[name]]
    set <- preparedReal(p$line)
    seed <- seedOf(name, size, rep, "data")
    rows <- withSeed(seed, splitReal(set, p$most))
    if (sum(set$y[rows$train]) == 0) {
      stop(
        "nothing was fitted: every training count is 0 in split ",
        rep,
        " of ",
        p$label
      )
    }
  }
}

## ---------------------------------------------------- their place in the list

# The rows a split has to train on, before units make it uneven.
trainingRows <- function(rows, most = realTraining) {
  pmin(rows - ceiling(rows / 5), most)
}

# A line's real outcome among the count problems: 30 splits below 2,500 rows and
# 10 above. In a study that cuts its cost one of more than 5,000 training rows
# has another name and at most 5,000.
realCountProblem <- function(line, most = realTraining) {
  rows <- trainingRows(line$rows, most)
  p <- countProblem(
    line$name,
    makeRealCounts(line$line, most),
    0L,
    if (line$rows < 2500) 30L else 10L,
    rows / 50,
    timing = as.integer(most == realTraining)
  )
  facts <- c("line", "source", "marked", "earlier")
  c(p, as.list(line[facts]), list(most = most, rows = rows))
}

realCountProblems <- function() {
  lines <- realLines()
  lines <- lines[lines$run, ]
  made <- lapply(seq_len(nrow(lines)), function(i) realCountProblem(lines[i, ]))
  names(made) <- paste0("real-", lines$line)
  large <- which(trainingRows(lines$rows) > cutTraining)
  cut <- lapply(large, function(i) realCountProblem(lines[i, ], cutTraining))
  names(cut) <- paste0("real5k-", lines$line[large])
  c(made, cut)
}
cutTraining <- 5000L

realNames <- function() {
  names(Filter(function(p) !is.null(p$line), countProblems))
}
