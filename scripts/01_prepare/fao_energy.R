#!/usr/bin/env Rscript
# Country dietary energy supply (FAO Food Balance Sheets), for osmo_sodium.R.
#
#   Rscript scripts/01_prepare/fao_energy.R
#
# GDD 2018 has no energy intake (v21 is in the codebook but not in the download, and all
# GDD intakes are standardised to 2000 kcal/day), so energy comes from FAO: daily calorie
# supply per person (kcal/day), FAOSTAT Food Balances, as exported by Our World in Data.
# This is food supply, not intake: it includes food wasted at retail and at home, so it
# overstates intake, more so in high-income countries. No uncertainty interval.
#
# Downloaded once (2026-12-04; OWID last updated 2026-11-23) into data/fao_energy/:
#   https://ourworldindata.org/grapher/daily-per-capita-caloric-supply.csv?v=1&csvType=full&useColumnShortNames=false
#   (and the matching .metadata.json)
# Rule: year 2018, to match GDD 2018.
# Output: data/energy_fao_country.csv  country_code, energy_kcal_d, year, source

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

RAW <- "data/fao_energy/daily-per-capita-caloric-supply.csv"
OUT <- "data/energy_fao_country.csv"
YEAR <- 2018

e <- read_csv(RAW, show_col_types = FALSE)
stopifnot(names(e) == c("Entity", "Code", "Year", "Daily calorie supply per person"))
out <- e %>%
  filter(Year == YEAR, !is.na(Code), nchar(Code) == 3) %>%
  transmute(country_code = Code, energy_kcal_d = round(`Daily calorie supply per person`),
            year = Year, source = "FAOSTAT Food Balances, daily calorie supply per person (via Our World in Data)") %>%
  arrange(country_code)
stopifnot(!anyDuplicated(out$country_code))
write_csv(out, OUT)
cat(sprintf("%d countries written to %s\n", nrow(out), OUT))
