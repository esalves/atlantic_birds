# sampling_summary.R
# ---------------------------------------------------------------------------
# WHAT: temporal and spatial sampling of every species, per trait, in the
# analytical sample (passer90.rda): number of records, first and last year,
# span (last minus first year), number of distinct years sampled, number of
# municipalities and contributors, and the longest span within one municipality.
# Also the temporal replication of contributors, municipalities and coordinate
# localities in the wing sample.
# WHY (peer review, 2026-12): the manuscript reported only the minimum span
# (5 years) and the minimum number of records (30, over all traits), so a
# reader could not judge how long the typical series is.
#
# RUN: Rscript Analysis/scripts/sampling_summary.R   (repo root, Analysis/ or scripts/)
# OUT: Analysis/output/sampling_by_species.csv   one row per species x trait
#      Analysis/output/sampling_summary.csv      one row per trait
#      Analysis/output/sampling_replication.csv  contributors / municipalities / localities (wing)
# ---------------------------------------------------------------------------
suppressMessages(library(dplyr))

.find_analysis_dir <- function() {
  d <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
  for (i in 1:10) {
    if (dir.exists(file.path(d, "data", "derived")) && dir.exists(file.path(d, "scripts"))) return(d)
    if (dir.exists(file.path(d, "Analysis", "data", "derived"))) return(normalizePath(file.path(d, "Analysis"), winslash = "/"))
    parent <- dirname(d); if (identical(parent, d)) break; d <- parent
  }
  stop("Could not locate Analysis/. Run from inside the atlantic_birds repo.")
}
ANALYSIS_DIR <- .find_analysis_dir()
derived_path <- function(...) file.path(ANALYSIS_DIR, "data", "derived", ...)
out_path     <- function(...) file.path(ANALYSIS_DIR, "output", ...)

load(derived_path("passer90.rda"))
d <- passer90 %>% mutate(wing = conc.wing.length,
                         wing_mass = ifelse(!is.na(conc.wing.length) & !is.na(Body_mass.g.), 1, NA))
TRAITS <- c(any = NA, wing = "wing", body_mass = "Body_mass.g.", bill_width = "Bill_width.mm.",
            bill_length = "Bill_length.mm.", tarsus = "Tarsus_length.mm.", wing_and_mass = "wing_mass")

by_species <- bind_rows(lapply(names(TRAITS), function(tr) {
  x <- if (is.na(TRAITS[[tr]])) d else d[!is.na(d[[TRAITS[[tr]]]]), ]
  site_span <- x %>% group_by(Binomial, Municipality) %>%
    summarise(s = max(Year) - min(Year), .groups = "drop") %>%
    group_by(Binomial) %>% summarise(longest_span_one_municipality = max(s), .groups = "drop")
  x %>% group_by(Binomial) %>%
    summarise(n_records = n(), first_year = min(Year), last_year = max(Year), span = max(Year) - min(Year),
              n_years = n_distinct(Year), n_municipalities = n_distinct(Municipality),
              n_contributors = n_distinct(Main_researcher), .groups = "drop") %>%
    left_join(site_span, by = "Binomial") %>% mutate(trait = tr, .before = 1)
}))

q <- function(x) sprintf("%s (%s-%s)", format(median(x)), min(x), max(x))
summary_tbl <- by_species %>% group_by(trait) %>%
  summarise(n_species = n(), total_records = sum(n_records),
            records_per_species = q(n_records), span_years = q(span), mean_span = round(mean(span), 1),
            distinct_years = q(n_years), municipalities = q(n_municipalities),
            spp_under_30_records = sum(n_records < 30),
            spp_span_ge5 = sum(span >= 5), spp_span_ge10 = sum(span >= 10),
            spp_span_ge15 = sum(span >= 15), spp_span_ge20 = sum(span >= 20), .groups = "drop") %>%
  arrange(match(trait, names(TRAITS)))

w <- d %>% filter(!is.na(wing)) %>% mutate(locality = paste(Longitude_decimal_degrees, Latitude_decimal_degrees))
rep_unit <- function(col, label) {
  s <- w %>% group_by(.data[[col]]) %>% summarise(n = n(), span = max(Year) - min(Year), ny = n_distinct(Year), .groups = "drop")
  data.frame(unit = label, n_units = nrow(s), median_distinct_years = median(s$ny), mean_distinct_years = round(mean(s$ny), 2),
             single_year_units = sum(s$ny == 1), records_in_single_year_units = sum(s$n[s$ny == 1]),
             units_calendar_span_ge10 = sum(s$span >= 9), records_calendar_span_ge10 = sum(s$n[s$span >= 9]),
             units_distinct_years_ge10 = sum(s$ny >= 10), records_distinct_years_ge10 = sum(s$n[s$ny >= 10]))
}
replication <- bind_rows(rep_unit("Main_researcher", "contributor"), rep_unit("Municipality", "municipality"),
                         rep_unit("locality", "coordinate locality"))

write.csv(by_species, out_path("sampling_by_species.csv"), row.names = FALSE)
write.csv(summary_tbl, out_path("sampling_summary.csv"), row.names = FALSE)
write.csv(replication, out_path("sampling_replication.csv"), row.names = FALSE)
print(as.data.frame(summary_tbl)); print(replication)
