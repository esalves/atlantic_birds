# avonet_migration.R
# ---------------------------------------------------------------------------
# WHAT: migratory status of the 73 analysed species from AVONET (Tobias et al.
# 2022, Ecology Letters 25: 581-597; CC BY 4.0). AVONET "Migration":
# 1 = sedentary, 2 = partially migratory, 3 = migratory.
# WHY (peer review, 2026-12): ATLANTIC BIRD TRAITS does not record migratory
# status, so the manuscript made no claim about residency. AVONET lets us say
# how many of the focal species are not sedentary.
#
# AVONET is not redistributed with this repository. Download "AVONET
# Supplementary dataset 1.xlsx" (https://doi.org/10.6084/m9.figshare.16586228)
# and pass its path:
# RUN: Rscript Analysis/scripts/avonet_migration.R --avonet <path to the xlsx>
# OUT: Analysis/output/avonet_migration.csv  (one row per species)
# ---------------------------------------------------------------------------
suppressMessages({ library(dplyr); library(readxl) })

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
raw_path     <- function(...) file.path(ANALYSIS_DIR, "data", "raw", ...)
derived_path <- function(...) file.path(ANALYSIS_DIR, "data", "derived", ...)
out_path     <- function(...) file.path(ANALYSIS_DIR, "output", ...)
script_path  <- function(...) file.path(ANALYSIS_DIR, "scripts", ...)
source(script_path("_phylo_engine.R"))          # phylo_species_name(): ABT -> current eBird/Clements names

a <- commandArgs(trailingOnly = TRUE); i <- match("--avonet", a)
if (is.na(i) || i == length(a) || !file.exists(a[i + 1])) stop("Pass --avonet <path to 'AVONET Supplementary dataset 1.xlsx'>")
AVONET <- a[i + 1]

load(derived_path("passer90.rda"))
spp <- passer90 %>% group_by(Binomial) %>%
  summarise(n_records = n(), n_wing = sum(!is.na(conc.wing.length)), .groups = "drop") %>%
  mutate(abt_name = gsub("_", " ", Binomial), ebird_name = gsub("_", " ", phylo_species_name(Binomial)))

read_excel <- function(...) suppressWarnings(readxl::read_excel(...))   # AVONET writes "NA" in numeric columns
ebird    <- read_excel(AVONET, sheet = "AVONET2_eBird")    %>% select(name = Species2, Migration)
birdlife <- read_excel(AVONET, sheet = "AVONET1_BirdLife") %>% select(name = Species1, Migration)
birdtree <- read_excel(AVONET, sheet = "AVONET3_BirdTree") %>% select(name = Species3, Migration)
lookup <- function(nm, tab) tab$Migration[match(nm, tab$name)]

# match on the current eBird name first, then on the 2018 ABT name, in each AVONET taxonomy
cand <- list(c("ebird_name", "ebird"), c("abt_name", "ebird"), c("ebird_name", "birdlife"), c("abt_name", "birdlife"),
             c("ebird_name", "birdtree"), c("abt_name", "birdtree"))
tabs <- list(ebird = ebird, birdlife = birdlife, birdtree = birdtree)
spp$migration <- NA_integer_; spp$matched_on <- NA_character_
for (cc in cand) {
  m <- suppressWarnings(as.integer(lookup(spp[[cc[1]]], tabs[[cc[2]]]))); fill <- is.na(spp$migration) & !is.na(m)
  spp$migration[fill] <- m[fill]; spp$matched_on[fill] <- paste(cc[2], cc[1], sep = ":")
}
spp$migration_label <- c("sedentary", "partially migratory", "migratory")[spp$migration]
out <- spp %>% select(abt_name, ebird_name, n_records, n_wing, migration, migration_label, matched_on) %>% arrange(desc(migration), abt_name)
write.csv(out, out_path("avonet_migration.csv"), row.names = FALSE)

cat("unmatched:", sum(is.na(out$migration)), "\n"); print(table(out$migration_label, useNA = "ifany"))
cat("records by status:\n"); print(out %>% group_by(migration_label) %>% summarise(species = n(), records = sum(n_records), wing = sum(n_wing)))
print(as.data.frame(out %>% filter(is.na(migration) | migration > 1)))
