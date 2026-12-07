# referee_span_filter_traits.R
# ---------------------------------------------------------------------------
# WHY (peer review, 2026-12): companion to referee_span_filter.R (wing length).
# Refits the fully adjusted model (M3) of log body mass, bill width and bill
# length on subsets of species defined by the span and number of that trait's
# own records, to see whether the estimates and the among-species variation in
# slopes depend on the species filter. The submitted filter (>= 30 records and
# span >= 5 years) was applied to all live records of a species, so a species
# can enter a trait model with few records, or a short series, for that trait.
#
# Model (as atlantic_multitrait.R, phylogenetic tier, M3):
#   y ~ Sex + scaled_yr + scaled_lat + scaled_lon + scaled_alt + season +
#       (1 + scaled_yr || spp) + (1 | src) + (1 | site) + (1 | ring)
#   on complete cases, plus the phylogenetic species intercept (propto).
# Scenarios: all (as submitted); trait span >= 5, 10, 15, 20 years; >= 30 trait
#   records; span >= 10 and >= 30 records. Covariates keep the full-sample
#   standardisation. glmmTMB REML on --trees trees (default 50), Rubin-pooled;
#   trees with a non-positive-definite Hessian are dropped.
#
# RUN:   Rscript Analysis/scripts/referee_span_filter_traits.R --trees 50 --cores 8
# smoke: Rscript Analysis/scripts/referee_span_filter_traits.R --trees 2
# OUT:   Analysis/output/referee_reruns/span_filter_traits.rds (+ _summary.csv)
# ---------------------------------------------------------------------------
suppressMessages({ library(dplyr); library(parallel) })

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
source(script_path("_phylo_engine.R"))

opt <- function(flag, default) { a <- commandArgs(trailingOnly = TRUE); i <- match(flag, a)
  if (is.na(i)) default else if (i == length(a) || startsWith(a[i + 1], "--")) TRUE else a[i + 1] }
N_TREES <- as.integer(opt("--trees", 50))
CORES   <- as.integer(opt("--cores", max(1L, detectCores() - 1L)))
OUT_DIR <- out_path("referee_reruns"); dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
tag <- if (N_TREES < 50) sprintf("_%dtrees", N_TREES) else ""

load(derived_path("passer90.rda"))
SD_YR <- as.numeric(attr(passer90$scaled_yr, "scaled:scale")); DEC <- 10 / SD_YR
d <- passer90 %>%
  mutate(scaled_yr = as.numeric(scaled_yr), scaled_lat = as.numeric(scaled_lat),
         scaled_lon = as.numeric(scaled_lon), scaled_alt = as.numeric(scaled_alt),
         Sex = factor(Sex, levels = c("Female", "Male")),
         src = factor(Main_researcher), site = factor(Municipality),
         ring = factor(ifelse(is.na(Ring), paste0("unringed_", ID_ABT), paste(Ring, Binomial, sep = "|"))),
         season = factor(season, levels = c("DJF", "MAM", "JJA", "SON")),
         species_name = phylo_species_name(Binomial), spp = factor(species_name))

TRAITS <- c(ln_body_mass = "ln_body_mass", bill_width = "Bill_width.mm.", bill_length = "Bill_length.mm.")
IS_LOG <- c(ln_body_mass = TRUE, bill_width = FALSE, bill_length = FALSE)
SCENARIOS <- list(
  all        = function(s) rep(TRUE, nrow(s)),
  span5      = function(s) s$span >= 5,
  span10     = function(s) s$span >= 10,
  span15     = function(s) s$span >= 15,
  span20     = function(s) s$span >= 20,
  n30        = function(s) s$n >= 30,
  span10_n30 = function(s) s$span >= 10 & s$n >= 30)
F3 <- y ~ Sex + scaled_yr + scaled_lat + scaled_lon + scaled_alt + season +
  (1 + scaled_yr || spp) + (1 | src) + (1 | site) + (1 | ring)

# complete-case frame per trait; species filters use the trait's own records before the complete-case step
frames <- list(); sizes <- list(); trait_mean <- c()
for (tr in names(TRAITS)) {
  dt <- d[!is.na(d[[TRAITS[[tr]]]]), ]; dt$y <- dt[[TRAITS[[tr]]]]
  trait_mean[tr] <- if (IS_LOG[[tr]]) mean(exp(dt$y)) else mean(dt$y)
  sp_tab <- dt %>% group_by(species_name) %>% summarise(n = n(), span = max(Year) - min(Year), .groups = "drop")
  for (sc in names(SCENARIOS)) {
    keep <- sp_tab$species_name[SCENARIOS[[sc]](sp_tab)]
    x <- dt %>% filter(species_name %in% keep, !is.na(site), !is.na(scaled_lon), !is.na(scaled_alt), !is.na(season)) %>%
      droplevels() %>% as.data.frame()
    frames[[paste(tr, sc)]] <- x
    sizes[[paste(tr, sc)]] <- data.frame(trait = tr, scenario = sc, n_species = n_distinct(x$species_name), n_records = nrow(x),
                                         n_contributors = nlevels(x$src), n_municipalities = nlevels(x$site))
  }
}
sizes <- do.call(rbind, sizes); rownames(sizes) <- NULL
print(sizes)

fit_one <- function(tr, sc, tree) {
  dat <- frames[[paste(tr, sc)]]
  empty <- data.frame(trait = tr, scenario = sc, tree = tree, estimate = NA, se = NA, sd_slope = NA, pd = FALSE)
  if (n_distinct(dat$species_name) < 5) return(empty)
  A <- phylo_A_list(sort(unique(as.character(dat$species_name))), n_trees = N_TREES)[[tree]]
  fit <- tryCatch(suppressWarnings(fit_phylo_glmmtmb(F3, dat, A)), error = function(e) NULL)
  if (is.null(fit)) return(empty)
  co <- summary(fit)$coefficients$cond
  # among-species SD of the year slope: the variance block that holds scaled_yr
  vc <- VarCorr(fit)$cond
  hit <- which(vapply(vc, function(v) "scaled_yr" %in% names(attr(v, "stddev")), TRUE))[1]
  sd_slope <- if (is.na(hit)) NA_real_ else unname(attr(vc[[hit]], "stddev")["scaled_yr"])
  data.frame(trait = tr, scenario = sc, tree = tree, estimate = co["scaled_yr", 1], se = co["scaled_yr", 2],
             sd_slope = sd_slope, pd = isTRUE(fit$sdr$pdHess))
}

jobs <- expand.grid(trait = names(TRAITS), scenario = names(SCENARIOS), tree = seq_len(N_TREES), stringsAsFactors = FALSE)
message(sprintf("[span-traits] %d fits on %d cores", nrow(jobs), CORES))
t0 <- Sys.time()
rows <- mclapply(seq_len(nrow(jobs)), function(k) fit_one(jobs$trait[k], jobs$scenario[k], jobs$tree[k]), mc.cores = CORES)
bad <- vapply(rows, function(r) !is.data.frame(r), TRUE); if (any(bad)) warning(sum(bad), " fits failed")
per_tree <- do.call(rbind, rows[!bad])

pooled <- per_tree %>% filter(pd, is.finite(estimate), is.finite(se)) %>%
  group_by(trait, scenario) %>%
  summarise(m_used = n(), qbar = mean(estimate), ubar = mean(se^2), b = if (n() > 1) var(estimate) else 0,
            sd_slope = mean(sd_slope), .groups = "drop") %>%
  mutate(se = sqrt(ubar + (1 + 1 / m_used) * b), lo = qbar - 1.96 * se, hi = qbar + 1.96 * se)
# per decade: % for log mass, mm for the bill traits; slope SD in the same unit
conv <- function(x, tr) ifelse(IS_LOG[tr], 100 * (exp(x * DEC) - 1), x * DEC)
summary_tbl <- pooled %>%
  transmute(trait, scenario, m_used, per_decade = conv(qbar, trait), lo = conv(lo, trait), hi = conv(hi, trait),
            unit = ifelse(IS_LOG[trait], "%/decade", "mm/decade"), slope_sd_per_decade = conv(sd_slope, trait)) %>%
  left_join(sizes, by = c("trait", "scenario")) %>%
  arrange(match(trait, names(TRAITS)), match(scenario, names(SCENARIOS)))
print(as.data.frame(summary_tbl), digits = 3)

res <- list(generated = Sys.time(), n_trees = N_TREES, formula = deparse1(F3),
            engine = "glmmTMB REML, propto phylogenetic species intercept, Rubin-pooled",
            trait_mean = trait_mean, sizes = sizes, per_tree = per_tree, pooled = pooled,
            summary = as.data.frame(summary_tbl), secs = as.numeric(Sys.time() - t0, units = "secs"))
saveRDS(res, file.path(OUT_DIR, paste0("span_filter_traits", tag, ".rds")))
write.csv(summary_tbl, file.path(OUT_DIR, paste0("span_filter_traits_summary", tag, ".csv")), row.names = FALSE)
message(sprintf("[done] %.1f min", res$secs / 60))
