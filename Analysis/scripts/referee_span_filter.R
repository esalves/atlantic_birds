# referee_span_filter.R
# ---------------------------------------------------------------------------
# WHY (peer review, 2026-12): the species filter asks
# for a temporal span of only 5 years, and the >= 30-record minimum is applied to
# all live records of a species, not to its wing records. The reviewer asks
# whether the result survives a stricter filter. This script refits the baseline
# (M0) and fully adjusted (M3) wing models on subsets of species defined by the
# span of their WING records (last minus first capture year) and by their number
# of wing records.
#
# Scenarios: span >= 5 (all 72 species; must reproduce Supplementary Table S5),
#   span >= 10, >= 15, >= 20; >= 30 wing records; span >= 10 and >= 30 records.
# Covariates keep the standardisation of the full sample, so slopes convert to
# mm/decade with the same SD of year in every scenario.
# Engine: glmmTMB REML with the phylogenetic species intercept (propto) on each
# of --trees trees (default 50), Rubin-pooled; trees with a non-positive-definite
# Hessian are dropped, as in pool_rubin_df().
#
# RUN:   Rscript Analysis/scripts/referee_span_filter.R --trees 50 --cores 8
# smoke: Rscript Analysis/scripts/referee_span_filter.R --trees 2
# OUT:   Analysis/output/referee_reruns/span_filter.rds (+ span_filter_summary.csv)
# ---------------------------------------------------------------------------

local({
  f <- c("Analysis/scripts/atlantic_parallel_controlled.R", "scripts/atlantic_parallel_controlled.R",
         "atlantic_parallel_controlled.R")
  f <- f[file.exists(f)][1]
  if (is.na(f)) stop("Run from the repo root, Analysis/ or Analysis/scripts/.")
  ex <- parse(f)
  stop_at <- which(vapply(ex, function(e) startsWith(deparse(e)[1], "YEAR_TERMS <-"), TRUE))[1]
  for (e in ex[seq_len(stop_at - 1)]) eval(e, envir = globalenv())
})
suppressMessages(library(parallel))

opt <- function(flag, default) { a <- commandArgs(trailingOnly = TRUE); i <- match(flag, a)
  if (is.na(i)) default else if (i == length(a) || startsWith(a[i + 1], "--")) TRUE else a[i + 1] }
N_TREES_SF <- as.integer(opt("--trees", 50))
CORES  <- as.integer(opt("--cores", max(1L, detectCores() - 1L)))
MODELS <- strsplit(opt("--models", "M0,M3"), ",")[[1]]
stopifnot(N_TREES_SF >= 1, all(MODELS %in% names(SPECS)))
OUT_DIR <- out_path("referee_reruns"); dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
tag <- if (N_TREES_SF < 50) sprintf("_%dtrees", N_TREES_SF) else ""
MMDEC <- 10 / SD_YEAR

source(script_path("_phylo_engine.R"))
tree_species <- readRDS(derived_path("phylo_A_50trees.rds"))$species
NOT_ON_TREE <- "Herpsilochmus_sellowi"
base <- frames$w_all
base$species_name <- phylo_species_name(base$Binomial)
base <- base %>% filter(species_name %in% setdiff(tree_species, NOT_ON_TREE))
stopifnot(nrow(base) == nrow(frames$w_all))          # every wing species is on the tree

# species-level sampling summary on the wing records
sp_tab <- base %>% group_by(species_name) %>%
  summarise(n_wing = n(), span = max(Year) - min(Year), n_years = n_distinct(Year), .groups = "drop")
SCENARIOS <- list(
  span5      = function(s) s$span >= 5,
  span10     = function(s) s$span >= 10,
  span15     = function(s) s$span >= 15,
  span20     = function(s) s$span >= 20,
  n30        = function(s) s$n_wing >= 30,
  span10_n30 = function(s) s$span >= 10 & s$n_wing >= 30)
frames_sf <- lapply(SCENARIOS, function(keep) {
  sp <- sp_tab$species_name[keep(sp_tab)]
  base %>% filter(species_name %in% sp) %>% mutate(spp = factor(species_name)) %>%
    select(-yr_site_mean, -yr_src_mean, -lat_spp_mean, -yr_within_site, -yr_within_src, -lat_within_spp) %>%
    finish()
})
sizes <- do.call(rbind, lapply(names(frames_sf), function(nm) { d <- frames_sf[[nm]]
  data.frame(scenario = nm, n_species = nlevels(d$spp), n_records = nrow(d),
             n_contributors = nlevels(d$src), n_municipalities = nlevels(d$site),
             median_span = median(sp_tab$span[sp_tab$species_name %in% levels(d$spp)])) }))
print(sizes)

fit_one <- function(scen, m, tree) {
  dat <- frames_sf[[scen]]; s <- guard_spec(SPECS[[m]], dat)
  f <- as.formula(paste("conc.wing.length ~ 1 +", s$fx, "+", s$re))
  A <- phylo_A_list(sort(unique(as.character(dat$species_name))), n_trees = N_TREES_SF)[[tree]]
  fit <- tryCatch(suppressWarnings(fit_phylo_glmmtmb(f, dat, A)), error = function(e) NULL)
  if (is.null(fit)) return(data.frame(scenario = scen, model = m, tree = tree, estimate = NA, se = NA, pd = FALSE))
  co <- summary(fit)$coefficients$cond
  data.frame(scenario = scen, model = m, tree = tree, estimate = co["scaled_yr", 1], se = co["scaled_yr", 2],
             pd = isTRUE(fit$sdr$pdHess))
}

jobs <- expand.grid(scenario = names(SCENARIOS), model = MODELS, tree = seq_len(N_TREES_SF), stringsAsFactors = FALSE)
message(sprintf("[span] %d fits (%s; %d scenarios; %d trees) on %d cores", nrow(jobs), paste(MODELS, collapse = "/"),
                length(SCENARIOS), N_TREES_SF, CORES))
t0 <- Sys.time()
rows <- mclapply(seq_len(nrow(jobs)), function(k) fit_one(jobs$scenario[k], jobs$model[k], jobs$tree[k]), mc.cores = CORES)
bad <- vapply(rows, function(r) !is.data.frame(r), TRUE); if (any(bad)) warning(sum(bad), " fits failed")
per_tree <- do.call(rbind, rows[!bad])

pooled <- per_tree %>% filter(pd, is.finite(estimate), is.finite(se)) %>%
  group_by(scenario, model) %>%
  summarise(m_used = n(), qbar = mean(estimate), ubar = mean(se^2), b = if (n() > 1) var(estimate) else 0, .groups = "drop") %>%
  mutate(se = sqrt(ubar + (1 + 1 / m_used) * b), lo = qbar - 1.96 * se, hi = qbar + 1.96 * se)
summary_tbl <- pooled %>%
  transmute(scenario, model, m_used, mm_decade = qbar * MMDEC, lo = lo * MMDEC, hi = hi * MMDEC, se = se * MMDEC) %>%
  left_join(sizes, by = "scenario") %>%
  arrange(match(scenario, names(SCENARIOS)), match(model, MODELS))
print(as.data.frame(summary_tbl), digits = 3)

res <- list(generated = Sys.time(), n_trees = N_TREES_SF, models = MODELS,
            engine = "glmmTMB REML, propto phylogenetic species intercept, Rubin-pooled",
            species = as.data.frame(sp_tab), sizes = sizes, per_tree = per_tree, pooled = pooled,
            summary = as.data.frame(summary_tbl), secs = as.numeric(Sys.time() - t0, units = "secs"))
saveRDS(res, file.path(OUT_DIR, paste0("span_filter", tag, ".rds")))
write.csv(summary_tbl, file.path(OUT_DIR, paste0("span_filter_summary", tag, ".csv")), row.names = FALSE)
message(sprintf("[done] %.1f min", res$secs / 60))
