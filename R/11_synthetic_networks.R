# 11_synthetic_networks.R
# Is a 75-person ward large enough? (response to the proposal feedback)
# We fit a simple model to the observed ward and use it to simulate larger "wards" of
# 75, 300 and 1,200 people with the same roles, the same expected number of contacts and
# contact hours per person, and the same role mixing. On each simulated network we repeat
# the main comparison, the incomplete-data experiment and spectral clustering, to see which
# conclusions depend on the size of the network.
#
# Generative model (fitted once to the observed ward):
#  - Edges: logit P(i and j ever meet) = b[role_i, role_j] + v_i + v_j (a beta-model with
#    role-pair effects). With the logit link and one indicator per person, the fitted expected
#    degree of every person equals their observed degree.
#  - Weights: log w_ij = a[role_i, role_j] + u_i + u_j + e_ij for pairs that meet, with e_ij
#    resampled from the fitted residuals. The person effect u_i keeps, for example, the
#    administrator who meets many people only briefly.
#  - Scaling: each observed person is a "type". A network of n = 75 m people has m people of
#    each type, and two people meet with probability P_hat(type_i, type_j) / m. Expected degree,
#    strength and role mixing per person stay the same as m grows; only the number of people
#    grows. m = 1 is a parametric bootstrap of the ward itself.
# Isolation budgets scale with n: k = m x (1, 3, 5, 10), i.e. the same 1.3%, 4%, 6.7%, 13.3% of
# people as in the ward. lambda and gamma are the values used for the ward (T9).

source("R/00_setup.R")
library(parallel)
g <- readRDS(file.path(PATHS$proc, "hospital_graph.rds"))
n0 <- vcount(g)
W0 <- as_adjacency_matrix(g, attr = "weight", sparse = FALSE)
lam_tab <- fread(file.path(PATHS$tab, "T9_chosen_lambdas.csv"))
lambdas <- setNames(lam_tab$lambda, lam_tab$level)

SYN <- list(
  scale       = c(1, 4, 16),   # n = 75, 300, 1,200
  n_nets      = 20,            # simulated networks per size
  n_runs      = 150,           # epidemic runs per network and condition (20 x 150 = 3,000)
  k_base      = PARAMS$k_values,
  major_share = PARAMS$major_cutoff / n0   # major outbreak: at least 20% of people (15 of 75)
)
# Each network uses its own seed, so results do not depend on the number of cores.
CORES <- if (.Platform$OS.type == "windows") 1L else max(1L, min(8L, detectCores() - 1L))

# ---- 1. Fit the generative model to the observed ward -----------------------------------------
roles_lv <- names(ROLE_COLS)
rid <- match(V(g)$role, roles_lv)
pt_index <- matrix(0L, 4, 4)                     # role pair -> column (10 unordered pairs)
pt_index[upper.tri(pt_index, diag = TRUE)] <- seq_len(10)
pt_index[lower.tri(pt_index)] <- t(pt_index)[lower.tri(pt_index)]
design <- function(i, j) {
  X <- matrix(0, length(i), n0 + 10)
  X[cbind(seq_along(i), i)] <- 1
  X[cbind(seq_along(j), j)] <- 1
  X[cbind(seq_along(i), n0 + pt_index[cbind(rid[i], rid[j])])] <- 1
  X
}
pairs <- t(combn(n0, 2))
X <- design(pairs[, 1], pairs[, 2])
w_obs <- W0[pairs]
met <- w_obs > 0
# Person effects within a role are confounded with the role-pair effects (4 aliased columns);
# predictions for every pair of types are still uniquely defined, so aliased coefficients are set to 0.
fit_e <- suppressWarnings(glm.fit(X, as.numeric(met), family = binomial(), control = list(maxit = 100)))
fit_w <- lm.fit(X[met, ], log(w_obs[met]))
coef_e <- fit_e$coefficients; coef_e[is.na(coef_e)] <- 0
coef_w <- fit_w$coefficients; coef_w[is.na(coef_w)] <- 0
res_w  <- fit_w$residuals
stopifnot(isTRUE(all.equal(unname(rowsum(c(fit_e$fitted.values, fit_e$fitted.values), c(pairs))[, 1]),
                           unname(degree(g)), tolerance = 1e-4)))   # fitted expected degree = observed degree
# 75 x 75 matrices of type-pair edge probabilities and mean log weights (diagonal = two people
# of the same type, which only occurs for m > 1)
v <- coef_e[1:n0]; Be <- matrix(coef_e[n0 + pt_index], 4)
u <- coef_w[1:n0]; Bw <- matrix(coef_w[n0 + pt_index], 4)
P_hat  <- plogis(outer(v, v, "+") + Be[rid, rid])
Mw_hat <- outer(u, u, "+") + Bw[rid, rid]

# ---- 2. Network generator and per-network analysis --------------------------------------------
gen_net <- function(m) {
  n <- n0 * m; tp <- rep(seq_len(n0), times = m)
  A <- upper.tri(diag(n)) & (matrix(runif(n * n), n) < P_hat[tp, tp] / m)
  ij <- which(A, arr.ind = TRUE)
  w  <- exp(Mw_hat[tp, tp][ij] + sample(res_w, nrow(ij), replace = TRUE))
  graph_from_data_frame(data.frame(from = ij[, 1], to = ij[, 2], weight = w), directed = FALSE,
                        vertices = data.frame(name = seq_len(n), role = roles_lv[rid[tp]]))
}

net_diag <- function(gg) {
  W <- as_adjacency_matrix(gg, attr = "weight", sparse = FALSE); r <- V(gg)$role
  share <- function(a, b) sum(W[r == a, r == b]) / sum(W[r == a, ])
  data.table(people = vcount(gg), density = edge_density(gg), mean_degree = mean(degree(gg)),
             mean_strength = mean(strength(gg)), median_strength = median(strength(gg)),
             cor_degree_strength = cor(degree(gg), strength(gg)),
             transitivity = transitivity(gg, type = "global"),
             pat_time_with_nurses = share("PAT", "NUR"), med_time_with_doctors = share("MED", "MED"),
             share_in_largest_component = max(components(gg)$csize) / vcount(gg))
}

jac <- function(a, b) length(intersect(a, b)) / length(union(a, b))

run_network <- function(s, r) {
  m <- SYN$scale[s]
  set.seed(PARAMS$seed + 1100 + 100 * s + r)
  gg <- gen_net(m); n <- vcount(gg)
  W  <- as_adjacency_matrix(gg, attr = "weight", sparse = FALSE)
  tiebreak <- runif(n)
  ks <- SYN$k_base * m
  major <- ceiling(SYN$major_share * n)
  out <- list()
  add <- function(miss, lv, strategy, kb, inf, jaccard = NA_real_)
    out[[length(out) + 1]] <<- data.table(m = m, n = n, net = r, miss = miss, level = lv,
      strategy = strategy, k_base = kb, k = kb * m, mean_ar = mean(inf) / n,
      p_major = mean(inf >= major), jaccard_vs_full = jaccard)

  # (a) complete data
  cs <- centrality_scores(gg)
  sel <- lapply(setNames(STRATEGIES, STRATEGIES), function(st) lapply(ks, function(k) select_top(cs[[st]], k, tiebreak)))
  for (lv in names(lambdas)) {
    lam <- lambdas[[lv]]
    add(0, lv, "none", 0, sim_fixed(W, lam, PARAMS$gamma, integer(0), SYN$n_runs))
    for (ki in seq_along(ks)) {
      add(0, lv, "random", SYN$k_base[ki], sim_random(W, lam, PARAMS$gamma, ks[ki], SYN$n_runs))
      for (st in STRATEGIES)
        add(0, lv, st, SYN$k_base[ki], sim_fixed(W, lam, PARAMS$gamma, sel[[st]][[ki]], SYN$n_runs))
    }
  }
  # (b) incomplete data: rank on a network with 20% / 40% of edges hidden, spread on the full one
  for (miss in PARAMS$miss_levels) {
    cso <- centrality_scores(delete_edges(gg, sample.int(ecount(gg), round(miss * ecount(gg)))))
    for (ki in seq_along(ks)) for (st in STRATEGIES) {
      iso <- select_top(cso[[st]], ks[ki], tiebreak)
      j <- jac(iso, sel[[st]][[ki]])
      for (lv in names(lambdas))
        add(miss, lv, st, SYN$k_base[ki], sim_fixed(W, lambdas[[lv]], PARAMS$gamma, iso, SYN$n_runs), j)
    }
  }
  # (c) spectral clustering (largest connected component), as in 08_communities.R
  comp <- components(gg); keep <- comp$membership == which.max(comp$csize)
  eig <- norm_laplacian_eigen(W[keep, keep])
  K_star <- which.max(diff(eig$values[1:12])[2:9]) + 1
  role_k <- V(gg)$role[keep]
  comm <- data.table(m = m, n = n, net = r, K_eigengap = K_star,
    ARI_eigengap = mclust::adjustedRandIndex(spectral_cluster(eig, K_star, nstart = 100), role_k),
    ARI_K4 = mclust::adjustedRandIndex(spectral_cluster(eig, 4, nstart = 100), role_k),
    role_modularity = modularity(gg, match(V(gg)$role, roles_lv), weights = E(gg)$weight))
  list(runs = rbindlist(out), diag = cbind(data.table(m = m, net = r), net_diag(gg)), comm = comm)
}

# ---- 3. Run (about 5-10 minutes with 8 cores) ------------------------------------------------
tasks <- expand.grid(r = seq_len(SYN$n_nets), s = seq_along(SYN$scale))
tasks <- tasks[order(-tasks$s, tasks$r), ]          # largest networks first
t0 <- Sys.time()
res <- mclapply(seq_len(nrow(tasks)), function(i) run_network(tasks$s[i], tasks$r[i]),
                mc.cores = CORES, mc.preschedule = FALSE)
bad <- vapply(res, function(x) inherits(x, "try-error") || is.null(x), logical(1))
if (any(bad)) stop("Synthetic-network task failed: ", paste(unique(unlist(res[bad])), collapse = "; "))
message(sprintf("synthetic networks done in %.1f min (%d cores)",
                as.numeric(difftime(Sys.time(), t0, units = "mins")), CORES))
runs <- rbindlist(lapply(res, `[[`, "runs"))
dg   <- rbindlist(lapply(res, `[[`, "diag"))
comm <- rbindlist(lapply(res, `[[`, "comm"))
fwrite(runs, file.path(PATHS$res, "synthetic_network_means.csv"))

size_lab <- function(m) factor(sprintf("Simulated, n = %s", prettyNum(n0 * m, big.mark = ",")),
                               sprintf("Simulated, n = %s", prettyNum(n0 * SYN$scale, big.mark = ",")))
# Intervals treat each simulated network as one unit (t interval over 20 networks), so they
# include both epidemic randomness and network-to-network variation.
tq <- qt(0.975, SYN$n_nets - 1)

# ---- 4. Model check: do the simulated networks look like the ward? ----------------------------
obs <- cbind(data.table(network = "Observed ward"), net_diag(g))
sim <- dg[, lapply(.SD, mean), by = m, .SDcols = -c("net")]
sim <- cbind(data.table(network = as.character(size_lab(sim$m))), sim[, -"m"])
fwrite(rbind(obs, sim), file.path(PATHS$tab, "T22_synthetic_model_check.csv"))
print(rbind(obs, sim))

# ---- 5. Attack rates and comparisons between rules --------------------------------------------
full <- runs[miss == 0]
summ <- full[, .(mean_ar = mean(mean_ar), se = sd(mean_ar) / sqrt(.N), p_major = mean(p_major), n_networks = .N),
             by = .(m, n, level, strategy, k_base, k)]
summ[, `:=`(lo = mean_ar - tq * se, hi = mean_ar + tq * se)]
summ[, level := factor(level, names(lambdas))]
setorder(summ, m, level, k_base, strategy)
fwrite(summ, file.path(PATHS$tab, "T23_synthetic_attack_rates.csv"))

# Paired by network: each rule minus degree, and each rule minus random isolation
paired <- function(ref) {
  d <- merge(full[!strategy %in% c("none", ref)], full[strategy == ref, .(m, net, level, k_base, ref_ar = mean_ar)],
             by = c("m", "net", "level", "k_base"))
  d[, .(diff = mean(mean_ar - ref_ar), lo = mean(mean_ar - ref_ar) - tq * sd(mean_ar - ref_ar) / sqrt(.N),
        hi = mean(mean_ar - ref_ar) + tq * sd(mean_ar - ref_ar) / sqrt(.N),
        better_in = sum(mean_ar < ref_ar), n_networks = .N), by = .(m, n, level, k_base, k, strategy)][, versus := ref]
}
cmp <- rbind(paired("degree"), paired("random"))
cmp[, level := factor(level, names(lambdas))]
setorder(cmp, versus, m, level, k_base, strategy)
fwrite(cmp, file.path(PATHS$tab, "T24_synthetic_differences.csv"))
print(dcast(cmp[versus == "degree" & strategy != "random", .(m, level, k_base, strategy, d = round(100 * diff, 1))],
            m + level + k_base ~ strategy, value.var = "d"))

# ---- 6. Incomplete data ------------------------------------------------------------------------
inc <- merge(runs[miss > 0], full[, .(m, net, level, strategy, k_base, full_ar = mean_ar)],
             by = c("m", "net", "level", "strategy", "k_base"))
inc <- merge(inc, full[strategy == "random", .(m, net, level, k_base, rand_ar = mean_ar)],
             by = c("m", "net", "level", "k_base"))
inc_summ <- inc[, .(mean_ar = mean(mean_ar), change_vs_complete = mean(mean_ar - full_ar),
                    change_lo = mean(mean_ar - full_ar) - tq * sd(mean_ar - full_ar) / sqrt(.N),
                    change_hi = mean(mean_ar - full_ar) + tq * sd(mean_ar - full_ar) / sqrt(.N),
                    diff_vs_random = mean(mean_ar - rand_ar),
                    diffr_hi = mean(mean_ar - rand_ar) + tq * sd(mean_ar - rand_ar) / sqrt(.N),
                    mean_jaccard = mean(jaccard_vs_full)),
                by = .(m, n, miss, level, strategy, k_base, k)]
inc_summ[, level := factor(level, names(lambdas))]
setorder(inc_summ, m, miss, level, k_base, strategy)
fwrite(inc_summ, file.path(PATHS$tab, "T25_synthetic_incomplete.csv"))

# ---- 7. Communities ----------------------------------------------------------------------------
comm_summ <- comm[, .(mean_K = mean(K_eigengap), share_K4 = mean(K_eigengap == 4),
                      mean_ARI_eigengap = mean(ARI_eigengap), mean_ARI_K4 = mean(ARI_K4),
                      ARI_K4_lo = quantile(ARI_K4, 0.1), ARI_K4_hi = quantile(ARI_K4, 0.9),
                      role_modularity = mean(role_modularity)), by = .(m, n)]
fwrite(comm_summ, file.path(PATHS$tab, "T26_synthetic_communities.csv"))
fwrite(comm, file.path(PATHS$res, "synthetic_communities_by_network.csv"))
print(comm_summ)

# One-line summaries for the report
cat("\nScaling summary:\n")
print(cmp[versus == "random", .(all_rules_beat_random = all(hi < 0)), by = .(m, k_base_ge3 = k_base >= 3)])
print(inc_summ[, .(change_min = round(100 * min(change_vs_complete), 1), change_max = round(100 * max(change_vs_complete), 1),
                   beats_random_k3plus = sum(diffr_hi < 0 & k_base >= 3), conditions_k3plus = sum(k_base >= 3),
                   jaccard_min = round(min(mean_jaccard), 2), jaccard_max = round(max(mean_jaccard), 2)), by = m])

# ---- 8. Figures (drawn from the saved tables only, so they can be redrawn without re-simulating) ----
lab <- sprintf("%s (λ = %s)", names(lambdas), lambdas); names(lab) <- names(lambdas)
size_short <- function(m) factor(sprintf("Simulated\n%s", prettyNum(n0 * m, big.mark = ",")),
                                 sprintf("Simulated\n%s", prettyNum(n0 * SYN$scale, big.mark = ",")))
x_title <- "People isolated per 75 (1, 3, 5, 10 = 1.3%, 4%, 6.7%, 13.3% of the ward)"
t23 <- fread(file.path(PATHS$tab, "T23_synthetic_attack_rates.csv"))
t24 <- fread(file.path(PATHS$tab, "T24_synthetic_differences.csv"))
t26 <- fread(file.path(PATHS$tab, "T26_synthetic_communities.csv"))

obs_vs_deg <- fread(file.path(PATHS$tab, "T19_stability_vs_degree.csv"))[strategy %in% STRATEGIES[-1],
                .(size = "Observed\nward (75)", level, k_base = k, strategy, diff = pooled_diff, lo = pooled_lo, hi = pooled_hi)]
sim_vs_deg <- t24[versus == "degree" & strategy %in% STRATEGIES[-1],
                  .(size = as.character(size_short(m)), level, k_base, strategy, diff, lo, hi)]
pd <- rbind(obs_vs_deg, sim_vs_deg)
pd[, `:=`(size = factor(size, c("Observed\nward (75)", levels(size_short(1)))),
          level = factor(level, names(lambdas)), strategy = factor(strategy, STRATEGIES[-1]))]
p1 <- ggplot(pd, aes(factor(k_base), diff, colour = strategy)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.6), size = 0.2) +
  facet_grid(size ~ level, labeller = labeller(level = lab)) +
  scale_colour_manual(values = STRAT_COLS) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = x_title, y = "Attack rate minus degree-based isolation", colour = "Selection rule",
       title = "Weighted measures minus degree, observed and simulated wards") +
  theme(strip.text.y = element_text(angle = 0), legend.position = "bottom")
save_fig(p1, "F16_synthetic_vs_degree.png", width = 6.9, height = 6.4)

base <- t23[strategy == "none"]
ps <- rbind(t23[strategy != "none"], rbindlist(lapply(c("random", STRATEGIES), function(s) copy(base)[, strategy := s])))
ps[, `:=`(strategy = factor(strategy, c("random", STRATEGIES)), size = size_short(m), level = factor(level, names(lambdas)))]
p2 <- ggplot(ps, aes(k_base, mean_ar, colour = strategy)) +
  geom_line(linewidth = 0.6) +
  geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.15, position = position_dodge(width = 0.6)) +
  facet_grid(size ~ level, labeller = labeller(level = lab), scales = "free_y") +
  scale_colour_manual(values = STRAT_COLS) +
  scale_x_continuous(breaks = c(0, SYN$k_base)) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = x_title, y = "Mean attack rate (95% interval)", colour = "Selection rule",
       title = "Outbreak size by isolation strategy in simulated wards") +
  theme(strip.text.y = element_text(angle = 0), legend.position = "bottom")
save_fig(p2, "F17_synthetic_attack_rate.png", width = 6.9, height = 5.4)

obs_ari <- fread(file.path(PATHS$tab, "T14_spectral_ari.csv"))
ca <- rbind(t26[, .(n, choice = "K from eigengap", ARI = mean_ARI_eigengap, lo = NA_real_, hi = NA_real_)],
            t26[, .(n, choice = "K = 4 (number of roles)", ARI = mean_ARI_K4, lo = ARI_K4_lo, hi = ARI_K4_hi)])
ref <- data.table(choice = c("K from eigengap", "K = 4 (number of roles)"),
                  ARI = c(obs_ari[K == 3, ARI_vs_roles], obs_ari[K == 4, ARI_vs_roles]))
p3 <- ggplot(ca, aes(factor(n), ARI)) +
  geom_hline(data = ref, aes(yintercept = ARI), linetype = 2, colour = "#d95f02") +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15, colour = "#2171b5", na.rm = TRUE) +
  geom_point(size = 2.2, colour = "#2171b5") +
  facet_wrap(~ choice) + coord_cartesian(ylim = c(0, 1)) +
  labs(x = "People in simulated ward", y = "Adjusted Rand index\nwith roles",
       title = "Spectral communities vs roles (dashed: observed ward)")
save_fig(p3, "F18_synthetic_communities.png", width = 6, height = 2.7)
