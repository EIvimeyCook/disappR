# Step 7: the GAMM layer (R/gamm.R), fitted with mgcv

gamm_toy <- function(n_id = 120, seed = 3, two_groups = TRUE, sd_slope = 0) {
  set.seed(seed)
  do.call(rbind, lapply(seq_len(n_id), function(i) {
    ls <- sample(4:14, 1); a <- 1:ls
    sex <- if (two_groups) ifelse(i %% 2 == 0, "F", "M") else "F"
    peak <- if (sex == "F") 5 else 8
    data.frame(id = i, age = a, sex = sex, lifespan = ls,
               trait = 10 + 2 * sin(pi * pmin(a, 2 * peak) / (2 * peak)) - 0.08 * pmax(a - peak, 0)^2 + 0.1 * ls +
                 stats::rnorm(1, 0, 0.5) + stats::rnorm(1, 0, sd_slope) * a + stats::rnorm(ls, 0, 0.5))
  }))
}
gamm_prep <- function(d, life = "", covars = "sex", random = character(0)) standardise_data(d, list(id = "id", age = "age", trait = "trait",
  alr = "__AUTO_LAST__", life = life, entry = "__AUTO_FIRST__", covars = covars, cov_factor = intersect(covars, "sex"),
  cov_int = character(0), group = "", nested = TRUE, random = random, censor = "", censor_value = "",
  condition = "", trials = "", start_mode = "afr", start_age = NA_real_, age_round = NA_real_, cov_age = character(0)))
gamm_gd_of <- function(...) { b <- gamm_prep(...); gamm_data(b$data, b$meta) }

test_that("the formula follows the settings and always carries the group main effect", {
  gd <- data.frame(id = factor(rep(1:5, each = 2)), age = 1:10, trait = 1:10, ALR = rep(c(4, 6, 8, 9, 10), each = 2), LS = NA_real_, AFR = 1,
                   .terminal = factor("no", levels = c("no", "yes")), cv_sex = factor(rep(c("F", "M"), 5)))
  s <- utils::modifyList(gamm_defaults(), list(group = "cv_sex", proxy_form = "ti"))
  for (st in c("G", "GS", "GI", "S", "I")) expect_match(gamm_formula(utils::modifyList(s, list(structure = st)), gd), "trait ~ cv_sex +", fixed = TRUE)
  expect_match(gamm_formula(utils::modifyList(s, list(structure = "GS")), gd), "bs = \"sz\"", fixed = TRUE)
  expect_match(gamm_formula(utils::modifyList(s, list(structure = "S")), gd), "id = 1", fixed = TRUE)
  expect_match(gamm_formula(utils::modifyList(s, list(structure = "I")), gd), "by = cv_sex", fixed = TRUE)
  f <- gamm_formula(utils::modifyList(s, list(structure = "G")), gd)
  expect_match(f, "ti(age, ALR", fixed = TRUE)
  expect_match(f, "s(id, bs = \"re\")", fixed = TRUE)
  expect_equal(lengths(regmatches(f, gregexpr("cv_sex", f))), 1)            # the group is not entered twice
  expect_match(gamm_formula(utils::modifyList(s, list(individual = "rs")), gd), "s(id, .age_c, bs = \"re\")", fixed = TRUE)
  expect_match(gamm_formula(s, gd, age_poly = 2L), "poly(age, 2, raw = TRUE)", fixed = TRUE)
})

test_that("a GAMM fits, reports checks and finds the late decline", {
  skip_if_not_installed("mgcv")
  gd <- gamm_gd_of(gamm_toy(two_groups = FALSE), covars = character(0))
  r <- gamm_fit(gd, gamm_defaults())
  expect_true(r$ok)
  tb <- gamm_tables(r)
  expect_true(any(grepl("s(age)", tb$smooth$Smooth, fixed = TRUE)))
  expect_gt(tb$smooth$edf[tb$smooth$Smooth == "s(age)"], 2)
  dv <- gamm_derivative(r)
  expect_true(all(dv$lower_sim <= dv$lower + 1e-9) && all(dv$upper_sim >= dv$upper - 1e-9))   # simultaneous are wider
  pr <- gamm_periods(dv)
  expect_true(any(pr$Change == "decline" & pr$From > 5))
  po <- gamm_peak_onset(r, n_draws = 200)
  expect_equal(nrow(po), 1)
  expect_true(abs(as.numeric(po[["Peak age"]]) - 5) < 1.5)
  cv <- gamm_curve(r)
  expect_true(all(cv$lower <= cv$fit & cv$fit <= cv$upper))
  expect_s3_class(gamm_kcheck(r), "data.frame")
  expect_s3_class(gamm_vcomp(r), "data.frame")
  expect_true(any(grepl("library(mgcv)", gamm_code(r), fixed = TRUE)))
  expect_length(gamm_reading(r, dv), 3)
})

test_that("groups that age differently are told apart, and groups that differ only in level are not", {
  skip_if_not_installed("mgcv")
  gd <- gamm_gd_of(gamm_toy())
  s <- utils::modifyList(gamm_defaults(), list(group = "cv_sex", structure = "I"))
  cmp <- gamm_group_comparison(gd, s)
  expect_setequal(cmp$table$Model, c("G", "GS", "GI", "S", "I"))
  expect_false(identical(cmp$table$Model[[1]], "G"))                   # the two sexes peak at different ages
  expect_gt(nrow(cmp$differences), 0)
  # same shape, different level: G (with the group main effect) should be within 2 AIC of the best
  set.seed(9)
  d <- do.call(rbind, lapply(1:150, function(i) { a <- 1:sample(4:12, 1); sx <- ifelse(i %% 2, "F", "M")
    data.frame(id = i, age = a, sex = sx, trait = 3 + (sx == "M") * 1.5 + sin(a / 3) + rnorm(1, 0, .4) + rnorm(length(a), 0, .4)) }))
  cmp2 <- gamm_group_comparison(gamm_gd_of(d), utils::modifyList(gamm_defaults(), list(group = "cv_sex", proxy = "none", proxy_form = "none")))
  expect_lt(cmp2$table$dAIC[cmp2$table$Model == "G"], 2)
})

test_that("comparisons use the same records even when lifespan is unknown for some individuals", {
  skip_if_not_installed("mgcv")
  d <- gamm_toy(n_id = 80, two_groups = FALSE)
  d$lifespan[d$id %% 4 == 0] <- NA                                      # still alive
  gd <- gamm_gd_of(d, life = "lifespan", covars = character(0))
  pc <- gamm_proxy_comparison(gd, utils::modifyList(gamm_defaults(), list(proxy = "LS")))
  expect_true(pc$ok)
  tab <- pc$tables$LS
  expect_equal(nrow(tab), 4)
  expect_true(all(is.finite(tab$AIC)))
  expect_equal(length(unique(tab$Records)), 1)
  expect_equal(unique(tab$Records), sum(is.finite(gd$LS)))
  expect_true(pc$verdicts[["LS"]] %in% c("age_dependent", "age_independent", "none", "caution"))
  r <- gamm_fit(gd, utils::modifyList(gamm_defaults(), list(proxy = "LS")))
  expect_true(any(grepl("without a known lifespan", gamm_cautions(r, gd = gd))))
  pr <- gamm_parametric_reference(gd, gamm_defaults())
  expect_setequal(pr$Model, c("No age effect", "Linear age", "Quadratic age", "Cubic age", "Smooth of age"))
  expect_true(all(is.finite(pr$AIC)))
  rd <- gamm_poly_reading(pr)
  expect_match(rd[1], "Evidence of an age effect")
  expect_match(paste(rd, collapse = " "), "smooth fits better than the best polynomial")
})

test_that("a covariate with one level, or constant random terms, do not break the fit", {
  skip_if_not_installed("mgcv")
  gd <- gamm_gd_of(gamm_toy(n_id = 60, two_groups = FALSE))       # sex is "F" for everyone
  r <- gamm_fit(gd, gamm_defaults())
  expect_true(r$ok)
  expect_true(any(grepl("do not vary", r$notes)))
})

test_that("every individual structure, the terminal term, AR1 and bam fit", {
  skip_if_not_installed("mgcv")
  gd <- gamm_gd_of(gamm_toy(n_id = 80, two_groups = FALSE, sd_slope = 0.1), life = "lifespan", covars = character(0))
  for (ind in c("rs", "fs", "none")) expect_true(gamm_fit(gd, utils::modifyList(gamm_defaults(), list(individual = ind)))$ok, info = ind)
  rt <- gamm_fit(gd, utils::modifyList(gamm_defaults(), list(terminal = TRUE)))
  expect_true(rt$ok); expect_match(rt$formula, ".terminal", fixed = TRUE)
  ra <- gamm_fit(gd, utils::modifyList(gamm_defaults(), list(ar1 = TRUE)))
  expect_true(ra$ok); expect_identical(ra$engine, "bam")
  rb <- gamm_fit(gd, utils::modifyList(gamm_defaults(), list(engine = "bam")))
  expect_true(rb$ok); expect_s3_class(gamm_curve(rb), "data.frame")
  rti <- gamm_fit(gd, utils::modifyList(gamm_defaults(), list(proxy_form = "ti")))
  expect_true(rti$ok)
  expect_equal(length(unique(gamm_curve(rti)$proxy)), 3)           # short-lived, median and long-lived curves
  nc <- gamm_naive_vs_corrected(gd, rti)
  expect_setequal(unique(nc$model), c("Without proxy terms (population curve)", "With proxy terms (within-individual curve)"))
})

test_that("non-Gaussian families fit and unsuitable data are refused with a message", {
  skip_if_not_installed("mgcv")
  set.seed(4)
  d <- do.call(rbind, lapply(1:80, function(i) { a <- 1:sample(3:10, 1); mu <- exp(1 + 0.3 * a - 0.03 * a^2 + rnorm(1, 0, .2))
    data.frame(id = i, age = a, trait = rpois(length(a), mu), surv = rbinom(length(a), 1, plogis(2 - 0.2 * a))) }))
  gd <- gamm_gd_of(d, covars = character(0))
  for (f in c("poisson", "nb", "tw", "ziP")) expect_true(gamm_fit(gd, utils::modifyList(gamm_defaults(), list(family = f)))$ok, info = f)
  qr <- gamm_quantile_residuals(gamm_fit(gd, utils::modifyList(gamm_defaults(), list(family = "poisson"))))
  expect_true(all(qr$u > 0 & qr$u < 1))
  d$trait <- d$surv
  gdb <- gamm_gd_of(d, covars = character(0))
  expect_true(gamm_fit(gdb, utils::modifyList(gamm_defaults(), list(family = "binomial")))$ok)
  expect_false(isTRUE(gamm_fit(gd, utils::modifyList(gamm_defaults(), list(family = "betar")))$ok))
  expect_false(isTRUE(gamm_fit(gd, utils::modifyList(gamm_defaults(), list(family = "binomial")))$ok))
  expect_false(isTRUE(gamm_fit(gd[1:10, ], gamm_defaults())$ok))
  expect_false(isTRUE(gamm_fit(gd, utils::modifyList(gamm_defaults(), list(proxy = "LS")))$ok))   # no lifespan mapped
})

test_that("the gamm4 engine fits what it can, and comparisons use one engine for every model", {
  skip_if_not_installed("mgcv"); skip_if_not_installed("gamm4")
  gd <- gamm_gd_of(gamm_toy(n_id = 80), life = "lifespan")
  r <- gamm_fit(gd, utils::modifyList(gamm_defaults(), list(engine = "gamm4", individual = "rs")))
  expect_true(r$ok); expect_identical(r$engine, "gamm4"); expect_false(is.null(r$mer))
  expect_true(is.finite(gamm_aic(r)))
  expect_s3_class(gamm_curve(r), "data.frame")
  expect_true(any(grepl("slope of age", gamm_vcomp(r)$Term)))
  expect_gt(nrow(gamm_individual_curves(r)), 0)
  expect_true(any(grepl("gamm4::gamm4", gamm_code(r), fixed = TRUE)))
  # ti() needs mgcv: the fit falls back to bam with a note
  rt <- gamm_fit(gd, utils::modifyList(gamm_defaults(), list(engine = "gamm4", proxy_form = "ti")))
  expect_identical(rt$engine, "bam"); expect_true(any(grepl("gamm4 cannot fit", rt$notes)))
  # with gamm4 the proxy comparison uses the varying-coefficient form, which gamm4 can fit, for every model
  pc <- gamm_proxy_comparison(gd, utils::modifyList(gamm_defaults(), list(engine = "gamm4")))
  expect_identical(pc$engine, "gamm4"); expect_true(pc$fast)
  expect_true(any(grepl("s(age, by = ALR)", pc$tables$ALR$Model, fixed = TRUE)))
  expect_true(all(is.finite(pc$tables$ALR$AIC)))
  # and the group comparison fits G, GI and I, and says why GS and S were not fitted
  gc <- gamm_group_comparison(gd, utils::modifyList(gamm_defaults(), list(engine = "gamm4", group = "cv_sex")))
  expect_true(gc$fast)
  expect_true(all(is.finite(gc$table$AIC[gc$table$Model %in% c("G", "GI", "I")])))
  expect_true(all(grepl("not fitted", gc$table$Status[gc$table$Model %in% c("GS", "S")])))
})

test_that("the varying-coefficient proxy form fits with mgcv and gamm4 and draws curves by proxy value", {
  skip_if_not_installed("mgcv")
  gd <- gamm_gd_of(gamm_toy(n_id = 80, two_groups = FALSE), covars = character(0))
  r <- gamm_fit(gd, utils::modifyList(gamm_defaults(), list(proxy_form = "vc")))
  expect_true(r$ok); expect_match(r$formula, "s(age, by = .ALR_c", fixed = TRUE)
  expect_equal(length(unique(gamm_curve(r)$proxy)), 3)
  expect_true(is.finite(r$centres$ALR))
  skip_if_not_installed("gamm4")
  r4 <- gamm_fit(gd, utils::modifyList(gamm_defaults(), list(proxy_form = "vc", engine = "gamm4")))
  expect_true(r4$ok); expect_identical(r4$engine, "gamm4")
  expect_equal(length(unique(gamm_curve(r4)$proxy)), 3)
})

test_that("an observation-level random effect fits with gamm4 and mgcv, and is left out of curves", {
  skip_if_not_installed("mgcv")
  set.seed(5)
  d <- do.call(rbind, lapply(1:80, function(i) { a <- 1:sample(3:9, 1)
    data.frame(id = i, age = a, trait = rpois(length(a), exp(1 + 0.4 * a - 0.04 * a^2 + rnorm(1, 0, .3) + rnorm(length(a), 0, .5)))) }))
  gd <- gamm_gd_of(d, covars = character(0))
  r <- gamm_fit(gd, utils::modifyList(gamm_defaults(), list(family = "poisson", olre = TRUE, engine = "gam")))
  expect_true(r$ok); expect_match(r$formula, "s(.obs, bs = \"re\")", fixed = TRUE)
  expect_true(any(grepl(".obs", gamm_random_smooths(r$fit)$labels, fixed = TRUE)))
  expect_true(all(is.finite(gamm_curve(r)$fit)))
  expect_gt(nrow(gamm_individual_curves(r)), 0)
  expect_true(any(grepl("gd$.obs <-", gamm_code(r), fixed = TRUE)))
  rg <- gamm_fit(gd, utils::modifyList(gamm_defaults(), list(family = "gaussian", olre = TRUE)))
  expect_false(grepl(".obs", rg$formula, fixed = TRUE)); expect_true(any(grepl("Poisson and binomial families only", rg$notes)))
  skip_if_not_installed("gamm4")
  r4 <- gamm_fit(gd, utils::modifyList(gamm_defaults(), list(family = "poisson", olre = TRUE)))
  expect_identical(r4$engine, "gamm4"); expect_match(r4$formula, "(1 | .obs)", fixed = TRUE)
})

test_that("the model output gives statistics, fixed terms with descriptions and random effects", {
  gd <- gamm_gd_of(gamm_toy(n_id = 60))
  r <- gamm_fit(gd, utils::modifyList(gamm_defaults(), list(k = 6, group = "cv_sex", structure = "I")))
  expect_true(r$ok)
  o <- gamm_output(r)
  expect_true(all(c("Records", "Individuals", "AIC", "Deviance explained", "Residual variance") %in% o$stats$Statistic))
  expect_true(all(c("Estimate", "SE", "Statistic", "P", "Description") %in% names(o$parametric)))
  expect_identical(attr(o$parametric, "stat"), "t")
  expect_true(any(o$parametric$Description == "Linear effect of ALR, per unit (selective disappearance)"))
  expect_true(any(o$parametric$Description == "sex = M, against the reference level"))
  expect_setequal(o$smooth$Description, c("Smooth of age for sex = F", "Smooth of age for sex = M"))
  expect_false(any(gamm_is_random_label(o$smooth$Smooth)))
  expect_true(all(c("SD", "Variance") %in% names(o$random)))
  expect_equal(o$random$Variance, o$random$SD^2)
  expect_true("Individual random intercepts" %in% o$random$Description)
  expect_true(any(grepl("edf", gamm_output_reading(o))))
  rt <- gamm_re_test(r)
  expect_true(rt$ok)
  expect_identical(rt$table$Term, "s(id)")
  expect_true(rt$table$P < 0.05)
})

test_that("gamm4 fits report lme4's variance components and decline the mgcv random-effect test", {
  skip_if_not_installed("gamm4")
  gd <- gamm_gd_of(gamm_toy(n_id = 60))
  r <- gamm_fit(gd, utils::modifyList(gamm_defaults(), list(k = 6, engine = "gamm4")))
  expect_true(r$ok)
  o <- gamm_output(r)
  expect_true("Individual random intercepts" %in% o$random$Description)
  expect_match(o$stats$Value[o$stats$Statistic == "Fitting engine"], "gamm4")
  expect_false(gamm_re_test(r)$ok)
})

test_that("the guided reading and the check summary answer for the fitted model", {
  gd <- gamm_gd_of(gamm_toy(n_id = 60))
  r <- gamm_fit(gd, utils::modifyList(gamm_defaults(), list(k = 6, group = "cv_sex", structure = "GI")))
  o <- gamm_output(r)
  g <- gamm_guide(r, o)
  qs <- vapply(g, `[[`, "", "question")
  expect_true(all(c("1. Is there evidence that the trait changes with age?", "2. Is a curve needed, or would a straight line or polynomial do?",
                    "3. Do the groups' age curves differ, and which group structure fits?", "4. Is the trait linked to lifespan (ALR or LS) or AFR, and does the link change with age?",
                    "5. What age pattern does the model estimate?") %in% qs))
  expect_match(g[[3]]$answer, "structure GI")
  expect_match(g[[1]]$next_step, "Is a smooth needed")
  pr <- gamm_parametric_reference(gd, utils::modifyList(gamm_defaults(), list(k = 6)))
  g2 <- gamm_guide(r, o, poly = pr)
  expect_identical(g2[[1]]$next_step, "")
  gc <- list(ok = TRUE, verdict = "test", table = data.frame(Model = c("G", "GI"), AIC = c(100, 110)))
  g3 <- gamm_guide(r, o, poly = pr, groups = gc)
  expect_match(g3[[3]]$next_step, "supports structure G, not the GI fitted here")
  # a comparison that did not run is treated as not run: no empty "Comparison:" line
  g4 <- gamm_guide(r, o, poly = pr, groups = list(ok = FALSE, message = "x"), proxy = list(ok = FALSE, message = "x"))
  q4 <- Filter(function(x) startsWith(x$question, "4."), g4)
  if (length(q4)) expect_false(grepl("^Comparison:\\s*$", q4[[1]]$next_step))
  expect_match(g4[[3]]$next_step, "Compare group structures")
  cs <- gamm_check_summary(r, gamm_kcheck(r), gamm_concurvity(r), NULL)
  expect_true(all(c("Basis size (k)", "Concurvity", "Correlation within individuals", "Data at old ages", "Convergence") %in% cs$Check))
  expect_true(attr(cs, "overall") %in% c("good", "caution", "problem"))
  expect_true(all(nzchar(cs[["What to do"]])))
})

test_that("negative binomial comparisons with many levels use gamm4 with theta fixed from the REML fit", {
  skip_if_not_installed("gamm4")
  set.seed(5)
  d <- do.call(rbind, lapply(1:340, function(i) { a <- 1:sample(3:7, 1); u <- rnorm(1, 0, 0.3)
    data.frame(id = i, age = a, trait = rnbinom(length(a), mu = exp(1 + 0.2 * a - 0.03 * a^2 + u), size = 2)) }))
  gd <- gamm_gd_of(d, covars = character(0))
  s <- utils::modifyList(gamm_defaults(), list(family = "nb", k = 5))
  s2 <- gamm_prepare_comparison(gd, s)
  expect_true(is.finite(s2$nb_theta) && s2$nb_theta > 0.5 && s2$nb_theta < 8)
  pr <- gamm_parametric_reference(gd, s)
  expect_identical(attr(pr, "engine"), "gamm4")
  expect_true(all(is.finite(pr$AIC)))
  expect_false(identical(pr$Model[[1]], "No age effect"))
})

test_that("each trait of a multi-trait example carries the paper's settings, and every preset names real columns", {
  tp <- example_trait_preset(EXAMPLES$tsui_mass, "FatScore")
  expect_identical(tp$family, "poisson")
  expect_identical(tp$gamm$k, 15)
  expect_identical(tp$gamm$proxy, "LS")                     # inherited from the example
  expect_false("RightTarsus_z" %in% tp$covars)
  expect_setequal(tp$cov_factor, c("newstat", "SexEstimate"))
  expect_identical(example_trait_preset(EXAMPLES$tsui_mass, "WingLength_z")$gamm$proxy_form, "smooth")
  expect_identical(example_trait_preset(EXAMPLES$sanghvi2021_flight, "propensity")$family, "nbinom2")
  expect_identical(gamm_suggest_family(example_trait_preset(EXAMPLES$sanghvi2021_flight, "propensity")$family), "nb")
  # the example's own trait gives the example's settings; a column the paper did not analyse gives none
  expect_identical(example_trait_preset(EXAMPLES$tsui_malaria, "TestResult")$gamm, EXAMPLES$tsui_malaria$gamm)
  expect_null(example_trait_preset(EXAMPLES$tsui_mass, "BodyMass"))
  for (k in names(EXAMPLES)) for (tr in names(EXAMPLES[[k]]$traits)) {
    ex <- disappr_example(k)
    p <- example_trait_preset(EXAMPLES[[k]], tr)
    expect_true(all(c(tr, p$covars) %in% names(ex$data)), info = paste(k, tr))
    expect_true(EXAMPLES[[k]]$mapping$trait %in% names(EXAMPLES[[k]]$traits), info = k)
  }
})

test_that("the proxy comparison uses the marginal-likelihood AIC, which detects age-independent selective disappearance", {
  skip_on_cran()
  d <- simulate_toy_data(list(trait = "mass", form = "Quadratic", sd_type = "independent", sd_dir = 1, n_id = 200, seed = 107))
  b <- standardise_data(d, toy_mapping(d)); gd <- gamm_data(b$data, b$meta)
  s <- utils::modifyList(gamm_defaults(), list(family = "gaussian"))
  rows <- gamm_common_rows(gd, list(gamm_formula(s, gd, proxy_form = "none"), gamm_formula(s, gd, proxy_form = "linear")), "gaussian")
  f0 <- gamm_fit(gd, s, method = "ML", proxy_form = "none", rows = rows)
  f1 <- gamm_fit(gd, s, method = "ML", proxy_form = "linear", rows = rows)
  # the conditional AIC hardly rewards ALR (the individual intercepts absorb it); the marginal AIC clearly does
  expect_lt(abs(gamm_aic(f0) - gamm_aic(f1)), 10)
  expect_gt(gamm_marginal_aic(f0) - gamm_marginal_aic(f1), 50)
  # and it is the AIC lme4 reports for the same models
  if (gamm_has_gamm4()) {
    g1 <- gamm_fit(gd, utils::modifyList(s, list(engine = "gamm4")), method = "ML", proxy_form = "linear", rows = rows)
    expect_equal(gamm_marginal_aic(f1), gamm_aic(g1), tolerance = 1e-3)
  }
  expect_identical(gamm_proxy_comparison(gd, s)$verdicts[["ALR"]], "age_independent")
  expect_true(is.na(gamm_marginal_aic(gamm_fit(gd, s))))     # REML fits have no marginal AIC
})

test_that("the guide asks for a refit when the proxy comparison supports another form than the one fitted", {
  pc <- list(verdicts = c(ALR = "age_dependent", AFR = "age_independent"))
  m <- gamm_proxy_refit(pc, "ALR", "linear", "none")
  expect_length(m, 2)
  expect_match(m[[1]], "age-dependent ALR form")
  expect_match(m[[2]], "linear AFR term")
  expect_length(gamm_proxy_refit(pc, "ALR", "ti", "linear"), 0)
  expect_length(gamm_proxy_refit(list(verdicts = c(ALR = "none")), "ALR", "linear", "none"), 0)
})

test_that("the memory advice warns only when the machine is short of memory", {
  m <- system_memory_gb()
  expect_true(is.na(m) || (is.numeric(m) && m > 0))
  expect_gt(gamm_memory_need_gb(7126, 4904), gamm_memory_need_gb(1901, 648))
  expect_identical(gamm_memory_advice(1901, 648, avail = 16)$level, "none")
  expect_identical(gamm_memory_advice(7126, 4904, avail = 16)$level, "caveat")
  w <- gamm_memory_advice(7126, 4904, avail = 2)
  expect_identical(w$level, "warning"); expect_match(w$text, "Not enough memory")
  expect_identical(gamm_memory_advice(7126, 4904, avail = NA_real_)$level, "caveat")   # unknown memory: caveat only
})

test_that("random-effect SDs are read from gam.vcomp in every mgcv version's format", {
  tab <- matrix(c(0.6, 0.48, 0.31, 0.28, 0.39, 0.29, 1.27, 0.58, 0.33), 3, dimnames = list(c("s(age)", "s(id)", "scale"), c("std.dev", "lower", "upper")))
  old <- gamm_vcomp_table(tab)                                                   # mgcv <= 1.9-3: a matrix
  expect_identical(old$Term, c("s(id)", "scale")); expect_equal(old$SD, c(0.48, 0.31)); expect_equal(old$Upper, c(0.58, 0.33))
  new <- structure(list(all = NULL, vc = tab, rank = 3, rank.hess = 3, conf.lev = 0.95), class = "gam.vcomp")   # mgcv >= 1.9-4
  expect_identical(gamm_vcomp_table(new), old)
  new_all <- new; new_all$all <- c(0.6, 0.48)                                    # $all present (linked components) and unnamed
  expect_identical(gamm_vcomp_table(new_all), old)
  sds <- c("s(age)" = 0.6, "s(id)" = 0.48, scale = 0.31)
  expect_equal(gamm_vcomp_table(list(vc = sds, all = sds))$SD, c(0.48, 0.31))   # no Hessian: named vectors
  expect_equal(gamm_vcomp_table(structure(unname(sds), class = "gam.vcomp"), c("s(age)", "s(id)"))$Term, c("s(id)", "scale"))
  expect_identical(nrow(gamm_vcomp_table(NULL)), 0L)
})
