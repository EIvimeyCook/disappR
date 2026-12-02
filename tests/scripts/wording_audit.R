# Wording audit (0.25.4): checks that the cautious wording reaches the user everywhere it should, and that none of the
# overconfident phrases it replaced survive in anything the app shows.
#   1. The interface itself (every tab, box title, note and help entry, rendered to HTML).
#   2. Every output the server renders, captured while tests/scripts/app_test.R drives a full session (simulated data
#      and examples, steps 1-7, saved results), plus the saved results' readings and the HTML and text reports.
#   3. Every branch of the verdict texts, called directly (saved readings, evidence summaries, GAMM guide answers).
# Run from the package root:   Rscript tests/scripts/wording_audit.R     (exits with status 1 on any problem)

suppressMessages(devtools::load_all(".", quiet = TRUE))
problems <- character(0)
flat <- function(x) {
  v <- unlist(x, use.names = FALSE)
  v <- v[is.character(v) | is.factor(v)]
  v <- as.character(v)
  v[!grepl("^data:image|^<img", v)]
}
squash <- function(v) gsub("\\s+", " ", gsub("<[^>]+>", " ", paste(v, collapse = " ")))

# Phrases that must no longer appear anywhere the user can see (case-insensitive regular expressions).
BANNED <- c(
  "Points to (AGE|age)-", "biased in shape", "the uncorrected", "strongest case", "Best supported:", "best supported:",
  "Age matters", "Does the trait change with age at all", "edf \\(1 = straight", "A linear age effect would do",
  "onset of senescence", "Significant (decline|increase)", "consistent with NO SELECTIVE", "better explained by individuals",
  "distorts the naive curve", "naive curve is distorted", "corrected for selective", "correcting for selective",
  ": no selection\\.", "indicates actuarial", "\\buncorrected [-0-9]", "\\bModel [0-9]+ best[;,]", "trait changes significantly with age",
  "Do groups age differently", "the groups age differently", "What is the pattern of ageing", "How far the correction",
  "How much the correction", "carries the correction", "Unbiased when", "is the contribution of selective",
  "Does selective disappearance or appearance shape the curve")
scan_banned <- function(text, where) {
  for (b in BANNED) {
    m <- regmatches(text, regexpr(paste0(".{0,60}", b, ".{0,40}"), text, ignore.case = TRUE, perl = TRUE))
    if (length(m)) problems <<- c(problems, sprintf("%s still shows '%s': ...%s...", where, b, m[[1]]))
  }
}
found <- list()
expect_phrase <- function(text, phrase, where, n = NA) {
  k <- lengths(regmatches(text, gregexpr(phrase, text, fixed = TRUE)))
  found[[length(found) + 1]] <<- data.frame(Where = where, Phrase = phrase, Times = k, stringsAsFactors = FALSE)
  if (k == 0 || (is.finite(n) && k != n)) problems <<- c(problems, sprintf("%s: '%s' appears %d time(s)%s", where, phrase, k, if (is.finite(n)) sprintf(", expected %d", n) else ""))
}

# ---- 1. the interface -----------------------------------------------------------------------------------------
owd <- setwd("inst/app"); source("global.R"); ui <- source("ui.R")$value; setwd(owd)
ui_text <- squash(as.character(htmltools::renderTags(ui)$html))
scan_banned(ui_text, "Interface")
expect_phrase(ui_text, "Reading these results:", "Interface (steps 2, 5 and 7, and the summary)", n = 4)
for (ph in c("Peak age and onset of the final decline in each model", "Do lifespan (ALR) or AFR terms change the curve?",
             "Do the groups' age curves differ?", "no clear sign of a selective process",
             "it is consistent with selective disappearance or appearance, but does not prove it",
             "there is evidence that the trait is changing at that age", "adjusts for which individuals are still present"))
  expect_phrase(ui_text, ph, "Interface")
help_text <- squash(flat(INFO))
scan_banned(help_text, "Help entries")
for (ph in c("consistent with actuarial senescence when disappearing means dying", "no clear sign of selection (it cannot be ruled out)",
             "Peak age and onset of the final decline", "These describe associations, not their cause",
             "can produce the same result", "evidence of a decline at that age"))
  expect_phrase(help_text, ph, "Help entries")
cat("1. Interface and help entries checked\n")

# ---- 2. every rendered output of a full session -----------------------------------------------------------------
src <- readLines("tests/scripts/app_test.R")
i_touch <- grep("^touch <- function", src)
i_end <- max(grep("^\\}\\)", src))
capture <- c(
  "CAP <- new.env()",
  "touch <- function(output_env, names) {",
  "  for (nm in names) {",
  "    res <- tryCatch({ v <- output_env[[nm]]; assign(paste0(nm, '#', length(ls(CAP))), v, envir = CAP); 'ok' },",
  "                    shiny.silent.error = function(e) 'ok', error = function(e) conditionMessage(e))",
  "    if (!identical(res, 'ok')) problems <<- c(problems, paste0(nm, ': ', res))",
  "  }",
  "}")
# the function body ends at the first line that is exactly "}" after its definition
i_touch_end <- i_touch + which(src[(i_touch + 1):length(src)] == "}")[1]
extra <- c(
  "  touch(output, c('evidence_summary', 'coef_interpretation', 'consistency_ui', 'gamm_guide_ui', 'gamm_proxy_verdict', 'gamm_groups_verdict', 'gamm_output_reading', 'gamm_reading_ui', 'gamm_poly_reading'))",
  "  assign('SAVED', saved_results(), envir = CAP)",
  "  assign('REPORT_HTML', rep_html, envir = CAP); assign('REPORT_TXT', rep_txt, envir = CAP)")
src2 <- c(src[seq_len(i_touch - 1)], capture, src[(i_touch_end + 1):(i_end - 1)], extra, src[i_end:length(src)])
src2 <- sub("if (!interactive()) quit(status = 1)", "invisible(NULL)", src2, fixed = TRUE)
# also capture the saved results and the evidence summary right after every save button has been pressed (the session
# clears its saved results later on)
i_saved <- grep('cat("Saved results:"', src2, fixed = TRUE)[1]
src2 <- append(src2, c("  assign('SAVED_ALL', saved_results(), envir = CAP)", "  touch(output, 'evidence_summary')"), after = i_saved)
# the peak result is saved straight after the first model fit (later in the session the data are subset, which makes
# the fitted models stale, so its save button then rightly asks for a refit)
i_fit <- grep("session$setInputs(fit_models = 1)", src2, fixed = TRUE)[1]
src2 <- append(src2, c("  session$setInputs(save_peak = 99)", "  assign('SAVED_PEAK', saved_results(), envir = CAP)"), after = i_fit)
tf <- tempfile(fileext = ".R"); writeLines(src2, tf)
app_env <- new.env()
sys.source(tf, envir = app_env)
CAP <- app_env$CAP
if (length(app_env$problems)) problems <- c(problems, paste("App session:", app_env$problems))
outs <- setdiff(ls(CAP), c("SAVED", "SAVED_ALL", "SAVED_PEAK", "REPORT_HTML", "REPORT_TXT"))
out_text <- vapply(outs, function(k) squash(flat(get(k, envir = CAP))), character(1))
names(out_text) <- sub("#.*$", "", outs)
for (nm in unique(names(out_text))) scan_banned(paste(out_text[names(out_text) == nm], collapse = " "), paste0("Output '", nm, "'"))
by_out <- function(nm) paste(out_text[names(out_text) == nm], collapse = " ")
expect_phrase(by_out("gamm_guide_ui"), "1. Is there evidence that the trait changes with age?", "Output 'gamm_guide_ui'")
expect_phrase(by_out("gamm_guide_ui"), "4. Is the trait linked to lifespan (ALR or LS) or AFR, and does the link change with age?", "Output 'gamm_guide_ui'")
expect_phrase(by_out("gamm_guide_ui"), "5. What age pattern does the model estimate?", "Output 'gamm_guide_ui'")
expect_phrase(by_out("coef_interpretation"), "consistent with", "Output 'coef_interpretation'")
expect_phrase(by_out("evidence_summary"), "pattern consistent with", "Output 'evidence_summary'")
expect_phrase(by_out("evidence_summary"), "has the lowest AIC", "Output 'evidence_summary'")
saved <- c(get("SAVED_PEAK", envir = CAP), get("SAVED_ALL", envir = CAP), get("SAVED", envir = CAP))
saved_text <- squash(vapply(saved, function(e) paste(c(e$title, e$text, e$meaning), collapse = " "), character(1)))
scan_banned(saved_text, "Saved results")
expect_phrase(saved_text, "Peak age and onset of the final decline", "Saved results")
meanings <- vapply(saved, function(e) e$meaning %||% "", character(1))
expect_phrase(squash(meanings), "Context for the ageing analysis", "Saved results' readings")
rep_html <- squash(get("REPORT_HTML", envir = CAP)); rep_txt <- squash(get("REPORT_TXT", envir = CAP))
scan_banned(rep_html, "HTML report"); scan_banned(rep_txt, "Text report")
expect_phrase(rep_html, "Reading these results:", "HTML report", n = 1)
expect_phrase(rep_txt, "Reading these results:", "Text report", n = 1)
if (nzchar(Sys.getenv("DISAPPR_AUDIT_RDS"))) saveRDS(list(outputs = out_text, saved = saved_text), Sys.getenv("DISAPPR_AUDIT_RDS"))
cat(sprintf("2. %d rendered outputs (%d distinct), %d saved results and both reports checked\n", length(outs), length(unique(names(out_text))), length(saved)))

# ---- 3. every branch of the verdict texts -----------------------------------------------------------------------
branch_text <- character(0)
for (v in c("age_dependent", "age_independent", "none", "caution", "context"))
  branch_text <- c(branch_text, saved_meaning("s", "t", verdict = v)$meaning)
for (st in list(list(), list(list(verdict = "age_dependent")), list(list(verdict = "none"), list(verdict = "none")),
                list(list(verdict = "age_dependent"), list(verdict = "caution")), list(list(verdict = "age_dependent"), list(verdict = "none"))))
  branch_text <- c(branch_text, concordance_state(st)$text)
mv <- function(kind, best = "Model 4", sup = best) list(type = "models", kind = kind, best = best, supported = sup, gap_next = 3, next_model = "Model 2", gap_m1 = 8,
                                                        random_slope = "none", age_function = "Quadratic", shape_ok = TRUE)
for (k in c("age_dependent", "age_independent", "none")) {
  g <- grade_evidence(list(list(evidence = mv(k))), "mass")
  branch_text <- c(branch_text, g$headline, g$finding, g$explanation, g$lines$Note)
}
branch_text <- squash(branch_text)
scan_banned(branch_text, "Verdict branches")
expect_phrase(branch_text, "Consistent with AGE-DEPENDENT", "Verdict branches")
expect_phrase(branch_text, "does not rule it out", "Verdict branches")
expect_phrase(branch_text, "share the same data and assumptions", "Verdict branches")
expect_phrase(branch_text, "has the lowest AIC", "Verdict branches")
cat("3. Verdict branches checked\n\n")

tab <- do.call(rbind, found)
print(tab, row.names = FALSE)
if (!is.na(out <- Sys.getenv("DISAPPR_AUDIT_CSV", NA))) utils::write.csv(tab, out, row.names = FALSE)
cat("\n", if (length(problems)) paste(c("Problems:", paste(" -", unique(problems))), collapse = "\n") else "No problems: the new wording appears where it should and none of the old wording remains.", "\n")
if (length(problems)) quit(status = 1)
