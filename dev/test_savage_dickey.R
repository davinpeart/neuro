# Manual checks for savage.dickey().
# Run from the package root (open neuro.Rproj), after each round of edits:
#   source("dev/test_savage_dickey.R")
# pkgload::load_all() loads the working copy in R/, so no reinstall is needed while editing.

pkgload::load_all(".", quiet = TRUE)
suppressMessages(library(brms))

fit <- readRDS("~/Desktop/Estrocaine Manuscript/RDS/reinstatementAov.RDS")
baseline <- readRDS("dev/savage_dickey_baseline.rds")

check <- function(name, ok) cat(if (isTRUE(ok)) "PASS" else "FAIL", "-", name, "\n")
quietly <- function(x) { invisible(capture.output(r <- suppressWarnings(x))); r }
bf01 <- function(expr) quietly(eval(bquote(savage.dickey(fit, .(expr), plot = FALSE))))
relDiff <- function(a, b) abs(a - b) / pmax(abs(a), abs(b))

# 1. single parameters reproduce the old version exactly (same draws, same estimator)
single <- sapply(baseline$single$parameter, function(p) tryCatch(bf01(as.name(p)), error = function(e) NA))
check("single parameters match the old version", all(relDiff(single, baseline$single$BF01) < 1e-6))

# 2. simple effects (combinations with a backticked interaction term) match brms::hypothesis()
combos <- c(
  Active_1 = quote(b_Active_Session1 + `b_Active_Session1:Group1`),
  Active_2 = quote(b_Active_Session1 - `b_Active_Session1:Group1`),
  Active_3 = quote(b_Active_Group1 + `b_Active_Session1:Group1`),
  Active_4 = quote(b_Active_Group1 - `b_Active_Session1:Group1`),
  Inactive_1 = quote(b_Inactive_Session1 + `b_Inactive_Session1:Group1`),
  Inactive_2 = quote(b_Inactive_Session1 - `b_Inactive_Session1:Group1`),
  Inactive_3 = quote(b_Inactive_Group1 + `b_Inactive_Session1:Group1`),
  Inactive_4 = quote(b_Inactive_Group1 - `b_Inactive_Session1:Group1`),
  Breaks_1 = quote(b_Breaks_Session1 + `b_Breaks_Session1:Group1`),
  Breaks_2 = quote(b_Breaks_Session1 - `b_Breaks_Session1:Group1`),
  Breaks_3 = quote(b_Breaks_Group1 + `b_Breaks_Session1:Group1`),
  Breaks_4 = quote(b_Breaks_Group1 - `b_Breaks_Session1:Group1`)
)
combo <- sapply(combos, function(e) tryCatch(bf01(e), error = function(err) NA))
moderate <- baseline$combos$BF01_hypothesis > .01 & baseline$combos$BF01_hypothesis < 100
check("combinations with backticked names run", !anyNA(combo))
check("combinations match hypothesis() within 15% (moderate BFs)",
      !anyNA(combo) && all(relDiff(combo[moderate], baseline$combos$BF01_hypothesis[moderate]) < .15))

# 3. an object in the global environment with a parameter's name is ignored
clean <- bf01(quote(b_Active_Group1 + b_Active_Session1))
assign("b_Active_Group1", 0, envir = globalenv())
shadowed <- tryCatch(bf01(quote(b_Active_Group1 + b_Active_Session1)), error = function(e) NA)
rm("b_Active_Group1", envir = globalenv())
check("global objects don't leak into the expression", isTRUE(relDiff(shadowed, clean) < 1e-6))

# 4. numeric literals work; names that aren't model parameters are rejected
scaled <- tryCatch(bf01(quote(2 * b_Active_Group1)), error = function(e) NA)
check("numeric literals in the expression work", isTRUE(relDiff(scaled, baseline$single$BF01[2]) < .05))
k <- 2
rejected <- tryCatch({ bf01(quote(k * b_Active_Group1)); FALSE }, error = function(e) grepl("k", conditionMessage(e)))
check("non-parameter names give an error naming them", rejected)

# 5. lab with plot = FALSE returns the BF instead of erroring
labelled <- tryCatch(quietly(savage.dickey(fit, b_Active_Group1, plot = FALSE, lab = "E2")), error = function(e) NA)
check("lab with plot = FALSE", is.numeric(labelled) && !is.na(labelled))

# 6. a warning when the point null is far into the tail of the posterior
warnedTail <- tryCatch({ capture.output(savage.dickey(fit, b_Active_Session1, plot = FALSE)); FALSE },
                       warning = function(w) TRUE)
warnedModerate <- tryCatch({ capture.output(savage.dickey(fit, b_Active_Group1, plot = FALSE)); FALSE },
                           warning = function(w) TRUE)
check("tail warning for an extreme BF", warnedTail)
check("no tail warning for a moderate BF", !warnedModerate)

# 7. an expression without any model parameter is an error
noPars <- tryCatch({ quietly(savage.dickey(fit, b_Active_Nonexistent, plot = FALSE)); FALSE }, error = function(e) TRUE)
check("unknown parameter gives an error", noPars)

# 8. the plot still works, including the label
p <- tryCatch(quietly(savage.dickey(fit, `b_Active_Session1:Group1`, lab = "Cocaine x E2")), error = function(e) NULL)
check("plot is returned", inherits(p, "ggplot"))

# 9. a parameter with a flat (improper) prior is an error, not a silent substitute
# In the toy fit, b_a1:b1 has brms's default flat prior, so it has no prior_ column of its own.
# brms::prior_draws() would silently return b_a1's prior for it (b_a1 is a prefix of b_a1:b1).
toy <- readRDS("dev/toy_flat_interaction.rds")
flat <- tryCatch({ quietly(savage.dickey(toy, `b_a1:b1`, plot = FALSE)); FALSE }, error = function(e) TRUE)
check("flat-prior parameter gives an error", flat)
proper <- tryCatch(quietly(savage.dickey(toy, b_a1, plot = FALSE)), error = function(e) NA)
check("proper-prior parameter in the same fit still works", is.numeric(proper) && !is.na(proper))

# 10. only regression coefficients (b_) are supported
notBeta <- tryCatch({ quietly(savage.dickey(fit, sd_Subject__Active_Intercept, plot = FALSE)); FALSE },
                    error = function(e) grepl("sd_Subject__Active_Intercept", conditionMessage(e)))
check("non-b parameters give an error naming them", notBeta)

# 11. results are identical across repeated calls (no shuffling)
again <- c(bf01(combos$Active_3), bf01(combos$Active_3))
check("combination BFs are identical across calls", isTRUE(again[1] == again[2]))

# 12. a data frame of draws gives exactly the same answer as the fit it came from
frame <- as.data.frame(fit)
fromFit   <- bf01(quote(b_Active_Session1))
fromFrame <- quietly(savage.dickey(frame, b_Active_Session1, plot = FALSE))
check("a data frame of draws matches the fit it came from", isTRUE(fromFit == fromFrame))

# 13. the b_ restriction applies to fits only, not to data frames
derived <- data.frame(E_1 = rnorm(4000, 0.5, 0.3), V_1 = rnorm(4000, 0, 0.3),
                      prior_E_1 = rnorm(4000, 0, 1), prior_V_1 = rnorm(4000, 0, 1))
nonBetaFrame <- tryCatch(quietly(savage.dickey(derived, E_1 - V_1, plot = FALSE)),
                         error = function(e) NA)
check("non-b column names are allowed for a data frame", is.numeric(nonBetaFrame) && !is.na(nonBetaFrame))

# 14. a data frame without a matching prior_ column is an error
noPrior <- derived[c("E_1", "V_1", "prior_V_1")]
missingPrior <- tryCatch({ quietly(savage.dickey(noPrior, E_1 - V_1, plot = FALSE)); FALSE },
                         error = function(e) grepl("sampled priors", conditionMessage(e)))
check("a data frame missing a prior column gives an error", missingPrior)

# 15. non-finite draws are dropped with a warning rather than erroring in logspline
infected <- derived
infected$E_1[1:5] <- Inf
# quietly() suppresses warnings, so capture this one directly as test 6 does
warnedInf <- tryCatch({ capture.output(savage.dickey(infected, E_1 - V_1, plot = FALSE)); FALSE },
                      warning = function(w) grepl("non-finite", conditionMessage(w)))
infBF <- quietly(savage.dickey(infected, E_1 - V_1, plot = FALSE))
check("non-finite draws warn and are dropped", warnedInf && is.numeric(infBF) && !is.na(infBF))

# 16. a global object does not shadow a data frame column either
E_1 <- rnorm(4000, 99, 1)
shadowedFrame <- quietly(savage.dickey(derived, E_1 - V_1, plot = FALSE))
check("global objects don't leak into the data frame route",
      isTRUE(relDiff(shadowedFrame, nonBetaFrame) < 1e-6))
rm(E_1)

# 17. neither a fit nor a data frame is rejected clearly
notDraws <- tryCatch({ savage.dickey(1:10, b_x, plot = FALSE); FALSE },
                     error = function(e) grepl("brmsfit or a data frame", conditionMessage(e)))
check("a non-fit non-frame object is rejected", notDraws)
