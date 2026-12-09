## Use case 4: from a messy registry to counts checked against Orphanet. One
## simulated registry extract (ten target conditions with known prevalence
## plus background cases, with typical coding defects) goes through orphaqc(),
## orphaharmonize() (English, then the French release for names left over),
## orphaaggregate() at the disorder level, and orphaprevref(). Observed counts
## before and after harmonisation are read against the number of cases the
## Orphanet point prevalence class implies for the covered population.
## Cases are simulated so that their prevalence, standardised to the European
## Standard Population 2013, equals the class midpoint.

library(orphacodes)
library(basetable)
root <- normalizePath(Sys.getenv("PAPER_ROOT", "."))
options(orphacodes.cache_dir = file.path(root, "data", "cache"))
dir.create(file.path(root, "results"), showWarnings = FALSE)

db <- orphafetch("2026", include = c("xrefs", "prevalence"), classifications = TRUE, allow_current = TRUE,
                 use = FALSE, quiet = TRUE)
fr <- orphafetch("2026", lang = "fr", include = character(), classifications = FALSE,
                 use = FALSE, quiet = TRUE)
stopifnot(db$meta$version == "2026", nrow(db$disorders) == 11645,
          nrow(fr$disorders) == 11645)
set.seed(20261112)

## Standard and registry populations ------------------------------------------
ages <- c(paste0(sprintf("%02d", seq(0, 85, 5)), "-", sprintf("%02d", seq(4, 89, 5))), "90+")
mid <- c(seq(2.5, 87.5, 5), 92.5)
esp <- c(5000, 5500, 5500, 5500, 6000, 6000, 6500, 7000, 7000, 7000, 7000, 6500,
         6000, 5500, 5000, 4000, 2500, 1500, 1000)   # ESP2013 (Eurostat 2013)
stopifnot(sum(esp) == 1e5, length(esp) == 19)
strata <- expand.grid(age = ages, sex = c("F", "M"), stringsAsFactors = FALSE)
strata$mid <- mid[match(strata$age, ages)]
std <- data.frame(age = strata$age, sex = strata$sex,
                  weight = esp[match(strata$age, ages)] / 2e5)
## a younger covered population than Europe, 1 million people
py <- exp(-mid / 30); py <- py / sum(py)
pop <- data.frame(age = strata$age, sex = strata$sex,
                  population = round(1e6 * py[match(strata$age, ages)] / 2))

## Ten target conditions: true standardised prevalence, age and sex profile,
## and ascertainment (share of cases the registry captures) -------------------
k <- data.frame(
  orphacode = c("586", "98896", "98878", "232", "716", "558", "399", "803", "589", "90291"),
  per100k   = c(30, 5, 5, 30, 30, 30, 30, 5, 30, 30),   # Orphanet class midpoints
  ascert    = c(0.95, 0.90, 0.85, 0.60, 0.90, 0.40, 0.60, 0.70, 0.50, 0.45),
  female    = c(1, 0, 0, 1, 1, 1, 1, 0.7, 1.5, 4),       # F:M ratio (0 = male only)
  fr_name   = c("Mucoviscidose", "Dystrophie musculaire de Duchenne", "Hémophilie A",
                "Drépanocytose", "Phénylcétonurie", "Syndrome de Marfan",
                "Maladie de Huntington", "Sclérose latérale amyotrophique",
                "Myasthénie auto-immune", "Sclérodermie systémique"),
  stringsAsFactors = FALSE)
k$name <- db$disorders$name[match(k$orphacode, db$disorders$orphacode)]
profile <- function(code, a) switch(code,
  "586" = exp(-a / 30), "98896" = exp(-a / 12) * (a < 40), "98878" = rep(1, length(a)),
  "232" = exp(-a / 40), "716" = ifelse(a < 55, 1, 0.2), "558" = exp(-a / 80),
  "399" = plogis((a - 40) / 6) * exp(-pmax(a - 70, 0) / 10),
  "803" = dnorm(a, 65, 10), "589" = dnorm(a, 55, 20), "90291" = dnorm(a, 55, 14))
cases <- do.call(rbind, lapply(seq_len(nrow(k)), function(i) {
  r <- profile(k$orphacode[i], strata$mid) *
       ifelse(strata$sex == "F", k$female[i], 1)
  p <- k$per100k[i] / 1e5 * r / sum(std$weight * r)    # standardised = per100k
  n <- rpois(nrow(strata), p * pop$population * k$ascert[i])
  data.frame(age = rep(strata$age, n), sex = rep(strata$sex, n),
             truth = k$orphacode[i], stringsAsFactors = FALSE)
}))

## Background cases: other active disorders, plus the defect sources ---------
d <- db$disorders
pickcodes <- function(keep, n) sample(d$orphacode[keep], n)
upd <- orphaupdate(d$orphacode[d$status == "Inactive: Deprecated" & d$level == "Disorder"], db = db)
moved <- upd$input[upd$changed & upd$status %in% "Active"]
bg <- data.frame(
  code = c(pickcodes(d$active & d$level == "Disorder" & !d$orphacode %in% k$orphacode, 200),
           sample(moved, 40),
           pickcodes(d$status == "Inactive: Obsolete" & d$level == "Disorder", 10),
           pickcodes(d$status == "Inactive: Non rare disease in Europe", 10),
           pickcodes(d$active & d$level == "Group of disorders", 30),
           as.character(sample(9e6:9.9e6, 10))),
  defect = rep(c("none", "deprecated", "obsolete", "non_rare", "group", "unknown"),
               c(200, 40, 10, 10, 30, 10)), stringsAsFactors = FALSE)
bg$truth <- bg$code
bg$age <- sample(ages, nrow(bg), TRUE, prob = py)
bg$sex <- sample(c("F", "M"), nrow(bg), TRUE)

## Coding defects on the target cases -------------------------------------
n <- nrow(cases)
cases$code <- cases$truth
cases$defect <- sample(c("none", "format", "excel", "name", "synonym", "typo", "swap", "french"),
                       n, TRUE, prob = c(0.70, 0.10, 0.02, 0.08, 0.04, 0.01, 0.01, 0.04))
cases$diagnosis <- NA_character_
i <- cases$defect == "format"
cases$code[i] <- sample(c("ORPHA:", "Orpha ", "ORPHA"), sum(i), TRUE)
cases$code[i] <- paste0(cases$code[i], cases$truth[i])
i <- cases$defect == "excel"
cases$code[i] <- paste0(cases$truth[i], ".0")
cases$diagnosis[i] <- k$name[match(cases$truth[i], k$orphacode)]
i <- cases$defect == "name"
cases$code[i] <- NA; cases$diagnosis[i] <- k$name[match(cases$truth[i], k$orphacode)]
syn <- db$synonyms[db$synonyms$orphacode %in% k$orphacode, ]
i <- which(cases$defect == "synonym")
for (j in i) {
  s <- syn$synonym[syn$orphacode == cases$truth[j]]
  if (length(s)) { cases$code[j] <- NA; cases$diagnosis[j] <- sample(s, 1) }
  else cases$defect[j] <- "none"
}
## two typing errors: one letter dropped, or two adjacent letters swapped
letters_at <- function(x) setdiff(which(grepl("[a-z]", strsplit(x, "")[[1]])), 1:2)
drop1 <- function(x) { p <- sample(letters_at(x), 1); paste0(substr(x, 1, p - 1), substring(x, p + 1)) }
swap <- function(x) {
  p <- sample(setdiff(letters_at(x), nchar(x)), 1)
  paste0(substr(x, 1, p - 1), substr(x, p + 1, p + 1), substr(x, p, p), substring(x, p + 2))
}
for (ty in c("typo", "swap")) {
  i <- which(cases$defect == ty)
  cases$code[i] <- NA
  cases$diagnosis[i] <- vapply(k$name[match(cases$truth[i], k$orphacode)],
                               if (ty == "typo") drop1 else swap, "")
}
i <- cases$defect == "french"
cases$code[i] <- NA; cases$diagnosis[i] <- k$fr_name[match(cases$truth[i], k$orphacode)]

bg$diagnosis <- NA_character_
reg <- rbind(cases[c("age", "sex", "code", "diagnosis", "truth", "defect")],
             bg[c("age", "sex", "code", "diagnosis", "truth", "defect")])
reg <- reg[sample(nrow(reg)), ]
reg$patient_id <- sprintf("P%05d", seq_len(nrow(reg)))
## 1% of patients entered twice
dup <- reg[sample(nrow(reg), round(0.01 * nrow(reg))), ]
dup$defect <- "duplicate"
reg <- rbind(reg, dup)
rownames(reg) <- NULL
cat("registry rows:", nrow(reg), " target cases:", nrow(cases), "\n")
print(table(reg$defect))
write.csv(reg[c("patient_id", "sex", "age", "code", "diagnosis")],
          file.path(root, "results", "supp-simulated-registry.csv"), row.names = FALSE)

## Step 1: quality control of the raw extract ------------------------------
qc0 <- orphaqc(reg, code = "code", id = "patient_id", db = db)
before <- table(qc0$.issue)

## Step 2: harmonise on release 2026, English names first, then French ----
h <- orphaharmonize(reg, code = "code", disease = "diagnosis", db = db)
left <- which(h$orphacode_source == "none" & !is.na(reg$diagnosis))
f <- orphastandardize(reg[left, "diagnosis", drop = FALSE], disease = "diagnosis", db = fr)
reg$code2 <- h$orphacode
reg$code2[left] <- f$orphacode
h <- orphaharmonize(reg, code = "code2", disease = "diagnosis", db = db)
h$orphacode_source[left[!is.na(f$orphacode)]] <- "name (French)"
qc1 <- orphaqc(h, code = "orphacode", id = "patient_id", db = db)
after <- table(qc1$.issue)

lv <- union(names(before), names(after))
tab3 <- data.frame(issue = lv, before = as.vector(before[lv]), after = as.vector(after[lv]))
tab3[is.na(tab3)] <- 0
print(tab3, row.names = FALSE)
write.csv(tab3, file.path(root, "results", "table3-registry-qc.csv"), row.names = FALSE)
src <- as.data.frame(table(h$orphacode_source))
print(src)

## Accuracy of the harmonised code against the simulated truth ------------
expect <- reg$truth
expect[reg$defect == "deprecated"] <- upd$orphacode[match(reg$truth[reg$defect == "deprecated"], upd$input)]
ok <- !is.na(h$orphacode) & h$orphacode == expect
acc <- tapply(ok, reg$defect, mean)
print(round(100 * acc, 1))
acc_tab <- data.frame(defect = names(acc), n = as.vector(table(reg$defect)[names(acc)]),
                      recovered_pct = round(100 * as.vector(acc), 1))
write.csv(acc_tab, file.path(root, "results", "supp-registry-recovery.csv"), row.names = FALSE)

## Step 3: counts per disorder, before and after harmonisation ------------
## raw: the extract as received (codes as typed, duplicates kept);
## harmonised: release 2026 codes, each person counted once.
rawc <- orphaaggregate(reg, code = "code", level = "disorder", db = db)
hp <- h[!duplicated(h$patient_id) & !is.na(h$orphacode), ]
harc <- orphaaggregate(hp, code = "orphacode", level = "disorder", db = db)
ref <- orphaprevref(k$orphacode, db = db)
N <- sum(pop$population)
## expected cases in the covered population implied by the Orphanet class
classlim <- list("<1 / 1 000 000" = c(0, 0.1), "1-9 / 1 000 000" = c(0.1, 0.9),
                 "1-9 / 100 000" = c(1, 9), "1-5 / 10 000" = c(10, 50),
                 "6-9 / 10 000" = c(60, 90), ">1 / 1000" = c(100, 1000))
res <- data.frame(orphacode = k$orphacode, name = k$name, ascertainment = k$ascert,
                  stringsAsFactors = FALSE)
res$orphanet_class <- ref$class[match(res$orphacode, ref$orphacode)]
res$orphanet_source <- ref$geographic[match(res$orphacode, ref$orphacode)]
res$class_low <- round(vapply(res$orphanet_class, function(cl) classlim[[cl]][1], 0) * N / 1e5)
res$class_high <- round(vapply(res$orphanet_class, function(cl) classlim[[cl]][2], 0) * N / 1e5)
## simulated truth: cases of each condition present in the extract
res$true_n <- as.vector(table(factor(cases$truth, levels = k$orphacode)))
res$raw_n <- rawc$n[match(res$orphacode, rawc$group)]
res$harmonised_n <- harc$n[match(res$orphacode, harc$group)]
res$raw_n[is.na(res$raw_n)] <- 0L
res$harmonised_n[is.na(res$harmonised_n)] <- 0L
res$raw_pct_true <- round(100 * res$raw_n / res$true_n, 1)
res$harmonised_pct_true <- round(100 * res$harmonised_n / res$true_n, 1)
res$harmonised_in_class <- res$class_low <= res$harmonised_n & res$harmonised_n <= res$class_high
print(res[c("name", "orphanet_class", "class_low", "class_high", "true_n", "raw_n",
            "harmonised_n", "harmonised_pct_true", "harmonised_in_class")], row.names = FALSE)
write.csv(res, file.path(root, "results", "fig5-counts.csv"), row.names = FALSE)

## Figure 5: observed counts against the Orphanet class ----------------------
draw <- function() {
  r <- res[order(res$class_high, res$true_n), ]
  op <- par(mar = c(4, 13, 4.2, 1), cex = 0.9)
  on.exit(par(op))
  y <- seq_len(nrow(r))
  xr <- range(c(1, r$class_high, r$raw_n[r$raw_n > 0], r$true_n))
  plot(NA, xlim = xr, ylim = c(0.5, nrow(r) + 0.5), log = "x", yaxt = "n",
       xlab = "Cases per 1 million covered people (log scale)", ylab = "")
  axis(2, y, r$name, las = 1, tick = FALSE)
  rect(pmax(r$class_low, xr[1]), y - 0.35, r$class_high, y + 0.35, col = "#e8eef6", border = NA)
  segments(pmax(r$raw_n, xr[1]), y, r$harmonised_n, y, col = "grey60")
  points(pmax(r$raw_n, xr[1]), y, pch = 1, cex = 0.9, col = "grey40")
  points(r$harmonised_n, y, pch = 19)
  points(r$true_n, y, pch = 4, col = "#b2182b")
  legend("top", inset = c(0, -0.2), xpd = NA, ncol = 2, bty = "n", cex = 0.85,
         legend = c("Cases implied by the Orphanet class", "Raw extract",
                    "After orphaharmonize()", "True cases in the extract"),
         pch = c(15, 1, 19, 4), col = c("#e8eef6", "grey40", "black", "#b2182b"),
         pt.cex = c(2, 0.9, 1, 1))
}
pdf(file.path(root, "results", "fig5-counts.pdf"), width = 6, height = 4.8); draw(); dev.off()
png(file.path(root, "results", "fig5-counts.png"), width = 6, height = 4.8, units = "in", res = 200); draw(); dev.off()

saveRDS(list(registry = reg, qc = tab3, sources = src, recovery = acc_tab, counts = res,
             population = pop, standard = std, release = db$meta$version),
        file.path(root, "results", "study4.rds"))
