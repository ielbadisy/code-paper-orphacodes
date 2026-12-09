## Checks for the supplement. Each check states what must hold and reports
## the number of items tested and the number that fail. The script stops if
## any check fails. Run after R/04-registry.R (reads results/study4.rds).

library(orphacodes)
library(basetable)
root <- normalizePath(Sys.getenv("PAPER_ROOT", "."))
options(orphacodes.cache_dir = file.path(root, "data", "cache"))

db <- orphafetch("2026", include = c("xrefs", "prevalence"), classifications = TRUE, allow_current = TRUE,
                 use = FALSE, quiet = TRUE)
fr <- orphafetch("2026", lang = "fr", include = character(), classifications = FALSE,
                 use = FALSE, quiet = TRUE)
stopifnot(db$meta$version == "2026", fr$meta$version == "2026")
d <- db$disorders
out <- list()
add <- function(check, n, fail) {
  out[[length(out) + 1]] <<- data.frame(check = check, n = n, fail = fail)
}

## 1. Parsing does not depend on the language: same codes and same decoded
##    status, type and level labels in the English and French releases.
m <- match(d$orphacode, fr$disorders$orphacode)
add("Same ORPHAcodes in English and French 2026", nrow(d), sum(is.na(m)))
for (v in c("status", "type", "level")) {
  add(paste0("Same decoded ", v, " label, English vs French"), nrow(d),
      sum(d[[v]] != fr$disorders[[v]][m], na.rm = TRUE))
}

## 2. orphaupdate() ends every deprecated code with a replacement on an
##    active code, and leaves active codes unchanged.
dep <- d$orphacode[d$status == "Inactive: Deprecated"]
u <- orphaupdate(dep, db = db)
res <- u[u$changed, ]
add("Deprecated code with replacement resolves to an active code", nrow(res),
    sum(!res$orphacode %in% d$orphacode[d$active]))
set.seed(20261111)
act <- sample(d$orphacode[d$active], 500)
ua <- orphaupdate(act, db = db)
add("Active code left unchanged by orphaupdate()", length(act),
    sum(ua$changed | ua$orphacode != act))

## 3. Mapping round trip: every exact ORPHAcode to ICD-10 alignment is found
##    again from the ICD-10 side (active codes by default; inactive ones only
##    with active_only = FALSE, by design).
ex <- db$xrefs[db$xrefs$source == "ICD10" & db$xrefs$relation %in% "E", ]
ex$active <- d$active[match(ex$orphacode, d$orphacode)]
key <- paste(ex$orphacode, ex$code)
back <- orphafrom(unique(ex$code), from = "ICD-10", db = db)
add("Exact ICD-10 alignment of an active code recovered by orphafrom()", sum(ex$active),
    sum(!key[ex$active] %in% paste(back$orphacode, back$input)))
back <- orphafrom(unique(ex$code), from = "ICD-10", db = db, active_only = FALSE)
add("Every exact ICD-10 alignment recovered with active_only = FALSE", length(key),
    sum(!key %in% paste(back$orphacode, back$input)))

## 4. Counting: orphaaggregate() keeps every row, at every level.
s4 <- readRDS(file.path(root, "results", "study4.rds"))
reg <- s4$registry
h <- orphaharmonize(reg, code = "code", disease = "diagnosis", db = db)
for (lv in c("code", "disorder", "specialty")) {
  a <- orphaaggregate(h, code = "orphacode", level = lv, db = db)
  add(paste0("orphaaggregate() total equals rows, level ", lv), nrow(h), abs(sum(a$n) - nrow(h)))
}
a <- orphaaggregate(reg, code = "code", level = "disorder", db = db)
add("orphaaggregate() total equals rows on the raw extract", nrow(reg), abs(sum(a$n) - nrow(reg)))

## 5. Reference prevalence: orphaprevref(best = TRUE) gives at most one row
##    per code, always a point prevalence with a documented class.
r <- orphaprevref(d$orphacode[d$active & d$level == "Disorder"], db = db)
add("orphaprevref() one row per code", nrow(r), sum(duplicated(r$orphacode)))
add("orphaprevref() row is a documented point prevalence", nrow(r),
    sum(r$type != "Point prevalence" | r$class %in% c("Unknown", "Not yet documented")))

tab <- do.call(rbind, out)
print(tab, row.names = FALSE)
write.csv(tab, file.path(root, "results", "supp-checks.csv"), row.names = FALSE)
stopifnot(all(tab$fail == 0))
