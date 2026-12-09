## Use case 3: what ICD-10 can and cannot say. From release 2026 alone, the
## ICD-10 and ICD-11 alignments of every active disorder-level ORPHAcode by
## relation (orphamap), then for every ICD-10 code the ORPHAcodes behind it
## (orphafrom). No external records.

library(orphacodes)
library(basetable)
root <- normalizePath(Sys.getenv("PAPER_ROOT", "."))
options(orphacodes.cache_dir = file.path(root, "data", "cache"))
dir.create(file.path(root, "results"), showWarnings = FALSE)

db <- orphafetch("2026", include = c("xrefs", "prevalence"), classifications = TRUE, allow_current = TRUE,
                 use = FALSE, quiet = TRUE)
stopifnot(db$meta$version == "2026", sum(db$xrefs$source %in% c("ICD10", "ICD11")) == 15318)
d <- db$disorders
dis <- d$orphacode[d$active & d$level == "Disorder"]
stopifnot(length(dis) == 6659)

## Best relation per disorder, ICD-10 and ICD-11 ----------------------------
rels <- c(E = "Exact", NTBT = "ORPHAcode narrower", BTNT = "ORPHAcode broader",
          ND = "Not yet decided", none = "No alignment")
best <- function(to) {
  m <- orphamap(dis, to = to, db = db, best = TRUE)
  r <- ifelse(is.na(m$relation), "none", m$relation)
  factor(rels[r], levels = rels)
}
cov <- data.frame(ICD10 = as.vector(table(best("ICD10"))),
                  ICD11 = as.vector(table(best("ICD11"))), row.names = rels)
cov$ICD10_pct <- round(100 * cov$ICD10 / length(dis), 1)
cov$ICD11_pct <- round(100 * cov$ICD11 / length(dis), 1)
cov <- cbind(relation = rels, cov)
print(cov, row.names = FALSE)
write.csv(cov, file.path(root, "results", "fig4-icd-coverage.csv"), row.names = FALSE)

## Every ICD-10 code: how many active disorders stand behind it -------------
all10 <- orphamap(dis, to = "ICD10", db = db)
codes10 <- sort(unique(all10$code[!is.na(all10$code)]))
back <- orphafrom(codes10, from = "ICD10", db = db)
back <- back[back$level == "Disorder", ]
per <- as.data.frame(count(back, "input", name = "n_orphacodes"))
per$n_exact <- as.vector(tapply(back$relation == "E", back$input, sum)[per$input])
per <- per[order(-per$n_orphacodes, per$input), ]
names(per)[1] <- "icd10"
write.csv(per, file.path(root, "results", "fig4-orphacodes-per-icd10.csv"), row.names = FALSE)

one <- per$n_orphacodes == 1
summ <- c(icd10_codes = nrow(per), one_disorder = sum(one),
          one_disorder_exact = sum(one & per$n_exact == 1),
          ten_or_more = sum(per$n_orphacodes >= 10),
          disorders_behind_ten_plus = sum(per$n_orphacodes[per$n_orphacodes >= 10]),
          median = median(per$n_orphacodes), max = max(per$n_orphacodes))
print(summ)
top <- head(per, 10)
## WHO ICD-10 (2019) titles of the ten codes, typed from the classification
titles <- c(Q87.8 = "Other specified congenital malformation syndromes",
            Q87.0 = "Malformation syndromes affecting facial appearance",
            G11.4 = "Hereditary spastic paraplegia",
            Q93.5 = "Other deletions of part of a chromosome",
            Q82.8 = "Other specified congenital malformations of skin",
            G60.0 = "Hereditary motor and sensory neuropathy",
            E88.8 = "Other specified metabolic disorders",
            Q87.1 = "Malformation syndromes associated with short stature",
            G71.0 = "Muscular dystrophy",
            Q92.3 = "Minor partial trisomy")
stopifnot(identical(names(titles), top$icd10))
top$title <- titles[top$icd10]
top$examples <- vapply(top$icd10, function(k) {
  nm <- back$name[back$input == k]
  paste(head(sort(nm[nchar(nm) <= 40]), 3), collapse = "; ")
}, "")
print(top, row.names = FALSE)
write.csv(top, file.path(root, "results", "fig4-top-icd10.csv"), row.names = FALSE)

## Figure 4 ------------------------------------------------------------------
pal <- c("#1b7837", "#7fbf7b", "#c2a5cf", "#bdbdbd", "#f0f0f0")
short <- c("Exact", "Narrower", "Broader", "Not decided", "None")
draw <- function() {
  layout(matrix(1:2, 1), widths = c(1.15, 1.9))
  op <- par(cex = 0.8, mar = c(4, 4, 3, 0.5))
  on.exit(par(op))
  m <- as.matrix(cov[, c("ICD10_pct", "ICD11_pct")])
  colnames(m) <- c("ICD-10", "ICD-11")
  barplot(m, col = pal, border = "grey40", ylab = "Active disorders (%)", las = 1,
          main = "A. Alignment by relation", width = 0.5, space = 0.4,
          xlim = c(0, 2.6))
  legend(1.5, 75, fill = rev(pal), legend = rev(short), bty = "n", cex = 0.85, title = "ORPHAcode is",
         xpd = TRUE)
  par(mar = c(4, 17, 3, 1))
  b <- rev(top$n_orphacodes)
  y <- barplot(b, horiz = TRUE, las = 1, col = "grey55", border = NA,
               names.arg = rev(paste0(top$icd10, " ", top$title)),
               xlab = "Active disorders aligned", xlim = c(0, 1.12 * max(b)),
               cex.names = 0.85)
  title(main = "B. ICD-10 codes linked to most disorders", adj = 1)
  text(b, y, b, pos = 4, cex = 0.8, offset = 0.2)
}
pdf(file.path(root, "results", "fig4-icd.pdf"), width = 9, height = 4.5); draw(); dev.off()
png(file.path(root, "results", "fig4-icd.png"), width = 9, height = 4.5, units = "in", res = 200); draw(); dev.off()

saveRDS(list(coverage = cov, per_icd10 = per, summary = summ, top = top,
             release = db$meta$version), file.path(root, "results", "study3.rds"))
