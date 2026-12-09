## Use case 2: free text to ORPHAcodes. The EMA and FDA orphan designation
## lists give the condition as free text ("Treatment of Dravet syndrome").
## A fixed rule set strips the indication to the condition, orphastandardize()
## codes it on release 2026, and the codes are rolled up to the Orphanet
## specialty and the Orphanet prevalence class. Inputs: data/SOURCES.md.

library(orphacodes)
library(basetable)
library(readxl)
library(xml2)
root <- normalizePath(Sys.getenv("PAPER_ROOT", "."))
options(orphacodes.cache_dir = file.path(root, "data", "cache"))
dir.create(file.path(root, "results"), showWarnings = FALSE)

db <- orphafetch("2026", include = c("xrefs", "prevalence"), classifications = TRUE, allow_current = TRUE,
                 use = FALSE, quiet = TRUE)
stopifnot(db$meta$version == "2026", nrow(db$disorders) == 11645, nrow(db$prevalence) > 0)

## Read the two lists --------------------------------------------------------
ema <- read_excel(file.path(root, "data", "raw", "ema-orphan-designations.xlsx"),
                  skip = 8, .name_repair = "minimal")
ema <- ema[!is.na(ema[["EU designation number"]]), ]
ema <- data.frame(source = "EMA", id = ema[["EU designation number"]],
                  status = ema$Status, text = ema[["Intended use"]],
                  year = as.integer(substr(ema[["Date of designation / refusal"]], 7, 10)),
                  stringsAsFactors = FALSE)

h <- read_html(file.path(root, "data", "raw", "fda-oopd.html"), encoding = "windows-1252")
tr <- xml_find_all(h, "//tr")
hd <- trimws(xml_text(xml_find_all(tr[[1]], "./th")))
cells <- lapply(tr[-1], function(x) trimws(xml_text(xml_find_all(x, "./td"))))
cells <- do.call(rbind, cells[lengths(cells) == length(hd)])
fda <- data.frame(source = "FDA", id = cells[, hd == "CF Grid Key"],
                  status = cells[, hd == "Orphan Designation Status"],
                  text = cells[, hd == "Orphan Designation"],
                  year = as.integer(sub(".*/", "", cells[, hd == "Date Designated"])),
                  stringsAsFactors = FALSE)
stopifnot(nrow(ema) == 3310, nrow(fda) == 8286)
des <- rbind(ema, fda)

## Indication to condition: fixed rules, same for both sources ---------------
condition <- function(x) {
  x <- gsub("\\s+", " ", trimws(x))
  x <- sub("[.;]+$", "", x)
  # leading purpose: "Treatment of", "Prevention and/or treatment of", "For use in the treatment of"
  purpose <- "(the |a |an )?((adjunctive|adjuvant|topical|prophylactic|therapeutic|first-line|second-line) )?(treatment|prevention|diagnosis|prophylaxis|management|detection|diagnostic|imaging|therapy)"
  x <- sub(paste0("^(for (use )?(in )?)?", purpose, "( (and|or|and/or) ", purpose, ")*( of| for| in)? "), "",
           x, ignore.case = TRUE)
  x <- sub("^(patients with|people with|subjects with) ", "", x, ignore.case = TRUE)
  # trailing qualifiers about population, line of therapy or severity
  x <- sub(" (in|among) (adult|adults|paediatric|pediatric|children|patients|infants|neonates|newborns|subjects|women|men|people|individuals|the setting|combination)\\b.*$", "", x, ignore.case = TRUE)
  x <- sub(" (who|that|which|requiring|following|after|prior to|undergoing)\\b.*$", "", x, ignore.case = TRUE)
  x <- gsub("\\s*\\([^)]*\\)", "", x)  # parenthesised abbreviations: "(ALS)"
  trimws(sub("[.,;:]+$", "", x))
}
des$condition <- condition(des$text)

## Code the conditions ------------------------------------------------------
t0 <- Sys.time()
coded <- orphastandardize(des, disease = "condition", db = db)
runtime <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
coded$orphacode_match <- factor(coded$orphacode_match,
                                levels = c("exact", "synonym", "fuzzy", "ambiguous", "none"))

## Table 2: match tiers by source -------------------------------------------
tab <- as.data.frame.matrix(table(coded$source, coded$orphacode_match))
tab$n <- rowSums(tab)
tab$coded <- tab$exact + tab$synonym + tab$fuzzy
tab$coded_pct <- round(100 * tab$coded / tab$n, 1)
tab <- cbind(source = rownames(tab), tab)
tab <- rbind(tab, data.frame(source = "Both", t(colSums(tab[, -1])), check.names = FALSE))
tab$coded_pct[nrow(tab)] <- round(100 * tab$coded[nrow(tab)] / tab$n[nrow(tab)], 1)
print(tab)
write.csv(tab, file.path(root, "results", "table2-designation-tiers.csv"), row.names = FALSE)

## Roll-up: specialty (preferential parent) and Orphanet prevalence class ----
ok <- coded[!is.na(coded$orphacode), ]
sp <- orphagroup(ok$orphacode, db = db, level = "specialty")
ok$specialty <- sp$group_name[match(ok$orphacode, sp$orphacode)]
ok$specialty[is.na(ok$specialty)] <- "No preferential parent"
pr <- orphaprevref(unique(ok$orphacode), db = db)
ok$prev_class <- pr$class[match(ok$orphacode, pr$orphacode)]
ok$prev_class[is.na(ok$prev_class)] <- "Unknown"
classes <- c("<1 / 1 000 000", "1-9 / 1 000 000", "1-9 / 100 000", "1-5 / 10 000",
             "6-9 / 10 000", ">1 / 1000", "Unknown")
ok$prev_class <- factor(ok$prev_class, levels = classes)

spec <- as.data.frame.matrix(table(ok$specialty, ok$source))
spec <- cbind(specialty = rownames(spec), spec)
spec <- spec[order(-(spec$EMA + spec$FDA)), ]
prev <- as.data.frame.matrix(table(ok$prev_class, ok$source))
prev <- cbind(prev_class = rownames(prev), prev)
write.csv(spec, file.path(root, "results", "fig3-designations-specialty.csv"), row.names = FALSE)
write.csv(prev, file.path(root, "results", "fig3-designations-prevalence.csv"), row.names = FALSE)

## Overlap of designated diseases between the two agencies -------------------
ce <- unique(ok$orphacode[ok$source == "EMA"])
cf <- unique(ok$orphacode[ok$source == "FDA"])
overlap <- c(ema_diseases = length(ce), fda_diseases = length(cf),
             both = length(intersect(ce, cf)), ema_only = length(setdiff(ce, cf)),
             fda_only = length(setdiff(cf, ce)))
print(overlap)
top <- sort(table(ok$name <- ok$orphacode_name), decreasing = TRUE)[1:15]
print(top)

## Figure 3: designations by specialty (top 12) and by prevalence class ------
k <- 12
s12 <- head(spec[spec$specialty != "No preferential parent", ], k)
s12$label <- sub("^Rare ", "", s12$specialty)
s12$label <- sub(" disease(s)?$", "", s12$label)
s12$label <- sub("developmental defect during embryogenesis", "developmental defect", s12$label)
s12$label <- paste0(toupper(substr(s12$label, 1, 1)), substring(s12$label, 2))
pv <- prev[rowSums(prev[, c("EMA", "FDA")]) > 0, ]
pal <- c(EMA = "#2c7fb8", FDA = "#d95f0e")
draw <- function() {
  op <- par(mfrow = c(1, 2), mar = c(4, 13.5, 2, 1), cex = 0.8)
  on.exit(par(op))
  m <- t(as.matrix(s12[rev(seq_len(nrow(s12))), c("EMA", "FDA")]))
  colnames(m) <- rev(s12$label)
  barplot(m, beside = TRUE, horiz = TRUE, las = 1, col = pal, border = NA,
          xlab = "Designations", main = "A. Orphanet specialty (top 12)",
          xlim = c(0, 1.05 * max(m)))
  legend("bottomright", fill = pal, legend = names(pal), border = NA, bty = "n")
  par(mar = c(4, 8, 2, 1))
  m <- t(as.matrix(pv[rev(seq_len(nrow(pv))), c("EMA", "FDA")]))
  colnames(m) <- rev(pv$prev_class)
  barplot(m, beside = TRUE, horiz = TRUE, las = 1, col = pal, border = NA,
          xlab = "Designations", main = "B. Orphanet prevalence class",
          xlim = c(0, 1.05 * max(m)))
}
pdf(file.path(root, "results", "fig3-designations.pdf"), width = 9, height = 4.5); draw(); dev.off()
png(file.path(root, "results", "fig3-designations.png"), width = 9, height = 4.5, units = "in", res = 200); draw(); dev.off()

## Review sample: 100 random fuzzy matches at the old default (max_distance
## 0.2), judged in R/02b-fuzzy-review.R; that review set the new default 0.1.
coded02 <- orphastandardize(des, disease = "condition", db = db, max_distance = 0.2)
set.seed(20261111)
fz <- coded02[coded02$orphacode_match == "fuzzy", ]
fz <- fz[!duplicated(fz$condition), ]
rev100 <- fz[sample(nrow(fz), min(100, nrow(fz))),
             c("source", "id", "text", "condition", "orphacode", "orphacode_name", "orphacode_score")]
write.csv(rev100, file.path(root, "results", "review-fuzzy-100-sample.csv"), row.names = FALSE)
tiers02 <- table(coded02$orphacode_match)

## Unmatched: most frequent conditions (for the Discussion) -----------------
nm <- sort(table(tolower(coded$condition[coded$orphacode_match == "none"])), decreasing = TRUE)
write.csv(data.frame(condition = names(nm), n = as.integer(nm)), file.path(root, "results",
          "supp-unmatched-conditions.csv"), row.names = FALSE)

saveRDS(list(coded = coded, tiers = tab, specialty = spec, prevalence = prev, overlap = overlap,
             runtime_s = runtime, tiers_d02 = tiers02, release = db$meta$version),
        file.path(root, "results", "study2.rds"))
cat(sprintf("runtime of orphastandardize(): %.1f s for %d designations\n", runtime, nrow(des)))
