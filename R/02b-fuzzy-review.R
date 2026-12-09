## Use case 2, fuzzy-tier review: one reviewer judged the 100 sampled fuzzy
## matches against release 2026. Correct = the code a coder would assign.
## Wrong = another disease, a broader or narrower entity when Orphanet has the
## exact one, or only part of a multi-disease indication. Precision by score band.
root <- normalizePath(Sys.getenv("PAPER_ROOT", "."))
x <- read.csv(file.path(root, "results", "review-fuzzy-100-sample.csv"), stringsAsFactors = FALSE)
f <- file.path(root, "results", "review-fuzzy-100.csv")
stopifnot(nrow(x) == 100)
j <- strsplit(paste0(
  "W W W W C C C C W C C B C W B C C C C C C W C B W C B C C C ",
  "C C C C C B B C B C C C C C W C C C C W W C W W C C B W W W ",
  "C B C C W W C C W B C W W W W C C C C C W B B C C B B C C C ",
  "C C C B C B C C C C"), " ")[[1]]
stopifnot(length(j) == 100)
## first-pass borderlines, settled against the nomenclature
j[c(12, 15, 86, 87)] <- "C"  # 637 is the classic form; no SPG47 or plain B-ALL code
j[c(24, 27, 36, 37, 39, 57, 62, 70, 82, 83, 94, 96)] <- "W"
stopifnot(!any(j == "B"))
note <- c(`1` = "subtype (APL) for AML", `2` = "group; EPP has its own code", `3` = "other factor",
  `4` = "syndrome for a sign", `9` = "other gene", 
  `14` = "other amyloid type", `22` = "NSCLC to SCLC",
  `24` = "idiopathic; PAH group 182090 exists", `25` = "HIES to HIDS", `27` = "adult form only",
  `36` = "sign to one cause", `37` = "carcinoma to sarcoma", `39` = "part of indication",
  `45` = "hantavirus to Hendra", `50` = "group to one syndrome", `51` = "CPT I to CPT II",
  `53` = "subtype for group", `54` = "ocular to acute GVHD", `57` = "hereditary only; wild type 330001 exists",
  `58` = "syndrome to pituitary disease", `59` = "lysosomal subtype", `60` = "CoQ10 to CD59",
  `62` = "rare ovarian cancer group", `65` = "other fluke", `66` = "myopathy only",
  `69` = "NSCLC to SCLC", `70` = "group; ORPHA:423 exists", `72` = "osteopetrosis to osteonecrosis",
  `73` = "GM2 to GM1", `74` = "hantavirus to Hendra", `75` = "cocaine to colchicine",
  `81` = "cavernous to AVM", `82` = "part of indication", `83` = "SPG79 synonym; SPG49 is ORPHA:320385",
  `94` = "part of indication",
  `96` = "group; type B 79270 exists", `100` = "5q SMA to type 4")
x$correct <- c(C = "correct", W = "wrong")[j]
x$note <- ""
x$note[as.integer(names(note))] <- note
write.csv(x, f, row.names = FALSE)

x$band <- cut(x$orphacode_score, c(0.79, 0.85, 0.9, 0.95, 1.001),
              labels = c("0.80-0.85", "0.85-0.90", "0.90-0.95", "0.95-1.00"), right = FALSE)
tab <- as.data.frame.matrix(table(x$band, factor(x$correct, c("correct", "wrong"))))
tab <- rbind(tab, All = colSums(tab))
tab$n <- rowSums(tab)
tab$precision <- round(100 * tab$correct / tab$n, 1)
ci <- t(sapply(seq_len(nrow(tab)), function(i) binom.test(tab$correct[i], tab$n[i])$conf.int))
tab$ci_low <- round(100 * ci[, 1], 1); tab$ci_high <- round(100 * ci[, 2], 1)
tab <- cbind(band = rownames(tab), tab)
print(tab, row.names = FALSE)
write.csv(tab, file.path(root, "results", "table2b-fuzzy-precision.csv"), row.names = FALSE)
