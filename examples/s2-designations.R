## Supplement S2: coding free-text conditions. Input: five designation-style names,
## 2026 release. Output: match tiers, specialty, Orphanet prevalence class.
## The full EMA/FDA analysis is R/02-designations.R in the code repository.
library(orphacodes)
# 2026 nomenclature plus current prevalence and classification products
db <- orphafetch("2026", include = c("xrefs", "prevalence"),
                 classifications = TRUE, allow_current = TRUE)
# condition names as written in orphan designations
des <- data.frame(condition = c("cystic fibrosis", "Duchenne muscular dystrophy",
  "amyotrophic lateral sclerosis", "acute myeloid leukaemia", "pancreatic cancer"))
m <- orphastandardize(des, disease = "condition", db = db)
m[, c("condition", "orphacode", "orphacode_match", "orphacode_score")]
table(m$orphacode_match)
orphagroup(m$orphacode, db = db, level = "specialty")[, c("orphacode", "group_name")]
orphaprevref(unique(na.omit(m$orphacode)), db = db)[, c("orphacode", "name", "class")]
