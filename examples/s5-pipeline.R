## Supplement S5: end-to-end pipeline on the example registry orphademo.
## Input: 2025 and 2026 releases (downloaded once, then cached).
## Output: QC before/after, harmonized registry, review list, ICD-10 alignment,
## counts, prevalence classes, release diff, saved database, citation.
library(orphacodes)

# 1. Build the database from one stated release (2026), with
#    current prevalence and classification products
db <- orphafetch("2026", include = c("xrefs", "prevalence"),
                 classifications = TRUE, allow_current = TRUE)

# 2. Example registry shipped with the package: codes as typed,
#    free-text diagnoses, one duplicated patient
reg <- orphademo
head(reg)

# 3. Check every record before repair
qc <- orphaqc(reg, code = "diagnosis_code", id = "patient_id", db = db)
table(qc$.issue)

# 4. Repair what resolves to a single code; keep the audit trail
h <- orphaharmonize(reg, code = "diagnosis_code",
                    disease = "diagnosis", db = db)
table(h$orphacode_source)

# 5. Check again after repair
qc2 <- orphaqc(h, code = "orphacode", id = "patient_id", db = db)
table(qc2$.issue)

# 6. Records left for a human decision
h[h$orphacode_review, c("patient_id", "diagnosis", "diagnosis_code",
                        "orphacode_match", "orphacode_status")]

# 7. ICD-10 alignment of the coded disorders
codes <- unique(na.omit(h$orphacode))
icd <- orphamap(codes, to = "ICD10", db = db, best = TRUE)
table(icd$relation)

# 8. Counts of coded records per disorder (one per patient),
#    and per specialty by sex
hc <- h[!is.na(h$orphacode), ]
# NA group: group-level codes, which sit above the disorder level
n <- orphaaggregate(hc, code = "orphacode", level = "disorder",
                    id = "patient_id", db = db)
head(n)
orphaaggregate(hc, code = "orphacode", level = "specialty", by = "sex",
               id = "patient_id", db = db)

# 9. Orphanet prevalence class of the coded disorders
pr <- orphaprevref(codes, db = db)
head(pr[, c("orphacode", "name", "type", "class")])

# 10. What changed since the previous release, and its effect on the codes
db25 <- orphafetch("2025", include = character())
d <- orphadiff(db25, db)
d
# deprecated codes in the registry and their active replacements
up <- orphaupdate(reg$diagnosis_code, db = db)
up[up$changed %in% TRUE, c("input", "orphacode", "name", "path")]

# 11. Save the database for offline reruns and cite the release used
f <- file.path(tempdir(), "orphadb-2026.rds")
orphasave(db, f)
identical(nrow(orphaload(f)$disorders), nrow(db$disorders))
orphacite(db)
