## Main-text example (Application Note, Methods). Input: orphademo, 2026 release.
## Output: QC report, harmonized registry, counts per disorder, release citation.
library(orphacodes)
# build the database from one stated release
db <- orphafetch("2026")
# orphademo: example registry shipped with the package
qc <- orphaqc(orphademo, code = "diagnosis_code",
              id = "patient_id", db = db)
h <- orphaharmonize(orphademo, code = "diagnosis_code",
                    disease = "diagnosis", db = db)
n <- orphaaggregate(h, code = "orphacode", level = "disorder",
                    id = "patient_id", db = db)
# citation of the release used
orphacite(db)
