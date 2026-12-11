## Supplement S3: ICD alignments. Input: 2026 release. Output: closest ICD-10
## relation for every active disorder, and the disorders behind Q87.8.
library(orphacodes)
db <- orphafetch("2026")
# active disorder-level entities
dis <- db$disorders$orphacode[db$disorders$active & db$disorders$level == "Disorder"]
length(dis)
# closest alignment: E exact, NTBT narrower, BTNT broader, ND not decided
m <- orphamap(dis, to = "ICD10", db = db, best = TRUE)
table(m$relation)
# disorders behind one ICD-10 code
q <- orphafrom("Q87.8", from = "ICD10", db = db)
q <- q[q$level == "Disorder", ]
nrow(q)
head(q[, c("orphacode", "name", "relation")])
