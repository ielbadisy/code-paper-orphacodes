## Study 1: nomenclature churn across the yearly Orphanet releases 2019-2026
## and the fate of a code set frozen in 2019. No external data: the eight
## English releases are fetched through orphacodes (RD-CODE, pinned commits).

library(orphacodes)
library(basetable)
root <- normalizePath(Sys.getenv("PAPER_ROOT", "."))
options(orphacodes.cache_dir = file.path(root, "data", "cache"))
dir.create(file.path(root, "results"), showWarnings = FALSE)

years <- as.character(2019:2026)
dbs <- lapply(years, function(v) orphafetch(v, include = character(), classifications = FALSE,
                                             use = FALSE, quiet = TRUE))
names(dbs) <- years
stopifnot(vapply(dbs, function(d) d$meta$version, "") == years)

## Table 1: per-release change counts -----------------------------------
rows <- lapply(seq_len(length(years) - 1), function(i) {
  d <- orphadiff(dbs[[i]], dbs[[i + 1]])
  st <- d$status
  data.frame(
    from = years[i], to = years[i + 1],
    entities_from = nrow(dbs[[i]]$disorders), entities_to = nrow(dbs[[i + 1]]$disorders),
    added = nrow(d$added), removed = nrow(d$removed), renamed = nrow(d$renamed),
    status_changes = nrow(st),
    deprecated = sum(st$status_new == "Inactive: Deprecated"),
    obsolete = sum(st$status_new == "Inactive: Obsolete"),
    non_rare = sum(st$status_new == "Inactive: Non rare disease in Europe"),
    reactivated = sum(grepl("^Inactive", st$status_old) & grepl("^Active", st$status_new)),
    level_changes = nrow(d$level),
    # preferential parents come from the linearisation file, absent before 2021
    parent_changes = if (all(is.na(dbs[[i]]$disorders$preferential_parent))) NA_integer_ else nrow(d$parent),
    stringsAsFactors = FALSE)
})
table1 <- do.call(rbind, rows)
print(table1)
write.csv(table1, file.path(root, "results", "table1-churn.csv"), row.names = FALSE)

## Status transitions, all consecutive pairs (supplement) -----------------
trans <- do.call(rbind, lapply(seq_len(length(years) - 1), function(i) {
  st <- orphadiff(dbs[[i]], dbs[[i + 1]])$status
  if (!nrow(st)) return(NULL)
  cbind(from = years[i], to = years[i + 1], as.data.frame(count(st, c("status_old", "status_new"))))
}))
write.csv(trans, file.path(root, "results", "supp-status-transitions.csv"), row.names = FALSE)

## Figure 2: fate of the 2019 active disorder-level code set --------------
d19 <- dbs[["2019"]]$disorders
set19 <- d19$orphacode[d19$active & d19$level == "Disorder"]
cat("2019 active disorder-level codes:", length(set19), "\n")

fate <- function(db, codes) {
  d <- db$disorders
  i <- match(codes, d$orphacode)
  status <- d$status[i]
  u <- orphaupdate(codes, db = db)
  renamed <- d$name[i] != d19$name[match(codes, d19$orphacode)]
  f <- ifelse(is.na(status), "Not in release",
       ifelse(status %in% c("Active", "Active: Historic") & !renamed, "Active, same name",
       ifelse(status %in% c("Active", "Active: Historic") & renamed, "Active, renamed",
       ifelse(status == "Inactive: Deprecated" & u$changed & !is.na(u$status) & grepl("^Active", u$status), "Deprecated, replacement active",
       ifelse(status == "Inactive: Deprecated", "Deprecated, no active replacement",
       ifelse(status == "Inactive: Non rare disease in Europe", "Reclassified non-rare",
       ifelse(status == "Inactive: Obsolete", "Obsolete", "Other inactive")))))))
  # level moves among still-active codes
  lvl <- d$level[i]
  f[f %in% c("Active, same name", "Active, renamed") & lvl != "Disorder"] <- "Active, level changed"
  f
}
lv <- c("Active, same name", "Active, renamed", "Active, level changed",
        "Deprecated, replacement active", "Deprecated, no active replacement",
        "Obsolete", "Reclassified non-rare", "Other inactive", "Not in release")
fig2 <- do.call(rbind, lapply(years[-1], function(v) {
  f <- factor(fate(dbs[[v]], set19), levels = lv)
  data.frame(release = v, fate = lv, n = as.integer(table(f)), stringsAsFactors = FALSE)
}))
fig2$pct <- 100 * fig2$n / length(set19)
write.csv(fig2, file.path(root, "results", "fig2-fate-2019-codes.csv"), row.names = FALSE)
print(towide(fig2[c("release", "fate", "n")], names = "release", values = "n"))

library(ggplot2)
fig2$fate <- factor(fig2$fate, levels = rev(lv))
pal <- c("Active, same name" = "grey85", "Active, renamed" = "grey65", "Active, level changed" = "grey45",
         "Deprecated, replacement active" = "#4575b4", "Deprecated, no active replacement" = "#91bfdb",
         "Obsolete" = "#d73027", "Reclassified non-rare" = "#fc8d59", "Other inactive" = "#fee090",
         "Not in release" = "black")
p <- ggplot(fig2[fig2$fate != "Active, same name", ], aes(release, pct, fill = fate)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = pal, breaks = lv[-1], name = NULL) +
  labs(x = "Orphanet release", y = sprintf("Percent of %d codes active in 2019", length(set19))) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom", legend.text = element_text(size = 10),
        panel.grid.major.x = element_blank()) +
  guides(fill = guide_legend(ncol = 2))
ggsave(file.path(root, "results", "fig2-fate-2019-codes.pdf"), p, width = 5.5, height = 5)
ggsave(file.path(root, "results", "fig2-fate-2019-codes.png"), p, width = 5.5, height = 5, dpi = 200)

## headline: share of the 2019 set that is invalid (inactive) in 2026
f26 <- fate(dbs[["2026"]], set19)
cat("Invalid in 2026:", sum(!grepl("^Active", f26)), "of", length(set19),
    sprintf("(%.1f%%)", 100 * mean(!grepl("^Active", f26))), "\n")
cat("Renamed but active in 2026:", sum(f26 == "Active, renamed"), "\n")
saveRDS(list(table1 = table1, fig2 = fig2, set19 = set19, f26 = f26),
        file.path(root, "results", "study1.rds"))
