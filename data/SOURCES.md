# Data sources

All files are public. Raw downloads live in `data/raw/` (not committed); the Orphanet releases are cached by orphacodes in `data/cache/`.

| File | Source | URL | Format | Downloaded |
|---|---|---|---|---|
| `raw/ema-orphan-designations.xlsx` | European Medicines Agency, "Download medicine data", orphan designations report | https://www.ema.europa.eu/en/documents/report/medicines-output-orphan_designations-report_en.xlsx (linked from https://www.ema.europa.eu/en/medicines/download-medicine-data) | Excel; 8 header lines, then one row per designation: medicine name, active substance, date, intended use, EU designation number, status, URL. 3,310 designations (2,200 positive, 986 withdrawn, 88 expired, 36 negative) | 2026-11-11 (file stamped 11/11/2026 06:00) |
| `raw/fda-oopd.html` | US FDA, Orphan Drug Designations and Approvals database | POST to https://www.accessdata.fda.gov/scripts/opdlisting/oopd/OOPD_Results.cfm with all designations 01/01/1983 to 11/11/2026, `Output_Format=Excel` | HTML table served as `.xls`; 19 columns incl. generic name, date designated, orphan designation, designation status, approval status. 8,286 designations | 2026-11-11 |
| `cache/2019-en` to `cache/2026-en` | Orphanet nomenclature pack via RD-CODE (GitHub, pinned commit) and Orphadata `en_product9_prev.xml` | `orphafetch()`; commit and URLs in each `manifest.rds` and `db$meta` | XML | 2026-11-07 (packs), 2026-11-11 (2026 classifications, prevalence) |

The titles of the ten ICD-10 codes in Figure 4B are typed into `R/03-icd.R` from WHO ICD-10 (2019 version, https://icd.who.int/browse10/2019/en); the alignments themselves come from the Orphanet pack.

The European Standard Population 2013 (Eurostat, Revision of the European Standard Population, 2013 edition) is typed into the use case 4 script as a 19-group table of weights.

Orphadata `en_product1.xml` (other cross-references) could not be downloaded on 2026-11-11 (slow server); the paper only uses the ICD-10 and ICD-11 alignments from the nomenclature pack.
