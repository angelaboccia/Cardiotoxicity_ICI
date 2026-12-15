# =============================================================================
# R exports needed by ICI_FAERS_CV_analyses_Colab_v3.ipynb
# Run in the R session where the DiAna objects (Demo, Drug, Reac, Indi, Ther, Outc, ATC,
# final_pt, all_event, macro_event) already exist. Adjust `path` if needed.
# =============================================================================
library(data.table)
out <- file.path(path, "notebook_inputs"); dir.create(out, showWarnings = FALSE)

library(DiAna)
import("DEMO","25Q3")
import("DRUG","25Q3")
import("REAC","25Q3")
import("INDI","25Q3")
import("THER","25Q3")
import("OUTC","25Q3")
Demo <- Demo[RB_duplicates_only_susp == FALSE]
Drug <- Drug[primaryid %in% Demo$primaryid]
Reac <- Reac[primaryid %in% Demo$primaryid]
Indi <- Indi[primaryid %in% Demo$primaryid]
Ther <- Ther[primaryid %in% Demo$primaryid]
Outc <- Outc[primaryid %in% Demo$primaryid]
import_ATC()
import_MedDRA()
# 1) Pre-filtered tables: ONLY reports with >=1 ICI as PS/SS, but ALL drugs of those reports
ici <- c("atezolizumab","nivolumab","pembrolizumab","durvalumab","cemiplimab","avelumab",
         "dostarlimab","ipilimumab","tremelimumab","retifanlimab","relatlimab")
ids <- unique(Drug[tolower(substance) %in% ici & role_cod %in% c("PS","SS"), primaryid])
fwrite(Demo[primaryid %in% ids], file.path(out, "DEMO.csv"))
fwrite(Drug[primaryid %in% ids], file.path(out, "DRUG.csv"))   # drug-level: needs primaryid, drug_seq, role_cod, substance
fwrite(Reac[primaryid %in% ids], file.path(out, "REAC.csv"))
fwrite(Ther[primaryid %in% ids], file.path(out, "THER.csv"))
fwrite(Outc[primaryid %in% ids], file.path(out, "OUTC.csv"))
fwrite(Indi_[primaryid %in% ids], file.path(out, "INDI.csv"))   # Indi_ = your table with HLT-based group labels (CSV avoids Excel id problems)

# 2) Dictionaries and event lists
fwrite(ATC[, intersect(c("substance","Lvl2","Lvl3","Lvl4"), names(ATC)), with = FALSE], file.path(out, "ATC.csv"))
fwrite(data.table(pt = if (is.data.frame(final_pt)) final_pt[[1]] else final_pt), file.path(out, "final_pt.csv"))
fwrite(data.table(pt = if (is.data.frame(all_event)) all_event[[1]] else all_event), file.path(out, "all_event.csv"))
fwrite(as.data.table(macro_event)[, .(pt, group)], file.path(out, "macro_event.csv"))

# 3) whole-FAERS denominators for the primary ROR comparator (A) and comparator B.
#    Computed on the FULL deduplicated database (not on the ICI-filtered tables).
norm <- function(x) tolower(trimws(as.character(x)))
macro <- unique(as.data.table(macro_event)[, .(pt_n = norm(pt), group = trimws(as.character(group)))])
slug  <- function(x) gsub("^_|_$", "", gsub("[^a-z0-9]+", "_", tolower(x)))
fin   <- norm(if (is.data.frame(final_pt)) final_pt[[1]] else final_pt)
brd   <- unique(c(norm(if (is.data.frame(all_event)) all_event[[1]] else all_event), fin))
Re <- unique(Reac[, .(primaryid = as.character(primaryid), pt_n = norm(pt))])
cv <- merge(Re[pt_n %in% fin], macro, by = "pt_n", all.x = TRUE, allow.cartesian = TRUE)
cv[is.na(group), group := "Other cardiovascular events"]
bg <- rbindlist(c(
  list(data.table(outcome = "total_reports", n_reports = uniqueN(Demo$primaryid)),
       data.table(outcome = "cv_any",        n_reports = uniqueN(cv$primaryid)),
       data.table(outcome = "cv_any_broad",  n_reports = uniqueN(Re[pt_n %in% brd, primaryid]))),
  lapply(unique(c(macro$group, "Other cardiovascular events")), function(g)
    data.table(outcome = paste0("cv_", slug(g)), n_reports = uniqueN(cv[group == g, primaryid])))))
fwrite(bg, file.path(out, "faers_background_counts.csv"))
message("Exports written to: ", out)
