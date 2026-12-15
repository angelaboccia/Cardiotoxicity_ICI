#demo
drug_selected <- ATC[Lvl4=="L01FF"|substance%in%c("ipilimumab","tremelimumab")]$substance
drug_selected <- union(drug_selected,"retifanlimab")
ICI <- union(drug_selected, "relatlimab")

pids_ICI <- unique(Drug[substance %in% ICI & role_cod %in% c("PS","SS")]$primaryid)
Demo_ <- Demo[primaryid %in% pids_ICI]
#indi
Indi_ <- copy(Indi)
Indi_ <- Indi_[primaryid %in% Drug_$primaryid]

polmone <- unique(MedDRA[hlt %in% c("upper respiratory tract neoplasms", "respiratory tract and pleural neoplasms malignant cell type unspecified nec",
                                    "respiratory tract and pleural neoplasms malignancy unspecified nec",
                                    "upper respiratory tract neoplasms", "mesotheliomas malignant and unspecified", "respiratory tract small cell carcinomas",
                                    "non-small cell neoplasms malignant of the respiratory tract cell type specified")]$pt)

melanoma <- unique(MedDRA[hlt %in% c("skin melanomas (excl ocular)","skin neoplasms malignant and unspecified (excl melanoma)")]$pt)

gastro_colon <- unique(MedDRA[hlt %in% c("oesophageal neoplasms malignant", "gastric neoplasms malignant",
                                         "colorectal neoplasms malignant")]$pt)

fegato <- unique(MedDRA[hlt %in% c("hepatic neoplasms malignant", "hepatobiliary neoplasms malignancy unspecified",
                                   "bile duct neoplasms malignant")]$pt)

rene <- unique(MedDRA[hlt == "renal neoplasms malignant"]$pt)

uro <- unique(MedDRA[hlt %in% c("bladder neoplasms malignant", "urinary tract neoplasms malignant nec")]$pt)

utero <- unique(MedDRA[hlt %in% c("uterine neoplasms malignant nec", "female reproductive neoplasms unspecified malignancy",
                                  "cervix neoplasms malignant", "ovarian neoplasms malignant (excl germ cell)",
                                  "endometrial neoplasms malignant" )]$pt)

mammella <- unique(MedDRA[hlt %in% c("breast and nipple neoplasms malignant", "breast neoplasms unspecified malignancy")]$pt)

testa_collo <- unique(MedDRA[hlt == "oropharyngeal, nasopharyngeal and tonsillar neoplasms malignant and unspecified"]$pt)

linfoma <- unique(MedDRA[hlgt == "lymphomas hodgkin's disease" & hlt == "diffuse large b-cell lymphoma"]$pt)

pancreas <- unique(MedDRA[hlt == "pancreatic neoplasms malignant (excl islet cell and carcinoid)"]$pt)

Indi_[indi_pt %in% polmone, indi_pt := "Lung (NSCLC and SCLC) and Pleural neoplasms"]
Indi_[indi_pt %in% melanoma, indi_pt := "Melanomas and Skin neoplasms"]
Indi_[indi_pt %in% gastro_colon, indi_pt:= "Gastric and Colorectal neoplasm"]
Indi_[indi_pt %in% fegato, indi_pt := "Hepatic neoplasms"]
Indi_[indi_pt %in% rene, indi_pt := "Renal neoplasms"]
Indi_[indi_pt %in% uro, indi_pt := "Bladder and urinary tract neoplasms"]
Indi_[indi_pt %in% utero, indi_pt:= "Uterin and cervix neoplasms"]
Indi_[indi_pt %in% mammella, indi_pt := "Breast and nipple neoplasms"]
Indi_[indi_pt %in% testa_collo, indi_pt := "Head and neck neoplasms"]
Indi_[indi_pt %in% linfoma, indi_pt := "Hodgkin's disease"]
Indi_[indi_pt %in% pancreas, indi_pt := "Pancreatic neoplasm"]

Indi_ <- distinct(Indi_)
write_xlsx(Indi_, paste0(path, "Indi.xlsx"))

#drug
ici_drugs <- Drug[
  tolower(substance) %in% ICI & role_cod %in% c("PS", "SS"),
  .(primaryid, substance = tolower(substance), role_cod)
]
ici_drugs <- unique(ici_drugs)

ici_ids <- unique(ici_drugs$primaryid)
if (!length(ici_ids)) stop("No eligible ICI reports found. Check substance names and role_cod.")
ici_by_report <- ici_drugs[, .(
  n_distinct_ici = uniqueN(substance),
  ici_agents = paste(sort(unique(substance)), collapse = ";")
), by = primaryid]

# All drug substances by report (used to identify partner agents).
drug_by_report <- Drug[, .(
  all_substances = list(unique(tolower(substance)))
), by = primaryid]

regimen_dt <- merge(ici_by_report, drug_by_report, by = "primaryid", all.x = TRUE)

# Identify exact combination pairs. A regimen is assigned only if the ICI
# agent and its partner are both present in the same report.
pair_match <- function(drugs, d1, d2) {
  all(c(d1, d2) %in% drugs)
}
regimen_dt[, regimen := NA_character_]

for (i in seq_len(nrow(regimen_pairs))) {
  d1 <- regimen_pairs$drug1[i]
  d2 <- regimen_pairs$drug2[i]
  rg <- regimen_pairs$regimen[i]
  hit <- vapply(regimen_dt$all_substances, pair_match, logical(1), d1, d2)
  # A report matching more than one predefined combination is flagged later.
  regimen_dt[hit & is.na(regimen), regimen := rg]
}

# Chemotherapy partners: antineoplastic cytotoxic classes L01A-L01D.
# L01X is intentionally not included automatically because it contains
# heterogeneous agents and can include targeted/immunological therapies.
chemo_substances <- unique(tolower(ATC[Lvl3 %in% c("L01A", "L01B", "L01C", "L01D")]$substance))
chemo_substances <- chemo_substances[!is.na(chemo_substances)]

regimen_dt[, has_chemo := vapply(all_substances,
                                 function(z) any(z %in% chemo_substances),
                                 logical(1))]
regimen_dt[, has_known_pair := !is.na(regimen)]

# ICI monotherapy means exactly one distinct suspect ICI and no other
# antineoplastic partner identified by the regimen rules.
regimen_dt[n_distinct_ici == 1 & !has_chemo & is.na(regimen),
           regimen := "ICI monotherapy"]

# ICI + chemotherapy is assigned only when there is a known cytotoxic partner
# and no already identified ICI+ICI / ICI+TKI pair.
regimen_dt[has_chemo & is.na(regimen), regimen := "ICI + CHEMO"]

# A report with >1 ICI but not a predefined pair is not forced into a group.
regimen_dt[is.na(regimen), regimen := "Other/mixed/unclassified"]

# Keep the explicit atezolizumab+bevacizumab combination distinct.
regimen_dt[vapply(all_substances, function(z)
  all(c("atezolizumab", "bevacizumab") %in% z), logical(1)),
  regimen := "Other/mixed/unclassified"]


