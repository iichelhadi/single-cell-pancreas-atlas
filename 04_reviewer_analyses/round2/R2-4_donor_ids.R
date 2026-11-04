################################################################################
# Shared helper for Reviewer 2, Comment 4 (4a-4e)
# File: R2-4_donor_ids.R
#
# make_metadata(obj): cell metadata with harmonized donor IDs
#   - GSE81608: donor_id from SRA run table
#   - GSE153855: BioSample from SRA run table
#   - GSE148073 / GSE150724 / GSE84133: technical runs merged to donor (BioSample)
#   - GSE98887 / GSE124742 (and other pooled studies): metadata-defined groups
#   - all other studies: existing donor/sample identifier (orig.ident)
#
# Inputs: revision_out/GSE81608.csv, revision_out/GSE153855.csv (SRA run tables)
################################################################################

ann81608 <- readr::read_csv("/data/scratch/gmsv2524/revision/R1-9__R2-15/revision_out/GSE81608.csv", show_col_types = FALSE) %>%
  dplyr::transmute(sample_name = as.character(Run),
                   annotated_donor = as.character(donor_id)) %>%
  dplyr::filter(!is.na(annotated_donor), annotated_donor != "") %>%
  dplyr::distinct()

ann153855 <- readr::read_csv("/data/scratch/gmsv2524/revision/R1-9__R2-15/revision_out/GSE153855.csv", show_col_types = FALSE) %>%
  dplyr::transmute(sample_name = as.character(Run),
                   annotated_biosample = as.character(BioSample)) %>%
  dplyr::filter(!is.na(annotated_biosample), annotated_biosample != "") %>%
  dplyr::distinct()


stopifnot(!anyDuplicated(ann81608$sample_name),
          !anyDuplicated(ann153855$sample_name))

# Technical runs -> donor (same mapping as Figure5H_SCENIC_consensus_analysis.R)
run_map <- tibble::tribble(
  ~orig.ident,   ~mapped_id,
  ## GSE148073
  "SRR11477627", "GSE148073::SAMN14534753",
  "SRR11477628", "GSE148073::SAMN14534753",
  "SRR11477629", "GSE148073::SAMN14534752",
  "SRR11477630", "GSE148073::SAMN14534751",
  "SRR11477631", "GSE148073::SAMN14534750",
  "SRR11477632", "GSE148073::SAMN14534749",
  "SRR11477633", "GSE148073::SAMN14534748",
  "SRR11477634", "GSE148073::SAMN14534748",
  "SRR11477635", "GSE148073::SAMN14534747",
  "SRR11477636", "GSE148073::SAMN14534747",
  "SRR11477637", "GSE148073::SAMN14534747",
  "SRR11477638", "GSE148073::SAMN14534746",
  "SRR11477639", "GSE148073::SAMN14534746",
  "SRR11477640", "GSE148073::SAMN14534745",
  "SRR11477641", "GSE148073::SAMN14534745",
  "SRR11477642", "GSE148073::SAMN14534744",
  "SRR11477643", "GSE148073::SAMN14534744",
  "SRR11477644", "GSE148073::SAMN14534744",
  "SRR11477645", "GSE148073::SAMN14534744",
  "SRR11477646", "GSE148073::SAMN14534744",
  "SRR11477647", "GSE148073::SAMN14534744",
  "SRR11477648", "GSE148073::SAMN14534743",
  "SRR11477649", "GSE148073::SAMN14534743",
  "SRR11477650", "GSE148073::SAMN14534743",
  "SRR11477651", "GSE148073::SAMN14534742",
  "SRR11477652", "GSE148073::SAMN14534742",
  "SRR11477653", "GSE148073::SAMN14534741",
  "SRR11477654", "GSE148073::SAMN14534741",
  "SRR11477655", "GSE148073::SAMN14534741",
  "SRR11477656", "GSE148073::SAMN14534741",
  "SRR11477657", "GSE148073::SAMN14534740",
  "SRR11477658", "GSE148073::SAMN14534740",
  ## GSE150724
  "SRR11804772", "GSE150724::SAMN11633049",
  "SRR11804773", "GSE150724::SAMN11633049",
  "SRR11804774", "GSE150724::SAMN11963659",
  "SRR11804775", "GSE150724::SAMN11963659",
  "SRR11804776", "GSE150724::SAMN12227196",
  "SRR11804777", "GSE150724::SAMN12227196",
  ## GSE84133
  "SRR3879601",  "GSE84133::SAMN05379702",
  "SRR3879602",  "GSE84133::SAMN05379702",
  "SRR3879603",  "GSE84133::SAMN05379702",
  "SRR3879604",  "GSE84133::SAMN05379703",
  "SRR3879605",  "GSE84133::SAMN05379703",
  "SRR3879606",  "GSE84133::SAMN05379703",
  "SRR3879607",  "GSE84133::SAMN05379704",
  "SRR3879608",  "GSE84133::SAMN05379704",
  "SRR3879609",  "GSE84133::SAMN05379704",
  "SRR3879610",  "GSE84133::SAMN05379704",
  "SRR3879611",  "GSE84133::SAMN05379705",
  "SRR3879612",  "GSE84133::SAMN05379705",
  "SRR3879613",  "GSE84133::SAMN05379705"
)

# HPAP donor metadata (PANC-DB Donor Summary): fills age / BMI / HbA1c missing in the objects
# (e.g. HPAP059, HPAP085, HPAP091 HbA1c; reviewer 2 comment 6)
hpap_ext <- readxl::read_excel("Donor_Summary_217.xlsx", sheet = "donor") %>%
  dplyr::transmute(orig.ident = gsub("-", "", donor_ID),
                   Age_ext   = as.numeric(age_years),
                   BMI_ext   = as.numeric(bmi),
                   Hba1c_ext = as.numeric(hba1c))

# Studies without donor identifiers: donors defined by metadata signature
fallback_studies <- c("GSE98887", "GSE124742", "EMTAB5061", "GSE86469", "GSE81547")

signature_value <- function(x) {
  x <- as.character(x)
  x[is.na(x) | x == ""] <- "NA"
  x
}

make_metadata <- function(obj) {
  
  md <- obj@meta.data %>%
    tibble::rownames_to_column("cell_id") %>%
    dplyr::mutate(
      orig.ident  = as.character(orig.ident),
      sample_name = as.character(sample_name),
      Study       = as.character(Study),
      Condition   = as.character(Condition),
      Age         = as.numeric(Age),
      BMI         = as.numeric(BMI),
      Hba1c       = as.numeric(Hba1c)
    ) %>%
    dplyr::left_join(hpap_ext, by = "orig.ident") %>%
    dplyr::mutate(
      Age   = dplyr::if_else(Study == "HPAP" & is.na(Age),   Age_ext,   Age),
      BMI   = dplyr::if_else(Study == "HPAP" & is.na(BMI),   BMI_ext,   BMI),
      Hba1c = dplyr::if_else(Study == "HPAP" & is.na(Hba1c), Hba1c_ext, Hba1c)
    ) %>%
    dplyr::left_join(ann81608, by = "sample_name") %>%
    dplyr::left_join(ann153855, by = "sample_name") %>%
    dplyr::left_join(run_map, by = "orig.ident") %>%
    dplyr::mutate(
      donor_signature = paste(
        signature_value(Age), signature_value(BMI), signature_value(Hba1c),
        signature_value(Gender), signature_value(Ethnicity), signature_value(Condition),
        sep = "|"
      ),
      donor_id = dplyr::case_when(
        !is.na(mapped_id)           ~ mapped_id,
        Study == "GSE81608"         ~ paste0(Study, "::", annotated_donor),
        Study == "GSE153855"        ~ paste0(Study, "::", annotated_biosample),
        Study %in% fallback_studies ~ paste0(Study, "::metadata::", donor_signature),
        TRUE                        ~ paste0(Study, "::", orig.ident)
      )
    )
  
  stopifnot(nrow(md) == ncol(obj),
            !anyDuplicated(md$cell_id),
            !any(is.na(md$donor_id)),
            !any(grepl("::NA$", md$donor_id)))
  
  md
}