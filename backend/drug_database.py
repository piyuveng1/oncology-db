"""
OncoDB - Drug Database
Curated database of oncology drugs with their targets and resistance profiles
"""

from backend.models import Drug, DrugClass
from datetime import datetime

# =============================================================================
# EGFR INHIBITORS
# =============================================================================

EGFR_DRUGS = {
    "gefitinib": Drug(
        id="gefitinib",
        name="Gefitinib",
        generic_name="gefitinib",
        brand_names=["Iressa"],
        drug_class=DrugClass.EGFR_INHIBITOR,
        targets=["EGFR"],
        fda_approved=True,
        approved_indications=["NSCLC with EGFR exon 19 deletions or L858R"],
        mechanism="1st generation reversible EGFR TKI that blocks ATP binding",
        resistance_mutations=["T790M", "C797S", "exon20ins"]
    ),

    "erlotinib": Drug(
        id="erlotinib",
        name="Erlotinib",
        generic_name="erlotinib",
        brand_names=["Tarceva"],
        drug_class=DrugClass.EGFR_INHIBITOR,
        targets=["EGFR"],
        fda_approved=True,
        approved_indications=["NSCLC with EGFR mutations", "Pancreatic cancer"],
        mechanism="1st generation reversible EGFR TKI",
        resistance_mutations=["T790M", "C797S", "exon20ins"]
    ),

    "afatinib": Drug(
        id="afatinib",
        name="Afatinib",
        generic_name="afatinib",
        brand_names=["Gilotrif"],
        drug_class=DrugClass.EGFR_INHIBITOR,
        targets=["EGFR", "HER2", "HER4"],
        fda_approved=True,
        approved_indications=["NSCLC with EGFR mutations", "Squamous NSCLC"],
        mechanism="2nd generation irreversible pan-HER TKI",
        resistance_mutations=["T790M", "C797S"]
    ),

    "osimertinib": Drug(
        id="osimertinib",
        name="Osimertinib",
        generic_name="osimertinib",
        brand_names=["Tagrisso"],
        drug_class=DrugClass.EGFR_INHIBITOR,
        targets=["EGFR", "EGFR T790M"],
        fda_approved=True,
        approved_indications=["NSCLC with EGFR mutations (1st line)", "T790M+ NSCLC"],
        mechanism="3rd generation irreversible EGFR TKI, mutant-selective, spares wild-type",
        resistance_mutations=["C797S", "MET amplification", "HER2 amplification"]
    ),

    "dacomitinib": Drug(
        id="dacomitinib",
        name="Dacomitinib",
        generic_name="dacomitinib",
        brand_names=["Vizimpro"],
        drug_class=DrugClass.EGFR_INHIBITOR,
        targets=["EGFR", "HER2", "HER4"],
        fda_approved=True,
        approved_indications=["NSCLC with EGFR exon 19 deletions or L858R"],
        mechanism="2nd generation irreversible pan-HER TKI",
        resistance_mutations=["T790M", "C797S"]
    ),

    "amivantamab": Drug(
        id="amivantamab",
        name="Amivantamab",
        generic_name="amivantamab-vmjw",
        brand_names=["Rybrevant"],
        drug_class=DrugClass.EGFR_INHIBITOR,
        targets=["EGFR", "MET"],
        fda_approved=True,
        approved_indications=["NSCLC with EGFR exon 20 insertions"],
        mechanism="Bispecific antibody targeting EGFR and MET with immune effector function",
        resistance_mutations=[]
    ),

    "mobocertinib": Drug(
        id="mobocertinib",
        name="Mobocertinib",
        generic_name="mobocertinib",
        brand_names=["Exkivity"],
        drug_class=DrugClass.EGFR_INHIBITOR,
        targets=["EGFR exon20ins"],
        fda_approved=True,
        approved_indications=["NSCLC with EGFR exon 20 insertions"],
        mechanism="Small molecule designed for EGFR exon 20 insertions",
        resistance_mutations=["C797S"]
    ),
}

# =============================================================================
# ALK INHIBITORS
# =============================================================================

ALK_DRUGS = {
    "crizotinib": Drug(
        id="crizotinib",
        name="Crizotinib",
        generic_name="crizotinib",
        brand_names=["Xalkori"],
        drug_class=DrugClass.ALK_INHIBITOR,
        targets=["ALK", "ROS1", "MET"],
        fda_approved=True,
        approved_indications=["ALK+ NSCLC", "ROS1+ NSCLC", "MET-altered NSCLC"],
        mechanism="1st generation ALK/ROS1/MET TKI",
        resistance_mutations=["L1196M", "G1202R", "I1171T", "F1174L"]
    ),

    "ceritinib": Drug(
        id="ceritinib",
        name="Ceritinib",
        generic_name="ceritinib",
        brand_names=["Zykadia"],
        drug_class=DrugClass.ALK_INHIBITOR,
        targets=["ALK"],
        fda_approved=True,
        approved_indications=["ALK+ NSCLC"],
        mechanism="2nd generation ALK TKI with activity against some crizotinib-resistant mutations",
        resistance_mutations=["G1202R", "F1174C"]
    ),

    "alectinib": Drug(
        id="alectinib",
        name="Alectinib",
        generic_name="alectinib",
        brand_names=["Alecensa"],
        drug_class=DrugClass.ALK_INHIBITOR,
        targets=["ALK"],
        fda_approved=True,
        approved_indications=["ALK+ NSCLC"],
        mechanism="2nd generation ALK TKI with CNS penetration",
        resistance_mutations=["G1202R", "I1171T", "V1180L"]
    ),

    "brigatinib": Drug(
        id="brigatinib",
        name="Brigatinib",
        generic_name="brigatinib",
        brand_names=["Alunbrig"],
        drug_class=DrugClass.ALK_INHIBITOR,
        targets=["ALK", "EGFR"],
        fda_approved=True,
        approved_indications=["ALK+ NSCLC"],
        mechanism="2nd generation ALK TKI with broad activity",
        resistance_mutations=["G1202R"]
    ),

    "lorlatinib": Drug(
        id="lorlatinib",
        name="Lorlatinib",
        generic_name="lorlatinib",
        brand_names=["Lorbrena"],
        drug_class=DrugClass.ALK_INHIBITOR,
        targets=["ALK", "ROS1"],
        fda_approved=True,
        approved_indications=["ALK+ NSCLC"],
        mechanism="3rd generation ALK TKI designed to overcome G1202R",
        resistance_mutations=["Compound mutations", "L1198F"]
    ),
}

# =============================================================================
# BRAF/MEK INHIBITORS
# =============================================================================

BRAF_MEK_DRUGS = {
    "vemurafenib": Drug(
        id="vemurafenib",
        name="Vemurafenib",
        generic_name="vemurafenib",
        brand_names=["Zelboraf"],
        drug_class=DrugClass.BRAF_INHIBITOR,
        targets=["BRAF V600E"],
        fda_approved=True,
        approved_indications=["BRAF V600E+ melanoma"],
        mechanism="Selective BRAF V600E inhibitor",
        resistance_mutations=["BRAF amplification", "BRAF splice variants", "MEK mutations", "NRAS mutations"]
    ),

    "dabrafenib": Drug(
        id="dabrafenib",
        name="Dabrafenib",
        generic_name="dabrafenib",
        brand_names=["Tafinlar"],
        drug_class=DrugClass.BRAF_INHIBITOR,
        targets=["BRAF V600E/K"],
        fda_approved=True,
        approved_indications=["BRAF V600E/K+ melanoma", "BRAF V600E+ NSCLC", "BRAF V600E+ ATC"],
        mechanism="Selective BRAF inhibitor, typically used with trametinib",
        resistance_mutations=["BRAF splice variants", "MEK mutations"]
    ),

    "encorafenib": Drug(
        id="encorafenib",
        name="Encorafenib",
        generic_name="encorafenib",
        brand_names=["Braftovi"],
        drug_class=DrugClass.BRAF_INHIBITOR,
        targets=["BRAF V600E/K"],
        fda_approved=True,
        approved_indications=["BRAF V600E+ melanoma", "BRAF V600E+ CRC"],
        mechanism="BRAF inhibitor with longer half-life",
        resistance_mutations=["BRAF amplification", "MEK mutations"]
    ),

    "trametinib": Drug(
        id="trametinib",
        name="Trametinib",
        generic_name="trametinib",
        brand_names=["Mekinist"],
        drug_class=DrugClass.MEK_INHIBITOR,
        targets=["MEK1", "MEK2"],
        fda_approved=True,
        approved_indications=["BRAF V600E/K+ melanoma (with dabrafenib)", "BRAF V600E+ NSCLC"],
        mechanism="MEK inhibitor, used in combination with BRAF inhibitors",
        resistance_mutations=["MEK1 C121S", "MEK2 mutations"]
    ),

    "cobimetinib": Drug(
        id="cobimetinib",
        name="Cobimetinib",
        generic_name="cobimetinib",
        brand_names=["Cotellic"],
        drug_class=DrugClass.MEK_INHIBITOR,
        targets=["MEK1", "MEK2"],
        fda_approved=True,
        approved_indications=["BRAF V600E/K+ melanoma (with vemurafenib)"],
        mechanism="MEK inhibitor",
        resistance_mutations=["MEK1/2 mutations"]
    ),

    "binimetinib": Drug(
        id="binimetinib",
        name="Binimetinib",
        generic_name="binimetinib",
        brand_names=["Mektovi"],
        drug_class=DrugClass.MEK_INHIBITOR,
        targets=["MEK1", "MEK2"],
        fda_approved=True,
        approved_indications=["BRAF V600E/K+ melanoma (with encorafenib)"],
        mechanism="MEK inhibitor",
        resistance_mutations=["MEK1/2 mutations"]
    ),
}

# =============================================================================
# KRAS INHIBITORS
# =============================================================================

KRAS_DRUGS = {
    "sotorasib": Drug(
        id="sotorasib",
        name="Sotorasib",
        generic_name="sotorasib",
        brand_names=["Lumakras"],
        drug_class=DrugClass.KRAS_INHIBITOR,
        targets=["KRAS G12C"],
        fda_approved=True,
        approved_indications=["KRAS G12C+ NSCLC"],
        mechanism="Covalent inhibitor specific for KRAS G12C",
        resistance_mutations=["KRAS Y96C", "KRAS R68S", "Secondary KRAS mutations", "MET amplification"]
    ),

    "adagrasib": Drug(
        id="adagrasib",
        name="Adagrasib",
        generic_name="adagrasib",
        brand_names=["Krazati"],
        drug_class=DrugClass.KRAS_INHIBITOR,
        targets=["KRAS G12C"],
        fda_approved=True,
        approved_indications=["KRAS G12C+ NSCLC"],
        mechanism="Covalent inhibitor specific for KRAS G12C with CNS penetration",
        resistance_mutations=["KRAS Y96C", "KRAS R68S", "Secondary mutations"]
    ),
}

# =============================================================================
# HER2 INHIBITORS
# =============================================================================

HER2_DRUGS = {
    "trastuzumab": Drug(
        id="trastuzumab",
        name="Trastuzumab",
        generic_name="trastuzumab",
        brand_names=["Herceptin"],
        drug_class=DrugClass.HER2_INHIBITOR,
        targets=["HER2"],
        fda_approved=True,
        approved_indications=["HER2+ breast cancer", "HER2+ gastric cancer"],
        mechanism="Monoclonal antibody targeting HER2 extracellular domain",
        resistance_mutations=["HER2 mutations", "PI3K pathway activation"]
    ),

    "pertuzumab": Drug(
        id="pertuzumab",
        name="Pertuzumab",
        generic_name="pertuzumab",
        brand_names=["Perjeta"],
        drug_class=DrugClass.HER2_INHIBITOR,
        targets=["HER2"],
        fda_approved=True,
        approved_indications=["HER2+ breast cancer (with trastuzumab)"],
        mechanism="Monoclonal antibody blocking HER2 dimerization",
        resistance_mutations=["HER2 mutations"]
    ),

    "trastuzumab_deruxtecan": Drug(
        id="trastuzumab_deruxtecan",
        name="Trastuzumab Deruxtecan",
        generic_name="fam-trastuzumab deruxtecan-nxki",
        brand_names=["Enhertu"],
        drug_class=DrugClass.HER2_INHIBITOR,
        targets=["HER2"],
        fda_approved=True,
        approved_indications=["HER2+ breast cancer", "HER2-low breast cancer", "HER2+ gastric cancer", "HER2-mutant NSCLC"],
        mechanism="Antibody-drug conjugate with topoisomerase I inhibitor payload",
        resistance_mutations=["SLX4 mutations", "Drug efflux pumps"]
    ),

    "trastuzumab_emtansine": Drug(
        id="trastuzumab_emtansine",
        name="Trastuzumab Emtansine",
        generic_name="ado-trastuzumab emtansine",
        brand_names=["Kadcyla"],
        drug_class=DrugClass.HER2_INHIBITOR,
        targets=["HER2"],
        fda_approved=True,
        approved_indications=["HER2+ breast cancer"],
        mechanism="Antibody-drug conjugate with microtubule inhibitor payload",
        resistance_mutations=["Drug efflux pumps", "HER2 downregulation"]
    ),

    "lapatinib": Drug(
        id="lapatinib",
        name="Lapatinib",
        generic_name="lapatinib",
        brand_names=["Tykerb"],
        drug_class=DrugClass.HER2_INHIBITOR,
        targets=["HER2", "EGFR"],
        fda_approved=True,
        approved_indications=["HER2+ breast cancer"],
        mechanism="Small molecule dual EGFR/HER2 TKI",
        resistance_mutations=["HER2 mutations", "PTEN loss"]
    ),

    "tucatinib": Drug(
        id="tucatinib",
        name="Tucatinib",
        generic_name="tucatinib",
        brand_names=["Tukysa"],
        drug_class=DrugClass.HER2_INHIBITOR,
        targets=["HER2"],
        fda_approved=True,
        approved_indications=["HER2+ breast cancer with brain metastases"],
        mechanism="Highly selective HER2 TKI with CNS penetration",
        resistance_mutations=["HER2 mutations"]
    ),

    "neratinib": Drug(
        id="neratinib",
        name="Neratinib",
        generic_name="neratinib",
        brand_names=["Nerlynx"],
        drug_class=DrugClass.HER2_INHIBITOR,
        targets=["HER2", "EGFR", "HER4"],
        fda_approved=True,
        approved_indications=["HER2+ breast cancer (extended adjuvant)"],
        mechanism="Irreversible pan-HER TKI",
        resistance_mutations=["T798I"]
    ),
}

# =============================================================================
# BCR-ABL INHIBITORS
# =============================================================================

BCR_ABL_DRUGS = {
    "imatinib": Drug(
        id="imatinib",
        name="Imatinib",
        generic_name="imatinib",
        brand_names=["Gleevec"],
        drug_class=DrugClass.BCR_ABL_INHIBITOR,
        targets=["BCR-ABL", "KIT", "PDGFR"],
        fda_approved=True,
        approved_indications=["CML", "Ph+ ALL", "GIST", "MDS/MPN"],
        mechanism="1st generation BCR-ABL TKI",
        resistance_mutations=["T315I", "E255K/V", "Y253H", "F359V"]
    ),

    "dasatinib": Drug(
        id="dasatinib",
        name="Dasatinib",
        generic_name="dasatinib",
        brand_names=["Sprycel"],
        drug_class=DrugClass.BCR_ABL_INHIBITOR,
        targets=["BCR-ABL", "SRC family"],
        fda_approved=True,
        approved_indications=["CML", "Ph+ ALL"],
        mechanism="2nd generation BCR-ABL/SRC inhibitor with broader activity",
        resistance_mutations=["T315I", "F317L", "V299L"]
    ),

    "nilotinib": Drug(
        id="nilotinib",
        name="Nilotinib",
        generic_name="nilotinib",
        brand_names=["Tasigna"],
        drug_class=DrugClass.BCR_ABL_INHIBITOR,
        targets=["BCR-ABL"],
        fda_approved=True,
        approved_indications=["CML"],
        mechanism="2nd generation BCR-ABL TKI with higher affinity than imatinib",
        resistance_mutations=["T315I", "E255K/V", "Y253H", "F359V"]
    ),

    "bosutinib": Drug(
        id="bosutinib",
        name="Bosutinib",
        generic_name="bosutinib",
        brand_names=["Bosulif"],
        drug_class=DrugClass.BCR_ABL_INHIBITOR,
        targets=["BCR-ABL", "SRC family"],
        fda_approved=True,
        approved_indications=["CML"],
        mechanism="2nd generation BCR-ABL/SRC inhibitor",
        resistance_mutations=["T315I", "V299L"]
    ),

    "ponatinib": Drug(
        id="ponatinib",
        name="Ponatinib",
        generic_name="ponatinib",
        brand_names=["Iclusig"],
        drug_class=DrugClass.BCR_ABL_INHIBITOR,
        targets=["BCR-ABL", "T315I mutant"],
        fda_approved=True,
        approved_indications=["CML or Ph+ ALL with T315I", "CML resistant to other TKIs"],
        mechanism="3rd generation TKI designed to overcome T315I",
        resistance_mutations=["Compound mutations"]
    ),

    "asciminib": Drug(
        id="asciminib",
        name="Asciminib",
        generic_name="asciminib",
        brand_names=["Scemblix"],
        drug_class=DrugClass.BCR_ABL_INHIBITOR,
        targets=["BCR-ABL myristoyl pocket"],
        fda_approved=True,
        approved_indications=["CML after 2+ prior TKIs", "CML with T315I"],
        mechanism="STAMP inhibitor binding to myristoyl pocket (allosteric)",
        resistance_mutations=["A337V", "P465S"]
    ),
}

# =============================================================================
# PARP INHIBITORS
# =============================================================================

PARP_DRUGS = {
    "olaparib": Drug(
        id="olaparib",
        name="Olaparib",
        generic_name="olaparib",
        brand_names=["Lynparza"],
        drug_class=DrugClass.PARP_INHIBITOR,
        targets=["PARP1", "PARP2"],
        fda_approved=True,
        approved_indications=["BRCA+ ovarian cancer", "BRCA+ breast cancer", "BRCA+ pancreatic cancer", "HRR+ prostate cancer"],
        mechanism="PARP inhibitor exploiting synthetic lethality in HRD tumors",
        resistance_mutations=["BRCA reversion", "53BP1 loss", "REV7 loss"]
    ),

    "rucaparib": Drug(
        id="rucaparib",
        name="Rucaparib",
        generic_name="rucaparib",
        brand_names=["Rubraca"],
        drug_class=DrugClass.PARP_INHIBITOR,
        targets=["PARP1", "PARP2", "PARP3"],
        fda_approved=True,
        approved_indications=["BRCA+ ovarian cancer", "BRCA+ prostate cancer"],
        mechanism="PARP inhibitor",
        resistance_mutations=["BRCA reversion", "Drug efflux"]
    ),

    "niraparib": Drug(
        id="niraparib",
        name="Niraparib",
        generic_name="niraparib",
        brand_names=["Zejula"],
        drug_class=DrugClass.PARP_INHIBITOR,
        targets=["PARP1", "PARP2"],
        fda_approved=True,
        approved_indications=["Ovarian cancer maintenance", "HRD+ ovarian cancer"],
        mechanism="PARP inhibitor with activity independent of BRCA status",
        resistance_mutations=["BRCA reversion"]
    ),

    "talazoparib": Drug(
        id="talazoparib",
        name="Talazoparib",
        generic_name="talazoparib",
        brand_names=["Talzenna"],
        drug_class=DrugClass.PARP_INHIBITOR,
        targets=["PARP1", "PARP2"],
        fda_approved=True,
        approved_indications=["BRCA+ breast cancer"],
        mechanism="PARP inhibitor with high PARP trapping activity",
        resistance_mutations=["BRCA reversion", "Drug efflux"]
    ),
}

# =============================================================================
# PI3K INHIBITORS
# =============================================================================

PI3K_DRUGS = {
    "alpelisib": Drug(
        id="alpelisib",
        name="Alpelisib",
        generic_name="alpelisib",
        brand_names=["Piqray"],
        drug_class=DrugClass.PI3K_INHIBITOR,
        targets=["PI3K alpha"],
        fda_approved=True,
        approved_indications=["PIK3CA-mutant HR+/HER2- breast cancer"],
        mechanism="Alpha-selective PI3K inhibitor",
        resistance_mutations=["PTEN loss", "AKT mutations"]
    ),
}

# =============================================================================
# RET INHIBITORS
# =============================================================================

RET_DRUGS = {
    "selpercatinib": Drug(
        id="selpercatinib",
        name="Selpercatinib",
        generic_name="selpercatinib",
        brand_names=["Retevmo"],
        drug_class=DrugClass.TKI,
        targets=["RET"],
        fda_approved=True,
        approved_indications=["RET fusion+ NSCLC", "RET fusion+ thyroid", "RET-mutant MTC"],
        mechanism="Highly selective RET inhibitor",
        resistance_mutations=["G810R/S/C", "Y806C/N"]
    ),

    "pralsetinib": Drug(
        id="pralsetinib",
        name="Pralsetinib",
        generic_name="pralsetinib",
        brand_names=["Gavreto"],
        drug_class=DrugClass.TKI,
        targets=["RET"],
        fda_approved=True,
        approved_indications=["RET fusion+ NSCLC", "RET-mutant MTC"],
        mechanism="Selective RET inhibitor",
        resistance_mutations=["G810R/S/C"]
    ),
}

# =============================================================================
# MET INHIBITORS
# =============================================================================

MET_DRUGS = {
    "capmatinib": Drug(
        id="capmatinib",
        name="Capmatinib",
        generic_name="capmatinib",
        brand_names=["Tabrecta"],
        drug_class=DrugClass.TKI,
        targets=["MET"],
        fda_approved=True,
        approved_indications=["MET exon 14 skipping NSCLC"],
        mechanism="Highly selective type Ib MET inhibitor",
        resistance_mutations=["D1228N/H", "Y1230C/H"]
    ),

    "tepotinib": Drug(
        id="tepotinib",
        name="Tepotinib",
        generic_name="tepotinib",
        brand_names=["Tepmetko"],
        drug_class=DrugClass.TKI,
        targets=["MET"],
        fda_approved=True,
        approved_indications=["MET exon 14 skipping NSCLC"],
        mechanism="Highly selective type Ib MET inhibitor",
        resistance_mutations=["D1228N/H", "Y1230C/H"]
    ),
}

# =============================================================================
# TRK INHIBITORS
# =============================================================================

TRK_DRUGS = {
    "larotrectinib": Drug(
        id="larotrectinib",
        name="Larotrectinib",
        generic_name="larotrectinib",
        brand_names=["Vitrakvi"],
        drug_class=DrugClass.TKI,
        targets=["TRKA", "TRKB", "TRKC"],
        fda_approved=True,
        approved_indications=["NTRK fusion+ solid tumors (tumor agnostic)"],
        mechanism="Highly selective TRK inhibitor",
        resistance_mutations=["G595R", "G667C", "F589L"]
    ),

    "entrectinib": Drug(
        id="entrectinib",
        name="Entrectinib",
        generic_name="entrectinib",
        brand_names=["Rozlytrek"],
        drug_class=DrugClass.TKI,
        targets=["TRKA", "TRKB", "TRKC", "ROS1", "ALK"],
        fda_approved=True,
        approved_indications=["NTRK fusion+ solid tumors", "ROS1+ NSCLC"],
        mechanism="Multi-kinase inhibitor with CNS penetration",
        resistance_mutations=["G595R", "G667C"]
    ),

    "repotrectinib": Drug(
        id="repotrectinib",
        name="Repotrectinib",
        generic_name="repotrectinib",
        brand_names=["Augtyro"],
        drug_class=DrugClass.TKI,
        targets=["TRKA", "TRKB", "TRKC", "ROS1", "ALK"],
        fda_approved=True,
        approved_indications=["ROS1+ NSCLC"],
        mechanism="Next-gen TRK/ROS1/ALK inhibitor designed for resistance mutations",
        resistance_mutations=[]
    ),
}

# =============================================================================
# IMMUNOTHERAPY (CHECKPOINT INHIBITORS)
# =============================================================================

IMMUNOTHERAPY_DRUGS = {
    "pembrolizumab": Drug(
        id="pembrolizumab",
        name="Pembrolizumab",
        generic_name="pembrolizumab",
        brand_names=["Keytruda"],
        drug_class=DrugClass.PD1_PDL1_INHIBITOR,
        targets=["PD-1"],
        fda_approved=True,
        approved_indications=["Multiple solid tumors", "MSI-H/dMMR tumors (tumor agnostic)", "TMB-H tumors"],
        mechanism="Anti-PD-1 monoclonal antibody",
        resistance_mutations=["JAK1/2 mutations", "B2M loss", "STK11/LKB1 loss"]
    ),

    "nivolumab": Drug(
        id="nivolumab",
        name="Nivolumab",
        generic_name="nivolumab",
        brand_names=["Opdivo"],
        drug_class=DrugClass.PD1_PDL1_INHIBITOR,
        targets=["PD-1"],
        fda_approved=True,
        approved_indications=["Multiple solid tumors", "Hematologic malignancies"],
        mechanism="Anti-PD-1 monoclonal antibody",
        resistance_mutations=["JAK1/2 mutations", "B2M loss"]
    ),

    "atezolizumab": Drug(
        id="atezolizumab",
        name="Atezolizumab",
        generic_name="atezolizumab",
        brand_names=["Tecentriq"],
        drug_class=DrugClass.PD1_PDL1_INHIBITOR,
        targets=["PD-L1"],
        fda_approved=True,
        approved_indications=["NSCLC", "SCLC", "Urothelial carcinoma", "HCC", "Melanoma"],
        mechanism="Anti-PD-L1 monoclonal antibody",
        resistance_mutations=["JAK1/2 mutations", "B2M loss"]
    ),

    "durvalumab": Drug(
        id="durvalumab",
        name="Durvalumab",
        generic_name="durvalumab",
        brand_names=["Imfinzi"],
        drug_class=DrugClass.PD1_PDL1_INHIBITOR,
        targets=["PD-L1"],
        fda_approved=True,
        approved_indications=["NSCLC", "SCLC", "Biliary tract cancer", "HCC"],
        mechanism="Anti-PD-L1 monoclonal antibody",
        resistance_mutations=["JAK1/2 mutations"]
    ),

    "ipilimumab": Drug(
        id="ipilimumab",
        name="Ipilimumab",
        generic_name="ipilimumab",
        brand_names=["Yervoy"],
        drug_class=DrugClass.CTLA4_INHIBITOR,
        targets=["CTLA-4"],
        fda_approved=True,
        approved_indications=["Melanoma", "RCC", "MSI-H CRC", "HCC", "NSCLC", "Mesothelioma"],
        mechanism="Anti-CTLA-4 monoclonal antibody",
        resistance_mutations=[]
    ),
}

# =============================================================================
# CDK4/6 INHIBITORS
# =============================================================================

CDK_DRUGS = {
    "palbociclib": Drug(
        id="palbociclib",
        name="Palbociclib",
        generic_name="palbociclib",
        brand_names=["Ibrance"],
        drug_class=DrugClass.CDK_INHIBITOR,
        targets=["CDK4", "CDK6"],
        fda_approved=True,
        approved_indications=["HR+/HER2- breast cancer"],
        mechanism="CDK4/6 inhibitor causing G1 arrest",
        resistance_mutations=["RB1 loss", "CDK6 amplification", "CCNE1 amplification"]
    ),

    "ribociclib": Drug(
        id="ribociclib",
        name="Ribociclib",
        generic_name="ribociclib",
        brand_names=["Kisqali"],
        drug_class=DrugClass.CDK_INHIBITOR,
        targets=["CDK4", "CDK6"],
        fda_approved=True,
        approved_indications=["HR+/HER2- breast cancer"],
        mechanism="CDK4/6 inhibitor",
        resistance_mutations=["RB1 loss", "CDK6 amplification"]
    ),

    "abemaciclib": Drug(
        id="abemaciclib",
        name="Abemaciclib",
        generic_name="abemaciclib",
        brand_names=["Verzenio"],
        drug_class=DrugClass.CDK_INHIBITOR,
        targets=["CDK4", "CDK6"],
        fda_approved=True,
        approved_indications=["HR+/HER2- breast cancer"],
        mechanism="CDK4/6 inhibitor with more CDK4 selectivity",
        resistance_mutations=["RB1 loss", "CCNE1 amplification"]
    ),
}

# =============================================================================
# COMBINED DRUG DATABASE
# =============================================================================

ALL_DRUGS = {
    **EGFR_DRUGS,
    **ALK_DRUGS,
    **BRAF_MEK_DRUGS,
    **KRAS_DRUGS,
    **HER2_DRUGS,
    **BCR_ABL_DRUGS,
    **PARP_DRUGS,
    **PI3K_DRUGS,
    **RET_DRUGS,
    **MET_DRUGS,
    **TRK_DRUGS,
    **IMMUNOTHERAPY_DRUGS,
    **CDK_DRUGS,
}


def get_drug(drug_id: str) -> Drug:
    """Retrieve a drug by ID"""
    return ALL_DRUGS.get(drug_id.lower())


def get_drugs_by_class(drug_class: DrugClass) -> list:
    """Get all drugs of a specific class"""
    return [drug for drug in ALL_DRUGS.values() if drug.drug_class == drug_class]


def get_drugs_for_target(target: str) -> list:
    """Get all drugs targeting a specific gene"""
    target_upper = target.upper()
    return [drug for drug in ALL_DRUGS.values() if target_upper in [t.upper() for t in drug.targets]]


def search_drugs(query: str) -> list:
    """Search drugs by name, class, or target"""
    results = []
    query_lower = query.lower()
    for drug in ALL_DRUGS.values():
        if (query_lower in drug.name.lower() or
            query_lower in drug.generic_name.lower() or
            any(query_lower in brand.lower() for brand in drug.brand_names) or
            any(query_lower in target.lower() for target in drug.targets)):
            results.append(drug)
    return results
