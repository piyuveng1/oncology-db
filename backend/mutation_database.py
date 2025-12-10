"""
OncoDB - Curated Mutation Database
Contains resistance mutations and their drug penalty scores
"""

from backend.models import (
    Mutation, MutationType, CancerType, EvidenceLevel,
    Drug, DrugClass
)

# =============================================================================
# EGFR MUTATIONS (Non-Small Cell Lung Cancer)
# =============================================================================

EGFR_MUTATIONS = {
    # Sensitizing mutations (respond well to EGFR TKIs)
    "L858R": Mutation(
        id="EGFR_L858R",
        gene="EGFR",
        protein_change="L858R",
        cdna_change="c.2573T>G",
        mutation_type=MutationType.SNV,
        position=858,
        reference_aa="L",
        variant_aa="R",
        resistance_scores={
            "gefitinib": -30,      # Sensitizing (negative = better response)
            "erlotinib": -30,
            "afatinib": -30,
            "osimertinib": -30,
            "dacomitinib": -30,
        },
        cancer_types=[CancerType.NSCLC],
        frequency=0.40,  # ~40% of EGFR+ NSCLC
        clinical_significance="Sensitizing mutation - responds to EGFR TKIs",
        evidence_level=EvidenceLevel.LEVEL_1A,
        pmids=["15118073", "16014882"],
        comments="Most common EGFR sensitizing mutation. Excellent response to all generations of EGFR TKIs. Median PFS ~10-14 months with 1st/2nd gen TKIs, ~18 months with osimertinib."
    ),

    "exon19del": Mutation(
        id="EGFR_exon19del",
        gene="EGFR",
        protein_change="E746_A750del",
        cdna_change="c.2235_2249del",
        mutation_type=MutationType.DELETION,
        position=746,
        reference_aa="ELREA",
        variant_aa="-",
        resistance_scores={
            "gefitinib": -35,
            "erlotinib": -35,
            "afatinib": -35,
            "osimertinib": -35,
            "dacomitinib": -35,
        },
        cancer_types=[CancerType.NSCLC],
        frequency=0.45,
        clinical_significance="Sensitizing mutation - best response to EGFR TKIs",
        evidence_level=EvidenceLevel.LEVEL_1A,
        pmids=["15118073", "28841975"],
        comments="Exon 19 deletions show slightly better outcomes than L858R. Associated with longer PFS and OS on EGFR TKIs."
    ),

    # Resistance mutations
    "T790M": Mutation(
        id="EGFR_T790M",
        gene="EGFR",
        protein_change="T790M",
        cdna_change="c.2369C>T",
        mutation_type=MutationType.SNV,
        position=790,
        reference_aa="T",
        variant_aa="M",
        resistance_scores={
            "gefitinib": 60,       # High resistance
            "erlotinib": 60,
            "afatinib": 45,
            "osimertinib": -20,    # Osimertinib specifically targets T790M
            "dacomitinib": 55,
        },
        cancer_types=[CancerType.NSCLC],
        frequency=0.50,  # ~50% of resistance cases
        clinical_significance="Primary resistance mechanism to 1st/2nd gen EGFR TKIs",
        evidence_level=EvidenceLevel.LEVEL_R1,
        pmids=["15753372", "28841975"],
        comments="Gatekeeper mutation causing resistance to 1st/2nd gen TKIs. Osimertinib specifically designed to overcome T790M. ~50% of acquired resistance cases."
    ),

    "C797S": Mutation(
        id="EGFR_C797S",
        gene="EGFR",
        protein_change="C797S",
        cdna_change="c.2389T>A",
        mutation_type=MutationType.SNV,
        position=797,
        reference_aa="C",
        variant_aa="S",
        resistance_scores={
            "gefitinib": 30,
            "erlotinib": 30,
            "afatinib": 45,
            "osimertinib": 70,     # High resistance to osimertinib
            "dacomitinib": 40,
        },
        cancer_types=[CancerType.NSCLC],
        frequency=0.20,
        clinical_significance="Resistance to 3rd generation EGFR TKIs",
        evidence_level=EvidenceLevel.LEVEL_R1,
        pmids=["25939062"],
        comments="Primary mechanism of acquired resistance to osimertinib. C797S in trans with T790M may retain sensitivity to 1st gen TKIs."
    ),

    "G719X": Mutation(
        id="EGFR_G719X",
        gene="EGFR",
        protein_change="G719A/S/C",
        cdna_change="c.2155G>A/C/T",
        mutation_type=MutationType.SNV,
        position=719,
        reference_aa="G",
        variant_aa="A/S/C",
        resistance_scores={
            "gefitinib": 10,
            "erlotinib": 10,
            "afatinib": -25,       # Better response to afatinib
            "osimertinib": -20,
            "dacomitinib": -20,
        },
        cancer_types=[CancerType.NSCLC],
        frequency=0.03,
        clinical_significance="Uncommon sensitizing mutation",
        evidence_level=EvidenceLevel.LEVEL_1A,
        pmids=["16014882"],
        comments="Uncommon sensitizing mutation (~3%). Better response to 2nd/3rd gen TKIs than 1st gen."
    ),

    "S768I": Mutation(
        id="EGFR_S768I",
        gene="EGFR",
        protein_change="S768I",
        cdna_change="c.2303G>T",
        mutation_type=MutationType.SNV,
        position=768,
        reference_aa="S",
        variant_aa="I",
        resistance_scores={
            "gefitinib": 15,
            "erlotinib": 15,
            "afatinib": -15,
            "osimertinib": -15,
            "dacomitinib": -10,
        },
        cancer_types=[CancerType.NSCLC],
        frequency=0.01,
        clinical_significance="Uncommon sensitizing mutation",
        evidence_level=EvidenceLevel.LEVEL_2B,
        pmids=["22331825"],
        comments="Uncommon mutation, often co-occurs with other EGFR mutations. Better response to 2nd/3rd gen TKIs."
    ),

    "exon20ins": Mutation(
        id="EGFR_exon20ins",
        gene="EGFR",
        protein_change="Various exon 20 insertions",
        cdna_change="Various",
        mutation_type=MutationType.INSERTION,
        position=769,
        reference_aa="-",
        variant_aa="Various",
        resistance_scores={
            "gefitinib": 50,
            "erlotinib": 50,
            "afatinib": 40,
            "osimertinib": 45,
            "amivantamab": -25,    # Specifically approved for exon20ins
            "mobocertinib": -20,
        },
        cancer_types=[CancerType.NSCLC],
        frequency=0.04,
        clinical_significance="Primary resistance to standard EGFR TKIs",
        evidence_level=EvidenceLevel.LEVEL_R1,
        pmids=["23371856"],
        comments="Most exon 20 insertions confer primary resistance to standard EGFR TKIs. Amivantamab and mobocertinib approved for this indication."
    ),
}

# =============================================================================
# KRAS MUTATIONS (NSCLC, Colorectal, Pancreatic)
# =============================================================================

KRAS_MUTATIONS = {
    "G12C": Mutation(
        id="KRAS_G12C",
        gene="KRAS",
        protein_change="G12C",
        cdna_change="c.34G>T",
        mutation_type=MutationType.SNV,
        position=12,
        reference_aa="G",
        variant_aa="C",
        resistance_scores={
            "sotorasib": -30,      # KRAS G12C inhibitor
            "adagrasib": -30,
            "cetuximab": 60,       # Anti-EGFR resistance
            "panitumumab": 60,
        },
        cancer_types=[CancerType.NSCLC, CancerType.COLORECTAL],
        frequency=0.13,  # ~13% of NSCLC
        clinical_significance="Targetable with KRAS G12C inhibitors",
        evidence_level=EvidenceLevel.LEVEL_1A,
        pmids=["32955176", "35172883"],
        comments="KRAS G12C is now targetable with sotorasib and adagrasib. Most common KRAS mutation in NSCLC. Confers resistance to anti-EGFR therapy in CRC."
    ),

    "G12D": Mutation(
        id="KRAS_G12D",
        gene="KRAS",
        protein_change="G12D",
        cdna_change="c.35G>A",
        mutation_type=MutationType.SNV,
        position=12,
        reference_aa="G",
        variant_aa="D",
        resistance_scores={
            "sotorasib": 60,       # G12C specific
            "adagrasib": 60,
            "cetuximab": 60,
            "panitumumab": 60,
        },
        cancer_types=[CancerType.COLORECTAL, CancerType.PANCREATIC, CancerType.NSCLC],
        frequency=0.35,  # Most common in CRC
        clinical_significance="No approved targeted therapy; anti-EGFR resistance",
        evidence_level=EvidenceLevel.LEVEL_R1,
        pmids=["18316791"],
        comments="Most common KRAS mutation in CRC and pancreatic cancer. Currently not directly targetable. G12D-specific inhibitors in development."
    ),

    "G12V": Mutation(
        id="KRAS_G12V",
        gene="KRAS",
        protein_change="G12V",
        cdna_change="c.35G>T",
        mutation_type=MutationType.SNV,
        position=12,
        reference_aa="G",
        variant_aa="V",
        resistance_scores={
            "sotorasib": 60,
            "adagrasib": 60,
            "cetuximab": 60,
            "panitumumab": 60,
        },
        cancer_types=[CancerType.NSCLC, CancerType.COLORECTAL, CancerType.PANCREATIC],
        frequency=0.20,
        clinical_significance="No approved targeted therapy; anti-EGFR resistance",
        evidence_level=EvidenceLevel.LEVEL_R1,
        pmids=["18316791"],
        comments="Second most common KRAS mutation. Confers resistance to anti-EGFR therapy."
    ),

    "G13D": Mutation(
        id="KRAS_G13D",
        gene="KRAS",
        protein_change="G13D",
        cdna_change="c.38G>A",
        mutation_type=MutationType.SNV,
        position=13,
        reference_aa="G",
        variant_aa="D",
        resistance_scores={
            "sotorasib": 60,
            "adagrasib": 60,
            "cetuximab": 40,      # May have some sensitivity
            "panitumumab": 45,
        },
        cancer_types=[CancerType.COLORECTAL],
        frequency=0.15,
        clinical_significance="Possible partial sensitivity to anti-EGFR",
        evidence_level=EvidenceLevel.LEVEL_3,
        pmids=["22392095"],
        comments="Some studies suggest G13D may retain partial sensitivity to cetuximab, though controversial."
    ),
}

# =============================================================================
# BRAF MUTATIONS (Melanoma, Colorectal, NSCLC, Thyroid)
# =============================================================================

BRAF_MUTATIONS = {
    "V600E": Mutation(
        id="BRAF_V600E",
        gene="BRAF",
        protein_change="V600E",
        cdna_change="c.1799T>A",
        mutation_type=MutationType.SNV,
        position=600,
        reference_aa="V",
        variant_aa="E",
        resistance_scores={
            "vemurafenib": -35,
            "dabrafenib": -35,
            "encorafenib": -35,
            "trametinib": -20,     # MEK inhibitor combination
            "binimetinib": -20,
            "cobimetinib": -20,
        },
        cancer_types=[CancerType.MELANOMA, CancerType.COLORECTAL, CancerType.NSCLC, CancerType.THYROID],
        frequency=0.50,  # ~50% of melanoma
        clinical_significance="Highly targetable with BRAF inhibitors",
        evidence_level=EvidenceLevel.LEVEL_1A,
        pmids=["20823850", "22663011"],
        comments="Most common BRAF mutation. BRAF+MEK inhibitor combination is standard of care in melanoma. In CRC, requires triple therapy (BRAF+MEK+EGFR inhibitor)."
    ),

    "V600K": Mutation(
        id="BRAF_V600K",
        gene="BRAF",
        protein_change="V600K",
        cdna_change="c.1798_1799GT>AA",
        mutation_type=MutationType.SNV,
        position=600,
        reference_aa="V",
        variant_aa="K",
        resistance_scores={
            "vemurafenib": -30,
            "dabrafenib": -30,
            "encorafenib": -30,
            "trametinib": -15,
            "binimetinib": -15,
            "cobimetinib": -15,
        },
        cancer_types=[CancerType.MELANOMA],
        frequency=0.10,
        clinical_significance="Targetable with BRAF inhibitors",
        evidence_level=EvidenceLevel.LEVEL_1A,
        pmids=["22608338"],
        comments="Second most common BRAF mutation in melanoma. Responds to BRAF inhibitors but may have slightly shorter duration of response than V600E."
    ),

    # Acquired resistance mutations
    "splice_variants": Mutation(
        id="BRAF_splice",
        gene="BRAF",
        protein_change="Various splice variants",
        cdna_change="Various",
        mutation_type=MutationType.SPLICE,
        position=0,
        reference_aa="-",
        variant_aa="-",
        resistance_scores={
            "vemurafenib": 55,
            "dabrafenib": 55,
            "encorafenib": 55,
            "trametinib": 10,      # May retain some MEK inhibitor sensitivity
            "binimetinib": 10,
            "cobimetinib": 10,
        },
        cancer_types=[CancerType.MELANOMA],
        frequency=0.15,
        clinical_significance="Acquired resistance mechanism",
        evidence_level=EvidenceLevel.LEVEL_R1,
        pmids=["22820643"],
        comments="BRAF splice variants cause resistance by enabling RAS-independent dimerization."
    ),
}

# =============================================================================
# ALK FUSIONS AND RESISTANCE MUTATIONS (NSCLC)
# =============================================================================

ALK_MUTATIONS = {
    "EML4-ALK_fusion": Mutation(
        id="ALK_EML4_fusion",
        gene="ALK",
        protein_change="EML4-ALK fusion",
        cdna_change="Various breakpoints",
        mutation_type=MutationType.FUSION,
        position=0,
        reference_aa="-",
        variant_aa="-",
        resistance_scores={
            "crizotinib": -30,
            "ceritinib": -35,
            "alectinib": -40,
            "brigatinib": -40,
            "lorlatinib": -45,
        },
        cancer_types=[CancerType.NSCLC],
        frequency=0.05,  # ~5% of NSCLC
        clinical_significance="Highly targetable with ALK inhibitors",
        evidence_level=EvidenceLevel.LEVEL_1A,
        pmids=["17625570", "28586279"],
        comments="ALK rearrangements occur in ~5% of NSCLC. Multiple generations of ALK TKIs available. Alectinib or brigatinib preferred 1st line over crizotinib."
    ),

    "G1202R": Mutation(
        id="ALK_G1202R",
        gene="ALK",
        protein_change="G1202R",
        cdna_change="c.3604G>A",
        mutation_type=MutationType.SNV,
        position=1202,
        reference_aa="G",
        variant_aa="R",
        resistance_scores={
            "crizotinib": 70,
            "ceritinib": 60,
            "alectinib": 55,
            "brigatinib": 50,
            "lorlatinib": -15,     # Lorlatinib active against G1202R
        },
        cancer_types=[CancerType.NSCLC],
        frequency=0.20,  # Most common ALK resistance mutation
        clinical_significance="Resistance to 1st/2nd gen ALK inhibitors",
        evidence_level=EvidenceLevel.LEVEL_R1,
        pmids=["24675041"],
        comments="Most common ALK resistance mutation. Confers resistance to all ALK TKIs except lorlatinib."
    ),

    "L1196M": Mutation(
        id="ALK_L1196M",
        gene="ALK",
        protein_change="L1196M",
        cdna_change="c.3586C>A",
        mutation_type=MutationType.SNV,
        position=1196,
        reference_aa="L",
        variant_aa="M",
        resistance_scores={
            "crizotinib": 60,
            "ceritinib": 20,
            "alectinib": 15,
            "brigatinib": 10,
            "lorlatinib": -10,
        },
        cancer_types=[CancerType.NSCLC],
        frequency=0.10,
        clinical_significance="Gatekeeper mutation - resistance to crizotinib",
        evidence_level=EvidenceLevel.LEVEL_R1,
        pmids=["21791641"],
        comments="ALK gatekeeper mutation. 2nd gen ALK TKIs retain activity."
    ),

    "I1171T/N/S": Mutation(
        id="ALK_I1171X",
        gene="ALK",
        protein_change="I1171T/N/S",
        cdna_change="Various",
        mutation_type=MutationType.SNV,
        position=1171,
        reference_aa="I",
        variant_aa="T/N/S",
        resistance_scores={
            "crizotinib": 50,
            "ceritinib": 40,
            "alectinib": 55,       # More resistant to alectinib
            "brigatinib": 20,
            "lorlatinib": -5,
        },
        cancer_types=[CancerType.NSCLC],
        frequency=0.08,
        clinical_significance="Acquired resistance, particularly to alectinib",
        evidence_level=EvidenceLevel.LEVEL_R1,
        pmids=["26698910"],
        comments="More commonly emerges after alectinib. Brigatinib or lorlatinib may retain activity."
    ),
}

# =============================================================================
# HER2/ERBB2 MUTATIONS (Breast, Gastric)
# =============================================================================

HER2_MUTATIONS = {
    "amplification": Mutation(
        id="HER2_amp",
        gene="ERBB2",
        protein_change="HER2 amplification",
        cdna_change="Gene amplification",
        mutation_type=MutationType.AMPLIFICATION,
        position=0,
        reference_aa="-",
        variant_aa="-",
        resistance_scores={
            "trastuzumab": -40,
            "pertuzumab": -35,
            "trastuzumab_deruxtecan": -45,
            "trastuzumab_emtansine": -35,
            "lapatinib": -25,
            "tucatinib": -30,
            "neratinib": -25,
        },
        cancer_types=[CancerType.BREAST, CancerType.GASTRIC],
        frequency=0.20,  # ~20% of breast cancer
        clinical_significance="Highly targetable with HER2-directed therapy",
        evidence_level=EvidenceLevel.LEVEL_1A,
        pmids=["11248153", "29863410"],
        comments="HER2 amplification is a key driver. Multiple HER2-targeted agents available. T-DXd shows activity even in HER2-low breast cancer."
    ),

    "exon20ins": Mutation(
        id="HER2_exon20ins",
        gene="ERBB2",
        protein_change="Various exon 20 insertions",
        cdna_change="Various",
        mutation_type=MutationType.INSERTION,
        position=776,
        reference_aa="-",
        variant_aa="Various",
        resistance_scores={
            "trastuzumab": 20,
            "pertuzumab": 25,
            "trastuzumab_deruxtecan": -30,  # Active against HER2 mutations
            "lapatinib": 15,
            "tucatinib": 10,
            "neratinib": -20,
            "poziotinib": -25,
        },
        cancer_types=[CancerType.NSCLC, CancerType.BREAST],
        frequency=0.02,
        clinical_significance="Targetable with select HER2 agents",
        evidence_level=EvidenceLevel.LEVEL_2B,
        pmids=["29420467"],
        comments="HER2 exon 20 insertions in NSCLC are oncogenic drivers. T-DXd and neratinib show activity."
    ),
}

# =============================================================================
# BCR-ABL MUTATIONS (CML, ALL)
# =============================================================================

BCR_ABL_MUTATIONS = {
    "BCR-ABL_fusion": Mutation(
        id="BCR_ABL_fusion",
        gene="BCR-ABL1",
        protein_change="BCR-ABL1 fusion",
        cdna_change="t(9;22)",
        mutation_type=MutationType.FUSION,
        position=0,
        reference_aa="-",
        variant_aa="-",
        resistance_scores={
            "imatinib": -40,
            "dasatinib": -40,
            "nilotinib": -40,
            "bosutinib": -35,
            "ponatinib": -45,
            "asciminib": -40,
        },
        cancer_types=[CancerType.LEUKEMIA_CML],
        frequency=0.95,  # Virtually all CML
        clinical_significance="Defining mutation of CML; highly targetable",
        evidence_level=EvidenceLevel.LEVEL_1A,
        pmids=["11287972"],
        comments="Philadelphia chromosome positive CML. TKIs have transformed CML into a chronic manageable disease. Deep molecular response can enable treatment-free remission."
    ),

    "T315I": Mutation(
        id="BCR_ABL_T315I",
        gene="BCR-ABL1",
        protein_change="T315I",
        cdna_change="c.944C>T",
        mutation_type=MutationType.SNV,
        position=315,
        reference_aa="T",
        variant_aa="I",
        resistance_scores={
            "imatinib": 70,
            "dasatinib": 70,
            "nilotinib": 70,
            "bosutinib": 70,
            "ponatinib": -25,      # Ponatinib designed for T315I
            "asciminib": 30,       # Partial activity
        },
        cancer_types=[CancerType.LEUKEMIA_CML],
        frequency=0.15,  # ~15% of resistant CML
        clinical_significance="Pan-resistant to 1st/2nd gen TKIs",
        evidence_level=EvidenceLevel.LEVEL_R1,
        pmids=["11423618"],
        comments="Gatekeeper mutation conferring resistance to all TKIs except ponatinib. Most clinically significant BCR-ABL resistance mutation."
    ),

    "F317L": Mutation(
        id="BCR_ABL_F317L",
        gene="BCR-ABL1",
        protein_change="F317L",
        cdna_change="c.949T>C",
        mutation_type=MutationType.SNV,
        position=317,
        reference_aa="F",
        variant_aa="L",
        resistance_scores={
            "imatinib": 30,
            "dasatinib": 60,       # High resistance to dasatinib
            "nilotinib": 15,
            "bosutinib": 25,
            "ponatinib": -10,
            "asciminib": -15,
        },
        cancer_types=[CancerType.LEUKEMIA_CML],
        frequency=0.05,
        clinical_significance="Selective resistance to dasatinib",
        evidence_level=EvidenceLevel.LEVEL_R1,
        pmids=["17015835"],
        comments="F317L confers high-level resistance to dasatinib. Switch to nilotinib or bosutinib recommended."
    ),

    "E255K/V": Mutation(
        id="BCR_ABL_E255X",
        gene="BCR-ABL1",
        protein_change="E255K/V",
        cdna_change="c.763G>A or c.764A>T",
        mutation_type=MutationType.SNV,
        position=255,
        reference_aa="E",
        variant_aa="K/V",
        resistance_scores={
            "imatinib": 50,
            "dasatinib": 20,
            "nilotinib": 55,       # High resistance to nilotinib
            "bosutinib": 25,
            "ponatinib": -10,
            "asciminib": -15,
        },
        cancer_types=[CancerType.LEUKEMIA_CML],
        frequency=0.08,
        clinical_significance="Selective resistance to nilotinib",
        evidence_level=EvidenceLevel.LEVEL_R1,
        pmids=["17015835"],
        comments="P-loop mutation with high-level nilotinib resistance. Dasatinib retains activity."
    ),
}

# =============================================================================
# PIK3CA MUTATIONS (Breast, Colorectal)
# =============================================================================

PIK3CA_MUTATIONS = {
    "H1047R": Mutation(
        id="PIK3CA_H1047R",
        gene="PIK3CA",
        protein_change="H1047R",
        cdna_change="c.3140A>G",
        mutation_type=MutationType.SNV,
        position=1047,
        reference_aa="H",
        variant_aa="R",
        resistance_scores={
            "alpelisib": -30,
            "fulvestrant": -10,    # Combination benefit
            "everolimus": -15,
        },
        cancer_types=[CancerType.BREAST],
        frequency=0.15,
        clinical_significance="Targetable with PI3K inhibitors",
        evidence_level=EvidenceLevel.LEVEL_1A,
        pmids=["31091374"],
        comments="Most common PIK3CA mutation. Alpelisib + fulvestrant approved for HR+/HER2- breast cancer with PIK3CA mutation."
    ),

    "E545K": Mutation(
        id="PIK3CA_E545K",
        gene="PIK3CA",
        protein_change="E545K",
        cdna_change="c.1633G>A",
        mutation_type=MutationType.SNV,
        position=545,
        reference_aa="E",
        variant_aa="K",
        resistance_scores={
            "alpelisib": -25,
            "fulvestrant": -10,
            "everolimus": -15,
        },
        cancer_types=[CancerType.BREAST, CancerType.COLORECTAL],
        frequency=0.10,
        clinical_significance="Targetable with PI3K inhibitors",
        evidence_level=EvidenceLevel.LEVEL_1A,
        pmids=["31091374"],
        comments="Helical domain hotspot mutation. Responds to alpelisib."
    ),

    "E542K": Mutation(
        id="PIK3CA_E542K",
        gene="PIK3CA",
        protein_change="E542K",
        cdna_change="c.1624G>A",
        mutation_type=MutationType.SNV,
        position=542,
        reference_aa="E",
        variant_aa="K",
        resistance_scores={
            "alpelisib": -25,
            "fulvestrant": -10,
            "everolimus": -15,
        },
        cancer_types=[CancerType.BREAST, CancerType.COLORECTAL],
        frequency=0.08,
        clinical_significance="Targetable with PI3K inhibitors",
        evidence_level=EvidenceLevel.LEVEL_1A,
        pmids=["31091374"],
        comments="Helical domain hotspot mutation. Responds to alpelisib."
    ),
}

# =============================================================================
# BRCA MUTATIONS (Breast, Ovarian, Prostate, Pancreatic)
# =============================================================================

BRCA_MUTATIONS = {
    "BRCA1_pathogenic": Mutation(
        id="BRCA1_pathogenic",
        gene="BRCA1",
        protein_change="Various pathogenic variants",
        cdna_change="Various",
        mutation_type=MutationType.SNV,
        position=0,
        reference_aa="-",
        variant_aa="-",
        resistance_scores={
            "olaparib": -35,
            "rucaparib": -35,
            "niraparib": -30,
            "talazoparib": -35,
            "platinum": -20,       # Platinum sensitivity
        },
        cancer_types=[CancerType.BREAST, CancerType.OVARIAN, CancerType.PROSTATE, CancerType.PANCREATIC],
        frequency=0.05,
        clinical_significance="PARP inhibitor sensitivity",
        evidence_level=EvidenceLevel.LEVEL_1A,
        pmids=["28578601"],
        comments="BRCA1 mutations create homologous recombination deficiency. PARP inhibitors exploit synthetic lethality."
    ),

    "BRCA2_pathogenic": Mutation(
        id="BRCA2_pathogenic",
        gene="BRCA2",
        protein_change="Various pathogenic variants",
        cdna_change="Various",
        mutation_type=MutationType.SNV,
        position=0,
        reference_aa="-",
        variant_aa="-",
        resistance_scores={
            "olaparib": -35,
            "rucaparib": -35,
            "niraparib": -30,
            "talazoparib": -35,
            "platinum": -20,
        },
        cancer_types=[CancerType.BREAST, CancerType.OVARIAN, CancerType.PROSTATE, CancerType.PANCREATIC],
        frequency=0.05,
        clinical_significance="PARP inhibitor sensitivity",
        evidence_level=EvidenceLevel.LEVEL_1A,
        pmids=["28578601"],
        comments="BRCA2 mutations create homologous recombination deficiency. PARP inhibitors are standard of care."
    ),

    "BRCA_reversion": Mutation(
        id="BRCA_reversion",
        gene="BRCA1/2",
        protein_change="Reversion mutations",
        cdna_change="Various",
        mutation_type=MutationType.SNV,
        position=0,
        reference_aa="-",
        variant_aa="-",
        resistance_scores={
            "olaparib": 60,
            "rucaparib": 60,
            "niraparib": 55,
            "talazoparib": 60,
            "platinum": 40,
        },
        cancer_types=[CancerType.OVARIAN, CancerType.BREAST],
        frequency=0.20,  # ~20% of PARP inhibitor resistance
        clinical_significance="PARP inhibitor resistance",
        evidence_level=EvidenceLevel.LEVEL_R1,
        pmids=["28765325"],
        comments="Reversion mutations restore BRCA function and cause PARP inhibitor resistance."
    ),
}

# =============================================================================
# RET MUTATIONS (Thyroid, NSCLC)
# =============================================================================

RET_MUTATIONS = {
    "RET_fusion": Mutation(
        id="RET_fusion",
        gene="RET",
        protein_change="Various RET fusions",
        cdna_change="Various",
        mutation_type=MutationType.FUSION,
        position=0,
        reference_aa="-",
        variant_aa="-",
        resistance_scores={
            "selpercatinib": -40,
            "pralsetinib": -40,
            "cabozantinib": -20,
            "vandetanib": -20,
        },
        cancer_types=[CancerType.NSCLC, CancerType.THYROID],
        frequency=0.02,  # ~2% of NSCLC
        clinical_significance="Highly targetable with RET inhibitors",
        evidence_level=EvidenceLevel.LEVEL_1A,
        pmids=["32846061"],
        comments="RET fusions are highly targetable. Selpercatinib and pralsetinib are selective RET inhibitors with high response rates."
    ),

    "M918T": Mutation(
        id="RET_M918T",
        gene="RET",
        protein_change="M918T",
        cdna_change="c.2753T>C",
        mutation_type=MutationType.SNV,
        position=918,
        reference_aa="M",
        variant_aa="T",
        resistance_scores={
            "selpercatinib": -35,
            "pralsetinib": -35,
            "cabozantinib": -25,
            "vandetanib": -25,
        },
        cancer_types=[CancerType.THYROID],
        frequency=0.75,  # ~75% of MEN2B
        clinical_significance="Targetable; associated with aggressive MTC",
        evidence_level=EvidenceLevel.LEVEL_1A,
        pmids=["32846061"],
        comments="Most common RET mutation in MEN2B and sporadic MTC. Responds to RET inhibitors."
    ),

    "G810X": Mutation(
        id="RET_G810X",
        gene="RET",
        protein_change="G810R/S/C",
        cdna_change="Various",
        mutation_type=MutationType.SNV,
        position=810,
        reference_aa="G",
        variant_aa="R/S/C",
        resistance_scores={
            "selpercatinib": 55,
            "pralsetinib": 55,
            "cabozantinib": 40,
            "vandetanib": 40,
        },
        cancer_types=[CancerType.NSCLC, CancerType.THYROID],
        frequency=0.15,  # ~15% of RET TKI resistance
        clinical_significance="Solvent front resistance mutation",
        evidence_level=EvidenceLevel.LEVEL_R1,
        pmids=["32846061"],
        comments="Solvent front mutations cause resistance to selective RET inhibitors."
    ),
}

# =============================================================================
# ROS1 MUTATIONS (NSCLC)
# =============================================================================

ROS1_MUTATIONS = {
    "ROS1_fusion": Mutation(
        id="ROS1_fusion",
        gene="ROS1",
        protein_change="Various ROS1 fusions",
        cdna_change="Various",
        mutation_type=MutationType.FUSION,
        position=0,
        reference_aa="-",
        variant_aa="-",
        resistance_scores={
            "crizotinib": -30,
            "entrectinib": -35,
            "lorlatinib": -30,
            "repotrectinib": -40,
        },
        cancer_types=[CancerType.NSCLC],
        frequency=0.02,  # ~2% of NSCLC
        clinical_significance="Highly targetable",
        evidence_level=EvidenceLevel.LEVEL_1A,
        pmids=["25264305"],
        comments="ROS1 fusions are highly targetable. Entrectinib preferred due to CNS activity."
    ),

    "G2032R": Mutation(
        id="ROS1_G2032R",
        gene="ROS1",
        protein_change="G2032R",
        cdna_change="c.6094G>A",
        mutation_type=MutationType.SNV,
        position=2032,
        reference_aa="G",
        variant_aa="R",
        resistance_scores={
            "crizotinib": 65,
            "entrectinib": 55,
            "lorlatinib": 50,
            "repotrectinib": -20,  # Active against G2032R
        },
        cancer_types=[CancerType.NSCLC],
        frequency=0.40,  # Most common ROS1 resistance mutation
        clinical_significance="Resistance to 1st gen ROS1 inhibitors",
        evidence_level=EvidenceLevel.LEVEL_R1,
        pmids=["31575554"],
        comments="Most common ROS1 resistance mutation. Repotrectinib designed to overcome G2032R."
    ),
}

# =============================================================================
# MET MUTATIONS (NSCLC, RCC)
# =============================================================================

MET_MUTATIONS = {
    "MET_amplification": Mutation(
        id="MET_amp",
        gene="MET",
        protein_change="MET amplification",
        cdna_change="Gene amplification",
        mutation_type=MutationType.AMPLIFICATION,
        position=0,
        reference_aa="-",
        variant_aa="-",
        resistance_scores={
            "capmatinib": -35,
            "tepotinib": -35,
            "crizotinib": -25,
            "savolitinib": -30,
            # Also causes EGFR TKI resistance
            "osimertinib": 40,
        },
        cancer_types=[CancerType.NSCLC],
        frequency=0.03,  # ~3% de novo, 5-20% of EGFR TKI resistance
        clinical_significance="Targetable; EGFR TKI resistance mechanism",
        evidence_level=EvidenceLevel.LEVEL_1A,
        pmids=["32530764"],
        comments="MET amplification can be primary driver or acquired resistance mechanism to EGFR TKIs. High-level amplification responds to MET TKIs."
    ),

    "MET_exon14_skip": Mutation(
        id="MET_exon14skip",
        gene="MET",
        protein_change="MET exon 14 skipping",
        cdna_change="Various splice site mutations",
        mutation_type=MutationType.SPLICE,
        position=0,
        reference_aa="-",
        variant_aa="-",
        resistance_scores={
            "capmatinib": -40,
            "tepotinib": -40,
            "crizotinib": -25,
            "savolitinib": -30,
        },
        cancer_types=[CancerType.NSCLC],
        frequency=0.03,
        clinical_significance="Highly targetable with MET inhibitors",
        evidence_level=EvidenceLevel.LEVEL_1A,
        pmids=["32530764"],
        comments="METex14 skipping mutations are oncogenic drivers. Capmatinib and tepotinib are FDA-approved for this indication."
    ),

    "D1228X": Mutation(
        id="MET_D1228X",
        gene="MET",
        protein_change="D1228N/H/V",
        cdna_change="Various",
        mutation_type=MutationType.SNV,
        position=1228,
        reference_aa="D",
        variant_aa="N/H/V",
        resistance_scores={
            "capmatinib": 50,
            "tepotinib": 50,
            "crizotinib": 60,
            "savolitinib": 45,
        },
        cancer_types=[CancerType.NSCLC],
        frequency=0.10,
        clinical_significance="MET TKI resistance mutation",
        evidence_level=EvidenceLevel.LEVEL_R1,
        pmids=["31575554"],
        comments="Acquired resistance mutation to type I MET inhibitors."
    ),
}

# =============================================================================
# NTRK MUTATIONS (Various solid tumors)
# =============================================================================

NTRK_MUTATIONS = {
    "NTRK_fusion": Mutation(
        id="NTRK_fusion",
        gene="NTRK1/2/3",
        protein_change="Various NTRK fusions",
        cdna_change="Various",
        mutation_type=MutationType.FUSION,
        position=0,
        reference_aa="-",
        variant_aa="-",
        resistance_scores={
            "larotrectinib": -40,
            "entrectinib": -40,
            "repotrectinib": -35,
            "selitrectinib": -35,
        },
        cancer_types=[CancerType.NSCLC, CancerType.COLORECTAL, CancerType.THYROID, CancerType.BREAST],
        frequency=0.01,  # ~1% across solid tumors
        clinical_significance="Highly targetable - tumor agnostic",
        evidence_level=EvidenceLevel.LEVEL_1A,
        pmids=["29466156"],
        comments="NTRK fusions are rare but highly targetable. Larotrectinib and entrectinib have tumor-agnostic FDA approval."
    ),

    "G595R": Mutation(
        id="NTRK1_G595R",
        gene="NTRK1",
        protein_change="G595R",
        cdna_change="c.1783G>A",
        mutation_type=MutationType.SNV,
        position=595,
        reference_aa="G",
        variant_aa="R",
        resistance_scores={
            "larotrectinib": 55,
            "entrectinib": 55,
            "repotrectinib": -15,
            "selitrectinib": -20,
        },
        cancer_types=[CancerType.NSCLC, CancerType.COLORECTAL],
        frequency=0.20,
        clinical_significance="Solvent front resistance mutation",
        evidence_level=EvidenceLevel.LEVEL_R1,
        pmids=["31253903"],
        comments="Solvent front mutation causing resistance to 1st gen TRK inhibitors. Next-gen inhibitors active."
    ),
}


# =============================================================================
# COMBINED MUTATION DATABASE
# =============================================================================

ALL_MUTATIONS = {
    "EGFR": EGFR_MUTATIONS,
    "KRAS": KRAS_MUTATIONS,
    "BRAF": BRAF_MUTATIONS,
    "ALK": ALK_MUTATIONS,
    "HER2": HER2_MUTATIONS,
    "BCR_ABL": BCR_ABL_MUTATIONS,
    "PIK3CA": PIK3CA_MUTATIONS,
    "BRCA": BRCA_MUTATIONS,
    "RET": RET_MUTATIONS,
    "ROS1": ROS1_MUTATIONS,
    "MET": MET_MUTATIONS,
    "NTRK": NTRK_MUTATIONS,
}


def get_mutation(gene: str, mutation: str) -> Mutation:
    """Retrieve a mutation by gene and protein change"""
    gene_upper = gene.upper()
    if gene_upper in ALL_MUTATIONS:
        gene_mutations = ALL_MUTATIONS[gene_upper]
        if mutation in gene_mutations:
            return gene_mutations[mutation]
    return None


def get_all_mutations_for_gene(gene: str) -> dict:
    """Get all mutations for a specific gene"""
    gene_upper = gene.upper()
    return ALL_MUTATIONS.get(gene_upper, {})


def search_mutations(query: str) -> list:
    """Search mutations by gene or protein change"""
    results = []
    query_upper = query.upper()
    for gene, mutations in ALL_MUTATIONS.items():
        if query_upper in gene:
            results.extend(mutations.values())
        else:
            for mut_name, mutation in mutations.items():
                if query_upper in mut_name.upper() or query_upper in mutation.protein_change.upper():
                    results.append(mutation)
    return results
