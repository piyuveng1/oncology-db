"""
OncoDB - Gene Database with GeneCards Information
Contains curated gene information including external database links
"""

from dataclasses import dataclass, field
from typing import Optional, List, Dict


@dataclass
class GeneInfo:
    """
    Comprehensive gene information including GeneCards and other database links
    """
    symbol: str                     # Official gene symbol (e.g., "EGFR")
    name: str                       # Full gene name
    aliases: List[str] = field(default_factory=list)  # Alternative names
    chromosome: str = ""            # Chromosomal location
    cytoband: str = ""              # Cytogenetic band

    # Database identifiers
    entrez_id: int = 0              # NCBI Entrez Gene ID
    ensembl_id: str = ""            # Ensembl gene ID
    uniprot_id: str = ""            # UniProt ID
    refseq_id: str = ""             # RefSeq mRNA ID
    hgnc_id: str = ""               # HGNC ID
    omim_id: str = ""               # OMIM ID

    # Gene description
    description: str = ""           # Brief description
    summary: str = ""               # Detailed summary
    function: str = ""              # Molecular function
    pathway: str = ""               # Major pathway involvement

    # External links (URLs)
    genecards_url: str = ""         # GeneCards URL
    ncbi_url: str = ""              # NCBI Gene URL
    ensembl_url: str = ""           # Ensembl URL
    uniprot_url: str = ""           # UniProt URL
    cosmic_url: str = ""            # COSMIC gene URL
    oncokb_url: str = ""            # OncoKB URL

    def to_dict(self) -> dict:
        return {
            "symbol": self.symbol,
            "name": self.name,
            "aliases": self.aliases,
            "chromosome": self.chromosome,
            "cytoband": self.cytoband,
            "entrez_id": self.entrez_id,
            "ensembl_id": self.ensembl_id,
            "uniprot_id": self.uniprot_id,
            "refseq_id": self.refseq_id,
            "hgnc_id": self.hgnc_id,
            "omim_id": self.omim_id,
            "description": self.description,
            "summary": self.summary,
            "function": self.function,
            "pathway": self.pathway,
            "external_links": {
                "genecards": self.genecards_url,
                "ncbi": self.ncbi_url,
                "ensembl": self.ensembl_url,
                "uniprot": self.uniprot_url,
                "cosmic": self.cosmic_url,
                "oncokb": self.oncokb_url
            }
        }


# =============================================================================
# Gene Database - Curated Gene Information
# =============================================================================

GENE_DATABASE: Dict[str, GeneInfo] = {
    "EGFR": GeneInfo(
        symbol="EGFR",
        name="Epidermal Growth Factor Receptor",
        aliases=["ERBB1", "HER1", "ERBB", "mENA"],
        chromosome="7",
        cytoband="7p11.2",
        entrez_id=1956,
        ensembl_id="ENSG00000146648",
        uniprot_id="P00533",
        refseq_id="NM_005228",
        hgnc_id="HGNC:3236",
        omim_id="131550",
        description="Receptor tyrosine kinase involved in cell proliferation and survival signaling",
        summary="The EGFR gene encodes a transmembrane glycoprotein that is a receptor for members of the epidermal growth factor family. Binding of the ligand induces receptor dimerization and autophosphorylation, activating downstream signaling cascades including RAS-RAF-MEK-ERK and PI3K-AKT-mTOR pathways.",
        function="Receptor tyrosine kinase; activates downstream signaling pathways controlling cell proliferation, survival, and differentiation",
        pathway="EGFR signaling, RAS-MAPK pathway, PI3K-AKT pathway",
        genecards_url="https://www.genecards.org/cgi-bin/carddisp.pl?gene=EGFR",
        ncbi_url="https://www.ncbi.nlm.nih.gov/gene/1956",
        ensembl_url="https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=ENSG00000146648",
        uniprot_url="https://www.uniprot.org/uniprotkb/P00533",
        cosmic_url="https://cancer.sanger.ac.uk/cosmic/gene/analysis?ln=EGFR",
        oncokb_url="https://www.oncokb.org/gene/EGFR"
    ),

    "KRAS": GeneInfo(
        symbol="KRAS",
        name="KRAS Proto-Oncogene, GTPase",
        aliases=["KRAS2", "RASK2", "K-RAS", "c-K-ras"],
        chromosome="12",
        cytoband="12p12.1",
        entrez_id=3845,
        ensembl_id="ENSG00000133703",
        uniprot_id="P01116",
        refseq_id="NM_004985",
        hgnc_id="HGNC:6407",
        omim_id="190070",
        description="Small GTPase involved in signal transduction from growth factor receptors",
        summary="KRAS is a member of the RAS family of small GTPases that act as molecular switches cycling between active GTP-bound and inactive GDP-bound states. Mutations in KRAS are among the most common oncogenic drivers in human cancers, leading to constitutive activation of downstream signaling.",
        function="Small GTPase; transduces signals from receptor tyrosine kinases to downstream effectors",
        pathway="RAS-MAPK pathway, PI3K-AKT pathway",
        genecards_url="https://www.genecards.org/cgi-bin/carddisp.pl?gene=KRAS",
        ncbi_url="https://www.ncbi.nlm.nih.gov/gene/3845",
        ensembl_url="https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=ENSG00000133703",
        uniprot_url="https://www.uniprot.org/uniprotkb/P01116",
        cosmic_url="https://cancer.sanger.ac.uk/cosmic/gene/analysis?ln=KRAS",
        oncokb_url="https://www.oncokb.org/gene/KRAS"
    ),

    "BRAF": GeneInfo(
        symbol="BRAF",
        name="B-Raf Proto-Oncogene, Serine/Threonine Kinase",
        aliases=["RAFB1", "B-RAF", "NS7", "BRAF1"],
        chromosome="7",
        cytoband="7q34",
        entrez_id=673,
        ensembl_id="ENSG00000157764",
        uniprot_id="P15056",
        refseq_id="NM_004333",
        hgnc_id="HGNC:1097",
        omim_id="164757",
        description="Serine/threonine protein kinase in the RAS-RAF-MEK-ERK pathway",
        summary="BRAF is a serine/threonine kinase that acts as a key component of the RAS-RAF-MEK-ERK signaling cascade. The V600E mutation is the most common BRAF alteration and results in constitutive kinase activation independent of RAS.",
        function="Serine/threonine kinase; phosphorylates and activates MEK1/2 in the MAPK pathway",
        pathway="RAS-MAPK pathway",
        genecards_url="https://www.genecards.org/cgi-bin/carddisp.pl?gene=BRAF",
        ncbi_url="https://www.ncbi.nlm.nih.gov/gene/673",
        ensembl_url="https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=ENSG00000157764",
        uniprot_url="https://www.uniprot.org/uniprotkb/P15056",
        cosmic_url="https://cancer.sanger.ac.uk/cosmic/gene/analysis?ln=BRAF",
        oncokb_url="https://www.oncokb.org/gene/BRAF"
    ),

    "ALK": GeneInfo(
        symbol="ALK",
        name="ALK Receptor Tyrosine Kinase",
        aliases=["CD246", "NBLST3"],
        chromosome="2",
        cytoband="2p23.2-p23.1",
        entrez_id=238,
        ensembl_id="ENSG00000171094",
        uniprot_id="Q9UM73",
        refseq_id="NM_004304",
        hgnc_id="HGNC:427",
        omim_id="105590",
        description="Receptor tyrosine kinase involved in nervous system development",
        summary="ALK is a receptor tyrosine kinase normally expressed in the nervous system. In cancer, ALK is frequently activated through chromosomal rearrangements creating fusion proteins (e.g., EML4-ALK in NSCLC) or through point mutations.",
        function="Receptor tyrosine kinase; activates RAS-MAPK, PI3K-AKT, and JAK-STAT pathways",
        pathway="ALK signaling, RAS-MAPK pathway, PI3K-AKT pathway, JAK-STAT pathway",
        genecards_url="https://www.genecards.org/cgi-bin/carddisp.pl?gene=ALK",
        ncbi_url="https://www.ncbi.nlm.nih.gov/gene/238",
        ensembl_url="https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=ENSG00000171094",
        uniprot_url="https://www.uniprot.org/uniprotkb/Q9UM73",
        cosmic_url="https://cancer.sanger.ac.uk/cosmic/gene/analysis?ln=ALK",
        oncokb_url="https://www.oncokb.org/gene/ALK"
    ),

    "HER2": GeneInfo(
        symbol="ERBB2",
        name="Erb-B2 Receptor Tyrosine Kinase 2",
        aliases=["HER2", "NEU", "NGL", "HER-2", "CD340"],
        chromosome="17",
        cytoband="17q12",
        entrez_id=2064,
        ensembl_id="ENSG00000141736",
        uniprot_id="P04626",
        refseq_id="NM_004448",
        hgnc_id="HGNC:3430",
        omim_id="164870",
        description="Receptor tyrosine kinase of the ERBB family, frequently amplified in breast cancer",
        summary="ERBB2 (HER2) is a member of the epidermal growth factor receptor family. Unlike other ERBB receptors, HER2 has no known ligand and is activated through homo- or heterodimerization. HER2 amplification/overexpression is a key oncogenic driver in breast and gastric cancers.",
        function="Receptor tyrosine kinase; lacks ligand binding but serves as preferred dimerization partner for other ERBB receptors",
        pathway="ERBB signaling, RAS-MAPK pathway, PI3K-AKT pathway",
        genecards_url="https://www.genecards.org/cgi-bin/carddisp.pl?gene=ERBB2",
        ncbi_url="https://www.ncbi.nlm.nih.gov/gene/2064",
        ensembl_url="https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=ENSG00000141736",
        uniprot_url="https://www.uniprot.org/uniprotkb/P04626",
        cosmic_url="https://cancer.sanger.ac.uk/cosmic/gene/analysis?ln=ERBB2",
        oncokb_url="https://www.oncokb.org/gene/ERBB2"
    ),

    "PIK3CA": GeneInfo(
        symbol="PIK3CA",
        name="Phosphatidylinositol-4,5-Bisphosphate 3-Kinase Catalytic Subunit Alpha",
        aliases=["p110alpha", "PI3K"],
        chromosome="3",
        cytoband="3q26.32",
        entrez_id=5290,
        ensembl_id="ENSG00000121879",
        uniprot_id="P42336",
        refseq_id="NM_006218",
        hgnc_id="HGNC:8975",
        omim_id="171834",
        description="Catalytic subunit of PI3K involved in cell growth, survival, and metabolism",
        summary="PIK3CA encodes the p110alpha catalytic subunit of PI3K. Mutations in PIK3CA are among the most frequent alterations in human cancers, leading to increased PI3K activity and activation of downstream AKT-mTOR signaling.",
        function="Lipid kinase; phosphorylates phosphatidylinositol substrates",
        pathway="PI3K-AKT-mTOR pathway",
        genecards_url="https://www.genecards.org/cgi-bin/carddisp.pl?gene=PIK3CA",
        ncbi_url="https://www.ncbi.nlm.nih.gov/gene/5290",
        ensembl_url="https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=ENSG00000121879",
        uniprot_url="https://www.uniprot.org/uniprotkb/P42336",
        cosmic_url="https://cancer.sanger.ac.uk/cosmic/gene/analysis?ln=PIK3CA",
        oncokb_url="https://www.oncokb.org/gene/PIK3CA"
    ),

    "BRCA1": GeneInfo(
        symbol="BRCA1",
        name="BRCA1 DNA Repair Associated",
        aliases=["FANCS", "RNF53", "BRCC1", "PPP1R53"],
        chromosome="17",
        cytoband="17q21.31",
        entrez_id=672,
        ensembl_id="ENSG00000012048",
        uniprot_id="P38398",
        refseq_id="NM_007294",
        hgnc_id="HGNC:1100",
        omim_id="113705",
        description="Tumor suppressor involved in DNA double-strand break repair",
        summary="BRCA1 is a tumor suppressor gene involved in DNA damage repair through homologous recombination. Germline mutations in BRCA1 significantly increase the risk of breast and ovarian cancer. BRCA1-deficient tumors are sensitive to PARP inhibitors due to synthetic lethality.",
        function="E3 ubiquitin ligase; DNA repair; transcriptional regulation",
        pathway="Homologous recombination, DNA damage response",
        genecards_url="https://www.genecards.org/cgi-bin/carddisp.pl?gene=BRCA1",
        ncbi_url="https://www.ncbi.nlm.nih.gov/gene/672",
        ensembl_url="https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=ENSG00000012048",
        uniprot_url="https://www.uniprot.org/uniprotkb/P38398",
        cosmic_url="https://cancer.sanger.ac.uk/cosmic/gene/analysis?ln=BRCA1",
        oncokb_url="https://www.oncokb.org/gene/BRCA1"
    ),

    "BRCA2": GeneInfo(
        symbol="BRCA2",
        name="BRCA2 DNA Repair Associated",
        aliases=["FANCD1", "BRCC2", "FACD"],
        chromosome="13",
        cytoband="13q13.1",
        entrez_id=675,
        ensembl_id="ENSG00000139618",
        uniprot_id="P51587",
        refseq_id="NM_000059",
        hgnc_id="HGNC:1101",
        omim_id="600185",
        description="Tumor suppressor involved in DNA double-strand break repair",
        summary="BRCA2 is essential for homologous recombination-mediated DNA repair. Like BRCA1, germline mutations in BRCA2 increase cancer risk, particularly for breast, ovarian, and prostate cancers. BRCA2-deficient tumors are sensitive to PARP inhibitors and platinum chemotherapy.",
        function="DNA repair; RAD51 loading onto DNA",
        pathway="Homologous recombination, DNA damage response",
        genecards_url="https://www.genecards.org/cgi-bin/carddisp.pl?gene=BRCA2",
        ncbi_url="https://www.ncbi.nlm.nih.gov/gene/675",
        ensembl_url="https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=ENSG00000139618",
        uniprot_url="https://www.uniprot.org/uniprotkb/P51587",
        cosmic_url="https://cancer.sanger.ac.uk/cosmic/gene/analysis?ln=BRCA2",
        oncokb_url="https://www.oncokb.org/gene/BRCA2"
    ),

    "MET": GeneInfo(
        symbol="MET",
        name="MET Proto-Oncogene, Receptor Tyrosine Kinase",
        aliases=["HGFR", "RCCP2", "c-Met"],
        chromosome="7",
        cytoband="7q31.2",
        entrez_id=4233,
        ensembl_id="ENSG00000105976",
        uniprot_id="P08581",
        refseq_id="NM_000245",
        hgnc_id="HGNC:7029",
        omim_id="164860",
        description="Receptor tyrosine kinase for hepatocyte growth factor",
        summary="MET is the receptor for hepatocyte growth factor (HGF). MET activation promotes cell proliferation, survival, and migration. MET amplification and exon 14 skipping mutations are oncogenic drivers in NSCLC and other cancers.",
        function="Receptor tyrosine kinase; activates RAS-MAPK, PI3K-AKT, and STAT pathways",
        pathway="HGF/MET signaling, RAS-MAPK pathway, PI3K-AKT pathway",
        genecards_url="https://www.genecards.org/cgi-bin/carddisp.pl?gene=MET",
        ncbi_url="https://www.ncbi.nlm.nih.gov/gene/4233",
        ensembl_url="https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=ENSG00000105976",
        uniprot_url="https://www.uniprot.org/uniprotkb/P08581",
        cosmic_url="https://cancer.sanger.ac.uk/cosmic/gene/analysis?ln=MET",
        oncokb_url="https://www.oncokb.org/gene/MET"
    ),

    "RET": GeneInfo(
        symbol="RET",
        name="Ret Proto-Oncogene",
        aliases=["CDHF12", "CDHR16", "HSCR1", "MEN2A", "MEN2B", "MTC1", "PTC", "RET51"],
        chromosome="10",
        cytoband="10q11.21",
        entrez_id=5979,
        ensembl_id="ENSG00000165731",
        uniprot_id="P07949",
        refseq_id="NM_020975",
        hgnc_id="HGNC:9967",
        omim_id="164761",
        description="Receptor tyrosine kinase involved in development and oncogenesis",
        summary="RET is a receptor tyrosine kinase that plays important roles in neural crest development. RET fusions and activating mutations are oncogenic drivers in thyroid cancer, NSCLC, and other malignancies.",
        function="Receptor tyrosine kinase; activates RAS-MAPK, PI3K-AKT, and PLCgamma pathways",
        pathway="RET signaling, RAS-MAPK pathway, PI3K-AKT pathway",
        genecards_url="https://www.genecards.org/cgi-bin/carddisp.pl?gene=RET",
        ncbi_url="https://www.ncbi.nlm.nih.gov/gene/5979",
        ensembl_url="https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=ENSG00000165731",
        uniprot_url="https://www.uniprot.org/uniprotkb/P07949",
        cosmic_url="https://cancer.sanger.ac.uk/cosmic/gene/analysis?ln=RET",
        oncokb_url="https://www.oncokb.org/gene/RET"
    ),

    "ROS1": GeneInfo(
        symbol="ROS1",
        name="ROS Proto-Oncogene 1, Receptor Tyrosine Kinase",
        aliases=["MCF3", "ROS", "c-ros-1"],
        chromosome="6",
        cytoband="6q22.1",
        entrez_id=6098,
        ensembl_id="ENSG00000047936",
        uniprot_id="P08922",
        refseq_id="NM_002944",
        hgnc_id="HGNC:10261",
        omim_id="165020",
        description="Receptor tyrosine kinase with unknown ligand",
        summary="ROS1 is an orphan receptor tyrosine kinase closely related to ALK. ROS1 gene fusions are oncogenic drivers in approximately 1-2% of NSCLC cases and are sensitive to several ALK/ROS1 inhibitors.",
        function="Receptor tyrosine kinase; activates RAS-MAPK, PI3K-AKT, and STAT pathways",
        pathway="ROS1 signaling, RAS-MAPK pathway, PI3K-AKT pathway",
        genecards_url="https://www.genecards.org/cgi-bin/carddisp.pl?gene=ROS1",
        ncbi_url="https://www.ncbi.nlm.nih.gov/gene/6098",
        ensembl_url="https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=ENSG00000047936",
        uniprot_url="https://www.uniprot.org/uniprotkb/P08922",
        cosmic_url="https://cancer.sanger.ac.uk/cosmic/gene/analysis?ln=ROS1",
        oncokb_url="https://www.oncokb.org/gene/ROS1"
    ),

    "NTRK1": GeneInfo(
        symbol="NTRK1",
        name="Neurotrophic Receptor Tyrosine Kinase 1",
        aliases=["TRK", "TRKA", "MTC", "p140-TrkA"],
        chromosome="1",
        cytoband="1q23.1",
        entrez_id=4914,
        ensembl_id="ENSG00000198400",
        uniprot_id="P04629",
        refseq_id="NM_002529",
        hgnc_id="HGNC:8031",
        omim_id="191315",
        description="High-affinity receptor for nerve growth factor",
        summary="NTRK1 encodes the TrkA receptor, which is the high-affinity receptor for nerve growth factor (NGF). NTRK1 fusions are oncogenic drivers across multiple tumor types and are highly sensitive to TRK inhibitors.",
        function="Receptor tyrosine kinase; mediates NGF signaling",
        pathway="Neurotrophin signaling, RAS-MAPK pathway, PI3K-AKT pathway",
        genecards_url="https://www.genecards.org/cgi-bin/carddisp.pl?gene=NTRK1",
        ncbi_url="https://www.ncbi.nlm.nih.gov/gene/4914",
        ensembl_url="https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=ENSG00000198400",
        uniprot_url="https://www.uniprot.org/uniprotkb/P04629",
        cosmic_url="https://cancer.sanger.ac.uk/cosmic/gene/analysis?ln=NTRK1",
        oncokb_url="https://www.oncokb.org/gene/NTRK1"
    ),

    "BCR": GeneInfo(
        symbol="BCR",
        name="BCR Activator Of RhoGEF And GTPase",
        aliases=["ALL", "BCR1", "CML", "D22S11", "D22S662", "PHL"],
        chromosome="22",
        cytoband="22q11.23",
        entrez_id=613,
        ensembl_id="ENSG00000186716",
        uniprot_id="P11274",
        refseq_id="NM_004327",
        hgnc_id="HGNC:1014",
        omim_id="151410",
        description="Multifunctional protein involved in the Philadelphia chromosome translocation",
        summary="BCR encodes a protein with serine/threonine kinase and GTPase activating activities. The BCR-ABL1 fusion, resulting from the Philadelphia chromosome translocation t(9;22), is the hallmark of chronic myeloid leukemia (CML).",
        function="Serine/threonine kinase; GTPase activating protein; component of BCR-ABL1 fusion",
        pathway="BCR-ABL signaling, RAS-MAPK pathway",
        genecards_url="https://www.genecards.org/cgi-bin/carddisp.pl?gene=BCR",
        ncbi_url="https://www.ncbi.nlm.nih.gov/gene/613",
        ensembl_url="https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=ENSG00000186716",
        uniprot_url="https://www.uniprot.org/uniprotkb/P11274",
        cosmic_url="https://cancer.sanger.ac.uk/cosmic/gene/analysis?ln=BCR",
        oncokb_url="https://www.oncokb.org/gene/BCR"
    ),

    "ABL1": GeneInfo(
        symbol="ABL1",
        name="ABL Proto-Oncogene 1, Non-Receptor Tyrosine Kinase",
        aliases=["ABL", "JTK7", "c-ABL", "p150", "v-abl"],
        chromosome="9",
        cytoband="9q34.12",
        entrez_id=25,
        ensembl_id="ENSG00000097007",
        uniprot_id="P00519",
        refseq_id="NM_005157",
        hgnc_id="HGNC:76",
        omim_id="189980",
        description="Non-receptor tyrosine kinase involved in cell growth and survival",
        summary="ABL1 is a non-receptor tyrosine kinase that regulates diverse cellular processes. The BCR-ABL1 fusion protein, a constitutively active tyrosine kinase, drives CML and is the target of imatinib and other BCR-ABL inhibitors.",
        function="Non-receptor tyrosine kinase; DNA damage response; cytoskeletal regulation",
        pathway="BCR-ABL signaling, DNA damage response",
        genecards_url="https://www.genecards.org/cgi-bin/carddisp.pl?gene=ABL1",
        ncbi_url="https://www.ncbi.nlm.nih.gov/gene/25",
        ensembl_url="https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=ENSG00000097007",
        uniprot_url="https://www.uniprot.org/uniprotkb/P00519",
        cosmic_url="https://cancer.sanger.ac.uk/cosmic/gene/analysis?ln=ABL1",
        oncokb_url="https://www.oncokb.org/gene/ABL1"
    ),

    "TP53": GeneInfo(
        symbol="TP53",
        name="Tumor Protein P53",
        aliases=["p53", "LFS1", "TRP53", "BCC7"],
        chromosome="17",
        cytoband="17p13.1",
        entrez_id=7157,
        ensembl_id="ENSG00000141510",
        uniprot_id="P04637",
        refseq_id="NM_000546",
        hgnc_id="HGNC:11998",
        omim_id="191170",
        description="Tumor suppressor protein that regulates cell cycle and apoptosis",
        summary="TP53 is the most frequently mutated gene in human cancers. The p53 protein functions as a transcription factor that responds to cellular stress by inducing cell cycle arrest, DNA repair, or apoptosis. Loss of p53 function contributes to genomic instability and cancer progression.",
        function="Transcription factor; tumor suppressor; cell cycle regulation; apoptosis",
        pathway="p53 signaling, Cell cycle regulation, DNA damage response",
        genecards_url="https://www.genecards.org/cgi-bin/carddisp.pl?gene=TP53",
        ncbi_url="https://www.ncbi.nlm.nih.gov/gene/7157",
        ensembl_url="https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=ENSG00000141510",
        uniprot_url="https://www.uniprot.org/uniprotkb/P04637",
        cosmic_url="https://cancer.sanger.ac.uk/cosmic/gene/analysis?ln=TP53",
        oncokb_url="https://www.oncokb.org/gene/TP53"
    ),

    "STK11": GeneInfo(
        symbol="STK11",
        name="Serine/Threonine Kinase 11",
        aliases=["LKB1", "PJS", "hLKB1"],
        chromosome="19",
        cytoband="19p13.3",
        entrez_id=6794,
        ensembl_id="ENSG00000118046",
        uniprot_id="Q15831",
        refseq_id="NM_000455",
        hgnc_id="HGNC:11389",
        omim_id="602216",
        description="Tumor suppressor serine/threonine kinase that regulates cell polarity and metabolism",
        summary="STK11 (LKB1) is a tumor suppressor that activates AMPK and other kinases regulating cell polarity, metabolism, and growth. STK11 loss is associated with poor response to immunotherapy in NSCLC.",
        function="Serine/threonine kinase; AMPK activation; cell polarity regulation",
        pathway="AMPK signaling, mTOR pathway",
        genecards_url="https://www.genecards.org/cgi-bin/carddisp.pl?gene=STK11",
        ncbi_url="https://www.ncbi.nlm.nih.gov/gene/6794",
        ensembl_url="https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=ENSG00000118046",
        uniprot_url="https://www.uniprot.org/uniprotkb/Q15831",
        cosmic_url="https://cancer.sanger.ac.uk/cosmic/gene/analysis?ln=STK11",
        oncokb_url="https://www.oncokb.org/gene/STK11"
    ),

    "KEAP1": GeneInfo(
        symbol="KEAP1",
        name="Kelch Like ECH Associated Protein 1",
        aliases=["INrf2", "KLHL19"],
        chromosome="19",
        cytoband="19p13.2",
        entrez_id=9817,
        ensembl_id="ENSG00000079999",
        uniprot_id="Q14145",
        refseq_id="NM_012289",
        hgnc_id="HGNC:23177",
        omim_id="606016",
        description="Negative regulator of NRF2 antioxidant response",
        summary="KEAP1 is a substrate adaptor protein that targets NRF2 for degradation. Loss of KEAP1 function leads to constitutive NRF2 activation and increased antioxidant response, which can promote tumor survival and treatment resistance.",
        function="E3 ubiquitin ligase adaptor; NRF2 regulation; oxidative stress response",
        pathway="NRF2 antioxidant pathway",
        genecards_url="https://www.genecards.org/cgi-bin/carddisp.pl?gene=KEAP1",
        ncbi_url="https://www.ncbi.nlm.nih.gov/gene/9817",
        ensembl_url="https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=ENSG00000079999",
        uniprot_url="https://www.uniprot.org/uniprotkb/Q14145",
        cosmic_url="https://cancer.sanger.ac.uk/cosmic/gene/analysis?ln=KEAP1",
        oncokb_url="https://www.oncokb.org/gene/KEAP1"
    ),
}


def get_gene_info(gene_symbol: str) -> Optional[GeneInfo]:
    """Get gene information by symbol"""
    # Try exact match first
    if gene_symbol.upper() in GENE_DATABASE:
        return GENE_DATABASE[gene_symbol.upper()]

    # Try alias lookup
    for gene in GENE_DATABASE.values():
        if gene_symbol.upper() in [a.upper() for a in gene.aliases]:
            return gene

    return None


def get_genecards_url(gene_symbol: str) -> str:
    """Generate GeneCards URL for a gene symbol"""
    return f"https://www.genecards.org/cgi-bin/carddisp.pl?gene={gene_symbol.upper()}"


def get_all_genes() -> Dict[str, GeneInfo]:
    """Get all genes in the database"""
    return GENE_DATABASE


def search_genes(query: str) -> List[GeneInfo]:
    """Search genes by symbol, name, or alias"""
    query = query.lower()
    results = []

    for gene in GENE_DATABASE.values():
        if (query in gene.symbol.lower() or
            query in gene.name.lower() or
            any(query in alias.lower() for alias in gene.aliases)):
            results.append(gene)

    return results
