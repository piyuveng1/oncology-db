"""
OncoDB - Oncology Drug Resistance Database
Data Models for Cancer Mutation and Drug Resistance Interpretation
"""

from dataclasses import dataclass, field
from typing import Optional, List, Dict
from enum import Enum
from datetime import datetime
import json


class CancerType(Enum):
    """Major cancer types supported"""
    NSCLC = "Non-Small Cell Lung Cancer"
    BREAST = "Breast Cancer"
    COLORECTAL = "Colorectal Cancer"
    MELANOMA = "Melanoma"
    PROSTATE = "Prostate Cancer"
    OVARIAN = "Ovarian Cancer"
    PANCREATIC = "Pancreatic Cancer"
    LEUKEMIA_AML = "Acute Myeloid Leukemia"
    LEUKEMIA_CML = "Chronic Myeloid Leukemia"
    LYMPHOMA = "Lymphoma"
    GLIOBLASTOMA = "Glioblastoma"
    RENAL = "Renal Cell Carcinoma"
    GASTRIC = "Gastric Cancer"
    HEPATOCELLULAR = "Hepatocellular Carcinoma"
    THYROID = "Thyroid Cancer"


class DrugClass(Enum):
    """Oncology drug classes"""
    TKI = "Tyrosine Kinase Inhibitor"
    EGFR_INHIBITOR = "EGFR Inhibitor"
    ALK_INHIBITOR = "ALK Inhibitor"
    BRAF_INHIBITOR = "BRAF Inhibitor"
    MEK_INHIBITOR = "MEK Inhibitor"
    HER2_INHIBITOR = "HER2 Inhibitor"
    CDK_INHIBITOR = "CDK4/6 Inhibitor"
    PARP_INHIBITOR = "PARP Inhibitor"
    PD1_PDL1_INHIBITOR = "PD-1/PD-L1 Inhibitor"
    CTLA4_INHIBITOR = "CTLA-4 Inhibitor"
    BCR_ABL_INHIBITOR = "BCR-ABL Inhibitor"
    VEGF_INHIBITOR = "VEGF Inhibitor"
    MTOR_INHIBITOR = "mTOR Inhibitor"
    HORMONAL = "Hormonal Therapy"
    CHEMOTHERAPY = "Chemotherapy"
    PI3K_INHIBITOR = "PI3K Inhibitor"
    KRAS_INHIBITOR = "KRAS Inhibitor"


class EvidenceLevel(Enum):
    """
    Evidence levels for clinical actionability
    Based on AMP/ASCO/CAP guidelines
    """
    LEVEL_1A = "FDA-approved therapy"
    LEVEL_1B = "Standard of care"
    LEVEL_2A = "FDA-approved therapy (different tumor)"
    LEVEL_2B = "Clinical trial evidence"
    LEVEL_3 = "Preclinical evidence"
    LEVEL_4 = "Biological evidence"
    LEVEL_R1 = "Resistance - Standard of care"
    LEVEL_R2 = "Resistance - Clinical evidence"


class ResistanceLevel(Enum):
    """Drug resistance interpretation levels"""
    SUSCEPTIBLE = "Susceptible"
    POTENTIAL_LOW = "Potential Low-Level Resistance"
    LOW = "Low-Level Resistance"
    INTERMEDIATE = "Intermediate Resistance"
    HIGH = "High-Level Resistance"


class MutationType(Enum):
    """Types of genetic alterations"""
    SNV = "Single Nucleotide Variant"
    INSERTION = "Insertion"
    DELETION = "Deletion"
    INDEL = "Insertion/Deletion"
    FUSION = "Gene Fusion"
    AMPLIFICATION = "Gene Amplification"
    LOSS = "Gene Loss/Deletion"
    SPLICE = "Splice Site Variant"


@dataclass
class Gene:
    """Gene information"""
    symbol: str
    name: str
    chromosome: str
    entrez_id: int
    ensembl_id: str
    uniprot_id: str
    refseq_id: str
    sequence: str = ""
    description: str = ""
    pathway: str = ""

    def to_dict(self) -> dict:
        return {
            "symbol": self.symbol,
            "name": self.name,
            "chromosome": self.chromosome,
            "entrez_id": self.entrez_id,
            "ensembl_id": self.ensembl_id,
            "uniprot_id": self.uniprot_id,
            "refseq_id": self.refseq_id,
            "description": self.description,
            "pathway": self.pathway
        }


@dataclass
class Mutation:
    """
    Represents a cancer mutation with drug resistance information
    """
    id: str
    gene: str
    protein_change: str  # e.g., "T790M", "L858R"
    cdna_change: str     # e.g., "c.2369C>T"
    mutation_type: MutationType
    position: int
    reference_aa: str
    variant_aa: str

    # Drug resistance penalty scores
    resistance_scores: Dict[str, int] = field(default_factory=dict)

    # Clinical annotations
    cancer_types: List[CancerType] = field(default_factory=list)
    frequency: float = 0.0  # Population frequency
    clinical_significance: str = ""
    evidence_level: Optional[EvidenceLevel] = None

    # Literature references
    pmids: List[str] = field(default_factory=list)

    # Clinical comments
    comments: str = ""

    def to_dict(self) -> dict:
        return {
            "id": self.id,
            "gene": self.gene,
            "protein_change": self.protein_change,
            "cdna_change": self.cdna_change,
            "mutation_type": self.mutation_type.value,
            "position": self.position,
            "reference_aa": self.reference_aa,
            "variant_aa": self.variant_aa,
            "resistance_scores": self.resistance_scores,
            "cancer_types": [ct.value for ct in self.cancer_types],
            "frequency": self.frequency,
            "clinical_significance": self.clinical_significance,
            "evidence_level": self.evidence_level.value if self.evidence_level else None,
            "pmids": self.pmids,
            "comments": self.comments
        }


@dataclass
class Drug:
    """Oncology drug information"""
    id: str
    name: str
    generic_name: str
    brand_names: List[str]
    drug_class: DrugClass
    targets: List[str]  # Gene targets

    # FDA approval info
    fda_approved: bool = False
    approved_indications: List[str] = field(default_factory=list)
    approval_date: Optional[datetime] = None

    # Mechanism and clinical info
    mechanism: str = ""
    dosing: str = ""
    side_effects: List[str] = field(default_factory=list)

    # Resistance mutations associated with this drug
    resistance_mutations: List[str] = field(default_factory=list)

    def to_dict(self) -> dict:
        return {
            "id": self.id,
            "name": self.name,
            "generic_name": self.generic_name,
            "brand_names": self.brand_names,
            "drug_class": self.drug_class.value,
            "targets": self.targets,
            "fda_approved": self.fda_approved,
            "approved_indications": self.approved_indications,
            "mechanism": self.mechanism,
            "resistance_mutations": self.resistance_mutations
        }


@dataclass
class DrugResistanceScore:
    """
    Drug resistance interpretation score using penalty scoring system
    """
    drug_id: str
    drug_name: str
    total_score: int
    resistance_level: ResistanceLevel
    contributing_mutations: List[Dict]  # {mutation, score, comment}
    interpretation: str

    def to_dict(self) -> dict:
        return {
            "drug_id": self.drug_id,
            "drug_name": self.drug_name,
            "total_score": self.total_score,
            "resistance_level": self.resistance_level.value,
            "contributing_mutations": self.contributing_mutations,
            "interpretation": self.interpretation
        }


@dataclass
class SequenceAnalysisResult:
    """
    Result of analyzing a submitted sequence
    """
    sequence_id: str
    gene: str
    submitted_sequence: str
    reference_sequence: str

    # Detected mutations
    mutations_detected: List[Mutation] = field(default_factory=list)

    # Drug resistance interpretation
    drug_resistance_scores: List[DrugResistanceScore] = field(default_factory=list)

    # Quality metrics
    sequence_quality: float = 0.0
    coverage: float = 0.0

    # Subtype/variant information
    cancer_subtype: Optional[str] = None

    # Analysis metadata
    analysis_date: datetime = field(default_factory=datetime.now)
    algorithm_version: str = "1.0"

    def to_dict(self) -> dict:
        return {
            "sequence_id": self.sequence_id,
            "gene": self.gene,
            "mutations_detected": [m.to_dict() for m in self.mutations_detected],
            "drug_resistance_scores": [d.to_dict() for d in self.drug_resistance_scores],
            "sequence_quality": self.sequence_quality,
            "coverage": self.coverage,
            "cancer_subtype": self.cancer_subtype,
            "analysis_date": self.analysis_date.isoformat(),
            "algorithm_version": self.algorithm_version
        }


@dataclass
class ClinicalTrial:
    """Clinical trial information for drugs/mutations"""
    nct_id: str
    title: str
    status: str
    phase: str
    conditions: List[str]
    interventions: List[str]
    biomarkers: List[str]  # Required mutations/biomarkers
    locations: List[str]
    url: str

    def to_dict(self) -> dict:
        return {
            "nct_id": self.nct_id,
            "title": self.title,
            "status": self.status,
            "phase": self.phase,
            "conditions": self.conditions,
            "interventions": self.interventions,
            "biomarkers": self.biomarkers,
            "url": self.url
        }


# Scoring thresholds
RESISTANCE_SCORE_THRESHOLDS = {
    ResistanceLevel.SUSCEPTIBLE: (0, 9),
    ResistanceLevel.POTENTIAL_LOW: (10, 14),
    ResistanceLevel.LOW: (15, 29),
    ResistanceLevel.INTERMEDIATE: (30, 59),
    ResistanceLevel.HIGH: (60, float('inf'))
}


def get_resistance_level(score: int) -> ResistanceLevel:
    """Convert numeric score to resistance level"""
    for level, (low, high) in RESISTANCE_SCORE_THRESHOLDS.items():
        if low <= score <= high:
            return level
    return ResistanceLevel.SUSCEPTIBLE
