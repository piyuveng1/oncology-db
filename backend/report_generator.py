"""
OncoDB - Comprehensive Report Generator
Generates detailed analysis reports with gene information, drug resistance,
and clinical annotations. Supports PDF, CSV, and JSON export formats.
"""

import json
import csv
from io import StringIO, BytesIO
from datetime import datetime
from typing import List, Dict, Any, Optional
from dataclasses import dataclass, field

from backend.gene_database import get_gene_info, get_genecards_url, GENE_DATABASE
from backend.mutation_database import ALL_MUTATIONS, get_mutation, get_all_mutations_for_gene
from backend.drug_database import ALL_DRUGS, get_drug, get_drugs_for_target


@dataclass
class MutationAnnotation:
    """Detailed annotation for a mutation"""
    gene: str
    protein_change: str
    mutation_id: str = ""
    variant_type: str = ""
    clinical_significance: str = ""

    # Gene information
    gene_full_name: str = ""
    gene_function: str = ""
    gene_pathway: str = ""
    gene_summary: str = ""
    chromosome: str = ""

    # Mutation details
    mutation_type: str = ""
    cancer_types: List[str] = field(default_factory=list)
    frequency: float = 0.0
    evidence_level: str = ""
    pmids: List[str] = field(default_factory=list)
    clinical_comment: str = ""

    # Drug implications
    sensitizing_drugs: List[str] = field(default_factory=list)
    resistance_drugs: List[str] = field(default_factory=list)

    # External links
    genecards_url: str = ""
    cosmic_url: str = ""
    oncokb_url: str = ""
    clinvar_url: str = ""

    def to_dict(self) -> dict:
        return {
            "gene": self.gene,
            "protein_change": self.protein_change,
            "mutation_id": self.mutation_id,
            "variant_type": self.variant_type,
            "clinical_significance": self.clinical_significance,
            "gene_info": {
                "full_name": self.gene_full_name,
                "function": self.gene_function,
                "pathway": self.gene_pathway,
                "summary": self.gene_summary,
                "chromosome": self.chromosome
            },
            "mutation_details": {
                "type": self.mutation_type,
                "cancer_types": self.cancer_types,
                "frequency": self.frequency,
                "evidence_level": self.evidence_level,
                "pmids": self.pmids,
                "clinical_comment": self.clinical_comment
            },
            "drug_implications": {
                "sensitizing": self.sensitizing_drugs,
                "resistance": self.resistance_drugs
            },
            "external_links": {
                "genecards": self.genecards_url,
                "cosmic": self.cosmic_url,
                "oncokb": self.oncokb_url,
                "clinvar": self.clinvar_url
            }
        }


@dataclass
class DrugRecommendation:
    """Detailed drug recommendation"""
    drug_id: str
    drug_name: str
    score: int
    resistance_level: str
    interpretation: str

    # Drug details
    mechanism: str = ""
    targets: List[str] = field(default_factory=list)
    approved_indications: List[str] = field(default_factory=list)

    # Relevant mutations
    sensitizing_mutations: List[str] = field(default_factory=list)
    resistance_mutations: List[str] = field(default_factory=list)

    # Clinical notes
    fda_approval: str = ""
    clinical_notes: str = ""

    def to_dict(self) -> dict:
        return {
            "drug_id": self.drug_id,
            "drug_name": self.drug_name,
            "score": self.score,
            "resistance_level": self.resistance_level,
            "interpretation": self.interpretation,
            "drug_details": {
                "mechanism": self.mechanism,
                "targets": self.targets,
                "approved_indications": self.approved_indications
            },
            "mutation_effects": {
                "sensitizing": self.sensitizing_mutations,
                "resistance": self.resistance_mutations
            },
            "clinical_info": {
                "fda_approval": self.fda_approval,
                "notes": self.clinical_notes
            }
        }


@dataclass
class AnalysisReport:
    """Comprehensive analysis report"""
    report_id: str
    generated_at: str

    # Sample information
    sample_id: str = ""
    patient_id: str = ""
    tumor_type: str = ""
    file_format: str = ""
    detected_lab: str = ""

    # Analysis summary
    total_variants: int = 0
    total_fusions: int = 0
    total_cnas: int = 0
    matched_mutations: int = 0
    confidence_level: str = ""

    # Detailed annotations
    mutation_annotations: List[MutationAnnotation] = field(default_factory=list)
    drug_recommendations: List[DrugRecommendation] = field(default_factory=list)

    # Key findings
    key_findings: List[str] = field(default_factory=list)
    therapeutic_implications: List[str] = field(default_factory=list)
    additional_testing: List[str] = field(default_factory=list)

    # Pathway analysis
    affected_pathways: Dict[str, List[str]] = field(default_factory=dict)

    def to_dict(self) -> dict:
        return {
            "report_id": self.report_id,
            "generated_at": self.generated_at,
            "sample_info": {
                "sample_id": self.sample_id,
                "patient_id": self.patient_id,
                "tumor_type": self.tumor_type,
                "file_format": self.file_format,
                "detected_lab": self.detected_lab
            },
            "analysis_summary": {
                "total_variants": self.total_variants,
                "total_fusions": self.total_fusions,
                "total_cnas": self.total_cnas,
                "matched_mutations": self.matched_mutations,
                "confidence_level": self.confidence_level
            },
            "mutation_annotations": [m.to_dict() for m in self.mutation_annotations],
            "drug_recommendations": [d.to_dict() for d in self.drug_recommendations],
            "clinical_summary": {
                "key_findings": self.key_findings,
                "therapeutic_implications": self.therapeutic_implications,
                "additional_testing": self.additional_testing
            },
            "pathway_analysis": self.affected_pathways
        }


class ReportGenerator:
    """Generates comprehensive analysis reports"""

    # Evidence level descriptions
    EVIDENCE_LEVELS = {
        "FDA-approved therapy": "Level 1: FDA-approved biomarker and drug",
        "Standard of care": "Level 1: Standard clinical practice",
        "Resistance - Standard of care": "Level R1: Resistance biomarker - Standard",
        "Clinical evidence": "Level 2: Strong clinical evidence",
        "Case studies": "Level 3: Case reports/small studies",
        "Preclinical": "Level 4: Preclinical evidence only"
    }

    # Pathway mapping
    PATHWAY_GENES = {
        "RAS-MAPK Pathway": ["KRAS", "NRAS", "HRAS", "BRAF", "RAF1", "MAP2K1", "MAP2K2"],
        "PI3K-AKT-mTOR Pathway": ["PIK3CA", "PTEN", "AKT1", "MTOR", "TSC1", "TSC2"],
        "Receptor Tyrosine Kinases": ["EGFR", "ERBB2", "HER2", "MET", "RET", "ALK", "ROS1", "NTRK1", "FGFR1", "FGFR2", "FGFR3"],
        "DNA Damage Repair": ["BRCA1", "BRCA2", "ATM", "ATR", "PALB2", "CHEK2", "RAD51C", "RAD51D"],
        "Cell Cycle Regulation": ["TP53", "RB1", "CDKN2A", "CDK4", "CDK6", "CCND1"],
        "Tumor Suppressors": ["TP53", "PTEN", "RB1", "STK11", "KEAP1", "NF1", "APC"],
    }

    def __init__(self):
        self.report_counter = 0

    def generate_report(
        self,
        interpretation_result: dict,
        parsed_variants: List[dict] = None,
        fusions: List[dict] = None,
        cnas: List[dict] = None,
        sample_info: dict = None
    ) -> AnalysisReport:
        """Generate comprehensive analysis report"""

        self.report_counter += 1
        report_id = f"ONCO-{datetime.now().strftime('%Y%m%d')}-{self.report_counter:04d}"

        sample_info = sample_info or {}
        parsed_variants = parsed_variants or []
        fusions = fusions or []
        cnas = cnas or []

        report = AnalysisReport(
            report_id=report_id,
            generated_at=datetime.now().isoformat(),
            sample_id=sample_info.get('sample_id', ''),
            patient_id=sample_info.get('patient_id', ''),
            tumor_type=sample_info.get('tumor_type', ''),
            file_format=sample_info.get('file_format', ''),
            detected_lab=sample_info.get('detected_lab', ''),
            total_variants=len(parsed_variants),
            total_fusions=len(fusions),
            total_cnas=len(cnas),
        )

        # Process matched mutations
        matched_mutations = interpretation_result.get('mutations', [])
        report.matched_mutations = len(matched_mutations)

        # Determine confidence level
        if report.matched_mutations >= 3:
            report.confidence_level = "High"
        elif report.matched_mutations >= 1:
            report.confidence_level = "Moderate"
        else:
            report.confidence_level = "Low"

        # Generate mutation annotations
        report.mutation_annotations = self._generate_mutation_annotations(
            parsed_variants, matched_mutations, fusions, cnas
        )

        # Generate drug recommendations
        drug_scores = interpretation_result.get('drug_scores', [])
        report.drug_recommendations = self._generate_drug_recommendations(
            drug_scores, matched_mutations
        )

        # Analyze affected pathways
        report.affected_pathways = self._analyze_pathways(report.mutation_annotations)

        # Generate key findings
        report.key_findings = self._generate_key_findings(report)

        # Generate therapeutic implications
        report.therapeutic_implications = self._generate_therapeutic_implications(report)

        # Suggest additional testing
        report.additional_testing = self._suggest_additional_testing(report)

        return report

    def _generate_mutation_annotations(
        self,
        parsed_variants: List[dict],
        matched_mutations: List[dict],
        fusions: List[dict],
        cnas: List[dict]
    ) -> List[MutationAnnotation]:
        """Generate detailed annotations for each mutation"""

        annotations = []

        # Create lookup for matched mutations
        matched_lookup = {}
        for m in matched_mutations:
            key = f"{m.get('gene', '')}_{m.get('protein_change', '')}".upper()
            matched_lookup[key] = m

        # Annotate parsed variants
        for v in parsed_variants:
            gene = v.get('gene', '').upper()
            protein_change = v.get('protein_change', '')
            key = f"{gene}_{protein_change}".upper()

            matched = matched_lookup.get(key)

            annotation = self._create_mutation_annotation(
                gene=gene,
                protein_change=protein_change,
                variant_type=v.get('variant_type', 'SNV'),
                matched_data=matched,
                vaf=v.get('allele_frequency', 0)
            )
            annotations.append(annotation)

        # Annotate fusions
        for f in fusions:
            gene1 = f.get('gene1', '').upper()
            gene2 = f.get('gene2', '').upper()
            fusion_name = f"{gene1}-{gene2} fusion"

            # Check if fusion is in matched mutations
            fusion_key = f"{gene1}_{gene1}-{gene2}".upper()
            matched = None
            for m in matched_mutations:
                if 'fusion' in m.get('protein_change', '').lower():
                    if gene1 in m.get('gene', '').upper() or gene2 in m.get('gene', '').upper():
                        matched = m
                        break

            annotation = self._create_fusion_annotation(gene1, gene2, f.get('fusion_type', ''), matched)
            annotations.append(annotation)

        # Annotate CNAs
        for c in cnas:
            gene = c.get('gene', '').upper()
            status = c.get('status', 'Amplification')

            annotation = self._create_cna_annotation(gene, status, c.get('copy_number', 0))
            annotations.append(annotation)

        return annotations

    def _create_mutation_annotation(
        self,
        gene: str,
        protein_change: str,
        variant_type: str,
        matched_data: dict = None,
        vaf: float = 0
    ) -> MutationAnnotation:
        """Create detailed mutation annotation"""

        # Get gene info
        gene_info = get_gene_info(gene)

        annotation = MutationAnnotation(
            gene=gene,
            protein_change=protein_change,
            variant_type=variant_type,
            genecards_url=get_genecards_url(gene),
        )

        # Add gene information
        if gene_info:
            annotation.gene_full_name = gene_info.name
            annotation.gene_function = gene_info.function
            annotation.gene_pathway = gene_info.pathway
            annotation.gene_summary = gene_info.summary
            annotation.chromosome = gene_info.chromosome
            annotation.cosmic_url = gene_info.cosmic_url
            annotation.oncokb_url = gene_info.oncokb_url

        # Add matched mutation data
        if matched_data:
            annotation.mutation_id = matched_data.get('id', '')
            annotation.mutation_type = matched_data.get('mutation_type', '')
            annotation.cancer_types = matched_data.get('cancer_types', [])
            annotation.frequency = matched_data.get('frequency', 0)
            annotation.evidence_level = matched_data.get('evidence_level', '')
            annotation.clinical_significance = matched_data.get('clinical_significance', '')
            annotation.pmids = matched_data.get('pmids', [])
            annotation.clinical_comment = matched_data.get('comments', '')

            # Extract drug implications from resistance scores
            resistance_scores = matched_data.get('resistance_scores', {})
            for drug, score in resistance_scores.items():
                if score < 0:
                    annotation.sensitizing_drugs.append(drug)
                elif score > 30:
                    annotation.resistance_drugs.append(drug)
        else:
            # Generate annotation for unmatched variant
            annotation.clinical_significance = "Variant of Unknown Significance (VUS)"
            annotation.clinical_comment = f"This {gene} {protein_change} variant was not found in the OncoDB curated database. Consider consulting OncoKB, CIViC, or COSMIC for additional annotation."

        # Generate ClinVar URL
        if gene and protein_change:
            annotation.clinvar_url = f"https://www.ncbi.nlm.nih.gov/clinvar/?term={gene}+{protein_change}"

        return annotation

    def _create_fusion_annotation(
        self,
        gene1: str,
        gene2: str,
        fusion_type: str,
        matched_data: dict = None
    ) -> MutationAnnotation:
        """Create annotation for gene fusion"""

        annotation = MutationAnnotation(
            gene=gene1,
            protein_change=f"{gene1}-{gene2} fusion",
            variant_type="Fusion",
            genecards_url=get_genecards_url(gene1),
        )

        # Get gene info for primary gene
        gene_info = get_gene_info(gene1)
        if gene_info:
            annotation.gene_full_name = gene_info.name
            annotation.gene_function = gene_info.function
            annotation.gene_pathway = gene_info.pathway
            annotation.gene_summary = gene_info.summary
            annotation.cosmic_url = gene_info.cosmic_url
            annotation.oncokb_url = gene_info.oncokb_url

        # Common fusion annotations
        fusion_notes = {
            ("ALK", "EML4"): {
                "significance": "Oncogenic - FDA-approved therapies available",
                "drugs": ["alectinib", "brigatinib", "lorlatinib", "crizotinib"],
                "note": "ALK fusions are oncogenic drivers in ~5% of NSCLC. Multiple generations of ALK TKIs available."
            },
            ("ROS1", "CD74"): {
                "significance": "Oncogenic - FDA-approved therapies available",
                "drugs": ["crizotinib", "entrectinib"],
                "note": "ROS1 fusions occur in ~1-2% of NSCLC and are sensitive to ROS1 inhibitors."
            },
            ("RET", "KIF5B"): {
                "significance": "Oncogenic - FDA-approved therapies available",
                "drugs": ["selpercatinib", "pralsetinib"],
                "note": "RET fusions are targetable with selective RET inhibitors."
            },
            ("BCR", "ABL1"): {
                "significance": "Oncogenic - FDA-approved therapies available",
                "drugs": ["imatinib", "dasatinib", "nilotinib", "bosutinib", "ponatinib"],
                "note": "BCR-ABL1 fusion is pathognomonic for CML. TKI therapy is highly effective."
            },
            ("NTRK1", ""): {
                "significance": "Oncogenic - FDA-approved therapies available",
                "drugs": ["larotrectinib", "entrectinib"],
                "note": "NTRK fusions are oncogenic drivers across multiple tumor types."
            }
        }

        # Check for known fusion patterns
        for (g1, g2), info in fusion_notes.items():
            if gene1.upper() == g1 or gene2.upper() == g1:
                annotation.clinical_significance = info["significance"]
                annotation.sensitizing_drugs = info["drugs"]
                annotation.clinical_comment = info["note"]
                break

        if matched_data:
            annotation.mutation_id = matched_data.get('id', '')
            annotation.evidence_level = matched_data.get('evidence_level', '')
            annotation.pmids = matched_data.get('pmids', [])

        return annotation

    def _create_cna_annotation(
        self,
        gene: str,
        status: str,
        copy_number: float
    ) -> MutationAnnotation:
        """Create annotation for copy number alteration"""

        is_amp = 'amp' in status.lower() or copy_number >= 6
        var_type = "Amplification" if is_amp else "Deletion"

        annotation = MutationAnnotation(
            gene=gene,
            protein_change=var_type.lower(),
            variant_type=var_type,
            genecards_url=get_genecards_url(gene),
        )

        # Get gene info
        gene_info = get_gene_info(gene)
        if gene_info:
            annotation.gene_full_name = gene_info.name
            annotation.gene_function = gene_info.function
            annotation.gene_pathway = gene_info.pathway
            annotation.cosmic_url = gene_info.cosmic_url
            annotation.oncokb_url = gene_info.oncokb_url

        # Common CNA annotations
        cna_notes = {
            "ERBB2": {
                "amp": {
                    "significance": "Oncogenic - FDA-approved therapies available",
                    "drugs": ["trastuzumab", "trastuzumab deruxtecan", "pertuzumab"],
                    "note": "HER2 amplification is a key driver in breast and gastric cancers."
                }
            },
            "MET": {
                "amp": {
                    "significance": "Oncogenic - FDA-approved therapies available",
                    "drugs": ["capmatinib", "tepotinib", "crizotinib"],
                    "note": "MET amplification is an oncogenic driver and resistance mechanism in NSCLC."
                }
            },
            "EGFR": {
                "amp": {
                    "significance": "Oncogenic - May predict EGFR TKI response",
                    "drugs": ["osimertinib", "erlotinib", "gefitinib"],
                    "note": "EGFR amplification may enhance sensitivity to EGFR TKIs."
                }
            },
            "CDKN2A": {
                "del": {
                    "significance": "Loss of tumor suppressor",
                    "drugs": ["palbociclib", "ribociclib", "abemaciclib"],
                    "note": "CDKN2A deletion may predict sensitivity to CDK4/6 inhibitors."
                }
            },
            "PTEN": {
                "del": {
                    "significance": "Loss of tumor suppressor - Activates PI3K pathway",
                    "drugs": [],
                    "note": "PTEN loss leads to PI3K-AKT pathway activation and may affect treatment response."
                }
            }
        }

        gene_upper = gene.upper()
        if gene_upper in cna_notes:
            alt_type = "amp" if is_amp else "del"
            if alt_type in cna_notes[gene_upper]:
                info = cna_notes[gene_upper][alt_type]
                annotation.clinical_significance = info["significance"]
                annotation.sensitizing_drugs = info.get("drugs", [])
                annotation.clinical_comment = info["note"]

        return annotation

    def _generate_drug_recommendations(
        self,
        drug_scores: List[dict],
        matched_mutations: List[dict]
    ) -> List[DrugRecommendation]:
        """Generate detailed drug recommendations"""

        recommendations = []

        # Get mutation info for drug context
        mutation_genes = set()
        for m in matched_mutations:
            mutation_genes.add(m.get('gene', '').upper())

        for ds in drug_scores:
            drug_id = ds.get('drug_id', '')
            drug_obj = get_drug(drug_id)

            rec = DrugRecommendation(
                drug_id=drug_id,
                drug_name=ds.get('drug_name', ''),
                score=ds.get('total_score', 0),
                resistance_level=ds.get('resistance_level', ''),
                interpretation=ds.get('interpretation', ''),
                mechanism=drug_obj.mechanism if drug_obj else '',
                targets=list(drug_obj.targets) if drug_obj and drug_obj.targets else [],
                approved_indications=drug_obj.approved_indications if drug_obj else [],
                fda_approval=str(drug_obj.approval_date) if drug_obj and drug_obj.approval_date else ''
            )

            # Identify which mutations affect this drug
            for m in matched_mutations:
                resistance_scores = m.get('resistance_scores', {})
                if drug_id in resistance_scores:
                    mut_str = f"{m.get('gene', '')} {m.get('protein_change', '')}"
                    if resistance_scores[drug_id] < 0:
                        rec.sensitizing_mutations.append(mut_str)
                    elif resistance_scores[drug_id] > 30:
                        rec.resistance_mutations.append(mut_str)

            # Add clinical notes based on score
            if rec.score < -30:
                rec.clinical_notes = "Strong sensitizing profile. Consider as primary therapy option."
            elif rec.score < 0:
                rec.clinical_notes = "Sensitizing mutations present. Good therapeutic candidate."
            elif rec.score < 30:
                rec.clinical_notes = "No significant resistance. May be effective."
            elif rec.score < 60:
                rec.clinical_notes = "Resistance mutations present. Reduced efficacy expected."
            else:
                rec.clinical_notes = "High-level resistance. Consider alternative therapy."

            recommendations.append(rec)

        # Sort by score (lower = better)
        recommendations.sort(key=lambda x: x.score)

        return recommendations

    def _analyze_pathways(self, annotations: List[MutationAnnotation]) -> Dict[str, List[str]]:
        """Analyze which pathways are affected by detected mutations"""

        affected = {}

        for annotation in annotations:
            gene = annotation.gene.upper()

            for pathway, genes in self.PATHWAY_GENES.items():
                if gene in genes:
                    if pathway not in affected:
                        affected[pathway] = []
                    mut_str = f"{annotation.gene} {annotation.protein_change}"
                    if mut_str not in affected[pathway]:
                        affected[pathway].append(mut_str)

        return affected

    def _generate_key_findings(self, report: AnalysisReport) -> List[str]:
        """Generate key findings summary"""

        findings = []

        # Actionable mutations
        actionable = [a for a in report.mutation_annotations
                     if a.sensitizing_drugs or 'FDA-approved' in a.clinical_significance]
        if actionable:
            genes = list(set(a.gene for a in actionable))
            findings.append(f"Actionable alterations detected in: {', '.join(genes)}")

        # Sensitizing mutations
        sensitizing_count = sum(1 for a in report.mutation_annotations if a.sensitizing_drugs)
        if sensitizing_count:
            findings.append(f"{sensitizing_count} mutation(s) associated with drug sensitivity")

        # Resistance mutations
        resistance_count = sum(1 for a in report.mutation_annotations if a.resistance_drugs)
        if resistance_count:
            findings.append(f"{resistance_count} mutation(s) associated with drug resistance")

        # Pathway analysis
        if report.affected_pathways:
            pathway_names = list(report.affected_pathways.keys())
            findings.append(f"Alterations detected in: {', '.join(pathway_names)}")

        # Co-occurring mutations
        if report.matched_mutations >= 2:
            findings.append(f"{report.matched_mutations} clinically significant mutations detected - consider comprehensive analysis")

        # Fusions
        if report.total_fusions > 0:
            findings.append(f"{report.total_fusions} gene fusion(s) detected - highly actionable")

        # CNAs
        if report.total_cnas > 0:
            findings.append(f"{report.total_cnas} copy number alteration(s) detected")

        return findings

    def _generate_therapeutic_implications(self, report: AnalysisReport) -> List[str]:
        """Generate therapeutic implications"""

        implications = []

        # Top recommended drugs
        recommended = [d for d in report.drug_recommendations if d.score < 0][:5]
        if recommended:
            drug_names = [d.drug_name for d in recommended]
            implications.append(f"Consider: {', '.join(drug_names)} based on mutation profile")

        # Drugs to avoid
        avoid = [d for d in report.drug_recommendations if d.score >= 60][:3]
        if avoid:
            drug_names = [d.drug_name for d in avoid]
            implications.append(f"Likely ineffective due to resistance: {', '.join(drug_names)}")

        # Specific mutation-based recommendations
        for annotation in report.mutation_annotations:
            # EGFR T790M
            if annotation.gene == "EGFR" and "T790M" in annotation.protein_change:
                implications.append("EGFR T790M: Osimertinib is preferred over 1st/2nd generation EGFR TKIs")

            # KRAS G12C
            if annotation.gene == "KRAS" and "G12C" in annotation.protein_change:
                implications.append("KRAS G12C: Sotorasib or adagrasib indicated")

            # ALK fusion
            if annotation.gene == "ALK" and "fusion" in annotation.protein_change.lower():
                implications.append("ALK fusion: Alectinib or brigatinib preferred over crizotinib")

            # BRCA
            if annotation.gene in ["BRCA1", "BRCA2"]:
                implications.append(f"{annotation.gene} alteration: PARP inhibitors (olaparib, rucaparib) indicated")

        # Combination therapy suggestions
        if "RAS-MAPK Pathway" in report.affected_pathways and "PI3K-AKT-mTOR Pathway" in report.affected_pathways:
            implications.append("Multiple pathway alterations: Combination therapy may be considered")

        return implications

    def _suggest_additional_testing(self, report: AnalysisReport) -> List[str]:
        """Suggest additional testing"""

        suggestions = []

        # If no actionable mutations found
        if report.matched_mutations == 0:
            suggestions.append("Consider comprehensive genomic profiling (CGP) for additional biomarkers")
            suggestions.append("Consider RNA sequencing for fusion detection")

        # If specific genes detected
        detected_genes = set(a.gene.upper() for a in report.mutation_annotations)

        if "EGFR" in detected_genes:
            suggestions.append("Monitor for EGFR T790M/C797S resistance mutations during treatment")

        if "ALK" in detected_genes:
            suggestions.append("Monitor for ALK resistance mutations (G1202R, L1196M)")

        # If tumor type not specified
        if not report.tumor_type:
            suggestions.append("Confirm tumor type for appropriate drug label indication")

        # TMB/MSI suggestion
        if "TP53" in detected_genes or report.matched_mutations >= 3:
            suggestions.append("Consider tumor mutational burden (TMB) and MSI testing for immunotherapy eligibility")

        # PD-L1 testing
        suggestions.append("Consider PD-L1 expression testing if immunotherapy is being considered")

        # HRD testing for BRCA
        if "BRCA1" in detected_genes or "BRCA2" in detected_genes:
            suggestions.append("Consider HRD (homologous recombination deficiency) testing")

        return suggestions

    def export_to_json(self, report: AnalysisReport) -> str:
        """Export report to JSON format"""
        return json.dumps(report.to_dict(), indent=2)

    def export_to_csv(self, report: AnalysisReport) -> str:
        """Export report to CSV format"""

        output = StringIO()

        # Write header section
        output.write("OncoDB Analysis Report\n")
        output.write(f"Report ID,{report.report_id}\n")
        output.write(f"Generated,{report.generated_at}\n")
        output.write(f"Sample ID,{report.sample_id}\n")
        output.write(f"Tumor Type,{report.tumor_type}\n")
        output.write(f"Total Variants,{report.total_variants}\n")
        output.write(f"Matched Mutations,{report.matched_mutations}\n")
        output.write(f"Confidence Level,{report.confidence_level}\n")
        output.write("\n")

        # Write mutation annotations
        output.write("MUTATION ANNOTATIONS\n")
        output.write("Gene,Protein Change,Type,Clinical Significance,Gene Function,Sensitizing Drugs,Resistance Drugs,GeneCards URL\n")
        for m in report.mutation_annotations:
            sens_drugs = "; ".join(m.sensitizing_drugs) if m.sensitizing_drugs else ""
            res_drugs = "; ".join(m.resistance_drugs) if m.resistance_drugs else ""
            output.write(f"{m.gene},{m.protein_change},{m.variant_type},\"{m.clinical_significance}\",\"{m.gene_function}\",\"{sens_drugs}\",\"{res_drugs}\",{m.genecards_url}\n")
        output.write("\n")

        # Write drug recommendations
        output.write("DRUG RECOMMENDATIONS\n")
        output.write("Drug,Score,Resistance Level,Interpretation,Mechanism,Clinical Notes\n")
        for d in report.drug_recommendations[:20]:  # Top 20
            output.write(f"{d.drug_name},{d.score},{d.resistance_level},\"{d.interpretation}\",\"{d.mechanism}\",\"{d.clinical_notes}\"\n")
        output.write("\n")

        # Write key findings
        output.write("KEY FINDINGS\n")
        for f in report.key_findings:
            output.write(f"\"{f}\"\n")
        output.write("\n")

        # Write therapeutic implications
        output.write("THERAPEUTIC IMPLICATIONS\n")
        for t in report.therapeutic_implications:
            output.write(f"\"{t}\"\n")
        output.write("\n")

        # Write additional testing suggestions
        output.write("ADDITIONAL TESTING SUGGESTIONS\n")
        for s in report.additional_testing:
            output.write(f"\"{s}\"\n")

        return output.getvalue()

    def export_to_html(self, report: AnalysisReport) -> str:
        """Export report to HTML format for PDF generation"""

        html = f"""<!DOCTYPE html>
<html>
<head>
    <meta charset="UTF-8">
    <title>OncoDB Analysis Report - {report.report_id}</title>
    <style>
        body {{ font-family: Arial, sans-serif; margin: 40px; color: #333; }}
        .header {{ background: #1a365d; color: white; padding: 20px; margin-bottom: 20px; }}
        .header h1 {{ margin: 0; }}
        .disclaimer {{ background: #fff3cd; border: 1px solid #ffc107; padding: 15px; margin-bottom: 20px; }}
        .section {{ margin-bottom: 30px; }}
        .section h2 {{ color: #1a365d; border-bottom: 2px solid #1a365d; padding-bottom: 5px; }}
        .summary-grid {{ display: grid; grid-template-columns: repeat(3, 1fr); gap: 15px; margin-bottom: 20px; }}
        .summary-box {{ background: #f8f9fa; padding: 15px; border-radius: 5px; text-align: center; }}
        .summary-box .number {{ font-size: 28px; font-weight: bold; color: #1a365d; }}
        .summary-box .label {{ color: #666; }}
        table {{ width: 100%; border-collapse: collapse; margin-top: 10px; }}
        th, td {{ border: 1px solid #ddd; padding: 10px; text-align: left; }}
        th {{ background: #f8f9fa; }}
        .sensitizing {{ background: #d4edda; }}
        .resistant {{ background: #f8d7da; }}
        .neutral {{ background: #fff; }}
        .finding {{ background: #e7f3ff; padding: 10px; margin: 5px 0; border-left: 4px solid #1a365d; }}
        .implication {{ background: #fff3cd; padding: 10px; margin: 5px 0; border-left: 4px solid #ffc107; }}
        .testing {{ background: #f8f9fa; padding: 10px; margin: 5px 0; border-left: 4px solid #6c757d; }}
        .footer {{ margin-top: 40px; padding-top: 20px; border-top: 1px solid #ddd; font-size: 12px; color: #666; }}
        a {{ color: #007bff; text-decoration: none; }}
        a:hover {{ text-decoration: underline; }}
        .badge {{ display: inline-block; padding: 3px 8px; border-radius: 3px; font-size: 12px; }}
        .badge-success {{ background: #28a745; color: white; }}
        .badge-danger {{ background: #dc3545; color: white; }}
        .badge-warning {{ background: #ffc107; color: black; }}
    </style>
</head>
<body>
    <div class="header">
        <h1>OncoDB Analysis Report</h1>
        <p>Report ID: {report.report_id} | Generated: {report.generated_at[:10]}</p>
    </div>

    <div class="disclaimer">
        <strong>FOR RESEARCH USE ONLY - NOT FOR CLINICAL DECISION MAKING</strong><br>
        This report is provided for research and educational purposes only. Always consult qualified healthcare professionals for patient care decisions.
    </div>

    <div class="section">
        <h2>Sample Information</h2>
        <table>
            <tr><td><strong>Sample ID</strong></td><td>{report.sample_id or 'N/A'}</td><td><strong>Patient ID</strong></td><td>{report.patient_id or 'N/A'}</td></tr>
            <tr><td><strong>Tumor Type</strong></td><td>{report.tumor_type or 'Not specified'}</td><td><strong>Lab Source</strong></td><td>{report.detected_lab or 'N/A'}</td></tr>
            <tr><td><strong>File Format</strong></td><td>{report.file_format.upper() if report.file_format else 'N/A'}</td><td><strong>Confidence</strong></td><td>{report.confidence_level}</td></tr>
        </table>
    </div>

    <div class="section">
        <h2>Analysis Summary</h2>
        <div class="summary-grid">
            <div class="summary-box">
                <div class="number">{report.total_variants}</div>
                <div class="label">Total Variants</div>
            </div>
            <div class="summary-box">
                <div class="number">{report.total_fusions}</div>
                <div class="label">Gene Fusions</div>
            </div>
            <div class="summary-box">
                <div class="number">{report.total_cnas}</div>
                <div class="label">Copy Number Alterations</div>
            </div>
            <div class="summary-box">
                <div class="number">{report.matched_mutations}</div>
                <div class="label">Matched in Database</div>
            </div>
            <div class="summary-box">
                <div class="number">{len([d for d in report.drug_recommendations if d.score < 0])}</div>
                <div class="label">Drugs Sensitizing</div>
            </div>
            <div class="summary-box">
                <div class="number">{len([d for d in report.drug_recommendations if d.score >= 60])}</div>
                <div class="label">Drugs Resistant</div>
            </div>
        </div>
    </div>

    <div class="section">
        <h2>Key Findings</h2>
        {''.join(f'<div class="finding">{f}</div>' for f in report.key_findings)}
    </div>

    <div class="section">
        <h2>Mutation Details</h2>
        <table>
            <tr>
                <th>Gene</th>
                <th>Alteration</th>
                <th>Type</th>
                <th>Significance</th>
                <th>Sensitizing Drugs</th>
                <th>Resistance Drugs</th>
                <th>Resources</th>
            </tr>
            {''.join(self._mutation_row_html(m) for m in report.mutation_annotations)}
        </table>
    </div>

    <div class="section">
        <h2>Drug Recommendations</h2>
        <table>
            <tr>
                <th>Drug</th>
                <th>Score</th>
                <th>Level</th>
                <th>Interpretation</th>
                <th>Relevant Mutations</th>
            </tr>
            {''.join(self._drug_row_html(d) for d in report.drug_recommendations[:15])}
        </table>
    </div>

    <div class="section">
        <h2>Therapeutic Implications</h2>
        {''.join(f'<div class="implication">{t}</div>' for t in report.therapeutic_implications)}
    </div>

    <div class="section">
        <h2>Pathway Analysis</h2>
        <table>
            <tr><th>Pathway</th><th>Affected Genes</th></tr>
            {''.join(f"<tr><td>{p}</td><td>{', '.join(g)}</td></tr>" for p, g in report.affected_pathways.items())}
        </table>
    </div>

    <div class="section">
        <h2>Additional Testing Recommendations</h2>
        {''.join(f'<div class="testing">{s}</div>' for s in report.additional_testing)}
    </div>

    <div class="footer">
        <p><strong>OncoDB - Oncology Drug Resistance Database</strong></p>
        <p>Report generated for research purposes only. Not for clinical decision making.</p>
        <p>Data sources: Published literature, FDA drug labels, NCCN guidelines, ClinVar, COSMIC, OncoKB, CIViC, GeneCards</p>
    </div>
</body>
</html>"""

        return html

    def _mutation_row_html(self, m: MutationAnnotation) -> str:
        """Generate HTML table row for mutation"""
        sens = ", ".join(m.sensitizing_drugs[:3]) if m.sensitizing_drugs else "-"
        res = ", ".join(m.resistance_drugs[:3]) if m.resistance_drugs else "-"

        links = []
        if m.genecards_url:
            links.append(f'<a href="{m.genecards_url}" target="_blank">GeneCards</a>')
        if m.oncokb_url:
            links.append(f'<a href="{m.oncokb_url}" target="_blank">OncoKB</a>')
        if m.cosmic_url:
            links.append(f'<a href="{m.cosmic_url}" target="_blank">COSMIC</a>')

        sig_class = ""
        if m.sensitizing_drugs:
            sig_class = "sensitizing"
        elif m.resistance_drugs:
            sig_class = "resistant"

        return f"""<tr class="{sig_class}">
            <td><strong>{m.gene}</strong></td>
            <td>{m.protein_change}</td>
            <td>{m.variant_type}</td>
            <td>{m.clinical_significance[:50] if m.clinical_significance else 'VUS'}...</td>
            <td>{sens}</td>
            <td>{res}</td>
            <td>{' | '.join(links)}</td>
        </tr>"""

    def _drug_row_html(self, d: DrugRecommendation) -> str:
        """Generate HTML table row for drug recommendation"""

        if d.score < 0:
            row_class = "sensitizing"
            badge = '<span class="badge badge-success">Sensitive</span>'
        elif d.score >= 60:
            row_class = "resistant"
            badge = '<span class="badge badge-danger">Resistant</span>'
        else:
            row_class = "neutral"
            badge = '<span class="badge badge-warning">Variable</span>'

        mutations = []
        if d.sensitizing_mutations:
            mutations.extend([f"+{m}" for m in d.sensitizing_mutations[:2]])
        if d.resistance_mutations:
            mutations.extend([f"-{m}" for m in d.resistance_mutations[:2]])

        return f"""<tr class="{row_class}">
            <td><strong>{d.drug_name}</strong></td>
            <td>{d.score}</td>
            <td>{badge}</td>
            <td>{d.interpretation[:60]}...</td>
            <td>{', '.join(mutations) if mutations else 'None'}</td>
        </tr>"""


# Convenience function
def generate_analysis_report(interpretation_result: dict, **kwargs) -> AnalysisReport:
    """Generate comprehensive analysis report"""
    generator = ReportGenerator()
    return generator.generate_report(interpretation_result, **kwargs)
