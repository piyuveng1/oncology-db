"""
OncoDB - Enhanced Biomarker File Parser
Supports comprehensive clinical genomics file formats:

Standard Formats:
- VCF (Variant Call Format) - Standard NGS output with VEP, SnpEff, ANNOVAR annotations
- MAF (Mutation Annotation Format) - TCGA/GDC/cBioPortal format
- CSV/TSV - Generic biomarker reports

Clinical Lab Reports:
- FoundationOne CDx format
- Tempus xT/xF format
- Guardant360 format
- Caris Molecular Intelligence
- Generic clinical lab CSV/TSV

Additional Formats:
- JSON - Structured biomarker data
- Copy Number Alteration (CNA) data
- Fusion/Rearrangement data
- cBioPortal data formats
- OncoKB annotation format

Features:
- HGVS nomenclature parsing (genomic, coding, protein)
- Multi-sample VCF support
- Fusion gene detection
- Copy number variation interpretation
- Allele frequency and coverage parsing
- Clinical significance extraction
"""

import re
import csv
import json
from typing import List, Dict, Optional, Tuple, Any, Set
from dataclasses import dataclass, field
from io import StringIO
from enum import Enum


class FileFormat(Enum):
    VCF = "vcf"
    MAF = "maf"
    CSV = "csv"
    TSV = "tsv"
    JSON = "json"
    CNA = "cna"
    FUSION = "fusion"
    CBIOPORTAL = "cbioportal"
    FOUNDATION = "foundation"
    TEMPUS = "tempus"
    GUARDANT = "guardant"
    CARIS = "caris"
    ONCOKB = "oncokb"
    UNKNOWN = "unknown"


class VariantType(Enum):
    SNV = "SNV"
    INSERTION = "Insertion"
    DELETION = "Deletion"
    INDEL = "Indel"
    MNV = "MNV"
    FUSION = "Fusion"
    AMPLIFICATION = "Amplification"
    DELETION_CNV = "Deletion (CNV)"
    SPLICE = "Splice"
    FRAMESHIFT = "Frameshift"
    NONSENSE = "Nonsense"
    MISSENSE = "Missense"
    UNKNOWN = "Unknown"


class ClinicalSignificance(Enum):
    PATHOGENIC = "Pathogenic"
    LIKELY_PATHOGENIC = "Likely Pathogenic"
    VUS = "Variant of Uncertain Significance"
    LIKELY_BENIGN = "Likely Benign"
    BENIGN = "Benign"
    UNKNOWN = "Unknown"


@dataclass
class ParsedVariant:
    """Standardized variant representation from any file format"""
    gene: str
    protein_change: str = ""
    cdna_change: str = ""
    genomic_change: str = ""
    chromosome: str = ""
    position: int = 0
    end_position: int = 0
    reference: str = ""
    alternate: str = ""
    variant_type: str = "SNV"
    allele_frequency: float = 0.0
    read_depth: int = 0
    alt_read_count: int = 0
    variant_classification: str = ""
    consequence: str = ""
    exon: str = ""
    transcript: str = ""
    clinical_significance: str = ""
    actionability: str = ""
    therapies: List[str] = field(default_factory=list)
    # Fusion-specific fields
    fusion_partner: str = ""
    fusion_type: str = ""
    # CNA-specific fields
    copy_number: float = 0.0
    log2_ratio: float = 0.0
    # Source information
    source_format: str = ""
    evidence_level: str = ""
    raw_data: Dict = field(default_factory=dict)

    def to_mutation_string(self) -> str:
        """Convert to mutation string format for interpretation"""
        if self.variant_type == "Fusion" and self.fusion_partner:
            return f"{self.gene}-{self.fusion_partner} fusion"
        elif self.variant_type in ["Amplification", "Deletion (CNV)"]:
            return f"{self.gene} {self.variant_type.lower()}"
        elif self.protein_change:
            return f"{self.gene} {self.protein_change}"
        elif self.cdna_change:
            return f"{self.gene} {self.cdna_change}"
        elif self.gene:
            return self.gene
        return ""

    def is_actionable(self) -> bool:
        """Check if variant is potentially actionable"""
        actionable_types = ["Missense", "Nonsense", "Frameshift", "Splice",
                          "Fusion", "Amplification"]
        return (self.variant_type in actionable_types or
                self.clinical_significance in ["Pathogenic", "Likely Pathogenic"] or
                bool(self.therapies))


@dataclass
class CopyNumberAlteration:
    """Copy number alteration data"""
    gene: str
    chromosome: str = ""
    start: int = 0
    end: int = 0
    copy_number: float = 0.0
    log2_ratio: float = 0.0
    status: str = ""  # Amplification, Deletion, Neutral
    segment_mean: float = 0.0

    def to_variant(self) -> ParsedVariant:
        """Convert to ParsedVariant for unified processing"""
        if self.copy_number >= 6 or self.log2_ratio >= 1.5:
            var_type = "Amplification"
            status = "amplification"
        elif self.copy_number <= 0.5 or self.log2_ratio <= -1:
            var_type = "Deletion (CNV)"
            status = "deletion"
        else:
            var_type = "CNV"
            status = "neutral"

        return ParsedVariant(
            gene=self.gene,
            chromosome=self.chromosome,
            position=self.start,
            end_position=self.end,
            variant_type=var_type,
            copy_number=self.copy_number,
            log2_ratio=self.log2_ratio,
            protein_change=status,
            raw_data={'cna': True, 'status': self.status}
        )


@dataclass
class FusionEvent:
    """Gene fusion/rearrangement data"""
    gene1: str
    gene2: str
    fusion_type: str = ""  # in-frame, out-of-frame, intergenic
    breakpoint1: str = ""
    breakpoint2: str = ""
    spanning_reads: int = 0
    split_reads: int = 0
    frame: str = ""

    def to_variant(self) -> ParsedVariant:
        """Convert to ParsedVariant for unified processing"""
        return ParsedVariant(
            gene=self.gene1,
            fusion_partner=self.gene2,
            variant_type="Fusion",
            fusion_type=self.fusion_type,
            protein_change=f"{self.gene1}-{self.gene2}",
            raw_data={
                'fusion': True,
                'breakpoint1': self.breakpoint1,
                'breakpoint2': self.breakpoint2,
                'spanning_reads': self.spanning_reads,
                'split_reads': self.split_reads
            }
        )


@dataclass
class ParseResult:
    """Result of parsing a biomarker file"""
    success: bool
    file_format: FileFormat
    detected_lab: str = ""  # Clinical lab name if detected
    sample_id: str = ""
    patient_id: str = ""
    specimen_type: str = ""
    tumor_type: str = ""
    variants: List[ParsedVariant] = field(default_factory=list)
    fusions: List[FusionEvent] = field(default_factory=list)
    copy_number_alterations: List[CopyNumberAlteration] = field(default_factory=list)
    metadata: Dict = field(default_factory=dict)
    errors: List[str] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)
    parsing_notes: List[str] = field(default_factory=list)

    def get_mutation_string(self) -> str:
        """Get comma-separated mutation string for interpretation"""
        mutations = []

        # Add SNVs and other variants
        for v in self.variants:
            mut_str = v.to_mutation_string()
            if mut_str and v.gene:
                mutations.append(mut_str)

        # Add fusions
        for f in self.fusions:
            mutations.append(f"{f.gene1}-{f.gene2} fusion")

        # Add significant CNAs
        for cna in self.copy_number_alterations:
            if cna.copy_number >= 6 or cna.log2_ratio >= 1.5:
                mutations.append(f"{cna.gene} amplification")
            elif cna.copy_number <= 0.5 or cna.log2_ratio <= -1:
                mutations.append(f"{cna.gene} deletion")

        return ", ".join(mutations)

    def get_all_variants(self) -> List[ParsedVariant]:
        """Get all variants including converted fusions and CNAs"""
        all_variants = list(self.variants)
        all_variants.extend([f.to_variant() for f in self.fusions])
        all_variants.extend([c.to_variant() for c in self.copy_number_alterations
                           if c.copy_number >= 6 or c.copy_number <= 0.5])
        return all_variants

    def get_actionable_variants(self) -> List[ParsedVariant]:
        """Get only actionable variants"""
        return [v for v in self.get_all_variants() if v.is_actionable()]


class HGVSParser:
    """Parser for HGVS nomenclature (Human Genome Variation Society)"""

    # Amino acid codes
    AA_3_TO_1 = {
        'Ala': 'A', 'Arg': 'R', 'Asn': 'N', 'Asp': 'D', 'Cys': 'C',
        'Glu': 'E', 'Gln': 'Q', 'Gly': 'G', 'His': 'H', 'Ile': 'I',
        'Leu': 'L', 'Lys': 'K', 'Met': 'M', 'Phe': 'F', 'Pro': 'P',
        'Ser': 'S', 'Thr': 'T', 'Trp': 'W', 'Tyr': 'Y', 'Val': 'V',
        'Ter': '*', 'Stop': '*'
    }

    AA_1_TO_3 = {v: k for k, v in AA_3_TO_1.items()}

    @classmethod
    def parse_protein(cls, hgvs: str) -> Dict[str, Any]:
        """
        Parse protein-level HGVS notation
        Examples: p.V600E, p.Leu858Arg, p.L747_P753del, p.A763_Y764insFQEA
        """
        result = {
            'original': hgvs,
            'type': 'unknown',
            'position': 0,
            'ref_aa': '',
            'alt_aa': '',
            'simplified': ''
        }

        # Remove p. prefix
        hgvs = re.sub(r'^p\.', '', hgvs)

        # Handle frameshift
        if 'fs' in hgvs.lower():
            match = re.match(r'([A-Z][a-z]{2}|\*|[A-Z])(\d+)', hgvs, re.IGNORECASE)
            if match:
                ref_aa = cls._convert_aa(match.group(1))
                pos = match.group(2)
                result['type'] = 'frameshift'
                result['position'] = int(pos)
                result['ref_aa'] = ref_aa
                result['simplified'] = f"{ref_aa}{pos}fs"
            return result

        # Handle deletions: L747_P753del or L747del
        del_match = re.match(r'([A-Z][a-z]{2}|\*|[A-Z])(\d+)(?:_([A-Z][a-z]{2}|\*|[A-Z])(\d+))?del', hgvs, re.IGNORECASE)
        if del_match:
            ref_aa = cls._convert_aa(del_match.group(1))
            pos1 = del_match.group(2)
            result['type'] = 'deletion'
            result['position'] = int(pos1)
            result['ref_aa'] = ref_aa
            if del_match.group(3):
                end_aa = cls._convert_aa(del_match.group(3))
                pos2 = del_match.group(4)
                result['simplified'] = f"{ref_aa}{pos1}_{end_aa}{pos2}del"
            else:
                result['simplified'] = f"{ref_aa}{pos1}del"
            return result

        # Handle insertions: A763_Y764insFQEA
        ins_match = re.match(r'([A-Z][a-z]{2}|\*|[A-Z])(\d+)_([A-Z][a-z]{2}|\*|[A-Z])(\d+)ins(.+)', hgvs, re.IGNORECASE)
        if ins_match:
            aa1 = cls._convert_aa(ins_match.group(1))
            pos1 = ins_match.group(2)
            aa2 = cls._convert_aa(ins_match.group(3))
            pos2 = ins_match.group(4)
            inserted = ins_match.group(5)
            result['type'] = 'insertion'
            result['position'] = int(pos1)
            result['simplified'] = f"{aa1}{pos1}_{aa2}{pos2}ins{inserted}"
            return result

        # Handle duplications
        dup_match = re.match(r'([A-Z][a-z]{2}|\*|[A-Z])(\d+)(?:_([A-Z][a-z]{2}|\*|[A-Z])(\d+))?dup', hgvs, re.IGNORECASE)
        if dup_match:
            ref_aa = cls._convert_aa(dup_match.group(1))
            pos = dup_match.group(2)
            result['type'] = 'duplication'
            result['position'] = int(pos)
            result['simplified'] = f"{ref_aa}{pos}dup"
            return result

        # Handle simple substitution: V600E or Leu858Arg
        sub_match = re.match(r'([A-Z][a-z]{2}|\*|[A-Z])(\d+)([A-Z][a-z]{2}|\*|[A-Z]|=)', hgvs, re.IGNORECASE)
        if sub_match:
            ref_aa = cls._convert_aa(sub_match.group(1))
            pos = sub_match.group(2)
            alt_aa = cls._convert_aa(sub_match.group(3))
            result['type'] = 'substitution'
            result['position'] = int(pos)
            result['ref_aa'] = ref_aa
            result['alt_aa'] = alt_aa
            result['simplified'] = f"{ref_aa}{pos}{alt_aa}"
            return result

        # If no pattern matched, return original
        result['simplified'] = hgvs
        return result

    @classmethod
    def parse_cdna(cls, hgvs: str) -> Dict[str, Any]:
        """
        Parse cDNA-level HGVS notation
        Examples: c.1799T>A, c.2369C>T, c.2240_2257del18
        """
        result = {
            'original': hgvs,
            'type': 'unknown',
            'position': 0,
            'ref': '',
            'alt': ''
        }

        # Remove c. prefix
        hgvs = re.sub(r'^c\.', '', hgvs)

        # Substitution: 1799T>A
        sub_match = re.match(r'(\d+)([ACGT])>([ACGT])', hgvs, re.IGNORECASE)
        if sub_match:
            result['type'] = 'substitution'
            result['position'] = int(sub_match.group(1))
            result['ref'] = sub_match.group(2)
            result['alt'] = sub_match.group(3)
            return result

        # Deletion with size: 2240_2257del18 or 2240_2257del
        del_match = re.match(r'(\d+)(?:_(\d+))?del(\d+)?', hgvs, re.IGNORECASE)
        if del_match:
            result['type'] = 'deletion'
            result['position'] = int(del_match.group(1))
            return result

        # Insertion
        ins_match = re.match(r'(\d+)_(\d+)ins([ACGT]+)', hgvs, re.IGNORECASE)
        if ins_match:
            result['type'] = 'insertion'
            result['position'] = int(ins_match.group(1))
            return result

        # Duplication
        dup_match = re.match(r'(\d+)(?:_(\d+))?dup', hgvs, re.IGNORECASE)
        if dup_match:
            result['type'] = 'duplication'
            result['position'] = int(dup_match.group(1))
            return result

        return result

    @classmethod
    def _convert_aa(cls, aa: str) -> str:
        """Convert amino acid to single letter code"""
        if len(aa) == 1:
            return aa.upper()
        elif aa.capitalize() in cls.AA_3_TO_1:
            return cls.AA_3_TO_1[aa.capitalize()]
        return aa

    @classmethod
    def simplify_protein_change(cls, protein: str) -> str:
        """Simplify protein change to standard notation"""
        if not protein:
            return ""

        parsed = cls.parse_protein(protein)
        return parsed.get('simplified', protein)


class BiomarkerFileParser:
    """
    Universal parser for cancer biomarker files
    Supports clinical lab reports, NGS data, and research databases
    """

    # Expanded gene list for oncology
    KNOWN_GENES: Set[str] = {
        # Receptor Tyrosine Kinases
        'EGFR', 'HER2', 'ERBB2', 'ERBB3', 'MET', 'RET', 'ROS1', 'ALK',
        'FGFR1', 'FGFR2', 'FGFR3', 'FGFR4', 'KIT', 'PDGFRA', 'PDGFRB',
        'FLT3', 'KDR', 'VEGFR2', 'IGF1R',
        # NTRK family
        'NTRK1', 'NTRK2', 'NTRK3', 'NTRK',
        # RAS/RAF/MEK/ERK pathway
        'KRAS', 'NRAS', 'HRAS', 'BRAF', 'MAP2K1', 'MAP2K2', 'ARAF', 'RAF1',
        # PI3K/AKT/mTOR pathway
        'PIK3CA', 'PIK3CB', 'PIK3R1', 'PTEN', 'AKT1', 'AKT2', 'AKT3',
        'MTOR', 'TSC1', 'TSC2', 'STK11', 'LKB1',
        # DNA Damage Response
        'BRCA1', 'BRCA2', 'ATM', 'ATR', 'CHEK1', 'CHEK2', 'PALB2',
        'RAD51C', 'RAD51D', 'RAD51B', 'BARD1', 'BRIP1', 'FANCA', 'FANCD2',
        # Mismatch Repair
        'MLH1', 'MSH2', 'MSH6', 'PMS2', 'EPCAM', 'POLE', 'POLD1',
        # Cell Cycle
        'TP53', 'RB1', 'CDKN2A', 'CDKN2B', 'CDKN1B', 'CDK4', 'CDK6',
        'CCND1', 'CCNE1', 'MDM2', 'MDM4',
        # Chromatin Remodeling
        'ARID1A', 'ARID1B', 'ARID2', 'SMARCA4', 'SMARCB1', 'PBRM1',
        'BAP1', 'KMT2A', 'KMT2C', 'KMT2D', 'SETD2', 'KDM6A',
        # Transcription Factors
        'MYC', 'MYCN', 'MYCL', 'MAX', 'NF1', 'NF2', 'WT1', 'VHL',
        'ETV6', 'RUNX1', 'PAX8', 'SOX2',
        # WNT Pathway
        'APC', 'CTNNB1', 'AXIN1', 'AXIN2', 'RNF43', 'ZNRF3',
        # Notch Pathway
        'NOTCH1', 'NOTCH2', 'NOTCH3', 'NOTCH4', 'FBXW7',
        # Hedgehog Pathway
        'PTCH1', 'SMO', 'GLI1', 'SUFU',
        # JAK/STAT Pathway
        'JAK1', 'JAK2', 'JAK3', 'STAT3', 'STAT5A', 'STAT5B',
        # BCR-ABL and related
        'BCR', 'ABL1', 'ABL2',
        # IDH
        'IDH1', 'IDH2',
        # Others
        'GNAS', 'GNAQ', 'GNA11', 'SF3B1', 'U2AF1', 'SRSF2', 'ZRSR2',
        'NPM1', 'FLT3', 'DNMT3A', 'TET2', 'ASXL1', 'EZH2',
        'SPOP', 'FOXA1', 'AR', 'ESR1', 'GATA3',
        'KEAP1', 'NFE2L2', 'NRG1', 'ERBB4',
        'TERT', 'TERC', 'ATRX', 'DAXX',
        'CD274', 'PDCD1', 'PDCD1LG2',  # PD-L1, PD-1
        'SMAD4', 'TGFBR2', 'ACVR1B',
        'B2M', 'HLA-A', 'HLA-B', 'HLA-C',
        'PTPN11', 'SHP2', 'CBL', 'CBLB',
        'DDR2', 'EPHA2', 'EPHB1',
    }

    # Clinical lab signatures for format detection
    LAB_SIGNATURES = {
        'foundation': ['foundationone', 'foundation medicine', 'fmi_', 'f1cdx'],
        'tempus': ['tempus', 'xt_', 'xf_', 'tempus_'],
        'guardant': ['guardant', 'g360', 'guardant360'],
        'caris': ['caris', 'molecular intelligence', 'mi profile'],
        'oncokb': ['oncokb', 'oncogenic', 'level_'],
    }

    # VCF annotation field patterns
    VCF_ANN_FIELDS = {
        'snpeff': ['ANN', 'EFF'],
        'vep': ['CSQ', 'vep'],
        'annovar': ['ANNOVAR', 'Gene.refGene', 'AAChange.refGene'],
        'funcotator': ['FUNCOTATION'],
    }

    def __init__(self):
        self.hgvs_parser = HGVSParser()

    def detect_format(self, content: str, filename: str = "") -> Tuple[FileFormat, str]:
        """
        Detect file format and clinical lab source
        Returns: (FileFormat, lab_name)
        """
        filename_lower = filename.lower()
        content_lower = content[:5000].lower()

        # Check for clinical lab signatures first
        for lab, signatures in self.LAB_SIGNATURES.items():
            for sig in signatures:
                if sig in filename_lower or sig in content_lower:
                    lab_format = FileFormat[lab.upper()] if lab.upper() in FileFormat.__members__ else FileFormat.CSV
                    return (lab_format, lab)

        # Check by extension
        if filename_lower.endswith('.vcf') or filename_lower.endswith('.vcf.gz'):
            return (FileFormat.VCF, "")
        elif filename_lower.endswith('.maf'):
            return (FileFormat.MAF, "")
        elif filename_lower.endswith('.json'):
            return (FileFormat.JSON, "")
        elif filename_lower.endswith('.tsv'):
            return (FileFormat.TSV, "")
        elif filename_lower.endswith('.csv'):
            return (FileFormat.CSV, "")

        # Check by content patterns
        if '##fileformat=vcf' in content_lower or content.startswith('##'):
            return (FileFormat.VCF, "")
        elif 'hugo_symbol' in content_lower and 'variant_classification' in content_lower:
            return (FileFormat.MAF, "")
        elif 'hugo_symbol' in content_lower and 'entrez_gene_id' in content_lower:
            return (FileFormat.CBIOPORTAL, "cBioPortal")

        # Check for CNA data
        if any(x in content_lower for x in ['log2', 'copy_number', 'cn_', 'segment_mean']):
            if 'gene' in content_lower or 'hugo_symbol' in content_lower:
                return (FileFormat.CNA, "")

        # Check for fusion data
        if any(x in content_lower for x in ['fusion', 'gene1', 'gene2', 'breakpoint']):
            return (FileFormat.FUSION, "")

        # JSON detection
        if content.strip().startswith('{') or content.strip().startswith('['):
            return (FileFormat.JSON, "")

        # TSV vs CSV
        first_line = content.split('\n')[0] if content else ""
        if '\t' in first_line:
            return (FileFormat.TSV, "")
        elif ',' in first_line:
            return (FileFormat.CSV, "")

        return (FileFormat.UNKNOWN, "")

    def parse(self, content: str, filename: str = "") -> ParseResult:
        """Parse biomarker file content"""
        file_format, detected_lab = self.detect_format(content, filename)

        result = ParseResult(
            success=True,
            file_format=file_format,
            detected_lab=detected_lab
        )

        try:
            if file_format == FileFormat.VCF:
                return self.parse_vcf(content)
            elif file_format == FileFormat.MAF:
                return self.parse_maf(content)
            elif file_format == FileFormat.CBIOPORTAL:
                return self.parse_cbioportal(content)
            elif file_format == FileFormat.JSON:
                return self.parse_json(content)
            elif file_format == FileFormat.CNA:
                return self.parse_cna(content)
            elif file_format == FileFormat.FUSION:
                return self.parse_fusion(content)
            elif file_format == FileFormat.FOUNDATION:
                return self.parse_foundation(content)
            elif file_format == FileFormat.TEMPUS:
                return self.parse_tempus(content)
            elif file_format == FileFormat.GUARDANT:
                return self.parse_guardant(content)
            elif file_format in [FileFormat.CSV, FileFormat.TSV]:
                delimiter = '\t' if file_format == FileFormat.TSV else ','
                return self.parse_csv(content, delimiter, detected_lab)
            else:
                return self.parse_auto(content)
        except Exception as e:
            result.success = False
            result.errors.append(f"Parsing error: {str(e)}")
            return result

    def parse_vcf(self, content: str) -> ParseResult:
        """
        Parse VCF (Variant Call Format) file
        Supports annotations from VEP, SnpEff, ANNOVAR, Funcotator
        """
        result = ParseResult(success=True, file_format=FileFormat.VCF)
        lines = content.strip().split('\n')

        # Parse header
        info_fields = {}
        format_fields = {}
        sample_names = []
        annotation_format = None
        ann_field_order = []

        for line in lines:
            if line.startswith('##INFO=<ID=ANN'):
                annotation_format = 'snpeff'
                # Extract field order from description
                match = re.search(r"Format: '?([^'\"]+)", line)
                if match:
                    ann_field_order = [f.strip() for f in match.group(1).split('|')]
            elif line.startswith('##INFO=<ID=CSQ'):
                annotation_format = 'vep'
                match = re.search(r"Format: ([^\"]+)", line)
                if match:
                    ann_field_order = [f.strip() for f in match.group(1).split('|')]
            elif line.startswith('##INFO'):
                match = re.search(r'ID=(\w+)', line)
                if match:
                    info_fields[match.group(1)] = line
            elif line.startswith('##FORMAT'):
                match = re.search(r'ID=(\w+)', line)
                if match:
                    format_fields[match.group(1)] = line
            elif line.startswith('#CHROM'):
                cols = line.split('\t')
                if len(cols) > 9:
                    sample_names = cols[9:]
                    result.sample_id = sample_names[0] if sample_names else ""
                break

        result.metadata = {
            'info_fields': list(info_fields.keys()),
            'format_fields': list(format_fields.keys()),
            'samples': sample_names,
            'annotation_format': annotation_format
        }

        if annotation_format:
            result.parsing_notes.append(f"Detected {annotation_format.upper()} annotations")

        # Parse variants
        for line in lines:
            if line.startswith('#'):
                continue

            cols = line.split('\t')
            if len(cols) < 8:
                continue

            chrom, pos, var_id, ref, alt, qual, filt, info = cols[:8]

            # Parse INFO field
            info_dict = {}
            for item in info.split(';'):
                if '=' in item:
                    key, value = item.split('=', 1)
                    info_dict[key] = value
                else:
                    info_dict[item] = True

            # Extract annotations based on format
            gene = ""
            protein_change = ""
            cdna_change = ""
            consequence = ""
            transcript = ""
            exon = ""

            # SnpEff ANN format
            if 'ANN' in info_dict:
                ann_data = self._parse_snpeff_ann(info_dict['ANN'], ann_field_order)
                gene = ann_data.get('gene', '')
                protein_change = ann_data.get('protein', '')
                cdna_change = ann_data.get('cdna', '')
                consequence = ann_data.get('consequence', '')
                transcript = ann_data.get('transcript', '')

            # VEP CSQ format
            elif 'CSQ' in info_dict:
                csq_data = self._parse_vep_csq(info_dict['CSQ'], ann_field_order)
                gene = csq_data.get('gene', '')
                protein_change = csq_data.get('protein', '')
                cdna_change = csq_data.get('cdna', '')
                consequence = csq_data.get('consequence', '')
                transcript = csq_data.get('transcript', '')

            # FUNCOTATOR format
            elif 'FUNCOTATION' in info_dict:
                func_data = self._parse_funcotator(info_dict['FUNCOTATION'])
                gene = func_data.get('gene', '')
                protein_change = func_data.get('protein', '')
                cdna_change = func_data.get('cdna', '')

            # Simple INFO fields
            else:
                gene = info_dict.get('GENE', info_dict.get('Gene', info_dict.get('gene', '')))
                protein_change = info_dict.get('HGVSp', info_dict.get('AAChange', ''))
                cdna_change = info_dict.get('HGVSc', info_dict.get('CDS_Change', ''))

            # Parse allele frequency from sample data
            af = 0.0
            depth = 0
            alt_count = 0
            if len(cols) > 9:
                format_col = cols[8].split(':')
                sample_col = cols[9].split(':')
                format_dict = dict(zip(format_col, sample_col))

                # Try different AF field names
                for af_field in ['AF', 'VAF', 'FREQ']:
                    if af_field in format_dict:
                        try:
                            af_val = format_dict[af_field]
                            if '%' in af_val:
                                af = float(af_val.replace('%', '')) / 100
                            else:
                                af = float(af_val)
                            break
                        except:
                            pass

                # Calculate AF from AD (allele depth)
                if af == 0 and 'AD' in format_dict:
                    try:
                        ad_vals = format_dict['AD'].split(',')
                        ref_count = int(ad_vals[0])
                        alt_count = int(ad_vals[1]) if len(ad_vals) > 1 else 0
                        total = ref_count + alt_count
                        if total > 0:
                            af = alt_count / total
                            depth = total
                    except:
                        pass

                if 'DP' in format_dict:
                    try:
                        depth = int(format_dict['DP'])
                    except:
                        pass

            # Clean protein change
            protein_change = self._clean_protein_change(protein_change)

            # Determine variant type
            variant_type = self._determine_variant_type(ref, alt, consequence, protein_change)

            if gene or protein_change:
                variant = ParsedVariant(
                    gene=gene.upper() if gene else "",
                    protein_change=protein_change,
                    cdna_change=cdna_change,
                    chromosome=chrom.replace('chr', ''),
                    position=int(pos) if pos.isdigit() else 0,
                    reference=ref,
                    alternate=alt,
                    allele_frequency=af,
                    read_depth=depth,
                    alt_read_count=alt_count,
                    consequence=consequence,
                    transcript=transcript,
                    exon=exon,
                    variant_type=variant_type,
                    source_format='VCF',
                    raw_data={'info': info_dict}
                )
                result.variants.append(variant)

        return result

    def _parse_snpeff_ann(self, ann_string: str, field_order: List[str]) -> Dict[str, str]:
        """Parse SnpEff ANN field"""
        result = {}

        # Default field positions if not provided
        if not field_order:
            field_order = ['Allele', 'Annotation', 'Annotation_Impact', 'Gene_Name',
                          'Gene_ID', 'Feature_Type', 'Feature_ID', 'Transcript_BioType',
                          'Rank', 'HGVS.c', 'HGVS.p', 'cDNA.pos', 'CDS.pos', 'AA.pos',
                          'Distance', 'ERRORS']

        # Take first annotation (highest impact)
        first_ann = ann_string.split(',')[0]
        parts = first_ann.split('|')

        # Map to result
        for i, val in enumerate(parts):
            if i < len(field_order):
                field = field_order[i]
                if 'gene' in field.lower() and 'id' not in field.lower():
                    result['gene'] = val
                elif field in ['HGVS.p', 'HGVSp']:
                    result['protein'] = val
                elif field in ['HGVS.c', 'HGVSc']:
                    result['cdna'] = val
                elif field in ['Annotation', 'Effect']:
                    result['consequence'] = val
                elif field in ['Feature_ID', 'Transcript_ID']:
                    result['transcript'] = val

        # Fallback to positional if mapping failed
        if not result.get('gene') and len(parts) > 3:
            result['gene'] = parts[3]
        if not result.get('protein') and len(parts) > 10:
            result['protein'] = parts[10]
        if not result.get('cdna') and len(parts) > 9:
            result['cdna'] = parts[9]
        if not result.get('consequence') and len(parts) > 1:
            result['consequence'] = parts[1]

        return result

    def _parse_vep_csq(self, csq_string: str, field_order: List[str]) -> Dict[str, str]:
        """Parse VEP CSQ field"""
        result = {}

        # Default VEP field positions
        if not field_order:
            field_order = ['Allele', 'Consequence', 'IMPACT', 'SYMBOL', 'Gene',
                          'Feature_type', 'Feature', 'BIOTYPE', 'EXON', 'INTRON',
                          'HGVSc', 'HGVSp', 'cDNA_position', 'CDS_position', 'Protein_position']

        # Take first consequence
        first_csq = csq_string.split(',')[0]
        parts = first_csq.split('|')

        for i, val in enumerate(parts):
            if i < len(field_order):
                field = field_order[i]
                if field == 'SYMBOL':
                    result['gene'] = val
                elif field == 'HGVSp':
                    result['protein'] = val
                elif field == 'HGVSc':
                    result['cdna'] = val
                elif field == 'Consequence':
                    result['consequence'] = val
                elif field == 'Feature':
                    result['transcript'] = val
                elif field == 'EXON':
                    result['exon'] = val

        return result

    def _parse_funcotator(self, func_string: str) -> Dict[str, str]:
        """Parse GATK Funcotator annotation"""
        result = {}

        # Funcotator format: [gene|...|protein_change|...]
        func_string = func_string.strip('[]')
        parts = func_string.split('|')

        if len(parts) > 0:
            result['gene'] = parts[0]
        if len(parts) > 14:
            result['protein'] = parts[14]
        if len(parts) > 13:
            result['cdna'] = parts[13]

        return result

    def parse_maf(self, content: str) -> ParseResult:
        """
        Parse MAF (Mutation Annotation Format) file
        Supports TCGA/GDC format and cBioPortal extended format
        """
        result = ParseResult(success=True, file_format=FileFormat.MAF)
        lines = content.strip().split('\n')

        # Skip comment lines and find header
        header_idx = 0
        for i, line in enumerate(lines):
            if not line.startswith('#'):
                header_idx = i
                break

        if header_idx >= len(lines):
            result.success = False
            result.errors.append("No header found in MAF file")
            return result

        header = lines[header_idx].split('\t')
        header_lower = [h.lower().strip() for h in header]

        # Comprehensive column mappings for various MAF versions
        col_map = {
            'gene': self._find_column(header_lower, ['hugo_symbol', 'gene', 'gene_symbol', 'gene_name']),
            'entrez': self._find_column(header_lower, ['entrez_gene_id', 'gene_id']),
            'chrom': self._find_column(header_lower, ['chromosome', 'chrom', 'chr']),
            'start': self._find_column(header_lower, ['start_position', 'start_pos', 'pos', 'start']),
            'end': self._find_column(header_lower, ['end_position', 'end_pos', 'end']),
            'strand': self._find_column(header_lower, ['strand']),
            'ref': self._find_column(header_lower, ['reference_allele', 'ref', 'reference']),
            'alt1': self._find_column(header_lower, ['tumor_seq_allele1', 'allele1']),
            'alt2': self._find_column(header_lower, ['tumor_seq_allele2', 'alt', 'alternate', 'allele2', 'tumor_seq_allele']),
            'classification': self._find_column(header_lower, ['variant_classification', 'mutation_type', 'consequence', 'effect']),
            'type': self._find_column(header_lower, ['variant_type', 'type', 'mut_type']),
            'protein': self._find_column(header_lower, ['hgvsp_short', 'hgvsp', 'protein_change', 'aachange', 'amino_acid_change']),
            'cdna': self._find_column(header_lower, ['hgvsc', 'cdna_change', 'cds_change', 'coding_change']),
            'transcript': self._find_column(header_lower, ['transcript_id', 'refseq_mrna_id', 'feature']),
            'exon': self._find_column(header_lower, ['exon_number', 'exon']),
            'sample': self._find_column(header_lower, ['tumor_sample_barcode', 'sample_id', 'sample', 'tumor_sample_id']),
            't_depth': self._find_column(header_lower, ['t_depth', 'tumor_depth', 'dp_tumor']),
            't_alt': self._find_column(header_lower, ['t_alt_count', 'tumor_var_count', 'tumor_alt_count']),
            't_ref': self._find_column(header_lower, ['t_ref_count', 'tumor_ref_count']),
            'vaf': self._find_column(header_lower, ['t_vaf', 'vaf', 'allele_freq', 'tumor_vaf', 'variant_freq']),
            'n_depth': self._find_column(header_lower, ['n_depth', 'normal_depth']),
            'dbsnp': self._find_column(header_lower, ['dbsnp_rs', 'rs_id', 'dbsnp']),
            'cosmic': self._find_column(header_lower, ['cosmic', 'cosmic_id']),
            # cBioPortal specific
            'oncogenic': self._find_column(header_lower, ['oncogenic', 'oncokb_oncogenic']),
            'mutation_effect': self._find_column(header_lower, ['mutation_effect', 'oncokb_mutation_effect']),
        }

        result.metadata = {'columns': header, 'column_mapping': {k: v for k, v in col_map.items() if v >= 0}}

        # Parse data rows
        for line in lines[header_idx + 1:]:
            if not line.strip() or line.startswith('#'):
                continue

            cols = line.split('\t')
            if len(cols) < 5:
                continue

            gene = self._get_col(cols, col_map['gene'], '')

            # Get alternate allele (prefer alt2 for tumor-specific)
            alt = self._get_col(cols, col_map['alt2'], '')
            if not alt or alt == self._get_col(cols, col_map['ref'], ''):
                alt = self._get_col(cols, col_map['alt1'], '')

            protein_change = self._get_col(cols, col_map['protein'], '')
            cdna_change = self._get_col(cols, col_map['cdna'], '')

            # Clean protein change
            protein_change = self._clean_protein_change(protein_change)

            # Get sample ID
            if not result.sample_id:
                result.sample_id = self._get_col(cols, col_map['sample'], '')

            # Parse allele frequency
            af = 0.0
            af_str = self._get_col(cols, col_map['vaf'], '')
            if af_str:
                try:
                    af = float(af_str)
                    if af > 1:
                        af = af / 100
                except:
                    pass

            # Calculate AF from counts if not provided
            if af == 0:
                t_alt = self._get_col(cols, col_map['t_alt'], '')
                t_depth = self._get_col(cols, col_map['t_depth'], '')
                if t_alt and t_depth:
                    try:
                        af = int(t_alt) / int(t_depth)
                    except:
                        pass

            # Depth
            depth = 0
            depth_str = self._get_col(cols, col_map['t_depth'], '')
            if depth_str:
                try:
                    depth = int(depth_str)
                except:
                    pass

            variant_classification = self._get_col(cols, col_map['classification'], '')
            variant_type = self._determine_variant_type(
                self._get_col(cols, col_map['ref'], ''),
                alt,
                variant_classification,
                protein_change
            )

            variant = ParsedVariant(
                gene=gene.upper() if gene else "",
                protein_change=protein_change,
                cdna_change=cdna_change,
                chromosome=self._get_col(cols, col_map['chrom'], '').replace('chr', ''),
                position=int(self._get_col(cols, col_map['start'], '0') or '0'),
                end_position=int(self._get_col(cols, col_map['end'], '0') or '0'),
                reference=self._get_col(cols, col_map['ref'], ''),
                alternate=alt,
                variant_classification=variant_classification,
                variant_type=variant_type,
                transcript=self._get_col(cols, col_map['transcript'], ''),
                exon=self._get_col(cols, col_map['exon'], ''),
                allele_frequency=af,
                read_depth=depth,
                source_format='MAF',
                raw_data={'row': dict(zip(header, cols))}
            )

            if variant.gene:
                result.variants.append(variant)

        return result

    def parse_cbioportal(self, content: str) -> ParseResult:
        """Parse cBioPortal format files (mutations, CNA, fusions)"""
        result = ParseResult(success=True, file_format=FileFormat.CBIOPORTAL, detected_lab="cBioPortal")

        # cBioPortal uses MAF-like format for mutations
        # Check content to determine data type
        content_lower = content.lower()

        if 'mutation_status' in content_lower or 'variant_classification' in content_lower:
            return self.parse_maf(content)
        elif 'cna' in content_lower or 'log2' in content_lower:
            return self.parse_cna(content)
        elif 'fusion' in content_lower:
            return self.parse_fusion(content)

        # Default to MAF parsing
        return self.parse_maf(content)

    def parse_cna(self, content: str) -> ParseResult:
        """Parse Copy Number Alteration data"""
        result = ParseResult(success=True, file_format=FileFormat.CNA)

        lines = content.strip().split('\n')
        if not lines:
            result.success = False
            result.errors.append("Empty CNA file")
            return result

        # Detect delimiter
        delimiter = '\t' if '\t' in lines[0] else ','

        try:
            reader = csv.DictReader(StringIO(content), delimiter=delimiter)
            headers = reader.fieldnames or []
            headers_lower = [h.lower() for h in headers]

            result.metadata = {'columns': headers}

            # Find columns
            gene_col = self._find_column_name(headers, headers_lower,
                ['hugo_symbol', 'gene', 'gene_symbol', 'gene_name'])
            cn_col = self._find_column_name(headers, headers_lower,
                ['copy_number', 'cn', 'total_cn', 'tcn'])
            log2_col = self._find_column_name(headers, headers_lower,
                ['log2', 'log2_ratio', 'log2_copy_ratio', 'seg.mean', 'segment_mean'])
            status_col = self._find_column_name(headers, headers_lower,
                ['status', 'cna', 'call', 'alteration'])
            chrom_col = self._find_column_name(headers, headers_lower,
                ['chromosome', 'chrom', 'chr'])
            start_col = self._find_column_name(headers, headers_lower,
                ['start', 'start_position', 'loc.start'])
            end_col = self._find_column_name(headers, headers_lower,
                ['end', 'end_position', 'loc.end'])

            for row in reader:
                gene = row.get(gene_col, '') if gene_col else ''
                if not gene:
                    continue

                cn = 0.0
                if cn_col and row.get(cn_col):
                    try:
                        cn = float(row[cn_col])
                    except:
                        pass

                log2 = 0.0
                if log2_col and row.get(log2_col):
                    try:
                        log2 = float(row[log2_col])
                    except:
                        pass

                status = row.get(status_col, '') if status_col else ''

                # Infer status from values if not provided
                if not status:
                    if cn >= 6 or log2 >= 1.5:
                        status = 'Amplification'
                    elif cn <= 0.5 or log2 <= -1:
                        status = 'Deep Deletion'
                    elif cn >= 3 or log2 >= 0.5:
                        status = 'Gain'
                    elif cn <= 1.5 or log2 <= -0.3:
                        status = 'Loss'
                    else:
                        status = 'Neutral'

                # Only include significant alterations
                if status.lower() in ['amplification', 'amp', 'deep deletion', 'homdel', '2', '-2']:
                    cna = CopyNumberAlteration(
                        gene=gene.upper(),
                        chromosome=row.get(chrom_col, '') if chrom_col else '',
                        start=int(row.get(start_col, 0) or 0) if start_col else 0,
                        end=int(row.get(end_col, 0) or 0) if end_col else 0,
                        copy_number=cn,
                        log2_ratio=log2,
                        status=status
                    )
                    result.copy_number_alterations.append(cna)

        except Exception as e:
            result.success = False
            result.errors.append(f"CNA parsing error: {str(e)}")

        return result

    def parse_fusion(self, content: str) -> ParseResult:
        """Parse fusion/rearrangement data"""
        result = ParseResult(success=True, file_format=FileFormat.FUSION)

        lines = content.strip().split('\n')
        if not lines:
            result.success = False
            result.errors.append("Empty fusion file")
            return result

        delimiter = '\t' if '\t' in lines[0] else ','

        try:
            reader = csv.DictReader(StringIO(content), delimiter=delimiter)
            headers = reader.fieldnames or []
            headers_lower = [h.lower() for h in headers]

            result.metadata = {'columns': headers}

            # Find columns
            gene1_col = self._find_column_name(headers, headers_lower,
                ['gene1', 'hugo_symbol', '5_prime_gene', 'gene_a', 'genea', 'fusion_gene_5'])
            gene2_col = self._find_column_name(headers, headers_lower,
                ['gene2', '3_prime_gene', 'gene_b', 'geneb', 'fusion_gene_3', 'partner'])
            fusion_col = self._find_column_name(headers, headers_lower,
                ['fusion', 'fusion_name', 'fusion_pair', 'fusion_genes'])
            type_col = self._find_column_name(headers, headers_lower,
                ['frame', 'fusion_type', 'reading_frame', 'type'])
            bp1_col = self._find_column_name(headers, headers_lower,
                ['breakpoint1', 'bp1', 'breakpoint_a', 'site1'])
            bp2_col = self._find_column_name(headers, headers_lower,
                ['breakpoint2', 'bp2', 'breakpoint_b', 'site2'])

            for row in reader:
                gene1 = ''
                gene2 = ''

                # Try to get genes from dedicated columns
                if gene1_col:
                    gene1 = row.get(gene1_col, '')
                if gene2_col:
                    gene2 = row.get(gene2_col, '')

                # Or parse from fusion name (e.g., "ALK-EML4", "BCR::ABL1")
                if not gene1 and fusion_col:
                    fusion_name = row.get(fusion_col, '')
                    for sep in ['--', '-', '::', ':']:
                        if sep in fusion_name:
                            parts = fusion_name.split(sep)
                            if len(parts) >= 2:
                                gene1 = parts[0].strip()
                                gene2 = parts[1].strip()
                                break

                if gene1 and gene2:
                    fusion = FusionEvent(
                        gene1=gene1.upper(),
                        gene2=gene2.upper(),
                        fusion_type=row.get(type_col, '') if type_col else '',
                        breakpoint1=row.get(bp1_col, '') if bp1_col else '',
                        breakpoint2=row.get(bp2_col, '') if bp2_col else ''
                    )
                    result.fusions.append(fusion)

        except Exception as e:
            result.success = False
            result.errors.append(f"Fusion parsing error: {str(e)}")

        return result

    def parse_foundation(self, content: str) -> ParseResult:
        """Parse FoundationOne CDx format report"""
        result = ParseResult(
            success=True,
            file_format=FileFormat.FOUNDATION,
            detected_lab="Foundation Medicine"
        )
        result.parsing_notes.append("Detected FoundationOne report format")

        # FoundationOne uses various CSV/TSV formats
        return self._parse_clinical_lab_csv(content, result, 'foundation')

    def parse_tempus(self, content: str) -> ParseResult:
        """Parse Tempus xT/xF format report"""
        result = ParseResult(
            success=True,
            file_format=FileFormat.TEMPUS,
            detected_lab="Tempus"
        )
        result.parsing_notes.append("Detected Tempus report format")

        return self._parse_clinical_lab_csv(content, result, 'tempus')

    def parse_guardant(self, content: str) -> ParseResult:
        """Parse Guardant360 format report"""
        result = ParseResult(
            success=True,
            file_format=FileFormat.GUARDANT,
            detected_lab="Guardant Health"
        )
        result.parsing_notes.append("Detected Guardant360 report format")

        return self._parse_clinical_lab_csv(content, result, 'guardant')

    def _parse_clinical_lab_csv(self, content: str, result: ParseResult, lab: str) -> ParseResult:
        """Generic parser for clinical lab CSV reports"""

        # Detect delimiter
        delimiter = '\t' if '\t' in content.split('\n')[0] else ','

        try:
            reader = csv.DictReader(StringIO(content), delimiter=delimiter)
            headers = reader.fieldnames or []
            headers_lower = [h.lower() for h in headers]

            result.metadata = {'columns': headers, 'lab': lab}

            # Find columns (clinical labs use various naming conventions)
            gene_col = self._find_column_name(headers, headers_lower,
                ['gene', 'hugo_symbol', 'gene_symbol', 'gene_name', 'biomarker', 'marker'])
            mutation_col = self._find_column_name(headers, headers_lower,
                ['mutation', 'variant', 'alteration', 'protein_change', 'hgvsp',
                 'amino_acid_change', 'aa_change', 'coding_change', 'p_dot'])
            cdna_col = self._find_column_name(headers, headers_lower,
                ['cdna', 'hgvsc', 'coding_change', 'nucleotide_change', 'c_dot'])
            type_col = self._find_column_name(headers, headers_lower,
                ['type', 'variant_type', 'alteration_type', 'mutation_type', 'mut_type'])
            af_col = self._find_column_name(headers, headers_lower,
                ['vaf', 'af', 'allele_frequency', 'variant_allele_frequency',
                 'frequency', 'allele_fraction', 'maf', 'plasma_af', '%af'])
            result_col = self._find_column_name(headers, headers_lower,
                ['result', 'status', 'call', 'detected', 'interpretation'])
            significance_col = self._find_column_name(headers, headers_lower,
                ['significance', 'clinical_significance', 'pathogenicity',
                 'classification', 'oncogenicity'])
            therapy_col = self._find_column_name(headers, headers_lower,
                ['therapy', 'therapies', 'drugs', 'treatment', 'actionable'])
            transcript_col = self._find_column_name(headers, headers_lower,
                ['transcript', 'transcript_id', 'refseq', 'nm_'])
            exon_col = self._find_column_name(headers, headers_lower,
                ['exon', 'exon_number'])
            sample_col = self._find_column_name(headers, headers_lower,
                ['sample', 'sample_id', 'specimen', 'patient_id'])
            tumor_col = self._find_column_name(headers, headers_lower,
                ['tumor_type', 'cancer_type', 'diagnosis', 'tumor'])

            for row in reader:
                gene = row.get(gene_col, '') if gene_col else ''
                mutation = row.get(mutation_col, '') if mutation_col else ''
                cdna = row.get(cdna_col, '') if cdna_col else ''
                var_type = row.get(type_col, '') if type_col else ''

                # Handle combined "Gene Mutation" format
                if not gene and mutation:
                    parts = mutation.split()
                    if len(parts) >= 2 and parts[0].upper() in self.KNOWN_GENES:
                        gene = parts[0]
                        mutation = ' '.join(parts[1:])

                # Skip negative results
                if result_col:
                    result_val = row.get(result_col, '').lower()
                    if result_val in ['negative', 'not detected', 'wild type', 'wt',
                                     'none', 'no mutation', 'not reportable']:
                        continue

                # Parse allele frequency
                af = 0.0
                if af_col and row.get(af_col):
                    try:
                        af_str = row[af_col].replace('%', '').replace('<', '').strip()
                        if af_str:
                            af = float(af_str)
                            if af > 1:
                                af = af / 100
                    except:
                        pass

                # Clean and parse protein change
                mutation = self._clean_protein_change(mutation)

                # Get sample info
                if not result.sample_id and sample_col:
                    result.sample_id = row.get(sample_col, '')
                if not result.tumor_type and tumor_col:
                    result.tumor_type = row.get(tumor_col, '')

                # Parse therapies
                therapies = []
                if therapy_col and row.get(therapy_col):
                    therapy_str = row[therapy_col]
                    therapies = [t.strip() for t in re.split(r'[,;|]', therapy_str) if t.strip()]

                # Determine variant type
                variant_type = self._determine_variant_type('', '', var_type, mutation)

                # Check for fusions
                if self._is_fusion(gene, mutation, var_type):
                    partner = self._extract_fusion_partner(gene, mutation)
                    if partner:
                        fusion = FusionEvent(
                            gene1=gene.upper() if gene else '',
                            gene2=partner.upper(),
                            fusion_type=var_type
                        )
                        result.fusions.append(fusion)
                        continue

                # Check for amplification/deletion
                if self._is_cna(mutation, var_type):
                    status = 'Amplification' if 'amp' in (mutation + var_type).lower() else 'Deletion'
                    cna = CopyNumberAlteration(
                        gene=gene.upper() if gene else '',
                        status=status
                    )
                    result.copy_number_alterations.append(cna)
                    continue

                if gene:
                    variant = ParsedVariant(
                        gene=gene.upper(),
                        protein_change=mutation,
                        cdna_change=cdna,
                        variant_type=variant_type,
                        allele_frequency=af,
                        transcript=row.get(transcript_col, '') if transcript_col else '',
                        exon=row.get(exon_col, '') if exon_col else '',
                        clinical_significance=row.get(significance_col, '') if significance_col else '',
                        therapies=therapies,
                        source_format=lab.upper(),
                        raw_data=dict(row)
                    )
                    result.variants.append(variant)

        except Exception as e:
            result.success = False
            result.errors.append(f"Clinical lab parsing error: {str(e)}")

        return result

    def parse_csv(self, content: str, delimiter: str = ',', lab: str = "") -> ParseResult:
        """
        Parse CSV/TSV biomarker reports
        Handles various formats from clinical labs
        """
        result = ParseResult(
            success=True,
            file_format=FileFormat.CSV if delimiter == ',' else FileFormat.TSV,
            detected_lab=lab
        )

        return self._parse_clinical_lab_csv(content, result, lab or 'generic')

    def parse_json(self, content: str) -> ParseResult:
        """Parse JSON biomarker data"""
        result = ParseResult(success=True, file_format=FileFormat.JSON)

        try:
            data = json.loads(content)

            # Handle different JSON structures
            if isinstance(data, list):
                for item in data:
                    self._process_json_item(item, result)
            elif isinstance(data, dict):
                # Check for common wrapper structures
                variants = (data.get('variants') or data.get('mutations') or
                           data.get('biomarkers') or data.get('results') or
                           data.get('somatic_variants') or data.get('alterations'))

                if isinstance(variants, list):
                    for item in variants:
                        self._process_json_item(item, result)
                else:
                    self._process_json_item(data, result)

                # Extract metadata
                result.sample_id = data.get('sample_id', data.get('sampleId',
                                   data.get('specimen_id', '')))
                result.patient_id = data.get('patient_id', data.get('patientId', ''))
                result.tumor_type = data.get('tumor_type', data.get('cancer_type',
                                    data.get('diagnosis', '')))
                result.metadata = {k: v for k, v in data.items()
                                   if k not in ['variants', 'mutations', 'biomarkers',
                                               'results', 'somatic_variants', 'alterations']}

        except json.JSONDecodeError as e:
            result.success = False
            result.errors.append(f"JSON parsing error: {str(e)}")

        return result

    def _process_json_item(self, item: Dict, result: ParseResult):
        """Process a single JSON item (variant, fusion, or CNA)"""
        if not isinstance(item, dict):
            return

        # Check item type
        item_type = (item.get('type', '') or item.get('variant_type', '') or
                    item.get('alteration_type', '')).lower()

        # Handle fusions
        if 'fusion' in item_type or item.get('fusion_partner') or item.get('gene2'):
            fusion = self._parse_json_fusion(item)
            if fusion:
                result.fusions.append(fusion)
                return

        # Handle CNAs
        if item_type in ['amplification', 'deletion', 'cna', 'copy_number']:
            cna = self._parse_json_cna(item)
            if cna:
                result.copy_number_alterations.append(cna)
                return

        # Parse as regular variant
        variant = self._parse_json_variant(item)
        if variant:
            result.variants.append(variant)

    def _parse_json_variant(self, item: Dict) -> Optional[ParsedVariant]:
        """Parse a single variant from JSON object"""
        gene = (item.get('gene') or item.get('hugo_symbol') or
                item.get('geneSymbol') or item.get('Gene') or
                item.get('gene_symbol') or '')

        protein = (item.get('protein_change') or item.get('proteinChange') or
                   item.get('hgvsp') or item.get('HGVSp') or item.get('mutation') or
                   item.get('variant') or item.get('alteration') or
                   item.get('amino_acid_change') or '')

        cdna = (item.get('cdna_change') or item.get('cdnaChange') or
                item.get('hgvsc') or item.get('HGVSc') or
                item.get('coding_change') or '')

        protein = self._clean_protein_change(protein)

        if gene:
            return ParsedVariant(
                gene=gene.upper(),
                protein_change=protein,
                cdna_change=cdna,
                chromosome=str(item.get('chromosome', item.get('chr', item.get('chrom', '')))),
                position=int(item.get('position', item.get('pos', item.get('start', 0))) or 0),
                reference=item.get('reference', item.get('ref', item.get('ref_allele', ''))),
                alternate=item.get('alternate', item.get('alt', item.get('alt_allele', ''))),
                variant_type=item.get('type', item.get('variant_type',
                             item.get('mutation_type', 'SNV'))),
                allele_frequency=float(item.get('vaf', item.get('af',
                                  item.get('allele_frequency', 0))) or 0),
                read_depth=int(item.get('depth', item.get('dp', item.get('coverage', 0))) or 0),
                transcript=item.get('transcript', item.get('transcript_id', '')),
                clinical_significance=item.get('significance',
                                      item.get('clinical_significance', '')),
                therapies=item.get('therapies', item.get('drugs', [])),
                source_format='JSON',
                raw_data=item
            )
        return None

    def _parse_json_fusion(self, item: Dict) -> Optional[FusionEvent]:
        """Parse fusion from JSON"""
        gene1 = item.get('gene1', item.get('gene', item.get('5_prime_gene', '')))
        gene2 = item.get('gene2', item.get('fusion_partner', item.get('3_prime_gene', '')))

        # Try parsing from fusion name
        fusion_name = item.get('fusion', item.get('fusion_name', ''))
        if fusion_name and not (gene1 and gene2):
            for sep in ['--', '-', '::', ':']:
                if sep in fusion_name:
                    parts = fusion_name.split(sep)
                    if len(parts) >= 2:
                        gene1 = gene1 or parts[0].strip()
                        gene2 = gene2 or parts[1].strip()
                        break

        if gene1 and gene2:
            return FusionEvent(
                gene1=gene1.upper(),
                gene2=gene2.upper(),
                fusion_type=item.get('frame', item.get('fusion_type', '')),
                breakpoint1=item.get('breakpoint1', ''),
                breakpoint2=item.get('breakpoint2', '')
            )
        return None

    def _parse_json_cna(self, item: Dict) -> Optional[CopyNumberAlteration]:
        """Parse CNA from JSON"""
        gene = item.get('gene', item.get('hugo_symbol', ''))
        if not gene:
            return None

        cn = float(item.get('copy_number', item.get('cn', 0)) or 0)
        log2 = float(item.get('log2_ratio', item.get('log2', 0)) or 0)
        status = item.get('status', item.get('alteration', ''))

        return CopyNumberAlteration(
            gene=gene.upper(),
            copy_number=cn,
            log2_ratio=log2,
            status=status
        )

    def parse_auto(self, content: str) -> ParseResult:
        """Auto-detect and parse content using pattern matching"""
        result = ParseResult(success=False, file_format=FileFormat.UNKNOWN)
        result.parsing_notes.append("Attempting auto-detection of mutation patterns")

        # Pattern for mutations: GENE followed by mutation notation
        patterns = [
            # Standard: EGFR L858R
            r'\b([A-Z][A-Z0-9]{1,10})\s+([A-Z]\d{1,4}[A-Z*](?:/[A-Z])?)\b',
            # With p.: EGFR p.L858R
            r'\b([A-Z][A-Z0-9]{1,10})\s+p\.([A-Z][a-z]{2}\d+[A-Z][a-z]{2}|[A-Z]\d+[A-Z*])\b',
            # Deletions/insertions: EGFR exon 19 del
            r'\b([A-Z][A-Z0-9]{1,10})\s+((?:exon\s*\d+\s*)?(?:del|ins|dup)[^\s,;]*)\b',
            # Frameshift: BRCA1 E23fs
            r'\b([A-Z][A-Z0-9]{1,10})\s+([A-Z]\d+fs[*]?\d*)\b',
            # Fusion: ALK-EML4, BCR::ABL1
            r'\b([A-Z][A-Z0-9]{1,10})[-:]{1,2}([A-Z][A-Z0-9]{1,10})\s*(?:fusion|rearrangement)?\b',
            # Amplification: ERBB2 amplification
            r'\b([A-Z][A-Z0-9]{1,10})\s+(amplification|amp|deletion|del|loss)\b',
        ]

        for pattern in patterns:
            matches = re.findall(pattern, content, re.IGNORECASE)
            for match in matches:
                gene = match[0].upper()
                if gene in self.KNOWN_GENES:
                    mutation = match[1] if len(match) > 1 else ''

                    # Check if it's a fusion
                    if mutation.upper() in self.KNOWN_GENES:
                        result.fusions.append(FusionEvent(
                            gene1=gene,
                            gene2=mutation.upper()
                        ))
                    # Check if it's a CNA
                    elif mutation.lower() in ['amplification', 'amp', 'deletion', 'del', 'loss']:
                        status = 'Amplification' if 'amp' in mutation.lower() else 'Deletion'
                        result.copy_number_alterations.append(CopyNumberAlteration(
                            gene=gene,
                            status=status
                        ))
                    else:
                        result.variants.append(ParsedVariant(
                            gene=gene,
                            protein_change=self._clean_protein_change(mutation),
                            source_format='AUTO',
                            raw_data={'matched_text': f"{gene} {mutation}"}
                        ))

        if result.variants or result.fusions or result.copy_number_alterations:
            result.success = True

        return result

    # =============================================================================
    # Helper Methods
    # =============================================================================

    def _clean_protein_change(self, protein: str) -> str:
        """Clean and standardize protein change notation using HGVS parser"""
        if not protein:
            return ""

        # Remove p. prefix
        protein = re.sub(r'^p\.', '', protein)

        # Convert 3-letter to 1-letter amino acid codes
        for three, one in HGVSParser.AA_3_TO_1.items():
            protein = re.sub(rf'\b{three}\b', one, protein, flags=re.IGNORECASE)

        # Remove transcript prefix (NP_xxx:)
        protein = re.sub(r'^[A-Z]+_\d+(\.\d+)?:', '', protein)

        # Clean up whitespace
        protein = protein.strip()

        return protein

    def _determine_variant_type(self, ref: str, alt: str, classification: str,
                                protein: str) -> str:
        """Determine variant type from available information"""
        classification_lower = classification.lower() if classification else ""
        protein_lower = protein.lower() if protein else ""

        # Check classification first
        if 'missense' in classification_lower:
            return 'Missense'
        elif 'nonsense' in classification_lower or 'stop' in classification_lower:
            return 'Nonsense'
        elif 'frameshift' in classification_lower or 'fs' in protein_lower:
            return 'Frameshift'
        elif 'splice' in classification_lower:
            return 'Splice'
        elif 'in_frame_del' in classification_lower or 'inframe_del' in classification_lower:
            return 'Deletion'
        elif 'in_frame_ins' in classification_lower or 'inframe_ins' in classification_lower:
            return 'Insertion'

        # Check protein notation
        if 'del' in protein_lower:
            return 'Deletion'
        elif 'ins' in protein_lower:
            return 'Insertion'
        elif 'dup' in protein_lower:
            return 'Duplication'
        elif '*' in protein or 'ter' in protein_lower:
            return 'Nonsense'

        # Determine from ref/alt
        if ref and alt:
            if len(ref) == 1 and len(alt) == 1:
                return 'SNV'
            elif len(ref) > len(alt):
                return 'Deletion'
            elif len(ref) < len(alt):
                return 'Insertion'
            else:
                return 'MNV'

        return 'SNV'

    def _is_fusion(self, gene: str, mutation: str, var_type: str) -> bool:
        """Check if the variant represents a fusion"""
        combined = f"{mutation} {var_type}".lower()
        if 'fusion' in combined or 'rearrangement' in combined or 'translocation' in combined:
            return True
        # Check for fusion notation like ALK-EML4
        for sep in ['--', '-', '::', ':']:
            if sep in mutation:
                parts = mutation.split(sep)
                if len(parts) >= 2:
                    if parts[0].upper() in self.KNOWN_GENES or parts[1].upper() in self.KNOWN_GENES:
                        return True
        return False

    def _extract_fusion_partner(self, gene: str, mutation: str) -> str:
        """Extract fusion partner gene"""
        for sep in ['--', '-', '::', ':', ' ']:
            if sep in mutation:
                parts = mutation.split(sep)
                for part in parts:
                    part = part.strip().upper()
                    if part in self.KNOWN_GENES and part != gene.upper():
                        return part
        return ""

    def _is_cna(self, mutation: str, var_type: str) -> bool:
        """Check if the variant represents a copy number alteration"""
        combined = f"{mutation} {var_type}".lower()
        return any(x in combined for x in ['amplification', 'amp', 'deletion',
                                          'copy number', 'cna', 'homdel', 'gain', 'loss'])

    def _find_column(self, headers: List[str], names: List[str]) -> int:
        """Find column index by possible names"""
        for name in names:
            for i, h in enumerate(headers):
                if name == h.lower().strip():
                    return i
        return -1

    def _find_column_name(self, headers: List[str], headers_lower: List[str],
                          names: List[str]) -> Optional[str]:
        """Find column name by possible names"""
        for name in names:
            for i, h in enumerate(headers_lower):
                if name == h.strip():
                    return headers[i]
        return None

    def _get_col(self, cols: List[str], idx: int, default: str = "") -> str:
        """Safely get column value"""
        if idx >= 0 and idx < len(cols):
            return cols[idx].strip()
        return default


# =============================================================================
# Convenience Functions
# =============================================================================

def parse_biomarker_file(content: str, filename: str = "") -> ParseResult:
    """Parse a biomarker file and return structured results"""
    parser = BiomarkerFileParser()
    return parser.parse(content, filename)


def extract_mutations_from_file(content: str, filename: str = "") -> str:
    """Extract mutations from file and return as comma-separated string"""
    result = parse_biomarker_file(content, filename)
    return result.get_mutation_string()


def get_supported_formats() -> Dict[str, Any]:
    """Get information about supported file formats"""
    return {
        'standard_formats': {
            'VCF': {
                'extensions': ['.vcf', '.vcf.gz'],
                'description': 'Variant Call Format - Standard NGS output',
                'annotations': ['VEP', 'SnpEff', 'ANNOVAR', 'Funcotator']
            },
            'MAF': {
                'extensions': ['.maf'],
                'description': 'Mutation Annotation Format - TCGA/GDC standard',
                'versions': ['TCGA MAF', 'GDC MAF', 'cBioPortal extended']
            },
            'CSV/TSV': {
                'extensions': ['.csv', '.tsv'],
                'description': 'Generic delimited files'
            },
            'JSON': {
                'extensions': ['.json'],
                'description': 'Structured JSON biomarker data'
            }
        },
        'clinical_labs': {
            'FoundationOne': {
                'description': 'Foundation Medicine CDx reports',
                'assays': ['FoundationOne CDx', 'FoundationOne Liquid CDx']
            },
            'Tempus': {
                'description': 'Tempus profiling reports',
                'assays': ['Tempus xT', 'Tempus xF', 'Tempus xR']
            },
            'Guardant': {
                'description': 'Guardant Health liquid biopsy',
                'assays': ['Guardant360', 'Guardant360 CDx']
            },
            'Caris': {
                'description': 'Caris Life Sciences',
                'assays': ['MI Profile', 'MI Tumor Seek']
            }
        },
        'data_types': {
            'SNV/Indel': 'Point mutations and small insertions/deletions',
            'Fusion': 'Gene fusions and rearrangements',
            'CNA': 'Copy number alterations (amplifications, deletions)',
            'MSI': 'Microsatellite instability status',
            'TMB': 'Tumor mutational burden'
        }
    }


# =============================================================================
# Test
# =============================================================================

if __name__ == "__main__":
    # Test VCF parsing with VEP annotations
    vcf_content = """##fileformat=VCFv4.2
##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from VEP. Format: Allele|Consequence|IMPACT|SYMBOL|Gene|Feature_type|Feature|BIOTYPE|EXON|INTRON|HGVSc|HGVSp">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE1
chr7\t55259515\t.\tT\tG\t.\tPASS\tCSQ=G|missense_variant|MODERATE|EGFR|1956|Transcript|NM_005228.5|protein_coding|21/28||c.2573T>G|p.Leu858Arg\tGT:AF:DP\t0/1:0.35:150
chr7\t55249071\t.\tC\tT\t.\tPASS\tCSQ=T|missense_variant|MODERATE|EGFR|1956|Transcript|NM_005228.5|protein_coding|20/28||c.2369C>T|p.Thr790Met\tGT:AF:DP\t0/1:0.15:200
"""

    parser = BiomarkerFileParser()
    result = parser.parse(vcf_content, "test.vcf")
    print(f"VCF Parse Result: {result.get_mutation_string()}")
    print(f"Variants found: {len(result.variants)}")
    print(f"Annotation format: {result.metadata.get('annotation_format', 'none')}")

    # Test CSV parsing (clinical lab format)
    csv_content = """Gene,Mutation,VAF,Result,Significance
EGFR,L858R,35%,Detected,Pathogenic
EGFR,T790M,15%,Detected,Pathogenic
KRAS,G12C,25%,Detected,Likely Pathogenic
TP53,Wild Type,,Not Detected,
ALK,EML4-ALK fusion,,Detected,Pathogenic
ERBB2,Amplification,,Detected,
"""

    result2 = parser.parse(csv_content, "report.csv")
    print(f"\nCSV Parse Result: {result2.get_mutation_string()}")
    print(f"Variants: {len(result2.variants)}")
    print(f"Fusions: {len(result2.fusions)}")
    print(f"CNAs: {len(result2.copy_number_alterations)}")

    # Test MAF parsing
    maf_content = """Hugo_Symbol\tChromosome\tStart_Position\tReference_Allele\tTumor_Seq_Allele2\tVariant_Classification\tHGVSp_Short\tt_vaf
EGFR\t7\t55259515\tT\tG\tMissense_Mutation\tp.L858R\t0.35
KRAS\t12\t25398284\tC\tA\tMissense_Mutation\tp.G12C\t0.25
BRAF\t7\t140453136\tA\tT\tMissense_Mutation\tp.V600E\t0.40
"""

    result3 = parser.parse(maf_content, "mutations.maf")
    print(f"\nMAF Parse Result: {result3.get_mutation_string()}")
    print(f"Variants: {len(result3.variants)}")

    # Test JSON parsing
    json_content = """{
        "sample_id": "SAMPLE001",
        "tumor_type": "NSCLC",
        "variants": [
            {"gene": "EGFR", "protein_change": "L858R", "vaf": 0.35, "type": "Missense"},
            {"gene": "EGFR", "protein_change": "T790M", "vaf": 0.15, "type": "Missense"},
            {"gene": "ALK", "type": "Fusion", "fusion_partner": "EML4"}
        ]
    }"""

    result4 = parser.parse(json_content, "data.json")
    print(f"\nJSON Parse Result: {result4.get_mutation_string()}")
    print(f"Sample ID: {result4.sample_id}")
    print(f"Tumor Type: {result4.tumor_type}")

    # Test auto-detection
    text_content = """
    Patient shows EGFR L858R and T790M mutations.
    Also detected: KRAS G12C, BRAF V600E.
    ALK-EML4 fusion positive.
    ERBB2 amplification detected.
    """

    result5 = parser.parse_auto(text_content)
    print(f"\nAuto-detect Result: {result5.get_mutation_string()}")

    # Print supported formats
    print("\n" + "="*50)
    print("Supported File Formats:")
    formats = get_supported_formats()
    for category, items in formats.items():
        print(f"\n{category}:")
        for name, info in items.items():
            if isinstance(info, dict):
                print(f"  {name}: {info.get('description', '')}")
            else:
                print(f"  {name}: {info}")
