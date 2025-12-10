"""
OncoDB - REST API
FastAPI-based web service for oncology drug resistance interpretation
"""

from fastapi import FastAPI, HTTPException, Query, Body, File, UploadFile, Form
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import JSONResponse, HTMLResponse, FileResponse, Response
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field
import os
from typing import List, Optional, Dict, Any
from datetime import datetime
import json

from backend.models import (
    CancerType, DrugClass, EvidenceLevel, ResistanceLevel,
    MutationType
)
from backend.mutation_database import (
    ALL_MUTATIONS, get_mutation, get_all_mutations_for_gene,
    search_mutations
)
from backend.drug_database import (
    ALL_DRUGS, get_drug, get_drugs_by_class,
    get_drugs_for_target, search_drugs
)
from backend.resistance_interpreter import (
    ResistanceInterpreter, quick_interpret, batch_interpret
)
from backend.file_parser import (
    BiomarkerFileParser, parse_biomarker_file, ParseResult, FileFormat,
    get_supported_formats, CopyNumberAlteration, FusionEvent
)
from backend.gene_database import (
    GENE_DATABASE, get_gene_info, get_genecards_url, search_genes
)
from backend.report_generator import (
    ReportGenerator, generate_analysis_report, AnalysisReport
)

# =============================================================================
# API Application
# =============================================================================

# =============================================================================
# Disclaimer Constants
# =============================================================================

DISCLAIMER = {
    "warning": "FOR RESEARCH USE ONLY - NOT FOR CLINICAL DECISION MAKING",
    "full_text": (
        "This database is provided for research and educational purposes only. "
        "The information should NOT be used for clinical decision making, diagnosis, "
        "or treatment of patients. Always consult qualified healthcare professionals "
        "and refer to FDA-approved drug labeling and clinical guidelines for patient care."
    ),
    "data_sources": (
        "Resistance scores and mutation data are derived from published literature "
        "and publicly available databases. This is NOT a substitute for validated "
        "clinical assays or FDA-cleared companion diagnostics."
    ),
    "limitations": [
        "Resistance scores are estimates based on available research data",
        "Not all mutations or drug combinations have been clinically validated",
        "Drug response varies by individual patient factors not captured here",
        "This database may not reflect the most current research findings"
    ]
}

# =============================================================================
# API Application
# =============================================================================

app = FastAPI(
    title="OncoDB - Oncology Drug Resistance Database",
    description="""
    A comprehensive oncology drug resistance database and interpretation system.

    ## IMPORTANT DISCLAIMER
    **FOR RESEARCH USE ONLY - NOT FOR CLINICAL DECISION MAKING**

    This database is provided for research and educational purposes only.
    The information should NOT be used for clinical decision making, diagnosis,
    or treatment of patients. Always consult qualified healthcare professionals.

    ## Features
    - **Mutation Database**: Curated database of cancer mutations with resistance scores
    - **Drug Database**: Comprehensive oncology drug information
    - **Resistance Interpretation**: Hybrid algorithm-based drug resistance scoring
    - **Batch Analysis**: Process multiple samples simultaneously

    ## Hybrid Scoring System
    This system provides:
    - Base penalty scoring for drug resistance mutations
    - Interaction rules for epistatic effects
    - Context modifiers for tissue type and prior therapies
    - Confidence scoring and warning flags
    - Clinical recommendations based on mutation profiles

    ## Limitations
    - Resistance scores are estimates based on available research data
    - Not all mutations or drug combinations have been clinically validated
    - Drug response varies by individual patient factors not captured here
    - This database may not reflect the most current research findings
    """,
    version="1.0.0",
    contact={
        "name": "OncoDB Support",
        "email": "support@oncodb.org"
    },
    license_info={
        "name": "MIT License"
    }
)

# CORS middleware
app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
)

# =============================================================================
# Request/Response Models
# =============================================================================

class MutationQuery(BaseModel):
    """Request model for mutation interpretation"""
    mutations: str = Field(
        ...,
        description="Comma-separated list of mutations (e.g., 'EGFR L858R, T790M')",
        example="EGFR L858R, T790M"
    )
    tissue_type: Optional[str] = Field(
        default=None,
        description="Tissue/cancer type for context-specific interpretation (e.g., 'nsclc', 'colorectal', 'melanoma')",
        example="nsclc"
    )
    prior_therapies: Optional[List[str]] = Field(
        default=None,
        description="List of prior therapies for context (e.g., ['prior_egfr_tki', 'prior_osimertinib'])",
        example=["prior_egfr_tki"]
    )

class BatchMutationQuery(BaseModel):
    """Request model for batch interpretation"""
    samples: List[str] = Field(
        ...,
        description="List of mutation strings, one per sample",
        example=["EGFR L858R", "KRAS G12C", "BRAF V600E"]
    )
    tissue_type: Optional[str] = Field(
        default=None,
        description="Tissue/cancer type for context-specific interpretation"
    )
    prior_therapies: Optional[List[str]] = Field(
        default=None,
        description="List of prior therapies for context"
    )

class SequenceQuery(BaseModel):
    """Request model for sequence analysis"""
    sequence: str = Field(..., description="DNA or protein sequence")
    gene: str = Field(..., description="Gene name (e.g., EGFR, KRAS)")
    sequence_type: str = Field(default="protein", description="'dna' or 'protein'")

class DrugResistanceResponse(BaseModel):
    """Response model for drug resistance score"""
    drug_id: str
    drug_name: str
    total_score: int
    resistance_level: str
    contributing_mutations: List[Dict]
    interpretation: str

class DisclaimerModel(BaseModel):
    """Disclaimer model included in all interpretation responses"""
    warning: str
    full_text: str
    data_sources: str
    limitations: List[str]

class EnhancedDrugResistanceResponse(BaseModel):
    """Enhanced response model with confidence and warnings"""
    drug_id: str
    drug_name: str
    base_score: int
    interaction_modifier: int
    context_modifier: int
    total_score: int
    resistance_level: str
    confidence: str
    contributing_mutations: List[Dict]
    interpretation: str
    warnings: List[Dict] = []
    interaction_explanation: Optional[str] = None

class InterpretationResponse(BaseModel):
    """Response model for mutation interpretation"""
    disclaimer: DisclaimerModel
    mutations_found: int
    mutations: List[Dict]
    drug_resistance: List[DrugResistanceResponse]
    enhanced_drug_resistance: List[EnhancedDrugResistanceResponse]
    summary: str
    recommendations: List[str]
    warnings: List[Dict]
    confidence: str
    context_applied: Dict
    analysis_date: str
    algorithm_version: str = "2.0 (Hybrid)"

# =============================================================================
# API Endpoints - Interpretation
# =============================================================================

@app.post("/api/v1/interpret", response_model=InterpretationResponse, tags=["Interpretation"])
async def interpret_mutations(query: MutationQuery):
    """
    Interpret a list of mutations and return drug resistance predictions.

    This is the main interpretation endpoint using the **hybrid approach**:
    - Base penalty scores (additive scoring)
    - Interaction rules (epistatic effects)
    - Context modifiers (tissue type, prior therapy)
    - Confidence scoring
    - Warning flags

    **Example mutations:**
    - EGFR L858R, T790M
    - KRAS G12C
    - BRAF V600E
    - ALK EML4-ALK_fusion, G1202R

    **Optional context:**
    - tissue_type: "nsclc", "colorectal", "melanoma"
    - prior_therapies: ["prior_egfr_tki", "prior_osimertinib"]
    """
    interpreter = ResistanceInterpreter()
    result = interpreter.interpret_mutations(
        query.mutations,
        tissue_type=query.tissue_type,
        prior_therapies=query.prior_therapies
    )

    return InterpretationResponse(
        disclaimer=DisclaimerModel(**DISCLAIMER),
        mutations_found=len(result.mutations),
        mutations=[m.to_dict() for m in result.mutations],
        drug_resistance=[
            DrugResistanceResponse(
                drug_id=score.drug_id,
                drug_name=score.drug_name,
                total_score=score.total_score,
                resistance_level=score.resistance_level.value,
                contributing_mutations=score.contributing_mutations,
                interpretation=score.interpretation
            )
            for score in result.drug_scores
        ],
        enhanced_drug_resistance=[
            EnhancedDrugResistanceResponse(
                drug_id=score.drug_id,
                drug_name=score.drug_name,
                base_score=score.base_score,
                interaction_modifier=score.interaction_modifier,
                context_modifier=score.context_modifier,
                total_score=score.total_score,
                resistance_level=score.resistance_level.value,
                confidence=score.confidence.value,
                contributing_mutations=score.contributing_mutations,
                interpretation=score.interpretation,
                warnings=score.warnings,
                interaction_explanation=score.interaction_explanation
            )
            for score in result.enhanced_scores
        ],
        summary=result.summary,
        recommendations=result.recommendations,
        warnings=result.warnings,
        confidence=result.confidence.value,
        context_applied=result.context_applied,
        analysis_date=datetime.now().isoformat(),
        algorithm_version="2.0 (Hybrid)"
    )

@app.post("/api/v1/interpret/batch", tags=["Interpretation"])
async def batch_interpret_mutations(query: BatchMutationQuery):
    """
    Batch interpretation for multiple samples using the hybrid approach.

    Submit multiple mutation lists and receive interpretations for all.

    Optional context (tissue_type, prior_therapies) applies to all samples.
    """
    results = batch_interpret(
        query.samples,
        tissue_type=query.tissue_type,
        prior_therapies=query.prior_therapies
    )

    return {
        "disclaimer": DISCLAIMER,
        "sample_count": len(results),
        "results": [
            {
                "sample_index": i,
                "mutations_found": len(r.mutations),
                "confidence": r.confidence.value,
                "warnings": r.warnings,
                "drug_resistance": [score.to_dict() for score in r.drug_scores],
                "enhanced_drug_resistance": [score.to_dict() for score in r.enhanced_scores],
                "summary": r.summary,
                "recommendations": r.recommendations,
                "context_applied": r.context_applied
            }
            for i, r in enumerate(results)
        ],
        "analysis_date": datetime.now().isoformat(),
        "algorithm_version": "2.0 (Hybrid)"
    }

@app.post("/api/v1/interpret/file", tags=["File Upload"])
async def interpret_biomarker_file(
    file: UploadFile = File(..., description="Biomarker file (VCF, MAF, CSV, TSV, or JSON)")
):
    """
    Upload and analyze a biomarker file.

    **Supported file formats:**
    - **VCF** - Variant Call Format with VEP, SnpEff, ANNOVAR, Funcotator annotations
    - **MAF** - Mutation Annotation Format (TCGA/GDC/cBioPortal format)
    - **CSV/TSV** - Clinical lab reports (FoundationOne, Tempus, Guardant360, Caris)
    - **JSON** - Structured biomarker data
    - **CNA** - Copy Number Alteration data
    - **Fusion** - Gene fusion/rearrangement data

    **Data types detected:**
    - SNVs and Indels (point mutations, insertions, deletions)
    - Gene Fusions (ALK-EML4, BCR-ABL, etc.)
    - Copy Number Alterations (amplifications, deletions)

    **Clinical lab auto-detection:**
    Files from FoundationOne, Tempus, Guardant360, and Caris are automatically
    detected and parsed using lab-specific formats.

    The file will be parsed to extract mutations, which are then analyzed
    for drug resistance using the OncoDB interpretation algorithm.
    """
    # Read file content
    try:
        content = await file.read()
        content_str = content.decode('utf-8')
    except UnicodeDecodeError:
        raise HTTPException(status_code=400, detail="File must be UTF-8 encoded text")

    # Parse the file
    parser = BiomarkerFileParser()
    parse_result = parser.parse(content_str, file.filename or "")

    if not parse_result.success:
        raise HTTPException(
            status_code=400,
            detail=f"Failed to parse file: {'; '.join(parse_result.errors)}"
        )

    # Check if we have any data
    has_data = (parse_result.variants or parse_result.fusions or
                parse_result.copy_number_alterations)

    if not has_data:
        return {
            "disclaimer": DISCLAIMER,
            "success": True,
            "file_format": parse_result.file_format.value,
            "detected_lab": parse_result.detected_lab,
            "filename": file.filename,
            "variants_found": 0,
            "fusions_found": 0,
            "cna_found": 0,
            "message": "No variants found in file",
            "parsed_variants": [],
            "fusions": [],
            "copy_number_alterations": [],
            "interpretation": None
        }

    # Get mutation string for interpretation (includes fusions and CNAs)
    mutation_string = parse_result.get_mutation_string()

    # Interpret mutations
    interpreter = ResistanceInterpreter()
    interpretation = interpreter.interpret_mutations(mutation_string)

    return {
        "disclaimer": DISCLAIMER,
        "success": True,
        "file_format": parse_result.file_format.value,
        "detected_lab": parse_result.detected_lab,
        "filename": file.filename,
        "sample_id": parse_result.sample_id,
        "patient_id": parse_result.patient_id,
        "tumor_type": parse_result.tumor_type,
        "variants_found": len(parse_result.variants),
        "fusions_found": len(parse_result.fusions),
        "cna_found": len(parse_result.copy_number_alterations),
        "parsed_variants": [
            {
                "gene": v.gene,
                "protein_change": v.protein_change,
                "cdna_change": v.cdna_change,
                "chromosome": v.chromosome,
                "position": v.position,
                "reference": v.reference,
                "alternate": v.alternate,
                "variant_type": v.variant_type,
                "allele_frequency": v.allele_frequency,
                "clinical_significance": v.clinical_significance,
                "transcript": v.transcript,
                "exon": v.exon,
                "source_format": v.source_format
            }
            for v in parse_result.variants
        ],
        "fusions": [
            {
                "gene1": f.gene1,
                "gene2": f.gene2,
                "fusion_type": f.fusion_type,
                "breakpoint1": f.breakpoint1,
                "breakpoint2": f.breakpoint2
            }
            for f in parse_result.fusions
        ],
        "copy_number_alterations": [
            {
                "gene": c.gene,
                "chromosome": c.chromosome,
                "copy_number": c.copy_number,
                "log2_ratio": c.log2_ratio,
                "status": c.status
            }
            for c in parse_result.copy_number_alterations
        ],
        "mutation_string": mutation_string,
        "interpretation": {
            "mutations_matched": len(interpretation.mutations),
            "mutations": [m.to_dict() for m in interpretation.mutations],
            "drug_resistance": [
                {
                    "drug_id": score.drug_id,
                    "drug_name": score.drug_name,
                    "total_score": score.total_score,
                    "resistance_level": score.resistance_level.value,
                    "interpretation": score.interpretation
                }
                for score in interpretation.drug_scores
            ],
            "summary": interpretation.summary,
            "recommendations": interpretation.recommendations
        },
        "parsing_notes": parse_result.parsing_notes,
        "warnings": parse_result.warnings,
        "analysis_date": datetime.now().isoformat()
    }


@app.post("/api/v1/parse/file", tags=["File Upload"])
async def parse_biomarker_file_only(
    file: UploadFile = File(..., description="Biomarker file to parse")
):
    """
    Parse a biomarker file without interpretation.

    Returns the extracted variants, fusions, and CNAs from the file in a standardized format.
    Use this endpoint if you want to review parsed data before interpretation.

    **Detects:**
    - Point mutations (SNVs, indels)
    - Gene fusions and rearrangements
    - Copy number alterations (amplifications, deletions)
    - Clinical lab source (FoundationOne, Tempus, Guardant360, etc.)
    """
    try:
        content = await file.read()
        content_str = content.decode('utf-8')
    except UnicodeDecodeError:
        raise HTTPException(status_code=400, detail="File must be UTF-8 encoded text")

    parser = BiomarkerFileParser()
    result = parser.parse(content_str, file.filename or "")

    return {
        "success": result.success,
        "file_format": result.file_format.value,
        "detected_lab": result.detected_lab,
        "filename": file.filename,
        "sample_id": result.sample_id,
        "patient_id": result.patient_id,
        "tumor_type": result.tumor_type,
        "variants_count": len(result.variants),
        "fusions_count": len(result.fusions),
        "cna_count": len(result.copy_number_alterations),
        "variants": [
            {
                "gene": v.gene,
                "protein_change": v.protein_change,
                "cdna_change": v.cdna_change,
                "chromosome": v.chromosome,
                "position": v.position,
                "reference": v.reference,
                "alternate": v.alternate,
                "variant_type": v.variant_type,
                "allele_frequency": v.allele_frequency,
                "variant_classification": v.variant_classification,
                "clinical_significance": v.clinical_significance,
                "transcript": v.transcript,
                "exon": v.exon,
                "source_format": v.source_format
            }
            for v in result.variants
        ],
        "fusions": [
            {
                "gene1": f.gene1,
                "gene2": f.gene2,
                "fusion_type": f.fusion_type,
                "breakpoint1": f.breakpoint1,
                "breakpoint2": f.breakpoint2
            }
            for f in result.fusions
        ],
        "copy_number_alterations": [
            {
                "gene": c.gene,
                "chromosome": c.chromosome,
                "copy_number": c.copy_number,
                "log2_ratio": c.log2_ratio,
                "status": c.status
            }
            for c in result.copy_number_alterations
        ],
        "mutation_string": result.get_mutation_string(),
        "metadata": result.metadata,
        "parsing_notes": result.parsing_notes,
        "errors": result.errors,
        "warnings": result.warnings
    }


@app.post("/api/v1/interpret/files", tags=["File Upload"])
async def interpret_multiple_files(
    files: List[UploadFile] = File(..., description="Multiple biomarker files")
):
    """
    Upload and analyze multiple biomarker files (batch processing).

    Each file will be parsed and interpreted separately, with results
    returned for each sample.
    """
    results = []
    parser = BiomarkerFileParser()
    interpreter = ResistanceInterpreter()

    for file in files:
        try:
            content = await file.read()
            content_str = content.decode('utf-8')

            parse_result = parser.parse(content_str, file.filename or "")

            if parse_result.success and parse_result.variants:
                mutation_string = parse_result.get_mutation_string()
                interpretation = interpreter.interpret_mutations(mutation_string)

                results.append({
                    "filename": file.filename,
                    "success": True,
                    "sample_id": parse_result.sample_id,
                    "variants_found": len(parse_result.variants),
                    "mutations_matched": len(interpretation.mutations),
                    "drug_resistance": [
                        {
                            "drug_name": score.drug_name,
                            "score": score.total_score,
                            "level": score.resistance_level.value
                        }
                        for score in interpretation.drug_scores
                    ],
                    "recommendations": interpretation.recommendations
                })
            else:
                results.append({
                    "filename": file.filename,
                    "success": False,
                    "error": "; ".join(parse_result.errors) if parse_result.errors else "No variants found"
                })

        except Exception as e:
            results.append({
                "filename": file.filename,
                "success": False,
                "error": str(e)
            })

    return {
        "disclaimer": DISCLAIMER,
        "files_processed": len(files),
        "successful": sum(1 for r in results if r.get("success")),
        "results": results,
        "analysis_date": datetime.now().isoformat()
    }


@app.get("/api/v1/file-formats", tags=["File Upload"])
async def list_supported_file_formats():
    """
    List supported biomarker file formats and their descriptions.

    Returns comprehensive information about:
    - Standard genomics formats (VCF, MAF, CSV, TSV, JSON)
    - Clinical lab report formats (FoundationOne, Tempus, Guardant360, Caris)
    - Supported data types (SNV/Indel, Fusions, CNAs)
    - VCF annotation formats supported (VEP, SnpEff, ANNOVAR, Funcotator)
    """
    # Get comprehensive format info from file parser
    formats_info = get_supported_formats()

    return {
        "standard_formats": [
            {
                "format": "VCF",
                "extensions": [".vcf", ".vcf.gz"],
                "description": "Variant Call Format - Standard NGS output from variant callers",
                "supported_annotations": ["VEP (CSQ)", "SnpEff (ANN)", "ANNOVAR", "GATK Funcotator"],
                "example_sources": ["GATK", "MuTect2", "VarScan", "Strelka", "FreeBayes"]
            },
            {
                "format": "MAF",
                "extensions": [".maf"],
                "description": "Mutation Annotation Format - Cancer genomics standard",
                "supported_versions": ["TCGA MAF", "GDC MAF", "cBioPortal extended MAF"],
                "example_sources": ["TCGA", "GDC Portal", "cBioPortal", "AACR GENIE"]
            },
            {
                "format": "CSV",
                "extensions": [".csv"],
                "description": "Comma-separated values - Generic biomarker reports",
                "auto_detected_labs": ["FoundationOne", "Tempus", "Guardant360", "Caris"],
                "example_sources": ["Clinical lab reports", "Custom exports"]
            },
            {
                "format": "TSV",
                "extensions": [".tsv"],
                "description": "Tab-separated values - Similar to CSV but tab-delimited",
                "example_sources": ["Research exports", "Database dumps", "cBioPortal data"]
            },
            {
                "format": "JSON",
                "extensions": [".json"],
                "description": "JSON format - Structured biomarker data",
                "example_sources": ["API exports", "OncoKB annotations", "Custom integrations"]
            }
        ],
        "clinical_labs": {
            "FoundationOne": {
                "description": "Foundation Medicine CDx reports",
                "assays": ["FoundationOne CDx", "FoundationOne Liquid CDx", "FoundationOne Heme"],
                "auto_detected": True
            },
            "Tempus": {
                "description": "Tempus comprehensive genomic profiling",
                "assays": ["Tempus xT (solid tumor)", "Tempus xF (liquid biopsy)", "Tempus xR (RNA)"],
                "auto_detected": True
            },
            "Guardant": {
                "description": "Guardant Health liquid biopsy",
                "assays": ["Guardant360", "Guardant360 CDx", "Guardant360 TissueNext"],
                "auto_detected": True
            },
            "Caris": {
                "description": "Caris Life Sciences molecular profiling",
                "assays": ["MI Profile", "MI Tumor Seek", "MI Exome"],
                "auto_detected": True
            }
        },
        "data_types_supported": {
            "SNV_Indel": {
                "description": "Point mutations and small insertions/deletions",
                "examples": ["EGFR L858R", "KRAS G12C", "BRAF V600E", "EGFR exon 19 del"]
            },
            "Fusion": {
                "description": "Gene fusions and rearrangements",
                "examples": ["ALK-EML4", "BCR-ABL1", "ROS1 fusions", "NTRK fusions"]
            },
            "CNA": {
                "description": "Copy number alterations",
                "examples": ["ERBB2 amplification", "MET amplification", "CDKN2A deletion"]
            }
        },
        "required_columns": {
            "minimum": ["gene"],
            "recommended": ["gene", "protein_change OR mutation", "variant_type"],
            "optional": ["chromosome", "position", "reference", "alternate", "vaf", "depth", "transcript", "exon"]
        },
        "notes": [
            "Files must be UTF-8 encoded text",
            "Maximum recommended file size: 10MB",
            "Clinical lab formats are auto-detected from filename or content patterns",
            "VCF files with VEP or SnpEff annotations provide best parsing accuracy",
            "HGVS notation (p.V600E, c.1799T>A) is automatically parsed and normalized",
            "Fusions can be specified as 'ALK-EML4', 'ALK::EML4', or 'ALK fusion'",
            "CNAs can be specified as 'ERBB2 amplification' or with copy number values"
        ]
    }


@app.get("/api/v1/interpret/quick", tags=["Interpretation"])
async def quick_mutation_interpret(
    gene: str = Query(..., description="Gene name (e.g., EGFR)"),
    mutation: str = Query(..., description="Mutation (e.g., L858R)")
):
    """
    Quick interpretation for a single mutation.

    Returns resistance information for a single gene mutation.
    """
    result = quick_interpret(gene, mutation)
    return result

# =============================================================================
# API Endpoints - Mutations Database
# =============================================================================

@app.get("/api/v1/mutations", tags=["Mutations"])
async def list_mutations(
    gene: Optional[str] = Query(None, description="Filter by gene"),
    cancer_type: Optional[str] = Query(None, description="Filter by cancer type"),
    limit: int = Query(100, description="Maximum results to return"),
    offset: int = Query(0, description="Offset for pagination")
):
    """
    List mutations in the database.
    """
    all_muts = []

    for gene_name, mutations in ALL_MUTATIONS.items():
        if gene and gene.upper() != gene_name:
            continue

        for mut_name, mutation in mutations.items():
            if cancer_type:
                cancer_types = [ct.value for ct in mutation.cancer_types]
                if cancer_type not in cancer_types:
                    continue
            all_muts.append(mutation.to_dict())

    total = len(all_muts)
    paginated = all_muts[offset:offset + limit]

    return {
        "total": total,
        "offset": offset,
        "limit": limit,
        "mutations": paginated
    }

@app.get("/api/v1/mutations/{gene}", tags=["Mutations"])
async def get_gene_mutations(gene: str):
    """
    Get all mutations for a specific gene.
    """
    mutations = get_all_mutations_for_gene(gene)

    if not mutations:
        raise HTTPException(status_code=404, detail=f"Gene {gene} not found")

    return {
        "gene": gene.upper(),
        "mutation_count": len(mutations),
        "mutations": [m.to_dict() for m in mutations.values()]
    }

@app.get("/api/v1/mutations/{gene}/{mutation}", tags=["Mutations"])
async def get_mutation_detail(gene: str, mutation: str):
    """
    Get detailed information about a specific mutation including comments, resistance scores, and gene info.
    """
    interpreter = ResistanceInterpreter()
    mut = interpreter.lookup_mutation(gene, mutation)

    if not mut:
        raise HTTPException(
            status_code=404,
            detail=f"Mutation {gene} {mutation} not found"
        )

    # Get gene information
    gene_info = get_gene_info(gene)
    gene_data = {
        "symbol": gene.upper(),
        "genecards_url": get_genecards_url(gene)
    }
    if gene_info:
        gene_data.update({
            "name": gene_info.name,
            "chromosome": gene_info.chromosome,
            "description": gene_info.description,
            "pathway": gene_info.pathway,
            "external_links": {
                "genecards": gene_info.genecards_url,
                "ncbi": gene_info.ncbi_url,
                "ensembl": gene_info.ensembl_url,
                "uniprot": gene_info.uniprot_url,
                "cosmic": gene_info.cosmic_url,
                "oncokb": gene_info.oncokb_url
            }
        })

    return {
        "mutation": mut.to_dict(),
        "gene_info": gene_data,
        "resistance_scores": mut.resistance_scores,
        "clinical_annotation": {
            "significance": mut.clinical_significance,
            "evidence_level": mut.evidence_level.value if mut.evidence_level else None,
            "frequency": f"{mut.frequency * 100:.1f}%",
            "comment": mut.comments,
            "references": [f"PMID:{pmid}" for pmid in mut.pmids]
        }
    }

@app.get("/api/v1/mutations/search", tags=["Mutations"])
async def search_mutations_endpoint(
    q: str = Query(..., description="Search query")
):
    """
    Search mutations by gene, protein change, or keyword.
    """
    results = search_mutations(q)

    return {
        "query": q,
        "result_count": len(results),
        "results": [m.to_dict() for m in results]
    }

# =============================================================================
# API Endpoints - Drugs Database
# =============================================================================

@app.get("/api/v1/drugs", tags=["Drugs"])
async def list_drugs(
    drug_class: Optional[str] = Query(None, description="Filter by drug class"),
    target: Optional[str] = Query(None, description="Filter by gene target"),
    limit: int = Query(100, description="Maximum results"),
    offset: int = Query(0, description="Offset for pagination")
):
    """
    List drugs in the database.
    """
    drugs = list(ALL_DRUGS.values())

    if drug_class:
        try:
            dc = DrugClass(drug_class)
            drugs = [d for d in drugs if d.drug_class == dc]
        except ValueError:
            pass

    if target:
        drugs = [d for d in drugs if target.upper() in [t.upper() for t in d.targets]]

    total = len(drugs)
    paginated = drugs[offset:offset + limit]

    return {
        "total": total,
        "offset": offset,
        "limit": limit,
        "drugs": [d.to_dict() for d in paginated]
    }

@app.get("/api/v1/drugs/{drug_id}", tags=["Drugs"])
async def get_drug_detail(drug_id: str):
    """
    Get detailed information about a specific drug.
    """
    drug = get_drug(drug_id)

    if not drug:
        raise HTTPException(status_code=404, detail=f"Drug {drug_id} not found")

    # Get associated mutations
    associated_mutations = []
    for gene_name, mutations in ALL_MUTATIONS.items():
        for mut_name, mutation in mutations.items():
            if drug_id in mutation.resistance_scores:
                associated_mutations.append({
                    "mutation": f"{mutation.gene} {mutation.protein_change}",
                    "score": mutation.resistance_scores[drug_id],
                    "type": "sensitizing" if mutation.resistance_scores[drug_id] < 0 else "resistance"
                })

    return {
        "drug": drug.to_dict(),
        "associated_mutations": associated_mutations
    }

@app.get("/api/v1/drugs/search", tags=["Drugs"])
async def search_drugs_endpoint(
    q: str = Query(..., description="Search query")
):
    """
    Search drugs by name, brand name, or target.
    """
    results = search_drugs(q)

    return {
        "query": q,
        "result_count": len(results),
        "results": [d.to_dict() for d in results]
    }

@app.get("/api/v1/drugs/classes", tags=["Drugs"])
async def list_drug_classes():
    """
    List all drug classes.
    """
    return {
        "drug_classes": [
            {"id": dc.name, "name": dc.value}
            for dc in DrugClass
        ]
    }

# =============================================================================
# API Endpoints - Reference Data
# =============================================================================

@app.get("/api/v1/genes", tags=["Reference"])
async def list_genes():
    """
    List all genes in the database with GeneCards information.
    """
    genes = []
    for gene_name, mutations in ALL_MUTATIONS.items():
        gene_info = get_gene_info(gene_name)
        gene_data = {
            "symbol": gene_name,
            "mutation_count": len(mutations),
            "mutations": list(mutations.keys()),
            "genecards_url": get_genecards_url(gene_name)
        }
        if gene_info:
            gene_data.update({
                "name": gene_info.name,
                "chromosome": gene_info.chromosome,
                "description": gene_info.description,
                "pathway": gene_info.pathway,
                "external_links": {
                    "genecards": gene_info.genecards_url,
                    "ncbi": gene_info.ncbi_url,
                    "ensembl": gene_info.ensembl_url,
                    "uniprot": gene_info.uniprot_url,
                    "cosmic": gene_info.cosmic_url,
                    "oncokb": gene_info.oncokb_url
                }
            })
        genes.append(gene_data)

    return {"genes": genes}

@app.get("/api/v1/genes/{gene_symbol}", tags=["Reference"])
async def get_gene_detail(gene_symbol: str):
    """
    Get detailed information about a specific gene including GeneCards data.
    """
    gene_info = get_gene_info(gene_symbol)
    mutations = get_all_mutations_for_gene(gene_symbol)

    if not gene_info and not mutations:
        raise HTTPException(status_code=404, detail=f"Gene {gene_symbol} not found")

    response = {
        "symbol": gene_symbol.upper(),
        "genecards_url": get_genecards_url(gene_symbol)
    }

    if gene_info:
        response.update(gene_info.to_dict())

    if mutations:
        response["mutations"] = {
            "count": len(mutations),
            "list": [m.to_dict() for m in mutations.values()]
        }

    return response

@app.get("/api/v1/cancer-types", tags=["Reference"])
async def list_cancer_types():
    """
    List all cancer types.
    """
    return {
        "cancer_types": [
            {"id": ct.name, "name": ct.value}
            for ct in CancerType
        ]
    }

@app.get("/api/v1/evidence-levels", tags=["Reference"])
async def list_evidence_levels():
    """
    List evidence levels for clinical actionability.

    Based on AMP/ASCO/CAP guidelines.
    """
    return {
        "evidence_levels": [
            {"id": el.name, "description": el.value}
            for el in EvidenceLevel
        ]
    }

@app.get("/api/v1/resistance-levels", tags=["Reference"])
async def list_resistance_levels():
    """
    List resistance interpretation levels and their score ranges.
    """
    from models import RESISTANCE_SCORE_THRESHOLDS

    return {
        "resistance_levels": [
            {
                "level": rl.name,
                "description": rl.value,
                "score_range": {
                    "min": RESISTANCE_SCORE_THRESHOLDS[rl][0],
                    "max": RESISTANCE_SCORE_THRESHOLDS[rl][1] if RESISTANCE_SCORE_THRESHOLDS[rl][1] != float('inf') else "∞"
                }
            }
            for rl in ResistanceLevel
        ]
    }

# =============================================================================
# API Endpoints - Algorithm Information
# =============================================================================

@app.get("/api/v1/algorithm", tags=["Algorithm"])
async def get_algorithm_info():
    """
    Get information about the interpretation algorithm.
    """
    return {
        "name": "OncoDB Resistance Interpretation Algorithm",
        "version": "1.0",
        "description": "Penalty score-based drug resistance interpretation for oncology",
        "scoring_method": "Additive penalty scores for each mutation",
        "resistance_thresholds": {
            "susceptible": "Score 0-9",
            "potential_low": "Score 10-14",
            "low": "Score 15-29",
            "intermediate": "Score 30-59",
            "high": "Score 60+"
        },
        "negative_scores": "Indicate sensitizing mutations (better drug response)",
        "supported_genes": list(ALL_MUTATIONS.keys()),
        "supported_drugs": len(ALL_DRUGS),
        "last_updated": "2024-01-01"
    }

# =============================================================================
# API Endpoints - Export
# =============================================================================

@app.get("/api/v1/export/mutations", tags=["Export"])
async def export_mutations(format: str = Query("json", description="Export format: json or csv")):
    """
    Export the complete mutation database.
    """
    all_muts = []
    for gene_name, mutations in ALL_MUTATIONS.items():
        for mut_name, mutation in mutations.items():
            all_muts.append(mutation.to_dict())

    if format == "csv":
        # Generate CSV
        import csv
        import io

        output = io.StringIO()
        if all_muts:
            writer = csv.DictWriter(output, fieldnames=all_muts[0].keys())
            writer.writeheader()
            for mut in all_muts:
                # Flatten nested structures for CSV
                flat_mut = {k: str(v) if isinstance(v, (list, dict)) else v for k, v in mut.items()}
                writer.writerow(flat_mut)

        return JSONResponse(
            content={"csv": output.getvalue()},
            media_type="application/json"
        )

    return {"mutations": all_muts}

@app.get("/api/v1/export/drugs", tags=["Export"])
async def export_drugs(format: str = Query("json", description="Export format")):
    """
    Export the complete drug database.
    """
    drugs = [d.to_dict() for d in ALL_DRUGS.values()]
    return {"drugs": drugs}

# =============================================================================
# Health Check
# =============================================================================

@app.get("/health", tags=["System"])
async def health_check():
    """Health check endpoint."""
    return {
        "status": "healthy",
        "service": "OncoDB API",
        "version": "1.0",
        "timestamp": datetime.now().isoformat()
    }

@app.get("/api", tags=["System"])
async def api_root():
    """Root endpoint with API information."""
    return {
        "name": "OncoDB - Oncology Drug Resistance Database",
        "version": "1.0",
        "description": "Oncology drug resistance interpretation using hybrid scoring",
        "disclaimer": DISCLAIMER["warning"],
        "documentation": "/docs",
        "endpoints": {
            "interpret": "/api/v1/interpret",
            "mutations": "/api/v1/mutations",
            "drugs": "/api/v1/drugs",
            "genes": "/api/v1/genes",
            "disclaimer": "/api/v1/disclaimer"
        }
    }

@app.get("/api/v1/disclaimer", tags=["System"])
async def get_disclaimer():
    """
    Get the full disclaimer for OncoDB.

    This endpoint returns the complete disclaimer that should be displayed
    to users when integrating with OncoDB or using its data.
    """
    return {
        "disclaimer": DISCLAIMER,
        "acknowledgement_required": True,
        "usage_terms": (
            "By using this database, you acknowledge that: "
            "(1) This is for research use only; "
            "(2) Results should not be used for clinical decision making; "
            "(3) You will cite OncoDB appropriately in publications; "
            "(4) You will not redistribute the data without attribution."
        )
    }


# =============================================================================
# Serve Frontend
# =============================================================================

# Get the frontend directory path
FRONTEND_DIR = os.path.join(os.path.dirname(os.path.dirname(__file__)), "frontend")

@app.get("/", response_class=HTMLResponse, include_in_schema=False)
async def serve_frontend():
    """Serve the main web interface."""
    index_path = os.path.join(FRONTEND_DIR, "index.html")
    if os.path.exists(index_path):
        with open(index_path, "r") as f:
            return HTMLResponse(content=f.read())
    return HTMLResponse(content="<h1>OncoDB</h1><p>Frontend not found. Use /docs for API.</p>")


# =============================================================================
# Report Generation Endpoints
# =============================================================================

# Global report generator instance
report_generator = ReportGenerator()


@app.post("/api/v1/report/generate", tags=["Reports"])
async def generate_report_from_file(
    file: UploadFile = File(..., description="Biomarker file to analyze")
):
    """
    Generate a comprehensive analysis report from a biomarker file.

    Returns detailed analysis including:
    - Gene annotations with GeneCards information
    - Mutation clinical significance
    - Drug sensitivity/resistance profiles
    - Pathway analysis
    - Therapeutic implications
    - Additional testing recommendations
    """
    try:
        content = await file.read()
        content_str = content.decode('utf-8')
    except UnicodeDecodeError:
        raise HTTPException(status_code=400, detail="File must be UTF-8 encoded text")

    # Parse file
    parser = BiomarkerFileParser()
    parse_result = parser.parse(content_str, file.filename or "")

    if not parse_result.success:
        raise HTTPException(
            status_code=400,
            detail=f"Failed to parse file: {'; '.join(parse_result.errors)}"
        )

    # Get mutation string and interpret
    mutation_string = parse_result.get_mutation_string()
    interpreter = ResistanceInterpreter()
    interpretation = interpreter.interpret_mutations(mutation_string)

    # Generate comprehensive report
    report = report_generator.generate_report(
        interpretation_result={
            "mutations": [m.to_dict() for m in interpretation.mutations],
            "drug_scores": [
                {
                    "drug_id": s.drug_id,
                    "drug_name": s.drug_name,
                    "total_score": s.total_score,
                    "resistance_level": s.resistance_level.value,
                    "interpretation": s.interpretation
                }
                for s in interpretation.drug_scores
            ]
        },
        parsed_variants=[
            {
                "gene": v.gene,
                "protein_change": v.protein_change,
                "variant_type": v.variant_type,
                "allele_frequency": v.allele_frequency,
                "clinical_significance": v.clinical_significance
            }
            for v in parse_result.variants
        ],
        fusions=[
            {"gene1": f.gene1, "gene2": f.gene2, "fusion_type": f.fusion_type}
            for f in parse_result.fusions
        ],
        cnas=[
            {"gene": c.gene, "status": c.status, "copy_number": c.copy_number}
            for c in parse_result.copy_number_alterations
        ],
        sample_info={
            "sample_id": parse_result.sample_id,
            "patient_id": parse_result.patient_id,
            "tumor_type": parse_result.tumor_type,
            "file_format": parse_result.file_format.value,
            "detected_lab": parse_result.detected_lab
        }
    )

    return {
        "disclaimer": DISCLAIMER,
        "report": report.to_dict()
    }


@app.post("/api/v1/report/export/json", tags=["Reports"])
async def export_report_json(
    file: UploadFile = File(..., description="Biomarker file to analyze")
):
    """
    Generate and export analysis report as JSON file.
    """
    try:
        content = await file.read()
        content_str = content.decode('utf-8')
    except UnicodeDecodeError:
        raise HTTPException(status_code=400, detail="File must be UTF-8 encoded text")

    # Parse and analyze
    parser = BiomarkerFileParser()
    parse_result = parser.parse(content_str, file.filename or "")

    if not parse_result.success:
        raise HTTPException(status_code=400, detail=f"Parse error: {parse_result.errors}")

    mutation_string = parse_result.get_mutation_string()
    interpreter = ResistanceInterpreter()
    interpretation = interpreter.interpret_mutations(mutation_string)

    # Generate report
    report = report_generator.generate_report(
        interpretation_result={
            "mutations": [m.to_dict() for m in interpretation.mutations],
            "drug_scores": [
                {
                    "drug_id": s.drug_id,
                    "drug_name": s.drug_name,
                    "total_score": s.total_score,
                    "resistance_level": s.resistance_level.value,
                    "interpretation": s.interpretation
                }
                for s in interpretation.drug_scores
            ]
        },
        parsed_variants=[{"gene": v.gene, "protein_change": v.protein_change, "variant_type": v.variant_type, "allele_frequency": v.allele_frequency} for v in parse_result.variants],
        fusions=[{"gene1": f.gene1, "gene2": f.gene2, "fusion_type": f.fusion_type} for f in parse_result.fusions],
        cnas=[{"gene": c.gene, "status": c.status, "copy_number": c.copy_number} for c in parse_result.copy_number_alterations],
        sample_info={"sample_id": parse_result.sample_id, "tumor_type": parse_result.tumor_type, "file_format": parse_result.file_format.value, "detected_lab": parse_result.detected_lab}
    )

    json_content = report_generator.export_to_json(report)

    return Response(
        content=json_content,
        media_type="application/json",
        headers={"Content-Disposition": f"attachment; filename=oncodb_report_{report.report_id}.json"}
    )


@app.post("/api/v1/report/export/csv", tags=["Reports"])
async def export_report_csv(
    file: UploadFile = File(..., description="Biomarker file to analyze")
):
    """
    Generate and export analysis report as CSV file.
    """
    try:
        content = await file.read()
        content_str = content.decode('utf-8')
    except UnicodeDecodeError:
        raise HTTPException(status_code=400, detail="File must be UTF-8 encoded text")

    # Parse and analyze
    parser = BiomarkerFileParser()
    parse_result = parser.parse(content_str, file.filename or "")

    if not parse_result.success:
        raise HTTPException(status_code=400, detail=f"Parse error: {parse_result.errors}")

    mutation_string = parse_result.get_mutation_string()
    interpreter = ResistanceInterpreter()
    interpretation = interpreter.interpret_mutations(mutation_string)

    # Generate report
    report = report_generator.generate_report(
        interpretation_result={
            "mutations": [m.to_dict() for m in interpretation.mutations],
            "drug_scores": [
                {
                    "drug_id": s.drug_id,
                    "drug_name": s.drug_name,
                    "total_score": s.total_score,
                    "resistance_level": s.resistance_level.value,
                    "interpretation": s.interpretation
                }
                for s in interpretation.drug_scores
            ]
        },
        parsed_variants=[{"gene": v.gene, "protein_change": v.protein_change, "variant_type": v.variant_type, "allele_frequency": v.allele_frequency} for v in parse_result.variants],
        fusions=[{"gene1": f.gene1, "gene2": f.gene2, "fusion_type": f.fusion_type} for f in parse_result.fusions],
        cnas=[{"gene": c.gene, "status": c.status, "copy_number": c.copy_number} for c in parse_result.copy_number_alterations],
        sample_info={"sample_id": parse_result.sample_id, "tumor_type": parse_result.tumor_type, "file_format": parse_result.file_format.value, "detected_lab": parse_result.detected_lab}
    )

    csv_content = report_generator.export_to_csv(report)

    return Response(
        content=csv_content,
        media_type="text/csv",
        headers={"Content-Disposition": f"attachment; filename=oncodb_report_{report.report_id}.csv"}
    )


@app.post("/api/v1/report/export/html", tags=["Reports"])
async def export_report_html(
    file: UploadFile = File(..., description="Biomarker file to analyze")
):
    """
    Generate and export analysis report as HTML file (printable/PDF-ready).
    """
    try:
        content = await file.read()
        content_str = content.decode('utf-8')
    except UnicodeDecodeError:
        raise HTTPException(status_code=400, detail="File must be UTF-8 encoded text")

    # Parse and analyze
    parser = BiomarkerFileParser()
    parse_result = parser.parse(content_str, file.filename or "")

    if not parse_result.success:
        raise HTTPException(status_code=400, detail=f"Parse error: {parse_result.errors}")

    mutation_string = parse_result.get_mutation_string()
    interpreter = ResistanceInterpreter()
    interpretation = interpreter.interpret_mutations(mutation_string)

    # Generate report
    report = report_generator.generate_report(
        interpretation_result={
            "mutations": [m.to_dict() for m in interpretation.mutations],
            "drug_scores": [
                {
                    "drug_id": s.drug_id,
                    "drug_name": s.drug_name,
                    "total_score": s.total_score,
                    "resistance_level": s.resistance_level.value,
                    "interpretation": s.interpretation
                }
                for s in interpretation.drug_scores
            ]
        },
        parsed_variants=[{"gene": v.gene, "protein_change": v.protein_change, "variant_type": v.variant_type, "allele_frequency": v.allele_frequency} for v in parse_result.variants],
        fusions=[{"gene1": f.gene1, "gene2": f.gene2, "fusion_type": f.fusion_type} for f in parse_result.fusions],
        cnas=[{"gene": c.gene, "status": c.status, "copy_number": c.copy_number} for c in parse_result.copy_number_alterations],
        sample_info={"sample_id": parse_result.sample_id, "tumor_type": parse_result.tumor_type, "file_format": parse_result.file_format.value, "detected_lab": parse_result.detected_lab}
    )

    html_content = report_generator.export_to_html(report)

    return Response(
        content=html_content,
        media_type="text/html",
        headers={"Content-Disposition": f"attachment; filename=oncodb_report_{report.report_id}.html"}
    )


@app.post("/api/v1/report/mutations", tags=["Reports"])
async def generate_report_from_mutations(
    mutations: str = Body(..., embed=True, description="Comma-separated mutation list"),
    sample_id: str = Body("", embed=True, description="Optional sample ID"),
    tumor_type: str = Body("", embed=True, description="Optional tumor type")
):
    """
    Generate a comprehensive analysis report from a mutation string.

    Example: "EGFR L858R, T790M, KRAS G12C"
    """
    interpreter = ResistanceInterpreter()
    interpretation = interpreter.interpret_mutations(mutations)

    # Parse mutations for variants list
    parsed_variants = []
    for m in interpretation.mutations:
        parsed_variants.append({
            "gene": m.gene,
            "protein_change": m.protein_change,
            "variant_type": m.mutation_type,
            "allele_frequency": 0
        })

    # Generate report
    report = report_generator.generate_report(
        interpretation_result={
            "mutations": [m.to_dict() for m in interpretation.mutations],
            "drug_scores": [
                {
                    "drug_id": s.drug_id,
                    "drug_name": s.drug_name,
                    "total_score": s.total_score,
                    "resistance_level": s.resistance_level.value,
                    "interpretation": s.interpretation
                }
                for s in interpretation.drug_scores
            ]
        },
        parsed_variants=parsed_variants,
        sample_info={"sample_id": sample_id, "tumor_type": tumor_type}
    )

    return {
        "disclaimer": DISCLAIMER,
        "report": report.to_dict()
    }


# =============================================================================
# Run Server
# =============================================================================

if __name__ == "__main__":
    import uvicorn
    uvicorn.run(app, host="0.0.0.0", port=8000)
