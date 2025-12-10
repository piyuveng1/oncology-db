"""
OncoDB - Drug Resistance Interpretation Engine (Hybrid Approach)

This interpreter uses a hybrid approach combining:
1. Base penalty scores (additive scoring)
2. Interaction rules (epistatic effects, non-additive interactions)
3. Context modifiers (tissue type, prior therapy)
4. Confidence scoring
5. Warning flags for special considerations

This approach provides more accurate predictions than simple additive scoring
while maintaining interpretability.
"""

from typing import List, Dict, Optional, Tuple
from dataclasses import dataclass, field
from backend.models import (
    Mutation, Drug, DrugResistanceScore, ResistanceLevel,
    SequenceAnalysisResult, get_resistance_level, RESISTANCE_SCORE_THRESHOLDS,
    EvidenceLevel
)
from backend.mutation_database import ALL_MUTATIONS, get_mutation, search_mutations
from backend.drug_database import ALL_DRUGS, get_drug, get_drugs_for_target
from backend.interaction_rules import (
    InteractionEngine, interaction_engine,
    ConfidenceLevel, Warning, WarningType
)


@dataclass
class EnhancedDrugScore:
    """Enhanced drug resistance score with confidence and warnings"""
    drug_id: str
    drug_name: str
    base_score: int                    # From additive penalty scores
    interaction_modifier: int          # From interaction rules
    context_modifier: int              # From tissue/therapy context
    total_score: int                   # Final combined score
    resistance_level: ResistanceLevel
    confidence: ConfidenceLevel
    contributing_mutations: List[Dict]
    interpretation: str
    warnings: List[Dict] = field(default_factory=list)
    interaction_explanation: Optional[str] = None

    def to_dict(self) -> Dict:
        return {
            "drug_id": self.drug_id,
            "drug_name": self.drug_name,
            "base_score": self.base_score,
            "interaction_modifier": self.interaction_modifier,
            "context_modifier": self.context_modifier,
            "total_score": self.total_score,
            "resistance_level": self.resistance_level.value,
            "confidence": self.confidence.value,
            "contributing_mutations": self.contributing_mutations,
            "interpretation": self.interpretation,
            "warnings": self.warnings,
            "interaction_explanation": self.interaction_explanation
        }


@dataclass
class InterpretationResult:
    """Complete interpretation result for a mutation profile"""
    mutations: List[Mutation]
    drug_scores: List[DrugResistanceScore]
    enhanced_scores: List[EnhancedDrugScore]
    summary: str
    recommendations: List[str]
    warnings: List[Dict]
    confidence: ConfidenceLevel
    clinical_trials: List[str] = field(default_factory=list)
    context_applied: Dict = field(default_factory=dict)


class ResistanceInterpreter:
    """
    Main interpretation engine for oncology drug resistance
    Uses hybrid approach: penalty scores + interaction rules + context modifiers
    """

    def __init__(self):
        self.mutations_db = ALL_MUTATIONS
        self.drugs_db = ALL_DRUGS
        self.interaction_engine = interaction_engine

    def parse_mutation_list(self, mutation_string: str) -> List[Tuple[str, str]]:
        """
        Parse a mutation list string into gene-mutation pairs
        Accepts formats like:
        - "EGFR L858R, T790M"
        - "EGFR:L858R, EGFR:T790M"
        - "EGFR L858R; KRAS G12C"
        """
        mutations = []
        current_gene = None

        # Normalize separators
        normalized = mutation_string.replace(';', ',').replace('\n', ',')

        for part in normalized.split(','):
            part = part.strip()
            if not part:
                continue

            # Check for gene:mutation format
            if ':' in part:
                gene, mut = part.split(':', 1)
                current_gene = gene.strip().upper()
                mutations.append((current_gene, mut.strip()))
            # Check for "GENE mutation" format
            elif ' ' in part:
                tokens = part.split()
                # First token might be gene name
                if tokens[0].upper() in self.mutations_db or tokens[0].upper() in [
                    'EGFR', 'KRAS', 'BRAF', 'ALK', 'HER2', 'ERBB2', 'BCR-ABL',
                    'PIK3CA', 'BRCA1', 'BRCA2', 'RET', 'ROS1', 'MET', 'NTRK1',
                    'NTRK2', 'NTRK3', 'BCR_ABL', 'TP53', 'STK11', 'KEAP1', 'PTEN'
                ]:
                    current_gene = tokens[0].upper()
                    for mut in tokens[1:]:
                        mutations.append((current_gene, mut.strip()))
                elif current_gene:
                    # Assume same gene as before
                    for token in tokens:
                        mutations.append((current_gene, token.strip()))
            else:
                # Just mutation name, use current gene
                if current_gene:
                    mutations.append((current_gene, part))

        return mutations

    def lookup_mutation(self, gene: str, mutation_name: str) -> Optional[Mutation]:
        """Look up a mutation in the database"""
        gene_upper = gene.upper().replace('-', '_')

        # Direct lookup
        if gene_upper in self.mutations_db:
            gene_muts = self.mutations_db[gene_upper]
            # Try exact match
            if mutation_name in gene_muts:
                return gene_muts[mutation_name]
            # Try case-insensitive match
            for key, mut in gene_muts.items():
                if key.lower() == mutation_name.lower():
                    return mut
                if mut.protein_change.lower() == mutation_name.lower():
                    return mut

        # Search across all mutations
        results = search_mutations(f"{gene} {mutation_name}")
        if results:
            return results[0]

        return None

    def calculate_base_score(
        self,
        drug_id: str,
        mutations: List[Mutation]
    ) -> Tuple[int, List[Dict]]:
        """
        Calculate base penalty score (additive) for a drug
        Returns score and list of contributing mutations
        """
        total_score = 0
        contributing = []

        for mutation in mutations:
            if drug_id in mutation.resistance_scores:
                score = mutation.resistance_scores[drug_id]
                total_score += score
                contributing.append({
                    "mutation": f"{mutation.gene} {mutation.protein_change}",
                    "score": score,
                    "comment": mutation.comments[:200] if mutation.comments else ""
                })

        return total_score, contributing

    def calculate_enhanced_drug_score(
        self,
        drug_id: str,
        mutations: List[Mutation],
        mutation_strings: List[str],
        interaction_modifiers: Dict[str, int],
        context_modifiers: Dict[str, int],
        warnings: List[Warning],
        overall_confidence: ConfidenceLevel
    ) -> EnhancedDrugScore:
        """
        Calculate enhanced drug score including interactions and context
        """
        drug = get_drug(drug_id)
        if not drug:
            return None

        # Calculate base score
        base_score, contributing = self.calculate_base_score(drug_id, mutations)

        # Get interaction modifier for this drug
        interaction_modifier = interaction_modifiers.get(drug_id, 0)

        # Get context modifier for this drug
        context_modifier = context_modifiers.get(drug_id, 0)

        # Calculate total score
        total_score = base_score + interaction_modifier + context_modifier

        # Determine resistance level from total score
        resistance_level = get_resistance_level(total_score)

        # Calculate drug-specific confidence
        drug_confidence = self._calculate_drug_confidence(
            drug_id, contributing, interaction_modifier, context_modifier, overall_confidence
        )

        # Get drug-specific warnings
        drug_warnings = [w.to_dict() for w in warnings if drug_id in w.affected_drugs]

        # Get interaction explanation if applicable
        interaction_explanation = None
        if interaction_modifier != 0:
            interaction_explanation = self.interaction_engine.explain_interaction(
                mutation_strings, drug_id
            )

        # Generate interpretation
        interpretation = self._generate_enhanced_interpretation(
            drug, base_score, interaction_modifier, context_modifier,
            total_score, resistance_level, contributing, drug_warnings
        )

        return EnhancedDrugScore(
            drug_id=drug_id,
            drug_name=drug.name,
            base_score=base_score,
            interaction_modifier=interaction_modifier,
            context_modifier=context_modifier,
            total_score=total_score,
            resistance_level=resistance_level,
            confidence=drug_confidence,
            contributing_mutations=contributing,
            interpretation=interpretation,
            warnings=drug_warnings,
            interaction_explanation=interaction_explanation
        )

    def _calculate_drug_confidence(
        self,
        drug_id: str,
        contributing: List[Dict],
        interaction_modifier: int,
        context_modifier: int,
        overall_confidence: ConfidenceLevel
    ) -> ConfidenceLevel:
        """Calculate confidence for a specific drug prediction"""
        # Start with overall confidence
        confidence_order = [
            ConfidenceLevel.HIGH,
            ConfidenceLevel.MODERATE,
            ConfidenceLevel.LOW,
            ConfidenceLevel.VERY_LOW
        ]
        conf_idx = confidence_order.index(overall_confidence)

        # Boost confidence if we have direct evidence
        if contributing:
            conf_idx = max(0, conf_idx - 1)

        # Lower confidence if we're relying heavily on modifiers
        if abs(interaction_modifier) > 30 or abs(context_modifier) > 30:
            conf_idx = min(len(confidence_order) - 1, conf_idx + 1)

        return confidence_order[conf_idx]

    def _generate_enhanced_interpretation(
        self,
        drug: Drug,
        base_score: int,
        interaction_modifier: int,
        context_modifier: int,
        total_score: int,
        level: ResistanceLevel,
        contributing: List[Dict],
        warnings: List[Dict]
    ) -> str:
        """Generate enhanced clinical interpretation text"""
        parts = []

        # Main resistance interpretation
        if level == ResistanceLevel.SUSCEPTIBLE:
            if total_score < 0:
                parts.append(f"Sensitizing mutations indicate favorable response to {drug.name}.")
            else:
                parts.append(f"No significant resistance to {drug.name} detected.")
        elif level == ResistanceLevel.POTENTIAL_LOW:
            parts.append(f"Potential low-level resistance to {drug.name}. Monitor response closely.")
        elif level == ResistanceLevel.LOW:
            parts.append(f"Low-level resistance to {drug.name}. Consider alternative agents.")
        elif level == ResistanceLevel.INTERMEDIATE:
            parts.append(f"Intermediate resistance to {drug.name}. Alternative therapy recommended.")
        elif level == ResistanceLevel.HIGH:
            parts.append(f"High-level resistance to {drug.name}. Drug likely ineffective.")

        # Add score breakdown if complex
        if interaction_modifier != 0 or context_modifier != 0:
            score_parts = [f"Base: {base_score:+d}"]
            if interaction_modifier != 0:
                score_parts.append(f"Interaction: {interaction_modifier:+d}")
            if context_modifier != 0:
                score_parts.append(f"Context: {context_modifier:+d}")
            parts.append(f"Score breakdown: {', '.join(score_parts)} = {total_score}")

        # Add warning summary
        critical_warnings = [w for w in warnings if w.get('severity') == 'critical']
        if critical_warnings:
            parts.append(f"CAUTION: {len(critical_warnings)} critical consideration(s) - see warnings.")

        return " ".join(parts)

    def _generate_interpretation(
        self,
        drug: Drug,
        score: int,
        level: ResistanceLevel,
        contributing: List[Dict]
    ) -> str:
        """Generate basic clinical interpretation text (for backward compatibility)"""
        if level == ResistanceLevel.SUSCEPTIBLE:
            if score < 0:
                return f"Mutations indicate sensitivity to {drug.name}. Consider as treatment option."
            return f"No significant resistance mutations detected for {drug.name}."

        elif level == ResistanceLevel.POTENTIAL_LOW:
            return f"Potential low-level resistance to {drug.name}. May retain clinical activity but monitor closely."

        elif level == ResistanceLevel.LOW:
            return f"Low-level resistance to {drug.name}. Reduced efficacy expected. Consider alternative agents."

        elif level == ResistanceLevel.INTERMEDIATE:
            return f"Intermediate resistance to {drug.name}. Significantly reduced efficacy expected. Alternative therapy recommended."

        elif level == ResistanceLevel.HIGH:
            return f"High-level resistance to {drug.name}. Drug likely ineffective. Use alternative agent."

        return "Unable to determine resistance level."

    def interpret_mutations(
        self,
        mutation_input: str,
        tissue_type: Optional[str] = None,
        prior_therapies: Optional[List[str]] = None
    ) -> InterpretationResult:
        """
        Main interpretation function using hybrid approach

        Args:
            mutation_input: String of mutations (e.g., "EGFR L858R, T790M")
            tissue_type: Optional tissue context (e.g., "nsclc", "colorectal", "melanoma")
            prior_therapies: Optional list of prior therapies

        Returns:
            InterpretationResult with enhanced scoring and warnings
        """
        # Parse mutations
        parsed = self.parse_mutation_list(mutation_input)

        # Look up mutations in database
        found_mutations = []
        unknown_mutations = []
        mutation_strings = []

        for gene, mut_name in parsed:
            mutation = self.lookup_mutation(gene, mut_name)
            if mutation:
                found_mutations.append(mutation)
                mutation_strings.append(f"{mutation.gene} {mutation.protein_change}")
            else:
                unknown_mutations.append(f"{gene} {mut_name}")
                # Still add to mutation strings for interaction checking
                mutation_strings.append(f"{gene} {mut_name}")

        # Evaluate interactions using the interaction engine
        interaction_modifiers, warnings, overall_confidence = self.interaction_engine.evaluate_interactions(
            mutation_strings,
            tissue_type=tissue_type,
            prior_therapies=prior_therapies
        )

        # Get context modifiers (if tissue type provided)
        context_modifiers = {}
        if tissue_type:
            from backend.interaction_rules import TISSUE_CONTEXT_MODIFIERS
            if tissue_type.lower() in TISSUE_CONTEXT_MODIFIERS:
                for modifier in TISSUE_CONTEXT_MODIFIERS[tissue_type.lower()]:
                    for drug_id, value in modifier.score_modifier.items():
                        context_modifiers[drug_id] = context_modifiers.get(drug_id, 0) + value

        # Determine relevant drugs based on genes
        relevant_genes = set(m.gene for m in found_mutations)
        relevant_drugs = set()

        for gene in relevant_genes:
            for drug in get_drugs_for_target(gene):
                relevant_drugs.add(drug.id)

        # Also add drugs from mutation resistance scores
        for mutation in found_mutations:
            for drug_id in mutation.resistance_scores.keys():
                relevant_drugs.add(drug_id)

        # Also add drugs from interaction modifiers
        relevant_drugs.update(interaction_modifiers.keys())
        relevant_drugs.update(context_modifiers.keys())

        # Calculate enhanced scores for all relevant drugs
        enhanced_scores = []
        basic_scores = []

        for drug_id in relevant_drugs:
            # Enhanced score
            enhanced = self.calculate_enhanced_drug_score(
                drug_id, found_mutations, mutation_strings,
                interaction_modifiers, context_modifiers,
                warnings, overall_confidence
            )
            if enhanced:
                enhanced_scores.append(enhanced)

            # Basic score for backward compatibility
            drug = get_drug(drug_id)
            if drug:
                base_score, contributing = self.calculate_base_score(drug_id, found_mutations)
                # For basic score, still include interaction modifiers
                total_score = base_score + interaction_modifiers.get(drug_id, 0)
                basic_scores.append(DrugResistanceScore(
                    drug_id=drug_id,
                    drug_name=drug.name,
                    total_score=total_score,
                    resistance_level=get_resistance_level(total_score),
                    contributing_mutations=contributing,
                    interpretation=self._generate_interpretation(
                        drug, total_score, get_resistance_level(total_score), contributing
                    )
                ))

        # Sort by resistance level and score
        enhanced_scores.sort(key=lambda x: (
            list(ResistanceLevel).index(x.resistance_level),
            x.total_score
        ))

        basic_scores.sort(key=lambda x: (
            list(ResistanceLevel).index(x.resistance_level),
            x.total_score
        ))

        # Generate summary and recommendations
        summary = self._generate_enhanced_summary(
            found_mutations, enhanced_scores, unknown_mutations, warnings, overall_confidence
        )
        recommendations = self._generate_enhanced_recommendations(
            found_mutations, enhanced_scores, warnings, tissue_type
        )

        return InterpretationResult(
            mutations=found_mutations,
            drug_scores=basic_scores,
            enhanced_scores=enhanced_scores,
            summary=summary,
            recommendations=recommendations,
            warnings=[w.to_dict() for w in warnings],
            confidence=overall_confidence,
            context_applied={
                "tissue_type": tissue_type,
                "prior_therapies": prior_therapies or [],
                "interaction_modifiers_applied": len(interaction_modifiers),
                "context_modifiers_applied": len(context_modifiers)
            }
        )

    def _generate_summary(
        self,
        mutations: List[Mutation],
        drug_scores: List[DrugResistanceScore],
        unknown: List[str]
    ) -> str:
        """Generate basic summary text (for backward compatibility)"""
        lines = []

        lines.append(f"Analyzed {len(mutations)} known mutation(s)")
        if unknown:
            lines.append(f"Note: {len(unknown)} mutation(s) not found in database: {', '.join(unknown)}")

        sensitive = [d for d in drug_scores if d.resistance_level == ResistanceLevel.SUSCEPTIBLE and d.total_score < 0]
        resistant = [d for d in drug_scores if d.resistance_level in [ResistanceLevel.HIGH, ResistanceLevel.INTERMEDIATE]]

        if sensitive:
            lines.append(f"\nSensitizing mutations detected for: {', '.join(d.drug_name for d in sensitive)}")

        if resistant:
            lines.append(f"\nResistance detected to: {', '.join(d.drug_name for d in resistant)}")

        return '\n'.join(lines)

    def _generate_enhanced_summary(
        self,
        mutations: List[Mutation],
        enhanced_scores: List[EnhancedDrugScore],
        unknown: List[str],
        warnings: List[Warning],
        confidence: ConfidenceLevel
    ) -> str:
        """Generate enhanced summary with confidence and warnings"""
        lines = []

        # Header with confidence
        lines.append(f"=== INTERPRETATION SUMMARY ===")
        lines.append(f"Confidence Level: {confidence.value}")
        lines.append(f"Mutations Analyzed: {len(mutations)} known, {len(unknown)} unknown")

        if unknown:
            lines.append(f"Unrecognized: {', '.join(unknown[:5])}" + ("..." if len(unknown) > 5 else ""))

        # Critical warnings first
        critical = [w for w in warnings if w.severity == "critical"]
        if critical:
            lines.append(f"\n!!! {len(critical)} CRITICAL CONSIDERATION(S) !!!")
            for w in critical[:2]:  # Show first 2
                lines.append(f"  - {w.message}")

        # Drug summary
        sensitive = [d for d in enhanced_scores if d.total_score < 0]
        susceptible = [d for d in enhanced_scores if d.resistance_level == ResistanceLevel.SUSCEPTIBLE and d.total_score >= 0]
        resistant = [d for d in enhanced_scores if d.resistance_level in [ResistanceLevel.HIGH, ResistanceLevel.INTERMEDIATE]]

        if sensitive:
            lines.append(f"\nSensitizing mutations for: {', '.join(d.drug_name for d in sensitive[:5])}")

        if resistant:
            lines.append(f"Resistance detected to: {', '.join(d.drug_name for d in resistant[:5])}")

        # Note about scoring method
        interaction_effects = sum(1 for d in enhanced_scores if d.interaction_modifier != 0)
        if interaction_effects > 0:
            lines.append(f"\nNote: {interaction_effects} drug(s) have score adjustments from mutation interactions")

        return '\n'.join(lines)

    def _generate_recommendations(
        self,
        mutations: List[Mutation],
        drug_scores: List[DrugResistanceScore]
    ) -> List[str]:
        """Generate basic recommendations (for backward compatibility)"""
        recommendations = []

        best_options = [
            d for d in drug_scores
            if d.total_score < 0 or d.resistance_level == ResistanceLevel.SUSCEPTIBLE
        ]
        best_options.sort(key=lambda x: x.total_score)

        if best_options:
            top_drugs = best_options[:3]
            recommendations.append(
                f"Recommended agents: {', '.join(d.drug_name for d in top_drugs)}"
            )

        avoid = [
            d for d in drug_scores
            if d.resistance_level in [ResistanceLevel.HIGH, ResistanceLevel.INTERMEDIATE]
        ]
        if avoid:
            recommendations.append(
                f"Avoid due to resistance: {', '.join(d.drug_name for d in avoid)}"
            )

        return recommendations

    def _generate_enhanced_recommendations(
        self,
        mutations: List[Mutation],
        enhanced_scores: List[EnhancedDrugScore],
        warnings: List[Warning],
        tissue_type: Optional[str]
    ) -> List[str]:
        """Generate enhanced recommendations with context awareness"""
        recommendations = []

        # Best options with confidence
        best_options = [
            d for d in enhanced_scores
            if d.total_score < 0 or d.resistance_level == ResistanceLevel.SUSCEPTIBLE
        ]
        best_options.sort(key=lambda x: x.total_score)

        if best_options:
            # Prioritize high-confidence options
            high_conf = [d for d in best_options if d.confidence == ConfidenceLevel.HIGH]
            if high_conf:
                recommendations.append(
                    f"High-confidence recommended agents: {', '.join(d.drug_name for d in high_conf[:3])}"
                )
            elif best_options:
                conf_level = best_options[0].confidence.value
                recommendations.append(
                    f"Recommended agents ({conf_level} confidence): {', '.join(d.drug_name for d in best_options[:3])}"
                )

        # Drugs to avoid
        avoid = [
            d for d in enhanced_scores
            if d.resistance_level in [ResistanceLevel.HIGH, ResistanceLevel.INTERMEDIATE]
        ]
        if avoid:
            recommendations.append(
                f"Avoid due to resistance: {', '.join(d.drug_name for d in avoid[:5])}"
            )

        # Warning-based recommendations
        for warning in warnings:
            if warning.severity == "critical":
                recommendations.append(f"IMPORTANT: {warning.recommendation}")

        # Gene-specific recommendations
        genes = set(m.gene for m in mutations)
        mutation_names = [f"{m.gene} {m.protein_change}" for m in mutations]

        if 'EGFR' in genes:
            has_t790m = any('T790M' in m.protein_change for m in mutations if m.gene == 'EGFR')
            has_c797s = any('C797S' in m.protein_change for m in mutations if m.gene == 'EGFR')

            if has_t790m and not has_c797s:
                recommendations.append("EGFR T790M detected: Osimertinib is preferred therapy")
            elif has_t790m and has_c797s:
                recommendations.append(
                    "EGFR T790M + C797S detected: Check cis/trans configuration. "
                    "Consider combination therapy or clinical trial enrollment."
                )

        if 'KRAS' in genes:
            has_g12c = any('G12C' in m.protein_change for m in mutations if m.gene == 'KRAS')
            if has_g12c:
                if tissue_type and tissue_type.lower() == 'colorectal':
                    recommendations.append(
                        "KRAS G12C in CRC: Response rates to G12C inhibitors lower than in NSCLC. "
                        "Consider combination approaches."
                    )
                else:
                    recommendations.append("KRAS G12C detected: Sotorasib or adagrasib indicated")

        if 'BRAF' in genes:
            has_v600e = any('V600E' in m.protein_change for m in mutations if m.gene == 'BRAF')
            if has_v600e and tissue_type:
                if tissue_type.lower() == 'colorectal':
                    recommendations.append(
                        "BRAF V600E in CRC: Single-agent BRAF inhibitors ineffective. "
                        "Use encorafenib + cetuximab or triplet therapy."
                    )
                elif tissue_type.lower() == 'melanoma':
                    recommendations.append(
                        "BRAF V600E in melanoma: BRAF + MEK inhibitor combination recommended."
                    )

        if 'ALK' in genes:
            has_g1202r = any('G1202R' in m.protein_change for m in mutations if m.gene == 'ALK')
            if has_g1202r:
                recommendations.append("ALK G1202R detected: Lorlatinib is preferred next-line therapy")

        # Compound mutation recommendations
        if len(mutations) > 2:
            recommendations.append(
                "Multiple mutations detected: Consider comprehensive genomic profiling and tumor board discussion."
            )

        return recommendations

    def calculate_drug_score(
        self,
        drug_id: str,
        mutations: List[Mutation]
    ) -> DrugResistanceScore:
        """
        Calculate basic resistance score for a single drug
        (For backward compatibility with existing API)
        """
        drug = get_drug(drug_id)
        if not drug:
            return None

        base_score, contributing = self.calculate_base_score(drug_id, mutations)
        resistance_level = get_resistance_level(base_score)
        interpretation = self._generate_interpretation(drug, base_score, resistance_level, contributing)

        return DrugResistanceScore(
            drug_id=drug_id,
            drug_name=drug.name,
            total_score=base_score,
            resistance_level=resistance_level,
            contributing_mutations=contributing,
            interpretation=interpretation
        )

    def get_mutation_comments(self, mutations: List[Mutation]) -> List[Dict]:
        """Get detailed comments for each mutation"""
        comments = []
        for mutation in mutations:
            comments.append({
                "mutation": f"{mutation.gene} {mutation.protein_change}",
                "clinical_significance": mutation.clinical_significance,
                "evidence_level": mutation.evidence_level.value if mutation.evidence_level else "Unknown",
                "frequency": f"{mutation.frequency * 100:.1f}%",
                "comment": mutation.comments,
                "references": mutation.pmids
            })
        return comments


# =============================================================================
# Sequence Analysis Functions
# =============================================================================

def analyze_sequence(sequence: str, gene: str) -> Dict:
    """
    Analyze a DNA/protein sequence for mutations
    Simplified implementation - would need reference sequences for full analysis
    """
    return {
        "status": "Sequence analysis requires reference alignment",
        "gene": gene,
        "sequence_length": len(sequence),
        "note": "Submit mutation list for interpretation, or use external variant caller"
    }


def batch_interpret(
    mutation_lists: List[str],
    tissue_type: Optional[str] = None,
    prior_therapies: Optional[List[str]] = None
) -> List[InterpretationResult]:
    """
    Batch interpretation for multiple samples
    """
    interpreter = ResistanceInterpreter()
    results = []

    for mutation_list in mutation_lists:
        result = interpreter.interpret_mutations(
            mutation_list,
            tissue_type=tissue_type,
            prior_therapies=prior_therapies
        )
        results.append(result)

    return results


# =============================================================================
# Quick Interpretation Functions
# =============================================================================

def quick_interpret(
    gene: str,
    mutation: str,
    tissue_type: Optional[str] = None
) -> Dict:
    """Quick single mutation interpretation"""
    interpreter = ResistanceInterpreter()
    result = interpreter.interpret_mutations(
        f"{gene} {mutation}",
        tissue_type=tissue_type
    )

    if not result.mutations:
        return {"error": f"Mutation {gene} {mutation} not found in database"}

    mutation_obj = result.mutations[0]

    return {
        "mutation": f"{gene} {mutation}",
        "clinical_significance": mutation_obj.clinical_significance,
        "evidence_level": mutation_obj.evidence_level.value if mutation_obj.evidence_level else None,
        "confidence": result.confidence.value,
        "drug_resistance": {
            score.drug_name: {
                "score": score.total_score,
                "level": score.resistance_level.value,
                "confidence": score.confidence.value if hasattr(score, 'confidence') else "N/A"
            }
            for score in result.enhanced_scores
        },
        "warnings": result.warnings,
        "recommendations": result.recommendations
    }


# =============================================================================
# Main entry point for testing
# =============================================================================

if __name__ == "__main__":
    interpreter = ResistanceInterpreter()

    print("=" * 70)
    print("Test Case 1: EGFR T790M + C797S (epistatic interaction)")
    print("=" * 70)

    result = interpreter.interpret_mutations("EGFR L858R, T790M, C797S")

    print(f"\nConfidence: {result.confidence.value}")
    print(f"\nSummary:\n{result.summary}")

    print(f"\nWarnings ({len(result.warnings)}):")
    for w in result.warnings:
        print(f"  [{w['severity'].upper()}] {w['message']}")
        print(f"    -> {w['recommendation']}")

    print(f"\nEnhanced Drug Scores:")
    for score in result.enhanced_scores[:5]:
        print(f"  {score.drug_name}:")
        print(f"    Base: {score.base_score}, Interaction: {score.interaction_modifier}, Total: {score.total_score}")
        print(f"    Level: {score.resistance_level.value}, Confidence: {score.confidence.value}")

    print("\n" + "=" * 70)
    print("Test Case 2: BRAF V600E in Colorectal (tissue-specific)")
    print("=" * 70)

    result2 = interpreter.interpret_mutations("BRAF V600E", tissue_type="colorectal")

    print(f"\nConfidence: {result2.confidence.value}")
    print(f"\nSummary:\n{result2.summary}")

    print(f"\nRecommendations:")
    for rec in result2.recommendations:
        print(f"  - {rec}")

    print("\n" + "=" * 70)
    print("Test Case 3: KRAS G12C with STK11 co-mutation")
    print("=" * 70)

    result3 = interpreter.interpret_mutations("KRAS G12C, STK11 loss")

    print(f"\nConfidence: {result3.confidence.value}")

    print(f"\nWarnings ({len(result3.warnings)}):")
    for w in result3.warnings:
        print(f"  [{w['severity'].upper()}] {w['message']}")
