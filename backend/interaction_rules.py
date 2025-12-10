"""
OncoDB - Interaction Rules Engine

This module implements epistatic interactions, context modifiers, and warning flags
to enhance the accuracy of the penalty score system.

The hybrid approach combines:
1. Base penalty scores (additive)
2. Interaction rules (non-additive effects)
3. Context modifiers (tissue type, prior therapy)
4. Confidence scoring
5. Warning flags for special considerations
"""

from enum import Enum
from dataclasses import dataclass, field
from typing import List, Dict, Optional, Tuple, Set
from backend.models import CancerType


class ConfidenceLevel(Enum):
    """Confidence level for predictions"""
    HIGH = "High"           # Well-validated, extensive clinical data
    MODERATE = "Moderate"   # Good evidence but some uncertainty
    LOW = "Low"             # Limited data, extrapolated
    VERY_LOW = "Very Low"   # Novel combination, minimal evidence


class WarningType(Enum):
    """Types of warning flags"""
    EPISTATIC_INTERACTION = "epistatic_interaction"
    CIS_TRANS_CHECK = "cis_trans_check"
    CO_MUTATION_EFFECT = "co_mutation_effect"
    TISSUE_SPECIFIC = "tissue_specific"
    PRIOR_THERAPY_RELEVANT = "prior_therapy_relevant"
    CLONAL_HETEROGENEITY = "clonal_heterogeneity"
    NOVEL_COMBINATION = "novel_combination"
    CONFLICTING_EVIDENCE = "conflicting_evidence"
    RESISTANCE_MECHANISM_UNKNOWN = "resistance_mechanism_unknown"


@dataclass
class Warning:
    """A warning flag for the interpretation"""
    warning_type: WarningType
    severity: str  # "critical", "important", "informational"
    message: str
    recommendation: str
    affected_drugs: List[str] = field(default_factory=list)
    pmids: List[str] = field(default_factory=list)

    def to_dict(self) -> Dict:
        return {
            "type": self.warning_type.value,
            "severity": self.severity,
            "message": self.message,
            "recommendation": self.recommendation,
            "affected_drugs": self.affected_drugs,
            "references": [f"PMID:{p}" for p in self.pmids]
        }


@dataclass
class InteractionEffect:
    """Defines an interaction between mutations"""
    mutations_required: Set[str]  # e.g., {"EGFR T790M", "EGFR C797S"}
    gene: str
    effect_type: str  # "synergistic_resistance", "synthetic_lethality", "epistatic"
    score_modifier: Dict[str, int]  # drug_id -> score adjustment
    description: str
    condition: Optional[str] = None  # e.g., "cis", "trans", "amplified"
    warning: Optional[Warning] = None
    pmids: List[str] = field(default_factory=list)


@dataclass
class ContextModifier:
    """Modifies scores based on context (tissue type, prior therapy)"""
    context_type: str  # "tissue", "prior_therapy", "biomarker"
    context_value: str  # e.g., "NSCLC", "prior_osimertinib", "high_TMB"
    mutations_affected: Set[str]
    score_modifier: Dict[str, int]  # drug_id -> score adjustment
    description: str


@dataclass
class CoMutationEffect:
    """Effects of co-occurring mutations that modify drug response"""
    primary_mutation: str  # The actionable mutation
    co_mutation: str       # The modifier mutation
    effect_on_drugs: Dict[str, int]  # drug_id -> score adjustment
    description: str
    evidence_level: str
    pmids: List[str] = field(default_factory=list)


# =============================================================================
# INTERACTION RULES DATABASE
# =============================================================================

# Epistatic interactions - mutations that don't add up linearly
INTERACTION_RULES: List[InteractionEffect] = [
    # EGFR C797S in cis with T790M - complete osimertinib resistance
    InteractionEffect(
        mutations_required={"EGFR T790M", "EGFR C797S"},
        gene="EGFR",
        effect_type="epistatic",
        score_modifier={
            "osimertinib": 60,  # Additional penalty beyond additive
            "lazertinib": 60,
        },
        description="C797S in cis with T790M confers complete resistance to 3rd-gen EGFR TKIs",
        condition="cis",
        warning=Warning(
            warning_type=WarningType.CIS_TRANS_CHECK,
            severity="critical",
            message="C797S and T790M detected - cis/trans configuration is critical",
            recommendation="Confirm cis/trans status. If C797S is in cis with T790M, "
                          "3rd-gen TKIs will be ineffective. If in trans, combination "
                          "therapy with 1st and 3rd gen TKIs may be considered.",
            affected_drugs=["osimertinib", "lazertinib"],
            pmids=["29151359", "28093075"]
        ),
        pmids=["29151359", "28093075"]
    ),

    # EGFR L858R + exon 20 insertion - different resistance profile
    InteractionEffect(
        mutations_required={"EGFR L858R", "EGFR Exon20ins"},
        gene="EGFR",
        effect_type="epistatic",
        score_modifier={
            "gefitinib": 30,
            "erlotinib": 30,
            "osimertinib": 20,
        },
        description="Concurrent L858R and exon 20 insertion has complex resistance pattern",
        warning=Warning(
            warning_type=WarningType.NOVEL_COMBINATION,
            severity="important",
            message="Unusual combination of sensitizing mutation with exon 20 insertion",
            recommendation="Consider exon 20-specific agents (mobocertinib, amivantamab) "
                          "or clinical trial enrollment.",
            affected_drugs=["gefitinib", "erlotinib", "osimertinib"]
        ),
        pmids=["32467386"]
    ),

    # ALK compound mutations - multiple ALK resistance mutations
    InteractionEffect(
        mutations_required={"ALK G1202R", "ALK L1196M"},
        gene="ALK",
        effect_type="synergistic_resistance",
        score_modifier={
            "crizotinib": 30,
            "alectinib": 40,
            "brigatinib": 30,
            "lorlatinib": 20,
        },
        description="Compound ALK mutations confer broader resistance than individual mutations",
        warning=Warning(
            warning_type=WarningType.EPISTATIC_INTERACTION,
            severity="critical",
            message="Multiple ALK resistance mutations detected - compound resistance",
            recommendation="Lorlatinib may retain some activity but response is unpredictable. "
                          "Consider clinical trial or chemotherapy.",
            affected_drugs=["crizotinib", "alectinib", "brigatinib", "lorlatinib"],
            pmids=["29636358"]
        ),
        pmids=["29636358"]
    ),

    # BCR-ABL compound mutations
    InteractionEffect(
        mutations_required={"BCR_ABL T315I", "BCR_ABL E255K"},
        gene="BCR_ABL",
        effect_type="synergistic_resistance",
        score_modifier={
            "imatinib": 30,
            "dasatinib": 40,
            "nilotinib": 40,
            "ponatinib": 30,
        },
        description="Compound BCR-ABL mutations may confer resistance even to ponatinib",
        warning=Warning(
            warning_type=WarningType.EPISTATIC_INTERACTION,
            severity="critical",
            message="Compound BCR-ABL mutations - pan-TKI resistance possible",
            recommendation="Consider asciminib or clinical trial. Monitor closely if using ponatinib.",
            affected_drugs=["imatinib", "dasatinib", "nilotinib", "ponatinib"],
            pmids=["24227816"]
        ),
        pmids=["24227816"]
    ),

    # BRAF V600E + EGFR activation in CRC
    InteractionEffect(
        mutations_required={"BRAF V600E"},
        gene="BRAF",
        effect_type="tissue_specific",
        score_modifier={
            "vemurafenib": 45,
            "dabrafenib": 45,
            "encorafenib": 30,
        },
        description="BRAF V600E in CRC requires EGFR inhibition for response",
        condition="colorectal",
        warning=Warning(
            warning_type=WarningType.TISSUE_SPECIFIC,
            severity="critical",
            message="BRAF V600E in colorectal cancer - single-agent BRAF inhibitors ineffective",
            recommendation="In CRC, use combination therapy (encorafenib + cetuximab) or "
                          "triplet therapy (BRAF + MEK + EGFR inhibitor). Single-agent "
                          "BRAF inhibitors will fail due to EGFR feedback activation.",
            affected_drugs=["vemurafenib", "dabrafenib", "encorafenib"],
            pmids=["31566309", "31566658"]
        ),
        pmids=["31566309"]
    ),
]


# Co-mutation effects - when a second mutation modifies response to targeted therapy
CO_MUTATION_EFFECTS: List[CoMutationEffect] = [
    # EGFR + TP53 - worse TKI response
    CoMutationEffect(
        primary_mutation="EGFR L858R",
        co_mutation="TP53",  # Any TP53 mutation
        effect_on_drugs={
            "gefitinib": 15,
            "erlotinib": 15,
            "afatinib": 15,
            "osimertinib": 10,
        },
        description="TP53 co-mutation associated with shorter PFS on EGFR TKIs",
        evidence_level="Level 2B",
        pmids=["29106415", "30104634"]
    ),

    # EGFR + MET amplification
    CoMutationEffect(
        primary_mutation="EGFR L858R",
        co_mutation="MET_amplification",
        effect_on_drugs={
            "gefitinib": 40,
            "erlotinib": 40,
            "osimertinib": 30,
        },
        description="MET amplification is a bypass resistance mechanism to EGFR TKIs",
        evidence_level="Level 1B",
        pmids=["17463250", "31601493"]
    ),

    # KRAS G12C + STK11 - worse sotorasib response
    CoMutationEffect(
        primary_mutation="KRAS G12C",
        co_mutation="STK11",
        effect_on_drugs={
            "sotorasib": 25,
            "adagrasib": 25,
        },
        description="STK11/LKB1 co-mutation associated with reduced KRAS G12C inhibitor efficacy",
        evidence_level="Level 2B",
        pmids=["34125184", "35609804"]
    ),

    # KRAS G12C + KEAP1
    CoMutationEffect(
        primary_mutation="KRAS G12C",
        co_mutation="KEAP1",
        effect_on_drugs={
            "sotorasib": 20,
            "adagrasib": 20,
        },
        description="KEAP1 co-mutation may reduce response to KRAS G12C inhibitors",
        evidence_level="Level 2B",
        pmids=["34125184"]
    ),

    # ALK fusion + TP53
    CoMutationEffect(
        primary_mutation="ALK EML4-ALK_fusion",
        co_mutation="TP53",
        effect_on_drugs={
            "crizotinib": 15,
            "alectinib": 10,
            "lorlatinib": 10,
        },
        description="TP53 co-mutation associated with shorter PFS on ALK TKIs",
        evidence_level="Level 2B",
        pmids=["30171036"]
    ),

    # PIK3CA + PTEN loss
    CoMutationEffect(
        primary_mutation="PIK3CA H1047R",
        co_mutation="PTEN_loss",
        effect_on_drugs={
            "alpelisib": -15,  # Actually may increase sensitivity
        },
        description="PTEN loss may increase dependence on PI3K pathway",
        evidence_level="Level 3",
        pmids=["30943474"]
    ),
]


# Context modifiers for tissue type
TISSUE_CONTEXT_MODIFIERS: Dict[str, List[ContextModifier]] = {
    "colorectal": [
        ContextModifier(
            context_type="tissue",
            context_value="colorectal",
            mutations_affected={"BRAF V600E"},
            score_modifier={
                "vemurafenib": 50,
                "dabrafenib": 50,
            },
            description="BRAF inhibitor monotherapy ineffective in CRC due to EGFR feedback"
        ),
        ContextModifier(
            context_type="tissue",
            context_value="colorectal",
            mutations_affected={"KRAS G12C"},
            score_modifier={
                "sotorasib": 15,
                "adagrasib": 15,
            },
            description="KRAS G12C inhibitors show lower response rates in CRC vs NSCLC"
        ),
    ],
    "nsclc": [
        ContextModifier(
            context_type="tissue",
            context_value="nsclc",
            mutations_affected={"EGFR L858R", "EGFR exon19del"},
            score_modifier={
                "osimertinib": -10,  # Better in NSCLC
            },
            description="Osimertinib highly effective first-line in NSCLC"
        ),
    ],
    "melanoma": [
        ContextModifier(
            context_type="tissue",
            context_value="melanoma",
            mutations_affected={"BRAF V600E"},
            score_modifier={
                "vemurafenib": -20,
                "dabrafenib": -20,
            },
            description="BRAF inhibitors highly effective in melanoma"
        ),
    ],
}


# Prior therapy modifiers
PRIOR_THERAPY_MODIFIERS: List[ContextModifier] = [
    ContextModifier(
        context_type="prior_therapy",
        context_value="prior_egfr_tki",
        mutations_affected={"EGFR L858R", "EGFR exon19del"},
        score_modifier={
            "gefitinib": 30,
            "erlotinib": 30,
            "afatinib": 30,
        },
        description="Prior EGFR TKI exposure increases likelihood of resistance mutations"
    ),
    ContextModifier(
        context_type="prior_therapy",
        context_value="prior_osimertinib",
        mutations_affected={"EGFR T790M"},
        score_modifier={
            "osimertinib": 40,  # C797S likely
        },
        description="Prior osimertinib - check for C797S and other 3rd-gen resistance mutations"
    ),
    ContextModifier(
        context_type="prior_therapy",
        context_value="prior_immunotherapy",
        mutations_affected={"EGFR L858R", "KRAS G12C"},
        score_modifier={},  # No direct score change, but important context
        description="Prior immunotherapy may affect subsequent TKI response"
    ),
]


# =============================================================================
# INTERACTION ENGINE
# =============================================================================

class InteractionEngine:
    """Engine for evaluating mutation interactions and context effects"""

    def __init__(self):
        self.interaction_rules = INTERACTION_RULES
        self.co_mutation_effects = CO_MUTATION_EFFECTS
        self.tissue_modifiers = TISSUE_CONTEXT_MODIFIERS
        self.prior_therapy_modifiers = PRIOR_THERAPY_MODIFIERS

    def evaluate_interactions(
        self,
        mutations: List[str],
        tissue_type: Optional[str] = None,
        prior_therapies: Optional[List[str]] = None
    ) -> Tuple[Dict[str, int], List[Warning], ConfidenceLevel]:
        """
        Evaluate all interactions and return score modifiers and warnings.

        Returns:
            - score_modifiers: Dict of drug_id -> score adjustment
            - warnings: List of Warning objects
            - confidence: Overall confidence level
        """
        score_modifiers: Dict[str, int] = {}
        warnings: List[Warning] = []
        mutation_set = set(mutations)

        # 1. Check epistatic interactions
        for rule in self.interaction_rules:
            if rule.mutations_required.issubset(mutation_set):
                # Check tissue condition if applicable
                if rule.condition == "colorectal" and tissue_type != "colorectal":
                    continue
                if rule.condition == "melanoma" and tissue_type != "melanoma":
                    continue

                # Apply score modifiers
                for drug_id, modifier in rule.score_modifier.items():
                    score_modifiers[drug_id] = score_modifiers.get(drug_id, 0) + modifier

                # Add warning
                if rule.warning:
                    warnings.append(rule.warning)

        # 2. Check co-mutation effects
        for co_effect in self.co_mutation_effects:
            if co_effect.primary_mutation in mutation_set:
                # Check if co-mutation is present (simplified - in real system would check gene)
                co_mut_gene = co_effect.co_mutation.split("_")[0] if "_" in co_effect.co_mutation else co_effect.co_mutation
                has_co_mutation = any(co_mut_gene in m for m in mutation_set)

                if has_co_mutation:
                    for drug_id, modifier in co_effect.effect_on_drugs.items():
                        score_modifiers[drug_id] = score_modifiers.get(drug_id, 0) + modifier

                    warnings.append(Warning(
                        warning_type=WarningType.CO_MUTATION_EFFECT,
                        severity="important",
                        message=f"Co-mutation detected: {co_effect.co_mutation}",
                        recommendation=co_effect.description,
                        affected_drugs=list(co_effect.effect_on_drugs.keys()),
                        pmids=co_effect.pmids
                    ))

        # 3. Apply tissue context modifiers
        if tissue_type and tissue_type.lower() in self.tissue_modifiers:
            for modifier in self.tissue_modifiers[tissue_type.lower()]:
                if modifier.mutations_affected.intersection(mutation_set):
                    for drug_id, mod_value in modifier.score_modifier.items():
                        score_modifiers[drug_id] = score_modifiers.get(drug_id, 0) + mod_value

                    if abs(list(modifier.score_modifier.values())[0] if modifier.score_modifier else 0) > 20:
                        warnings.append(Warning(
                            warning_type=WarningType.TISSUE_SPECIFIC,
                            severity="important",
                            message=f"Tissue-specific effect in {tissue_type}",
                            recommendation=modifier.description,
                            affected_drugs=list(modifier.score_modifier.keys())
                        ))

        # 4. Apply prior therapy modifiers
        if prior_therapies:
            for therapy in prior_therapies:
                for modifier in self.prior_therapy_modifiers:
                    if therapy.lower() in modifier.context_value.lower():
                        if modifier.mutations_affected.intersection(mutation_set):
                            for drug_id, mod_value in modifier.score_modifier.items():
                                score_modifiers[drug_id] = score_modifiers.get(drug_id, 0) + mod_value

                            warnings.append(Warning(
                                warning_type=WarningType.PRIOR_THERAPY_RELEVANT,
                                severity="important",
                                message=f"Prior therapy ({therapy}) affects interpretation",
                                recommendation=modifier.description,
                                affected_drugs=list(modifier.score_modifier.keys())
                            ))

        # 5. Calculate confidence level
        confidence = self._calculate_confidence(mutations, warnings, tissue_type)

        return score_modifiers, warnings, confidence

    def _calculate_confidence(
        self,
        mutations: List[str],
        warnings: List[Warning],
        tissue_type: Optional[str]
    ) -> ConfidenceLevel:
        """Calculate overall confidence in the prediction"""

        # Start with high confidence
        confidence_score = 100

        # Deduct for multiple mutations (more complex)
        if len(mutations) > 3:
            confidence_score -= 20
        elif len(mutations) > 1:
            confidence_score -= 10

        # Deduct for critical warnings
        critical_warnings = sum(1 for w in warnings if w.severity == "critical")
        confidence_score -= critical_warnings * 25

        # Deduct for important warnings
        important_warnings = sum(1 for w in warnings if w.severity == "important")
        confidence_score -= important_warnings * 10

        # Deduct if no tissue context provided
        if not tissue_type:
            confidence_score -= 15

        # Check for novel combinations (mutations we haven't seen together)
        known_combinations = self._get_known_combinations()
        mutation_set = frozenset(mutations)
        if len(mutations) > 1 and mutation_set not in known_combinations:
            confidence_score -= 20
            # Note: Could add novel combination warning here

        # Convert to confidence level
        if confidence_score >= 75:
            return ConfidenceLevel.HIGH
        elif confidence_score >= 50:
            return ConfidenceLevel.MODERATE
        elif confidence_score >= 25:
            return ConfidenceLevel.LOW
        else:
            return ConfidenceLevel.VERY_LOW

    def _get_known_combinations(self) -> Set[frozenset]:
        """Return set of known mutation combinations we have data for"""
        known = set()

        # Add single mutations as "known"
        single_mutations = [
            "EGFR L858R", "EGFR T790M", "EGFR C797S", "EGFR exon19del",
            "KRAS G12C", "KRAS G12D", "KRAS G12V",
            "BRAF V600E", "BRAF V600K",
            "ALK EML4-ALK_fusion", "ALK G1202R",
            "BCR_ABL BCR-ABL_fusion", "BCR_ABL T315I",
        ]
        for m in single_mutations:
            known.add(frozenset([m]))

        # Add known combinations from interaction rules
        for rule in self.interaction_rules:
            known.add(frozenset(rule.mutations_required))

        # Add known combinations from co-mutation data
        for co_effect in self.co_mutation_effects:
            known.add(frozenset([co_effect.primary_mutation, co_effect.co_mutation]))

        return known

    def get_drug_specific_warnings(
        self,
        drug_id: str,
        mutations: List[str]
    ) -> List[Warning]:
        """Get warnings specific to a drug for the given mutations"""
        warnings = []

        # Check all interaction rules for this drug
        mutation_set = set(mutations)
        for rule in self.interaction_rules:
            if drug_id in rule.score_modifier and rule.mutations_required.issubset(mutation_set):
                if rule.warning:
                    warnings.append(rule.warning)

        return warnings

    def explain_interaction(
        self,
        mutations: List[str],
        drug_id: str
    ) -> Optional[str]:
        """Get a human-readable explanation of why mutations interact for a drug"""
        mutation_set = set(mutations)

        for rule in self.interaction_rules:
            if drug_id in rule.score_modifier and rule.mutations_required.issubset(mutation_set):
                return (
                    f"{rule.description} "
                    f"This results in a score adjustment of {rule.score_modifier[drug_id]:+d} "
                    f"for {drug_id}."
                )

        return None


# Singleton instance
interaction_engine = InteractionEngine()
