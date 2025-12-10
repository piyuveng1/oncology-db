# Data Sources and Attribution

This document provides attribution for the data sources used in OncoDB.

> **IMPORTANT DISCLAIMER**
>
> OncoDB data is derived from publicly available sources and published literature for **research and educational purposes only**. This is NOT a substitute for validated clinical assays or FDA-cleared companion diagnostics. Do not use this information for clinical decision making.

## Primary Data Sources

### 1. Published Literature

Mutation-drug resistance associations are curated from peer-reviewed publications. Key references include:

#### EGFR Mutations
- Lynch TJ, et al. N Engl J Med. 2004;350(21):2129-2139. [PMID: 15118073]
- Pao W, et al. PLoS Med. 2005;2(1):e17. [PMID: 15696205]
- Kobayashi S, et al. N Engl J Med. 2005;352(8):786-792. [PMID: 15728811]
- Yun CH, et al. Proc Natl Acad Sci USA. 2008;105(6):2070-2075. [PMID: 18227510]
- Cross DA, et al. Cancer Discov. 2014;4(9):1046-1061. [PMID: 24893891]

#### KRAS Mutations
- Hong DS, et al. N Engl J Med. 2020;383(13):1207-1217. [PMID: 32955176]
- Skoulidis F, et al. N Engl J Med. 2021;384(25):2371-2381. [PMID: 34161704]

#### BRAF Mutations
- Davies H, et al. Nature. 2002;417(6892):949-954. [PMID: 12068308]
- Chapman PB, et al. N Engl J Med. 2011;364(26):2507-2516. [PMID: 21639808]

#### ALK Fusions & Resistance
- Soda M, et al. Nature. 2007;448(7153):561-566. [PMID: 17625570]
- Shaw AT, et al. N Engl J Med. 2014;371(21):1963-1971. [PMID: 25264305]
- Gainor JF, et al. Cancer Discov. 2016;6(10):1118-1133. [PMID: 27432227]

### 2. Online Databases

#### GeneCards (Weizmann Institute of Science)
- URL: https://www.genecards.org/
- Citation: Stelzer G, et al. Curr Protoc Bioinformatics. 2016;54:1.30.1-1.30.33. [PMID: 27322403]
- License: GeneCards is freely available for academic, non-profit use. Commercial use requires a license.
- Usage: Gene information, external database links, functional annotations

#### OncoKB (Memorial Sloan Kettering Cancer Center)
- URL: https://www.oncokb.org/
- Citation: Chakravarty D, et al. JCO Precis Oncol. 2017;2017. [PMID: 28890946]
- License: OncoKB content is provided under specific terms. Users should review OncoKB's terms of use.

#### CIViC (Clinical Interpretation of Variants in Cancer)
- URL: https://civicdb.org/
- Citation: Griffith M, et al. Nat Genet. 2017;49(2):170-174. [PMID: 28138153]
- License: CC0 1.0 Universal Public Domain Dedication

#### COSMIC (Catalogue of Somatic Mutations in Cancer)
- URL: https://cancer.sanger.ac.uk/cosmic
- Citation: Tate JG, et al. Nucleic Acids Res. 2019;47(D1):D941-D947. [PMID: 30371878]
- License: COSMIC data requires a license for commercial use.

#### ClinVar (NCBI)
- URL: https://www.ncbi.nlm.nih.gov/clinvar/
- License: Public domain

### 3. FDA Drug Labels

Drug information and approved indications are derived from:
- FDA Drugs@FDA: https://www.accessdata.fda.gov/scripts/cder/daf/
- FDA Drug Labels: https://labels.fda.gov/

### 4. Clinical Guidelines

#### NCCN Guidelines (National Comprehensive Cancer Network)
- URL: https://www.nccn.org/guidelines/
- Note: NCCN Guidelines require registration and are copyrighted. Specific recommendations should be verified against current NCCN guidelines.

## Algorithm Attribution

### Penalty Score Approach
OncoDB uses a hybrid penalty score approach for resistance scoring. This method assigns numerical penalties to mutations based on their impact on drug sensitivity, with additional interaction rules for epistatic effects and context-specific modifiers.

## Data Curation Process

1. **Literature Review**: Published studies reporting drug-mutation associations are reviewed
2. **Evidence Classification**: Each association is assigned an evidence level based on:
   - Level A: FDA-approved biomarker
   - Level B: Clinical trial evidence / guideline recommendation
   - Level C: Case studies / small cohorts
   - Level D: Preclinical data
3. **Score Assignment**: Penalty scores are assigned based on:
   - Degree of resistance (IC50 shift, clinical outcomes)
   - Consistency of evidence
   - Prevalence of the mutation
4. **Regular Updates**: Data is periodically reviewed against new publications

## Limitations of Data

- **Completeness**: Not all known mutations are included
- **Currency**: Data may not reflect the most recent research
- **Context**: Resistance may vary by tumor type, treatment history, and other factors
- **Validation**: Scores are estimates; clinical response varies by individual

## Contributing Data

If you would like to contribute mutation data:
1. Provide PubMed IDs (PMIDs) for supporting literature
2. Include evidence level classification
3. Note any conflicting evidence
4. Submit via GitHub issues or pull requests

## Contact

For questions about data sources or attribution, please open an issue on GitHub.

---

**Last Updated**: January 2024

*This document should be updated when new data sources are incorporated.*
