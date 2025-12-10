# OncoDB - Oncology Drug Resistance Database

A comprehensive oncology drug resistance database and interpretation system for cancer targeted therapies.

---

> **WARNING: FOR RESEARCH USE ONLY - NOT FOR CLINICAL DECISION MAKING**
>
> This database is provided for research and educational purposes only. The information should NOT be used for clinical decision making, diagnosis, or treatment of patients. Always consult qualified healthcare professionals and refer to FDA-approved drug labeling and clinical guidelines for patient care.

---

## Overview

OncoDB provides mutation-based drug resistance interpretation for cancer targeted therapies. It uses a hybrid penalty score-based algorithm with interaction rules to predict drug sensitivity and resistance based on detected mutations.

### Key Features

- **Mutation Database**: Curated database of cancer resistance mutations with penalty scores
- **Drug Database**: 60+ oncology drugs with mechanism and target information
- **Resistance Interpretation**: Hybrid algorithm-based scoring system with interaction rules
- **File Upload**: Support for VCF, MAF, CSV, TSV, and JSON biomarker files
- **Clinical Recommendations**: Evidence-based treatment suggestions
- **REST API**: Programmatic access for workflow integration
- **Web Interface**: User-friendly interface for mutation analysis

## Supported Genes & Pathways

| Gene | Cancer Types | Drug Classes |
|------|--------------|--------------|
| EGFR | NSCLC | EGFR TKIs (gefitinib, erlotinib, osimertinib, etc.) |
| KRAS | NSCLC, CRC, Pancreatic | KRAS G12C inhibitors (sotorasib, adagrasib) |
| BRAF | Melanoma, CRC, NSCLC | BRAF/MEK inhibitors |
| ALK | NSCLC | ALK TKIs (crizotinib, alectinib, lorlatinib) |
| HER2 | Breast, Gastric | HER2 inhibitors (trastuzumab, T-DXd) |
| BCR-ABL | CML | BCR-ABL TKIs (imatinib, ponatinib) |
| PIK3CA | Breast | PI3K inhibitors (alpelisib) |
| BRCA1/2 | Ovarian, Breast | PARP inhibitors (olaparib, rucaparib) |
| RET | NSCLC, Thyroid | RET inhibitors (selpercatinib) |
| ROS1 | NSCLC | ROS1 inhibitors |
| MET | NSCLC | MET inhibitors (capmatinib, tepotinib) |
| NTRK | Various solid tumors | TRK inhibitors (larotrectinib) |

## Installation

```bash
# Clone or download the repository
git clone https://github.com/yourusername/oncodb.git
cd oncodb

# Create virtual environment
python3 -m venv venv
source venv/bin/activate  # On Windows: venv\Scripts\activate

# Install dependencies
pip install fastapi uvicorn python-multipart

# Run the server
uvicorn backend.api:app --host 0.0.0.0 --port 8000
```

## Usage

### Web Interface

Open http://localhost:8000 in your browser.

Enter mutations in formats like:
- `EGFR L858R, T790M`
- `KRAS G12C`
- `BRAF V600E`

Or upload biomarker files in VCF, MAF, CSV, TSV, or JSON format.

### API Usage

```python
import requests

# Interpret mutations
response = requests.post(
    "http://localhost:8000/api/v1/interpret",
    json={"mutations": "EGFR L858R, T790M"}
)
result = response.json()

print(result['summary'])
print(result['recommendations'])
```

### File Upload

```bash
# Upload a biomarker file
curl -X POST "http://localhost:8000/api/v1/interpret/file" \
  -F "file=@biomarkers.csv"
```

### API Endpoints

| Endpoint | Method | Description |
|----------|--------|-------------|
| `/api/v1/interpret` | POST | Interpret mutation list |
| `/api/v1/interpret/batch` | POST | Batch interpretation |
| `/api/v1/interpret/file` | POST | Upload and analyze biomarker file |
| `/api/v1/interpret/files` | POST | Batch file upload |
| `/api/v1/mutations` | GET | List all mutations |
| `/api/v1/mutations/{gene}` | GET | Get mutations for gene |
| `/api/v1/mutations/{gene}/{mutation}` | GET | Get mutation details |
| `/api/v1/drugs` | GET | List all drugs |
| `/api/v1/drugs/{id}` | GET | Get drug details |
| `/api/v1/genes` | GET | List supported genes |
| `/api/v1/file-formats` | GET | List supported file formats |
| `/api/v1/disclaimer` | GET | Get usage disclaimer |
| `/docs` | GET | Interactive API documentation |

## Supported File Formats

### Standard Formats
| Format | Extension | Description |
|--------|-----------|-------------|
| VCF | .vcf, .vcf.gz | Variant Call Format with VEP, SnpEff, ANNOVAR, Funcotator annotations |
| MAF | .maf | Mutation Annotation Format (TCGA/GDC/cBioPortal) |
| CSV | .csv | Comma-separated values |
| TSV | .tsv | Tab-separated values |
| JSON | .json | Structured biomarker data |

### Clinical Lab Reports (Auto-Detected)
| Lab | Assays |
|-----|--------|
| FoundationOne | CDx, Liquid CDx, Heme |
| Tempus | xT (solid tumor), xF (liquid biopsy), xR (RNA) |
| Guardant | Guardant360, Guardant360 CDx |
| Caris | MI Profile, MI Tumor Seek |

### Data Types Supported
- **SNVs/Indels**: Point mutations, small insertions/deletions
- **Fusions**: Gene rearrangements (ALK-EML4, BCR-ABL, etc.)
- **Copy Number Alterations**: Amplifications, deletions

## Scoring System

OncoDB uses a penalty score system combined with interaction rules:

| Score Range | Resistance Level |
|-------------|------------------|
| < 0 | Sensitizing (better response) |
| 0-9 | Susceptible |
| 10-14 | Potential Low-Level Resistance |
| 15-29 | Low-Level Resistance |
| 30-59 | Intermediate Resistance |
| ≥60 | High-Level Resistance |

**Negative scores** indicate sensitizing mutations that predict better drug response.
**Positive scores** indicate resistance mutations.

## Example Output

```
Input: EGFR L858R, T790M

Summary:
- Analyzed 2 known mutation(s)
- Sensitizing mutations detected for: Osimertinib
- Resistance detected to: Gefitinib, Erlotinib

Drug Resistance Scores:
- Osimertinib: -50 (Susceptible) - Sensitizing
- Gefitinib: +60 (High Resistance)
- Erlotinib: +60 (High Resistance)

Recommendations:
- EGFR T790M detected: Osimertinib is preferred therapy
- Avoid gefitinib, erlotinib due to T790M resistance
```

## Project Structure

```
oncodb/
├── backend/
│   ├── api.py                 # FastAPI REST API
│   ├── models.py              # Data models
│   ├── mutation_database.py   # Curated mutation data
│   ├── drug_database.py       # Drug information
│   ├── resistance_interpreter.py  # Scoring algorithm
│   └── file_parser.py         # Biomarker file parser
├── frontend/
│   └── index.html             # Web interface
├── LICENSE                    # MIT License
├── CITATION.cff               # Citation file
├── DATA_SOURCES.md            # Data attribution
└── README.md
```

## Limitations

- Resistance scores are estimates based on available research data
- Not all mutations or drug combinations have been clinically validated
- Drug response varies by individual patient factors not captured here
- This database may not reflect the most current research findings
- Not a substitute for FDA-cleared companion diagnostics

## Data Sources

Mutation and drug resistance information is curated from:
- Peer-reviewed literature
- FDA drug labels
- NCCN Clinical Guidelines
- ClinVar database
- COSMIC database
- OncoKB, CIViC databases
- GeneCards database
- Clinical trial data

See [DATA_SOURCES.md](DATA_SOURCES.md) for detailed attribution.

## Citation

If you use OncoDB in your research, please cite:

```bibtex
@software{oncodb,
  title = {OncoDB: Oncology Drug Resistance Database},
  author = {OncoDB Contributors},
  year = {2024},
  url = {https://github.com/yourusername/oncodb},
  note = {For research use only}
}
```

See [CITATION.cff](CITATION.cff) for more citation formats.

## Contributing

Contributions are welcome! Please read the contributing guidelines before submitting pull requests.

When contributing mutation data:
1. Provide PubMed references (PMIDs)
2. Include evidence level classification
3. Note any conflicting evidence

## Disclaimer

**FOR RESEARCH USE ONLY - NOT FOR CLINICAL DECISION MAKING**

This database is provided for research and educational purposes only. The information should NOT be used for clinical decision making, diagnosis, or treatment of patients.

The resistance scores, drug information, and mutation data are derived from published literature and publicly available databases. This is NOT a substitute for validated clinical assays or FDA-cleared companion diagnostics.

**Limitations:**
- Resistance scores are estimates based on available research data
- Not all mutations or drug combinations have been clinically validated
- Drug response varies by individual patient factors not captured here
- This database may not reflect the most current research findings

Always consult qualified healthcare professionals and refer to FDA-approved drug labeling and clinical guidelines for patient care decisions.

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

## Related Resources

- [GeneCards](https://www.genecards.org/) - Human gene database
- [OncoKB](https://www.oncokb.org/) - MSK precision oncology knowledge base
- [CIViC](https://civicdb.org/) - Clinical Interpretation of Variants in Cancer
- [COSMIC](https://cancer.sanger.ac.uk/cosmic) - Catalogue of Somatic Mutations in Cancer

## Contact

For questions, suggestions, or bug reports, please open an issue on GitHub.

