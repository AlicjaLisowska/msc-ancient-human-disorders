# ClinVar SNV annotation

Scripts for screening genotyped samples (VCF) against known ClinVar variants.

The workflow downloads single nucleotide variants (SNVs) from ClinVar for selected genes or diseases, prepares position lists for both genome builds (GRCh37 and GRCh38), and reports which ALT alleles found in a sample match ClinVar records, together with the associated conditions and ClinVar IDs.

## Workflow

```
ClinVar (NCBI) ──► clinvar_snv.py ──► snp_list.csv
                                         │
                   snp_cutter.sh ◄───────┤   chr + pos per build 
                                         │
 sample.vcf ─────► snp_interpreter.py ◄──┘
                         │
                         ▼
                 sample_clinvar_hits.tsv
```

| Script | Purpose |
|---|---|
| `clinvar_snv.py` | Download SNV records from ClinVar for given genes, diseases and filters |
| `snp_cutter.sh` | Extract unique `chr` + `pos` for GRCh37 and GRCh38 |
| `snp_interpreter.py` | Find sample ALT genotypes that match ClinVar variants |

## Requirements

- Python 3.8+
- [`requests`](https://pypi.org/project/requests/) (only for `clinvar_snv.py`)
- Bash and awk (any version: gawk, mawk or BSD awk)
- Internet access to `eutils.ncbi.nlm.nih.gov` (only for `clinvar_snv.py`)

```bash
pip install requests
```

## 1. Download variants from ClinVar

```bash
python3 clinvar_snv.py --gene FGFR3 NPR2 --disease achondroplasia "acromesomelic dysplasia" \
    --significance pathogenic "likely pathogenic" -o snp_list.csv
```

Multiple values within one option are combined with OR; different options are combined with AND. Only records of type *single nucleotide variant* are kept.

| Option | Description |
|---|---|
| `--gene` | Gene symbol(s) |
| `--disease` | Disease or phenotype (broad match, as in ClinVar search) |
| `--significance` | Clinical significance, e.g. `pathogenic`, `"likely pathogenic"`, `"uncertain significance"` |
| `--review-status` | e.g. `"reviewed by expert panel"` |
| `--molcons` | Molecular consequence, e.g. `missense`, `nonsense` |
| `--origin` | e.g. `germline`, `somatic` |
| `--chromosome` | Chromosome(s) |
| `--extra-query` | Any additional Entrez query fragment |
| `--per-condition` | One row per variant–condition pair (with RCV accession and per-condition classification) |
| `--show-query` | Print the query and hit count without downloading |
| `-o` | Output file; format follows the extension: `.csv`, `.tsv` or `.json` |

**Output columns:** `variation_id`, `vcv_accession`, `allele_id`, `rsid`, `gene`, `variation_name`, `protein_change`, `molecular_consequence`, `grch37_chr/pos/ref/alt/change`, `grch38_chr/pos/ref/alt/change`, `clinical_significance`, `review_status`, `last_evaluated`, `conditions`, `condition_ids`.

NCBI asks for a contact e-mail and limits requests to 3/s (10/s with an API key). Pass them as options or, better, as environment variables so they stay out of the code:

```bash
export NCBI_EMAIL="you@example.com"
export NCBI_API_KEY="your_key"   # optional
```

## 2. Extract positions per genome build

```bash
./snp_cutter.sh snp_list.csv      # -> snp_list_GRCh37_pos.tsv, snp_list_GRCh38_pos.tsv
```

`snp_cutter.sh` writes unique positions only (`chr`, `pos`) and skips rows without coordinates in a given build. The output can be used as a region list for genotyping.

## 3. Match sample genotypes to ClinVar

```bash
python3 snp_interpreter.py --clinvar snp_list.csv sample_GRCh37.vcf
python3 snp_interpreter.py --clinvar snp_list.csv --build 38 -o results/ *.vcf.gz
```

A sample genotype is reported when it carries an ALT allele (not `0/0`) and its chromosome, position, REF and ALT match a ClinVar variant in the same build. The genome build is detected from the file name or VCF header (`GRCh37`, `hg19`, `hs37d5`, `GRCh38`, `hg38`, …) and can be forced with `--build 37|38`. Multi-sample VCFs, `.vcf.gz`, `chr`-prefixed contigs.

**Output** (`<vcf_name>_clinvar_hits.tsv`, one row per sample × allele × ClinVar variant): `sample`, `chr`, `pos`, `ref`, `alt`, `genotype`, `depth`, `match`, `conditions`, `condition_ids`, `clinical_significance`, `review_status`, `gene`, `variation_name`, `variation_id`, `vcv_accession`.

With `--include-position-only`, positions where the sample has a different ALT than ClinVar are also reported (`match = position_only`, ClinVar alleles in `clinvar_alleles`).

Only positions present in the ClinVar table are checked: a sample variant in a gene that was not included in step 1 will not be reported.

## Data source

Variant data come from [ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/) via [NCBI E-utilities](https://www.ncbi.nlm.nih.gov/books/NBK25501/).
