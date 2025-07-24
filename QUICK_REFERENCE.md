# PyFOCUS Quick Reference

## Installation
```bash
pip install pyfocus --user
```

## Basic Command Line Usage

### Fine-mapping
```bash
focus finemap gwas.txt.gz 1000G.EUR weights.db \
    --chr 1 --tissue adipose --out results
```

### Import Weights
```bash
# FUSION format
focus import fusion adipose.pos --tissue adipose --output weights.db

# PrediXcan format  
focus import predixcan GTEx.db --tissue adipose --output weights.db
```

### Train Weights
```bash
focus train genotypes.bed expression.txt genes.txt \
    --method GBLUP --tissue adipose --out weights
```

## Python API Quick Start

### Basic Fine-mapping
```python
import pyfocus as pf

# Load data
gwas = pf.GWAS.from_file("gwas.txt.gz")
ref_panel = pf.LDRefPanel.from_plink("1000G.EUR")
db = pf.load_db("weights.db")

# Fine-map
results = pf.fine_map(gwas, weights, ref_panel)

# Add credible sets
results = pf.add_credible_set(results, credible_set=0.9)
```

### Train Models
```python
# Load expression data
expr_ref = pf.ExprRef.from_plink("genotypes")
expr_ref.parse_pheno("expression.txt")
expr_ref.parse_gene_info("genes.txt")

# Train for each gene
for y, X, G, snps, gene in expr_ref:
    model = pf.train_model(y, X, G, method="GBLUP")
```

## Key Functions

| Function | Purpose |
|----------|---------|
| `fine_map()` | Main fine-mapping function |
| `add_credible_set()` | Add credible set flags |
| `train_model()` | Train expression weights |
| `assoc_test()` | TWAS association test |
| `load_db()` | Load weight database |

## Key Classes

| Class | Purpose |
|-------|---------|
| `GWAS` | GWAS summary statistics |
| `LDRefPanel` | LD reference panel |
| `Model` | Expression prediction model |
| `ExprRef` | Expression reference data |

## Common Parameters

### fine_map()
- `prior_prob`: Prior causal probability (default: 1e-3)
- `credible_level`: Credible set level (default: 0.9)
- `max_genes`: Max causal genes (default: 3)
- `ridge`: LD ridge parameter (default: 0.1)

### train_model()
- `method`: "GBLUP", "LASSO", or "ENET"
- `p_threshold`: Heritability p-value cutoff (default: 0.01)
- `include_ses`: Include standard errors (default: False)

## File Formats

### GWAS Summary Statistics
Required columns: CHR, SNP, BP, A1, A2, Z

### Expression Data
Tab-delimited with samples as columns, genes as rows

### Gene Information
Required: txid, chrom, txstart, txstop

## Tips

1. Use `--plot` flag for visualization
2. Filter strand-ambiguous SNPs with `check_valid_snp()`
3. Align alleles with `flip_alleles()` before analysis
4. Use tissue-specific weights when available
5. Check heritability before training models