# FOCUS API Documentation

## Overview

FOCUS (Fine-mapping Of CaUsal gene Sets) is a Python package for fine-mapping transcriptome-wide association study (TWAS) statistics at genomic risk regions. This documentation covers all public APIs, functions, and components with examples and usage instructions.

## Table of Contents

1. [Installation](#installation)
2. [Command Line Interface](#command-line-interface)
3. [Core API](#core-api)
4. [Data Classes](#data-classes)
5. [Model Classes](#model-classes)
6. [Utility Functions](#utility-functions)
7. [Visualization](#visualization)
8. [Examples](#examples)

## Installation

### Using pip
```bash
pip install pyfocus --user
```

### From source
```bash
git clone https://github.com/bogdanlab/focus.git
cd focus
python setup.py install
```

Verify installation:
```bash
focus --help
```

## Command Line Interface

FOCUS provides several command-line tools for different stages of the analysis pipeline.

### Main Commands

#### `focus finemap`
Perform TWAS and fine-map regional results.

**Usage:**
```bash
focus finemap <sumstats> <ldref> <weights_db> [options]
```

**Required Arguments:**
- `sumstats`: Path to GWAS summary statistics file
- `ldref`: Path to LD reference panel (plink format)
- `weights_db`: Path to molecular weights database

**Key Options:**
- `--chr <int>`: Chromosome to analyze
- `--tissue <str>`: Prioritize specific tissue type
- `--out <str>`: Output prefix (default: FOCUS)
- `--plot`: Generate visualization plots
- `--credible-level <float>`: Credible set level (default: 0.9)
- `--prior-prob <float>`: Prior probability for gene causality (default: 1e-3)
- `--max-genes <int>`: Maximum genes in causal configuration (default: 3)

**Example:**
```bash
focus finemap LDL_2010.clean.sumstats.gz 1000G.EUR.QC.1 gtex_v7.db \
    --chr 1 --tissue adipose --out LDL_2010.chr1 --plot
```

#### `focus munge`
Clean and format GWAS summary statistics.

**Usage:**
```bash
focus munge <input> [options]
```

**Key Options:**
- `--out <str>`: Output file prefix
- `--merge-alleles <file>`: Merge with allele information
- `--n-cas <int>`: Number of cases
- `--n-con <int>`: Number of controls
- `--info-min <float>`: Minimum INFO score threshold

**Example:**
```bash
focus munge raw_gwas.txt --out cleaned_gwas --n-cas 10000 --n-con 50000
```

#### `focus import`
Import weights from FUSION or PrediXcan formats.

**Usage:**
```bash
focus import <method> <input_path> [options]
```

**Methods:**
- `fusion`: Import FUSION weights
- `predixcan`: Import PrediXcan weights

**Example:**
```bash
focus import fusion /path/to/fusion/weights --tissue liver --out imported_weights.db
```

## Core API

### Main Fine-mapping Function

#### `pyfocus.fine_map()`

The primary function for performing TWAS fine-mapping.

```python
def fine_map(gwas, wcollection, ref_geno, intercept=False, heterogeneity=False, 
             max_genes=3, ridge=0.1, prior_prob=1e-3, prior_chisq=40, 
             credible_level=0.9, plot=False)
```

**Parameters:**
- `gwas` (pyfocus.GWAS): GWAS object for the risk region
- `wcollection` (pandas.DataFrame): Overlapping eQTL weight information
- `ref_geno` (pyfocus.LDRefPanel): LD reference panel for the region
- `intercept` (bool): Estimate average TWAS signal due to tagged pleiotropy
- `heterogeneity` (bool): Compute sample variance assuming multiplicative random effect
- `max_genes` (int): Maximum genes in any causal configuration
- `ridge` (float): Ridge adjustment for LD estimation (default: 0.1)
- `prior_prob` (float): Prior probability for gene causality (default: 1e-3)
- `prior_chisq` (float): Prior effect-size variance scaled by GWAS sample size
- `credible_level` (float): Credible level for gene sets (default: 0.9)
- `plot` (bool): Generate visualizations

**Returns:**
- `pandas.DataFrame`: TWAS statistics and fine-mapping results
- If `plot=True`: `(pandas.DataFrame, list)` with results and plot objects

**Example:**
```python
import pyfocus as pf

# Load data
gwas = pf.GWAS.parse_gwas('gwas_data.txt')
ldref = pf.LDRefPanel.parse_plink('ldref_prefix')
weights = pf.load_weights_db('weights.db')

# Perform fine-mapping
results = pf.fine_map(
    gwas=gwas,
    wcollection=weights,
    ref_geno=ldref,
    prior_prob=1e-3,
    credible_level=0.9,
    plot=True
)
```

### Supporting Functions

#### `pyfocus.add_credible_set()`

Add credible set annotations to results.

```python
def add_credible_set(df, credible_set=0.9)
```

**Parameters:**
- `df` (pandas.DataFrame): TWAS summary results
- `credible_set` (float): Sensitivity for credible set computation

**Returns:**
- `pandas.DataFrame`: Results with `in_cred_set` flag

**Example:**
```python
results_with_credset = pf.add_credible_set(results, credible_set=0.95)
```

#### `pyfocus.assoc_test()`

Perform TWAS association test.

```python
def assoc_test(weights, gwas, ldmat, heterogeneity=False)
```

**Parameters:**
- `weights` (numpy.ndarray): eQTL weights for a gene
- `gwas` (pyfocus.GWAS): GWAS summary data
- `ldmat` (numpy.ndarray): LD correlation matrix
- `heterogeneity` (bool): Account for heterogeneity

**Returns:**
- `tuple`: (beta, standard_error)

#### `pyfocus.estimate_cor()`

Estimate local TWAS correlation structure.

```python
def estimate_cor(wmat, ldmat, intercept=False)
```

**Parameters:**
- `wmat` (numpy.ndarray): Weight matrix (SNPs x genes)
- `ldmat` (numpy.ndarray): LD correlation matrix
- `intercept` (bool): Include intercept term

**Returns:**
- `tuple`: (correlation_matrix, swld_matrix)

## Data Classes

### GWAS Class

Main class for handling GWAS summary statistics.

```python
class pyfocus.GWAS(pandas.DataFrame)
```

**Required Columns:**
- `CHR`: Chromosome
- `SNP`: SNP identifier
- `BP`: Base pair position
- `A1`: Effect allele
- `A2`: Other allele
- `Z`: Z-score

**Methods:**

#### `parse_gwas()`
```python
@classmethod
def parse_gwas(cls, stream)
```

Parse GWAS summary statistics from file.

**Example:**
```python
gwas = pf.GWAS.parse_gwas('summary_stats.txt')
```

#### `subset_by_pos()`
```python
def subset_by_pos(self, chrom, start=None, stop=None)
```

Subset GWAS data by genomic position.

**Example:**
```python
region_gwas = gwas.subset_by_pos(chrom=1, start=1000000, stop=2000000)
```

### LDRefPanel Class

Class for handling LD reference panel data.

```python
class pyfocus.LDRefPanel(object)
```

**Attributes:**
- `CHRCOL`: Chromosome column name
- `SNPCOL`: SNP column name  
- `BPCOL`: Base pair column name
- `A1COL`: Allele 1 column name
- `A2COL`: Allele 2 column name

**Methods:**

#### `subset_by_pos()`
```python
def subset_by_pos(self, chrom, start=None, stop=None, clean_snps=True)
```

Subset reference panel by genomic position.

**Example:**
```python
region_ld = ldref.subset_by_pos(chrom=1, start=1000000, stop=2000000)
```

### ExprRef Class

Class for expression reference data.

```python
class pyfocus.ExprRef(object)
```

**Constructor:**
```python
def __init__(self, geno, sample_info, var_info, pheno=None, covar=None, gene_info=None)
```

**Parameters:**
- `geno`: Genotype data (IID x SNP)
- `sample_info`: Individual information
- `var_info`: Variant information
- `pheno`: Phenotype data (optional)
- `covar`: Covariate data (optional)
- `gene_info`: Gene information (optional)

## Model Classes

### Database Models

FOCUS uses SQLAlchemy ORM models for weight databases.

#### `RefPanel`
```python
class pyfocus.RefPanel(Base, FocusMixin)
```

Reference panel information.

**Attributes:**
- `ref_name`: Reference panel name
- `tissue`: Tissue type
- `assay`: Assay type

#### `Model`
```python
class pyfocus.Model(Base, FocusMixin)
```

Predictive model information.

**Attributes:**
- `inference`: Inference method used
- `ref_panel`: Link to RefPanel
- `weights`: Associated weights
- `mol_feature`: Molecular feature
- `attrs`: Model attributes

#### `Weight`
```python
class pyfocus.Weight(Base, FocusMixin)
```

Individual SNP weights.

**Attributes:**
- `snp`: SNP identifier
- `chrom`: Chromosome
- `pos`: Position
- `effect_allele`: Effect allele
- `alt_allele`: Alternative allele
- `effect`: Weight effect size
- `std_error`: Standard error

### Model Training

#### `pyfocus.train_model()`

Train predictive models for TWAS.

```python
def train_model(y, X, G, method="GBLUP", include_ses=False, p_threshold=0.01)
```

**Parameters:**
- `y`: Expression phenotype
- `X`: Covariate matrix
- `G`: Genotype matrix
- `method`: Training method ("GBLUP", "LASSO", "ENET")
- `include_ses`: Include standard errors
- `p_threshold`: P-value threshold

**Methods Available:**
- `GBLUP`: Genomic Best Linear Unbiased Prediction
- `LASSO`: Least Absolute Shrinkage and Selection Operator
- `ENET`: Elastic Net

**Example:**
```python
model_results = pf.train_model(
    y=expression_data,
    X=covariates,
    G=genotypes,
    method="ENET",
    include_ses=True
)
```

## Utility Functions

### `pyfocus.inv_norm()`

Inverse normal transformation.

```python
def inv_norm(pheno)
```

**Parameters:**
- `pheno` (numpy.ndarray): Phenotype vector

**Returns:**
- `numpy.ndarray`: Inverse normal transformed values

**Example:**
```python
normalized_pheno = pf.inv_norm(raw_phenotype)
```

### I/O Functions

#### `pyfocus.is_file()`
```python
def is_file(f)
```

Check if object is file-like.

#### `pyfocus.write_output()`
```python
def write_output(results, output, append=False)
```

Write results to file.

**Example:**
```python
pf.write_output(results, "output.txt", append=False)
```

### Allele Functions

#### `pyfocus.check_valid_snp()`
```python
def check_valid_snp(a1, a2)
```

Check if SNP alleles are valid.

#### `pyfocus.flip_alleles()`
```python
def flip_alleles(zscores, gwas_a1, gwas_a2, ref_a1, ref_a2)
```

Flip alleles to match reference orientation.

## Visualization

### `pyfocus.focus_plot()`

Create comprehensive TWAS fine-mapping visualization.

```python
def focus_plot(wcor, twas_df)
```

**Parameters:**
- `wcor` (numpy.ndarray): Sample correlation matrix for predicted expression
- `twas_df` (pandas.DataFrame): TWAS results with z-scores and gene names

**Returns:**
- `list`: List of matplotlib figure objects

**Features:**
- Scatter plot of TWAS z-scores
- Heatmap of local correlation structure
- Color-coded posterior inclusion probabilities

**Example:**
```python
plots = pf.focus_plot(correlation_matrix, twas_results)
for plot in plots:
    plot.savefig(f'focus_plot_{i}.png', dpi=300, bbox_inches='tight')
```

### Individual Plot Components

#### `pyfocus.make_scatter()`
```python
def make_scatter(twas_df)
```

Create scatter plot of TWAS z-scores.

#### `pyfocus.heatmap()`
```python
def heatmap(wcor)
```

Create correlation heatmap.

## Examples

### Complete Fine-mapping Workflow

```python
import pyfocus as pf
import pandas as pd

# 1. Load and prepare data
print("Loading GWAS data...")
gwas = pf.GWAS.parse_gwas('LDL_gwas.txt')

print("Loading LD reference...")
ldref = pf.LDRefPanel.parse_plink('1000G_EUR_chr1')

print("Loading weights database...")
weights_db = pf.load_db('gtex_v7_weights.db')

# 2. Subset to chromosome of interest
chrom = 1
gwas_chr = gwas.subset_by_pos(chrom=chrom)
ldref_chr = ldref.subset_by_pos(chrom=chrom)

# 3. Query weights for the region
weights_chr = pf.query_weights(weights_db, chrom=chrom, 
                               tissue='adipose_subcutaneous')

# 4. Perform fine-mapping
print("Performing fine-mapping...")
results, plots = pf.fine_map(
    gwas=gwas_chr,
    wcollection=weights_chr,
    ref_geno=ldref_chr,
    prior_prob=1e-3,
    credible_level=0.9,
    max_genes=3,
    plot=True
)

# 5. Save results
print("Saving results...")
pf.write_output(results, 'finemap_results.txt')

# 6. Save plots
for i, plot in enumerate(plots):
    plot.savefig(f'finemap_plot_{i}.png', dpi=300, bbox_inches='tight')

# 7. Print summary
credible_genes = results[results['in_cred_set'] == 1]
print(f"\nFound {len(credible_genes)} genes in credible set:")
for _, gene in credible_genes.iterrows():
    print(f"  {gene['ens_gene_id']}: PIP = {gene['pip']:.3f}")
```

### Custom Analysis with Fine-grained Control

```python
import pyfocus as pf
import numpy as np

# Load data
gwas = pf.GWAS.parse_gwas('gwas.txt')
ldref = pf.LDRefPanel.parse_plink('ldref')
weights = pf.load_weights_db('weights.db')

# Align data
aligned_data = pf.align_data(gwas, ldref, weights, ridge=0.1)
if aligned_data is None:
    print("Data alignment failed")
    exit(1)

gwas_aligned, wmat, meta_data, ldmat = aligned_data

# Compute TWAS statistics
zscores = []
for idx, gene_weights in enumerate(wmat.T):
    beta, se = pf.assoc_test(gene_weights, gwas_aligned, ldmat)
    zscores.append(beta / se)

zscores = np.array(zscores)

# Estimate correlation structure
wcor, swld = pf.estimate_cor(wmat, ldmat, intercept=False)

# Compute Bayes factors and PIPs
n_genes = len(zscores)
pips = np.zeros(n_genes)

# Enumerate all possible causal configurations
from itertools import combinations
for k in range(1, min(4, n_genes + 1)):  # up to 3 causal genes
    for causal_set in combinations(range(n_genes), k):
        bf = pf.bayes_factor(zscores, causal_set, wcor, 
                           prior_chisq=40, prb=1e-3)
        # Update PIPs based on Bayes factor...

# Create output
results = pf.create_output(meta_data, None, zscores, pips, 
                          null_res=0.1, region="chr1:1000000-2000000")

# Add credible set
results = pf.add_credible_set(results, credible_set=0.9)

print(results.head())
```

### Working with Different Weight Databases

```python
import pyfocus as pf

# Import FUSION weights
pf.import_fusion(
    path='/path/to/fusion/weights/',
    name='GTEx_v7',
    tissue='Adipose_Subcutaneous',
    assay='RNA-seq',
    use_ens_id=True,
    session=db_session
)

# Import PrediXcan weights  
pf.import_predixcan(
    path='/path/to/predixcan/weights.db',
    name='GTEx_v8',
    tissue='Liver',
    assay='RNA-seq',
    method='ElasticNet',
    session=db_session
)

# Query specific tissues
liver_weights = pf.query_weights(db, tissue='liver')
adipose_weights = pf.query_weights(db, tissue='adipose')

# Combine multiple tissues
combined_weights = pf.combine_weights([liver_weights, adipose_weights])
```

## Error Handling

FOCUS provides informative error messages for common issues:

```python
try:
    results = pf.fine_map(gwas, weights, ldref)
except ValueError as e:
    print(f"Data validation error: {e}")
except FileNotFoundError as e:
    print(f"File not found: {e}")
except pf.AlignmentError as e:
    print(f"Data alignment failed: {e}")
```

## Performance Tips

1. **Memory Management**: For large datasets, process chromosomes separately
2. **Parallel Processing**: Use multiple cores for chromosome-wise analysis
3. **Data Filtering**: Filter low-quality SNPs before analysis
4. **Database Indexing**: Ensure weight databases are properly indexed

## Version Information

Current version: 0.7

For the latest updates and bug fixes, see the [GitHub repository](https://github.com/bogdanlab/focus).

## Citation

If you use FOCUS in your research, please cite:

> Mancuso, N., Freund, M.K., Johnson, R. et al. Probabilistic fine-mapping of transcriptome-wide association studies. Nat Genet 51, 675–682 (2019). https://doi.org/10.1038/s41588-019-0367-1