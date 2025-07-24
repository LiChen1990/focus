# PyFOCUS API Documentation

## Overview

PyFOCUS (Fine-mapping Of CaUsal gene Sets) is a Python package for fine-mapping transcriptome-wide association study (TWAS) statistics at genomic risk regions. It takes GWAS summary data and eQTL weights as input and outputs a credible set of genes to explain observed genomic risk.

## Installation

```bash
pip install pyfocus --user
```

Or from source:
```bash
git clone https://github.com/bogdanlab/focus.git
cd focus
python setup.py install
```

## Core Modules

### 1. Fine-mapping Module (`pyfocus.finemap`)

#### `fine_map(gwas, wcollection, ref_geno, intercept=False, heterogeneity=False, max_genes=3, ridge=0.1, prior_prob=1e-3, prior_chisq=40, credible_level=0.9, plot=False)`

Main function to perform TWAS and fine-map the results.

**Parameters:**
- `gwas` (pyfocus.GWAS): GWAS object for the risk region
- `wcollection` (pandas.DataFrame): DataFrame containing overlapping eQTL weight information
- `ref_geno` (pyfocus.LDRefPanel): LD reference panel object for the risk region
- `intercept` (bool, default=False): Estimate average TWAS signal due to tagged pleiotropy
- `heterogeneity` (bool, default=False): Compute sample variance assuming multiplicative random effect
- `max_genes` (int or None, default=3): Maximum genes in any causal configuration
- `ridge` (float, default=0.1): Ridge adjustment for LD estimation
- `prior_prob` (float, default=1e-3): Prior probability for a gene to be causal
- `prior_chisq` (float, default=40): Prior effect-size variance scaled by GWAS sample size
- `credible_level` (float, default=0.9): Credible level for computing credible gene sets
- `plot` (bool, default=False): Generate visualizations at the risk region

**Returns:**
- pandas.DataFrame: TWAS statistics and fine-mapping results
- If plot=True: (DataFrame, list of plot objects)

**Example:**
```python
import pyfocus as pf

# Load data
gwas = pf.GWAS.from_file("gwas_summary.txt")
wcollection = pf.load_weights("eqtl_weights.db")
ref_panel = pf.LDRefPanel.from_plink("1000G.EUR")

# Fine-map
results = pf.fine_map(gwas, wcollection, ref_panel, 
                      prior_prob=1e-3, 
                      credible_level=0.9)
```

#### `add_credible_set(df, credible_set=0.9)`

Compute the credible gene set and add it to the dataframe.

**Parameters:**
- `df` (pandas.DataFrame): TWAS summary results
- `credible_set` (float, default=0.9): Sensitivity for credible set computation

**Returns:**
- pandas.DataFrame: Results augmented with `in_cred_set` flag

**Example:**
```python
# Add 90% credible set
results_with_cs = pf.add_credible_set(results, credible_set=0.9)
```

#### `assoc_test(weights, gwas, ldmat, heterogeneity=False)`

Perform association test between predicted expression and phenotype.

**Parameters:**
- `weights` (numpy.ndarray): Gene expression weights
- `gwas` (pyfocus.GWAS): GWAS summary statistics
- `ldmat` (numpy.ndarray): LD matrix
- `heterogeneity` (bool): Account for heterogeneity

**Returns:**
- tuple: (beta coefficient, standard error)

#### `estimate_cor(wmat, ldmat, intercept=False)`

Estimate sample correlation structure for predicted expression.

**Parameters:**
- `wmat` (numpy.ndarray): eQTL weight matrix
- `ldmat` (numpy.ndarray): LD matrix
- `intercept` (bool): Return intercept variable

**Returns:**
- tuple: (correlation matrix, intercept or None)

#### `get_resid(zscores, swld, wcor)`

Regress out average pleiotropic signal from TWAS.

**Parameters:**
- `zscores` (numpy.ndarray): TWAS z-scores
- `swld` (numpy.ndarray): Intercept variable
- `wcor` (numpy.ndarray): Predicted expression correlation

**Returns:**
- tuple: (residual z-scores, intercept z-score)

#### `bayes_factor(zscores, idx_set, wcor, prior_chisq, prb, use_log=True)`

Compute Bayes Factor for gene set evidence.

**Parameters:**
- `zscores` (numpy.ndarray): TWAS z-scores
- `idx_set` (list): Indices of genes in set
- `wcor` (numpy.ndarray): Expression correlation
- `prior_chisq` (float): Prior chi-squared parameter
- `prb` (float): Prior probability
- `use_log` (bool): Return log Bayes Factor

**Returns:**
- float: (Log) Bayes Factor

#### `align_data(gwas, ref_geno, wcollection, ridge=0.1)`

Align GWAS, LD reference, and expression weights.

**Parameters:**
- `gwas` (pyfocus.GWAS): GWAS data
- `ref_geno` (pyfocus.LDRefPanel): Reference panel
- `wcollection` (pandas.DataFrame): Weight collection
- `ridge` (float): Ridge parameter for LD

**Returns:**
- tuple: (aligned_gwas, weight_matrix, metadata, ld_matrix) or None

#### `create_output(meta_data, attr, zscores, pips, null_res, region)`

Create formatted TWAS output DataFrame.

**Parameters:**
- `meta_data` (pandas.DataFrame): Gene metadata
- `attr` (pandas.DataFrame): Model attributes
- `zscores` (numpy.ndarray): TWAS z-scores
- `pips` (numpy.ndarray): Posterior inclusion probabilities
- `null_res` (float): Null model posterior
- `region` (str): Region identifier

**Returns:**
- pandas.DataFrame: Formatted results

### 2. Data Classes

#### `pyfocus.GWAS`

DataFrame wrapper for GWAS summary data.

**Required columns:**
- `CHR`: Chromosome
- `SNP`: SNP identifier
- `BP`: Base pair position
- `A1`: Allele 1
- `A2`: Allele 2
- `Z`: Z-score

**Methods:**
- `from_file(path)`: Load GWAS data from file
- `subset_by_pos(chrom, start, stop)`: Extract region

**Example:**
```python
# Load GWAS data
gwas = pf.GWAS.from_file("LDL_gwas.txt.gz")

# Subset to region
gwas_region = gwas.subset_by_pos(chrom=1, start=1000000, stop=2000000)
```

#### `pyfocus.LDRefPanel`

LD reference panel for computing correlations.

**Attributes:**
- `snp_info`: DataFrame with SNP information
- `sample_info`: Sample metadata
- `geno`: Genotype matrix

**Methods:**
- `from_plink(prefix)`: Load from PLINK files
- `subset_by_pos(chrom, start, stop)`: Extract region
- `compute_ld(idx)`: Compute LD matrix for SNP indices

**Example:**
```python
# Load reference panel
ref_panel = pf.LDRefPanel.from_plink("1000G.EUR.QC")

# Subset to region
ref_region = ref_panel.subset_by_pos(chrom=1, start=1000000, stop=2000000)

# Compute LD
ld_matrix = ref_region.compute_ld()
```

### 3. Model Training (`pyfocus.models.train`)

#### `train_model(y, X, G, method="GBLUP", include_ses=False, p_threshold=0.01)`

Train predictive models for gene expression.

**Parameters:**
- `y` (numpy.ndarray): Gene expression values
- `X` (numpy.ndarray): Covariates matrix
- `G` (numpy.ndarray): Genotype matrix
- `method` (str): Training method ("GBLUP", "LASSO", "ENET")
- `include_ses` (bool): Include standard errors
- `p_threshold` (float): P-value threshold for cis-heritability

**Returns:**
- dict: Model weights and performance metrics

**Example:**
```python
# Train GBLUP model
model = pf.train_model(expression, covariates, genotypes, 
                       method="GBLUP", 
                       p_threshold=0.01)

# Train LASSO model
model = pf.train_model(expression, covariates, genotypes, 
                       method="LASSO")
```

### 4. Database Operations (`pyfocus.models.db`)

#### Database Models

**`Model`**: Stores trained prediction models
- `ens_gene_id`: Ensembl gene ID
- `mol_name`: Gene name
- `tissue`: Tissue type
- `assay`: Assay type (RNA-seq, microarray)

**`Weight`**: Stores SNP weights
- `snp`: SNP identifier
- `weight`: Effect size
- `se`: Standard error (optional)

**`ModelAttribute`**: Model performance metrics
- `cv_r2`: Cross-validation R²
- `cv_pval`: Cross-validation p-value
- `n_snps`: Number of SNPs

#### Functions

**`load_db(path)`**: Load weight database

**`build_model(gene_info, snp_info, db_ref_panel, weights, ses, attrs, method)`**: Build model object

**Example:**
```python
# Load database
session = pf.load_db("gtex_v7.db")

# Query models for adipose tissue
adipose_models = session.query(pf.Model).filter_by(tissue="adipose").all()
```

### 5. Import/Export Functions (`pyfocus.models.convert`)

#### `import_fusion(path, name, tissue, assay, use_ens_id, from_gencode, session)`

Import FUSION format weights.

**Parameters:**
- `path`: Path to FUSION .pos file
- `name`: Reference panel name
- `tissue`: Tissue name
- `assay`: Assay type
- `use_ens_id`: Use Ensembl IDs
- `from_gencode`: Convert from GENCODE
- `session`: Database session

**Example:**
```python
# Import FUSION weights
pf.import_fusion("adipose.pos", "1000G", "adipose", "rnaseq", 
                 use_ens_id=True, from_gencode=False, session=session)
```

#### `import_predixcan(path, name, tissue, assay, method, session)`

Import PrediXcan format weights.

**Parameters:**
- `path`: Path to PrediXcan database
- `name`: Reference panel name
- `tissue`: Tissue name
- `assay`: Assay type
- `method`: Training method
- `session`: Database session

### 6. Visualization (`pyfocus.viz`)

#### `focus_plot(wcor, twas_df)`

Create comprehensive visualization of fine-mapping results.

**Parameters:**
- `wcor` (numpy.ndarray): Weight correlation matrix
- `twas_df` (pandas.DataFrame): TWAS results

**Returns:**
- matplotlib.figure.Figure: Combined plot with scatter and heatmap

**Example:**
```python
# Generate plots
fig = pf.focus_plot(weight_correlations, twas_results)
fig.savefig("finemapping_results.png", dpi=300)
```

#### `make_scatter(twas_df)`

Create scatter plot of TWAS z-scores.

**Parameters:**
- `twas_df` (pandas.DataFrame): TWAS results with z-scores and PIPs

**Returns:**
- numpy.ndarray: RGB formatted scatter plot

#### `heatmap(wcor)`

Create correlation heatmap.

**Parameters:**
- `wcor` (numpy.ndarray): Correlation matrix

**Returns:**
- numpy.ndarray: RGB formatted heatmap

### 7. Utility Functions

#### `pyfocus.util.inv_norm(pheno)`

Inverse normal transformation.

**Parameters:**
- `pheno` (numpy.ndarray): Phenotype values

**Returns:**
- numpy.ndarray: Transformed values

#### `pyfocus.io.write_output(results, output, append=False)`

Write results to file.

**Parameters:**
- `results` (pandas.DataFrame): Results to write
- `output` (str): Output file path
- `append` (bool): Append to existing file

#### `pyfocus.io.is_file(f)`

Check if path is a valid file.

**Parameters:**
- `f` (str): File path to check

**Returns:**
- bool: True if valid file

### 8. Allele Handling Functions (`pyfocus.data.alleles`)

#### `check_valid_snp(a1, a2)`

Check that alleles are unambiguous (not strand ambiguous).

**Parameters:**
- `a1` (pandas.Series): A1 allele column
- `a2` (pandas.Series): A2 allele column

**Returns:**
- pandas.Series: Boolean indicating valid SNPs

**Example:**
```python
# Check for strand-ambiguous SNPs
valid_snps = pf.check_valid_snp(gwas['A1'], gwas['A2'])
gwas_clean = gwas[valid_snps]
```

#### `check_valid_alleles(gwas_a1, gwas_a2, ref_a1, ref_a2)`

Check that GWAS alleles match reference panel alleles.

**Parameters:**
- `gwas_a1` (pandas.Series): GWAS A1 allele
- `gwas_a2` (pandas.Series): GWAS A2 allele
- `ref_a1` (pandas.Series): Reference A1 allele
- `ref_a2` (pandas.Series): Reference A2 allele

**Returns:**
- pandas.Series: Boolean indicating matching alleles

#### `flip_alleles(zscores, gwas_a1, gwas_a2, ref_a1, ref_a2)`

Flip z-scores to match reference allele coding.

**Parameters:**
- `zscores` (numpy.ndarray): Z-scores to flip
- `gwas_a1` (pandas.Series): GWAS A1 allele
- `gwas_a2` (pandas.Series): GWAS A2 allele
- `ref_a1` (pandas.Series): Reference A1 allele
- `ref_a2` (pandas.Series): Reference A2 allele

**Returns:**
- numpy.ndarray: Sign-aligned z-scores

### 9. Expression Reference (`pyfocus.data.ExprRef`)

Class for managing expression reference panel data.

#### Constructor

```python
ExprRef(geno, sample_info, var_info, pheno=None, covar=None, gene_info=None)
```

**Parameters:**
- `geno`: Genotype matrix (individuals × SNPs)
- `sample_info`: Sample information DataFrame
- `var_info`: Variant information DataFrame
- `pheno`: Phenotype data
- `covar`: Covariate data
- `gene_info`: Gene information

#### Methods

**`from_plink(path)`**: Load from PLINK format

**`parse_pheno(path)`**: Load phenotype data

**`parse_covar(path)`**: Load covariate data

**`parse_gene_info(path)`**: Load gene information

**`align()`**: Align all data sources

**Example:**
```python
# Load expression reference
expr_ref = pf.ExprRef.from_plink("expression_geno")
expr_ref.parse_pheno("expression_values.txt")
expr_ref.parse_covar("covariates.txt")
expr_ref.parse_gene_info("gene_info.txt")

# Iterate through genes for training
for y, X, G, snps, gene_info in expr_ref:
    # Train model for this gene
    weights = pf.train_model(y, X, G, method="GBLUP")
```

## Command Line Interface

### Basic Usage

```bash
focus finemap <gwas_file> <ld_reference> <weight_db> [options]
```

### Main Commands

#### `finemap`

Perform fine-mapping analysis.

**Arguments:**
- `gwas_file`: GWAS summary statistics
- `ld_reference`: LD reference panel prefix
- `weight_db`: Expression weight database

**Options:**
- `--chr`: Chromosome to analyze
- `--start`: Start position
- `--stop`: Stop position
- `--tissue`: Tissue to prioritize
- `--out`: Output prefix
- `--plot`: Generate plots
- `--max-genes`: Maximum genes per configuration
- `--prior-prob`: Prior causal probability
- `--credible-level`: Credible set level

**Example:**
```bash
focus finemap LDL_gwas.txt.gz 1000G.EUR.QC gtex_v7.db \
    --chr 1 \
    --tissue adipose \
    --out LDL_chr1 \
    --plot
```

#### `import`

Import expression weights from other formats.

**Subcommands:**
- `fusion`: Import FUSION weights
- `predixcan`: Import PrediXcan weights

**Example:**
```bash
# Import FUSION weights
focus import fusion adipose.pos \
    --tissue adipose \
    --name 1000G \
    --assay rnaseq \
    --output weights.db

# Import PrediXcan weights
focus import predixcan GTEx_v7_adipose.db \
    --tissue adipose \
    --assay rnaseq \
    --output weights.db
```

#### `export`

Export weights to other formats.

**Example:**
```bash
# Export to FUSION format
focus export fusion weights.db --output fusion_weights/

# Export to PrediXcan format
focus export predixcan weights.db --output predixcan.db
```

#### `munge`

Prepare GWAS summary statistics.

**Options:**
- `--N`: Sample size
- `--N-cas`: Number of cases
- `--N-con`: Number of controls
- `--snp`: SNP column name
- `--a1`: Allele 1 column
- `--a2`: Allele 2 column
- `--p`: P-value column

**Example:**
```bash
focus munge raw_gwas.txt \
    --N 100000 \
    --snp rsid \
    --a1 allele1 \
    --a2 allele2 \
    --p pvalue \
    --out cleaned_gwas
```

#### `train`

Train expression prediction weights from genotype and expression data.

**Arguments:**
- `genotype`: Path to genotype data (PLINK format)
- `pheno`: Path to phenotype/expression data
- `info`: Path to gene information file

**Options:**
- `--covar`: Path to covariate data
- `--method`: Training method (GBLUP, LASSO, ENET)
- `--include-ses`: Include standard errors
- `--p-threshold`: Minimum heritability p-value
- `--name`: Reference panel name
- `--tissue`: Tissue type
- `--assay`: Assay type (rnaseq, array)

**Example:**
```bash
focus train genotypes.bed expression.txt gene_info.txt \
    --covar covariates.txt \
    --method GBLUP \
    --tissue adipose \
    --assay rnaseq \
    --name GTEx_v8 \
    --out adipose_weights
```

## Complete Example Workflow

```python
import pyfocus as pf
import pandas as pd

# 1. Load GWAS data
gwas = pf.GWAS.from_file("LDL_2010.clean.sumstats.gz")

# 2. Load LD reference panel
ref_panel = pf.LDRefPanel.from_plink("1000G.EUR.QC")

# 3. Load expression weights database
db_session = pf.load_db("gtex_v7.db")

# 4. Query weights for specific tissue
adipose_weights = db_session.query(pf.Model).filter_by(
    tissue="adipose"
).all()

# 5. Fine-map chromosome 1
chr1_gwas = gwas.subset_by_pos(chrom=1)
chr1_ref = ref_panel.subset_by_pos(chrom=1)

results = pf.fine_map(
    chr1_gwas, 
    adipose_weights, 
    chr1_ref,
    prior_prob=1e-3,
    credible_level=0.9,
    plot=True
)

# 6. Add credible sets
results = pf.add_credible_set(results, credible_set=0.9)

# 7. Save results
pf.write_output(results, "LDL_chr1_finemapping.txt")

# 8. Filter significant genes
sig_genes = results[results['in_cred_set'] == 1]
print(f"Found {len(sig_genes)} genes in 90% credible set")
```

## Notes

- Python 3.6+ required
- Uses LDSC-style munged summary statistics
- Supports multiple training methods (GBLUP, LASSO, Elastic Net)
- Can import/export FUSION and PrediXcan formats
- Handles multiple tissues and assay types