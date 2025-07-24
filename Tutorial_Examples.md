# FOCUS Tutorial and Examples

## Table of Contents

1. [Getting Started](#getting-started)
2. [Basic Workflow](#basic-workflow)
3. [Data Preparation](#data-preparation)
4. [Fine-mapping Analysis](#fine-mapping-analysis)
5. [Advanced Usage](#advanced-usage)
6. [Interpretation of Results](#interpretation-of-results)
7. [Common Use Cases](#common-use-cases)
8. [Best Practices](#best-practices)

## Getting Started

### Prerequisites

Before using FOCUS, ensure you have:

1. **Python 3.6+** installed
2. **Required dependencies**: numpy, pandas, scipy, matplotlib, seaborn, sqlalchemy
3. **GWAS summary statistics** in proper format
4. **LD reference panel** (e.g., 1000 Genomes)
5. **Molecular QTL weights** (e.g., GTEx, FUSION, PrediXcan)

### Installation

```bash
# Install from PyPI
pip install pyfocus --user

# Or install from source
git clone https://github.com/bogdanlab/focus.git
cd focus
python setup.py install

# Verify installation
focus --help
```

## Basic Workflow

The typical FOCUS workflow involves three main steps:

1. **Data Preparation**: Clean GWAS summary statistics
2. **Weight Import**: Import molecular QTL weights
3. **Fine-mapping**: Perform TWAS and fine-mapping analysis

### Quick Start Example

```bash
# Step 1: Clean GWAS summary statistics
focus munge raw_gwas.txt --out cleaned_gwas

# Step 2: Import weights (if needed)
focus import fusion /path/to/fusion/weights --tissue liver --out weights.db

# Step 3: Perform fine-mapping
focus finemap cleaned_gwas.sumstats.gz 1000G_EUR weights.db \
    --chr 1 --tissue liver --out results --plot
```

## Data Preparation

### Preparing GWAS Summary Statistics

GWAS summary statistics must be properly formatted before analysis.

#### Example 1: Basic GWAS Munging

Starting with raw GWAS data:

```
variant_id    chromosome    position    effect_allele    other_allele    beta    se    pvalue    n
rs1234567     1            1000000     A               G               0.05    0.02  0.012     50000
rs2345678     1            1001000     T               C               -0.03   0.017 0.072     50000
```

Clean the data:

```bash
focus munge raw_gwas.txt \
    --snp variant_id \
    --chr chromosome \
    --bp position \
    --a1 effect_allele \
    --a2 other_allele \
    --beta beta \
    --se se \
    --p pvalue \
    --n-col n \
    --out cleaned_gwas
```

#### Example 2: Case-Control Study

For case-control studies with odds ratios:

```bash
focus munge case_control_gwas.txt \
    --or odds_ratio \
    --n-cas 10000 \
    --n-con 40000 \
    --info-min 0.8 \
    --maf-min 0.01 \
    --out cleaned_cc_gwas
```

#### Example 3: Quality Control Filtering

Apply stringent quality control:

```bash
focus munge gwas.txt \
    --info-min 0.9 \
    --maf-min 0.05 \
    --merge-alleles reference_alleles.txt \
    --out high_quality_gwas
```

### Preparing LD Reference Panel

FOCUS requires LD reference data in PLINK binary format. If you have VCF files, convert them:

```bash
# Convert VCF to PLINK format
plink --vcf 1000G_phase3_chr1.vcf.gz \
      --make-bed \
      --out 1000G_EUR_chr1

# Quality control
plink --bfile 1000G_EUR_chr1 \
      --maf 0.01 \
      --hwe 1e-6 \
      --geno 0.02 \
      --mind 0.02 \
      --make-bed \
      --out 1000G_EUR_chr1_QC
```

## Fine-mapping Analysis

### Example 1: Single Chromosome Analysis

Analyze chromosome 1 for LDL cholesterol:

```bash
focus finemap LDL_gwas.sumstats.gz 1000G_EUR_chr1_QC gtex_v8_weights.db \
    --chr 1 \
    --tissue "Liver" \
    --prior-prob 0.01 \
    --credible-level 0.9 \
    --max-genes 3 \
    --plot \
    --out LDL_chr1_results
```

This command:
- Analyzes chromosome 1 only
- Prioritizes liver tissue
- Uses 1% prior probability for gene causality
- Computes 90% credible sets
- Allows up to 3 causal genes per region
- Generates visualization plots

### Example 2: Region-Specific Analysis

Focus on a specific genomic region (e.g., APOE locus):

```bash
focus finemap APOE_gwas.sumstats.gz 1000G_EUR_chr19_QC gtex_weights.db \
    --chr 19 \
    --start 44900000 \
    --stop 45500000 \
    --tissue "Brain_Cortex" \
    --prior-prob 0.05 \
    --out APOE_locus_results
```

### Example 3: Multi-tissue Analysis

Compare results across tissues:

```bash
# Liver analysis
focus finemap gwas.sumstats.gz ldref weights.db \
    --chr 1 --tissue "Liver" --out liver_results

# Adipose analysis  
focus finemap gwas.sumstats.gz ldref weights.db \
    --chr 1 --tissue "Adipose_Subcutaneous" --out adipose_results

# Muscle analysis
focus finemap gwas.sumstats.gz ldref weights.db \
    --chr 1 --tissue "Muscle_Skeletal" --out muscle_results
```

## Advanced Usage

### Custom Statistical Parameters

#### Adjusting Prior Probabilities

For traits with many expected causal genes:

```bash
focus finemap gwas.sumstats.gz ldref weights.db \
    --chr 1 \
    --prior-prob 0.1 \
    --prior-chisq 20 \
    --max-genes 5 \
    --out high_polygenicity_results
```

For traits with few expected causal genes:

```bash
focus finemap gwas.sumstats.gz ldref weights.db \
    --chr 1 \
    --prior-prob 0.001 \
    --prior-chisq 100 \
    --max-genes 2 \
    --out low_polygenicity_results
```

#### Accounting for Pleiotropy

When horizontal pleiotropy is suspected:

```bash
focus finemap gwas.sumstats.gz ldref weights.db \
    --chr 1 \
    --intercept \
    --heterogeneity \
    --out pleiotropy_adjusted_results
```

### Working with Different Weight Databases

#### Import FUSION Weights

```bash
# Import GTEx v7 FUSION weights
focus import fusion /data/fusion_weights/GTEx_v7/ \
    --tissue "Adipose_Subcutaneous" \
    --name "GTEx_v7" \
    --use-ens-id \
    --out gtex_v7_adipose.db

# Import multiple tissues
for tissue in Liver Muscle_Skeletal Brain_Cortex; do
    focus import fusion /data/fusion_weights/GTEx_v7/ \
        --tissue "$tissue" \
        --name "GTEx_v7" \
        --use-ens-id \
        --out gtex_v7_${tissue}.db
done
```

#### Import PrediXcan Weights

```bash
# Import PrediXcan elastic net models
focus import predixcan /data/predixcan/gtex_v8_liver_elasticnet.db \
    --tissue "Liver" \
    --method "ElasticNet" \
    --name "GTEx_v8" \
    --out combined_weights.db
```

### Programmatic Usage

#### Python API Example

```python
import pyfocus as pf
import pandas as pd
import numpy as np

# Load data
print("Loading GWAS data...")
gwas = pf.GWAS.parse_gwas('cleaned_gwas.sumstats.gz')

print("Loading LD reference...")
ldref = pf.LDRefPanel.parse_plink('1000G_EUR_chr1_QC')

print("Loading weights database...")
db_session = pf.load_db('gtex_v8_weights.db')

# Query weights for specific tissue and chromosome
weights = pf.query_weights(
    session=db_session,
    chrom=1,
    tissue='Liver',
    start_pos=1000000,
    stop_pos=2000000
)

# Subset data to region of interest
gwas_region = gwas.subset_by_pos(chrom=1, start=1000000, stop=2000000)
ldref_region = ldref.subset_by_pos(chrom=1, start=1000000, stop=2000000)

# Perform fine-mapping
results, plots = pf.fine_map(
    gwas=gwas_region,
    wcollection=weights,
    ref_geno=ldref_region,
    prior_prob=0.01,
    credible_level=0.9,
    max_genes=3,
    plot=True
)

# Save results
pf.write_output(results, 'python_api_results.tsv')

# Process results
credible_genes = results[results['in_cred_set'] == 1]
print(f"Found {len(credible_genes)} genes in credible set")

# Print top genes by PIP
top_genes = results.nlargest(5, 'pip')
for _, gene in top_genes.iterrows():
    print(f"{gene['mol_name']}: PIP = {gene['pip']:.3f}, Z = {gene['twas_z']:.2f}")
```

#### Batch Processing Multiple Chromosomes

```python
import pyfocus as pf
import os
from multiprocessing import Pool

def process_chromosome(chr_num):
    """Process a single chromosome"""
    try:
        # Load data for chromosome
        gwas = pf.GWAS.parse_gwas('gwas.sumstats.gz')
        gwas_chr = gwas.subset_by_pos(chrom=chr_num)
        
        ldref = pf.LDRefPanel.parse_plink(f'1000G_EUR_chr{chr_num}_QC')
        
        db_session = pf.load_db('weights.db')
        weights = pf.query_weights(db_session, chrom=chr_num, tissue='Liver')
        
        # Perform fine-mapping
        results = pf.fine_map(
            gwas=gwas_chr,
            wcollection=weights,
            ref_geno=ldref,
            prior_prob=0.01
        )
        
        # Save results
        output_file = f'results_chr{chr_num}.tsv'
        pf.write_output(results, output_file)
        
        return f"Chromosome {chr_num} completed successfully"
        
    except Exception as e:
        return f"Chromosome {chr_num} failed: {str(e)}"

# Process chromosomes in parallel
chromosomes = range(1, 23)  # Chromosomes 1-22
with Pool(processes=4) as pool:
    results = pool.map(process_chromosome, chromosomes)

for result in results:
    print(result)
```

## Interpretation of Results

### Understanding Output Columns

The main results file contains several key columns:

```python
import pandas as pd

# Load results
results = pd.read_csv('results.tsv', sep='\t')

# Key columns explained:
# - ens_gene_id: Ensembl gene identifier
# - mol_name: Gene symbol/name  
# - chrom: Chromosome
# - txstart/txstop: Gene boundaries
# - twas_z: TWAS z-score (effect size / standard error)
# - pip: Posterior inclusion probability (0-1)
# - in_cred_set: Credible set membership (1=yes, 0=no)

print("Results summary:")
print(f"Total genes analyzed: {len(results)}")
print(f"Genes in credible set: {sum(results['in_cred_set'])}")
print(f"Mean PIP: {results['pip'].mean():.3f}")
print(f"Max PIP: {results['pip'].max():.3f}")
```

### Identifying Causal Genes

#### High-Confidence Causal Genes

```python
# Genes with high posterior inclusion probability
high_pip_genes = results[results['pip'] > 0.5]
print(f"High-confidence genes (PIP > 0.5): {len(high_pip_genes)}")

for _, gene in high_pip_genes.iterrows():
    print(f"  {gene['mol_name']}: PIP = {gene['pip']:.3f}, Z = {gene['twas_z']:.2f}")
```

#### Credible Set Analysis

```python
# Analyze credible set
credible_set = results[results['in_cred_set'] == 1].sort_values('pip', ascending=False)

print(f"90% Credible Set ({len(credible_set)} genes):")
cumulative_pip = 0
for _, gene in credible_set.iterrows():
    cumulative_pip += gene['pip']
    print(f"  {gene['mol_name']}: PIP = {gene['pip']:.3f} (cumulative: {cumulative_pip:.3f})")
```

### Statistical Significance

```python
import scipy.stats as stats

# Convert TWAS z-scores to p-values
results['twas_p'] = 2 * stats.norm.sf(abs(results['twas_z']))

# Apply multiple testing correction
from statsmodels.stats.multitest import multipletests
_, results['twas_p_fdr'], _, _ = multipletests(results['twas_p'], method='fdr_bh')

# Significant genes after FDR correction
sig_genes = results[results['twas_p_fdr'] < 0.05]
print(f"Significant genes (FDR < 0.05): {len(sig_genes)}")
```

## Common Use Cases

### Use Case 1: Cardiovascular Disease GWAS

Analyzing coronary artery disease GWAS data:

```bash
# Step 1: Prepare CAD GWAS data
focus munge CAD_GWAS_2018.txt \
    --n-cas 60801 \
    --n-con 123504 \
    --info-min 0.8 \
    --out CAD_cleaned

# Step 2: Fine-map using heart tissue
focus finemap CAD_cleaned.sumstats.gz 1000G_EUR heart_weights.db \
    --tissue "Heart_Left_Ventricle" \
    --prior-prob 0.02 \
    --credible-level 0.9 \
    --plot \
    --out CAD_heart_results

# Step 3: Compare with arterial tissue
focus finemap CAD_cleaned.sumstats.gz 1000G_EUR arterial_weights.db \
    --tissue "Artery_Coronary" \
    --prior-prob 0.02 \
    --out CAD_artery_results
```

### Use Case 2: Metabolic Trait Analysis

Analyzing BMI GWAS with multiple relevant tissues:

```bash
# Analyze BMI in metabolically relevant tissues
for tissue in "Adipose_Subcutaneous" "Adipose_Visceral" "Hypothalamus" "Liver"; do
    focus finemap BMI_GWAS.sumstats.gz 1000G_EUR gtex_weights.db \
        --tissue "$tissue" \
        --prior-prob 0.05 \
        --max-genes 5 \
        --out BMI_${tissue}_results
done

# Compare results across tissues
python compare_tissues.py BMI_*_results.tsv
```

### Use Case 3: Neurological Disorder Analysis

Analyzing Alzheimer's disease with brain-specific weights:

```bash
# Focus on brain tissues for AD analysis
focus finemap AD_GWAS.sumstats.gz 1000G_EUR brain_weights.db \
    --tissue "Brain_Cortex" \
    --chr 19 \
    --start 44000000 \
    --stop 46000000 \
    --prior-prob 0.1 \
    --intercept \
    --out AD_APOE_locus_results
```

### Use Case 4: Cross-Ancestry Analysis

Comparing results across different populations:

```bash
# European ancestry
focus finemap trait_GWAS_EUR.sumstats.gz 1000G_EUR_QC weights.db \
    --tissue "Liver" \
    --out EUR_results

# East Asian ancestry  
focus finemap trait_GWAS_EAS.sumstats.gz 1000G_EAS_QC weights.db \
    --tissue "Liver" \
    --out EAS_results

# African ancestry
focus finemap trait_GWAS_AFR.sumstats.gz 1000G_AFR_QC weights.db \
    --tissue "Liver" \
    --out AFR_results
```

## Best Practices

### 1. Data Quality Control

```bash
# Always apply stringent QC to GWAS data
focus munge raw_gwas.txt \
    --info-min 0.8 \
    --maf-min 0.01 \
    --merge-alleles reference_alleles.txt \
    --out qc_gwas

# Check for genomic inflation
python check_lambda_gc.py qc_gwas.sumstats.gz
```

### 2. Tissue Selection

Choose tissues based on biological relevance:

```python
# Example tissue selection logic
trait_tissue_map = {
    'BMI': ['Adipose_Subcutaneous', 'Adipose_Visceral', 'Hypothalamus'],
    'LDL': ['Liver', 'Adipose_Subcutaneous'],
    'Height': ['Muscle_Skeletal', 'Bone'],
    'Alzheimer': ['Brain_Cortex', 'Brain_Hippocampus'],
    'Diabetes': ['Pancreas', 'Liver', 'Muscle_Skeletal']
}

trait = 'BMI'
relevant_tissues = trait_tissue_map.get(trait, ['all'])
```

### 3. Parameter Tuning

Adjust parameters based on trait characteristics:

```python
# High polygenicity traits (many causal genes expected)
high_poly_params = {
    'prior_prob': 0.05,
    'max_genes': 5,
    'prior_chisq': 20
}

# Low polygenicity traits (few causal genes expected)  
low_poly_params = {
    'prior_prob': 0.001,
    'max_genes': 2,
    'prior_chisq': 100
}

# Pleiotropy-prone traits
pleiotropy_params = {
    'intercept': True,
    'heterogeneity': True
}
```

### 4. Multiple Testing Considerations

```python
# Bonferroni correction for multiple tissues
n_tissues = 5
bonferroni_threshold = 0.05 / n_tissues

# FDR correction across genes
from statsmodels.stats.multitest import multipletests
_, fdr_pvals, _, _ = multipletests(pvals, method='fdr_bh')
```

### 5. Result Validation

```python
# Cross-validate results
def validate_results(results_file):
    results = pd.read_csv(results_file, sep='\t')
    
    # Check for reasonable PIP distribution
    pip_mean = results['pip'].mean()
    if pip_mean > 0.1:
        print("Warning: High mean PIP, check prior parameters")
    
    # Check credible set size
    credible_size = sum(results['in_cred_set'])
    if credible_size > 10:
        print("Warning: Large credible set, consider stricter parameters")
    
    # Check for extreme z-scores
    extreme_z = abs(results['twas_z']) > 10
    if any(extreme_z):
        print("Warning: Extreme z-scores detected, check data quality")
    
    return results

# Validate all result files
import glob
for result_file in glob.glob("*_results.tsv"):
    print(f"Validating {result_file}...")
    validate_results(result_file)
```

### 6. Reproducibility

```bash
# Always log the exact command used
echo "focus finemap gwas.sumstats.gz ldref weights.db --chr 1 --tissue liver --out results" > analysis_log.txt
date >> analysis_log.txt

# Save parameter files
cat > analysis_params.txt << EOF
prior_prob=0.01
credible_level=0.9
max_genes=3
ridge=0.1
EOF
```

### 7. Performance Optimization

```bash
# For large-scale analyses, process chromosomes separately
for chr in {1..22}; do
    echo "Processing chromosome $chr"
    focus finemap gwas.sumstats.gz ldref_chr${chr} weights.db \
        --chr $chr \
        --out results_chr${chr} &
    
    # Limit parallel jobs
    if (( $chr % 4 == 0 )); then
        wait
    fi
done
wait

# Combine results
cat results_chr*.tsv > combined_results.tsv
```

This tutorial provides comprehensive examples and best practices for using FOCUS effectively. Remember to always validate your results and consider the biological context when interpreting findings.