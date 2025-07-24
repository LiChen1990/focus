# FOCUS Command-Line Interface Reference

## Overview

FOCUS provides a command-line interface for fine-mapping transcriptome-wide association studies. This document provides detailed reference information for all available commands and options.

## General Usage

```bash
focus <command> [arguments] [options]
```

## Global Options

These options are available for most commands:

- `-q, --quiet`: Suppress output to stdout
- `--verbose`: Enable verbose logging with debug information
- `-o, --output <prefix>`: Output file prefix (default: FOCUS)

## Commands

### `focus finemap`

Perform transcriptome-wide association study (TWAS) and fine-map the results to identify causal genes.

#### Syntax

```bash
focus finemap <sumstats> <ldref> <weights> [options]
```

#### Required Arguments

1. **sumstats** (string)
   - Path to GWAS summary statistics file
   - Must be formatted according to LDSC standards
   - Required columns: CHR, SNP, BP, A1, A2, Z
   - Supports compressed files (.gz, .bz2)

2. **ldref** (string)
   - Path prefix for LD reference panel in PLINK format
   - Should include .bed, .bim, .fam files
   - Example: `1000G.EUR.QC` (for files 1000G.EUR.QC.bed, etc.)

3. **weights** (string)
   - Path to molecular QTL weights database
   - SQLite database with trained prediction models
   - Can be created using `focus import` command

#### Options

##### Analysis Parameters

- `--chr <int>`
  - Chromosome to analyze (1-22, X, Y)
  - Default: Analyze all chromosomes
  - Example: `--chr 1`

- `--start <int>`
  - Start position for analysis (base pairs)
  - Used with --chr to define analysis window
  - Example: `--start 1000000`

- `--stop <int>`
  - Stop position for analysis (base pairs)
  - Used with --chr to define analysis window
  - Example: `--stop 2000000`

##### Model Selection

- `--tissue <string>`
  - Prioritize specific tissue for analysis
  - Must match tissue names in weights database
  - Example: `--tissue "Adipose_Subcutaneous"`

- `--assay <string>`
  - Specify assay type (e.g., "RNA-seq", "Proteomics")
  - Default: Use all available assays
  - Example: `--assay "RNA-seq"`

##### Statistical Parameters

- `--prior-prob <float>`
  - Prior probability for a gene to be causal
  - Range: 0.0 to 1.0
  - Default: 1e-3
  - Example: `--prior-prob 0.001`

- `--prior-chisq <float>`
  - Prior effect-size variance scaled by GWAS sample size
  - Default: 40
  - Example: `--prior-chisq 50`

- `--credible-level <float>`
  - Credible set coverage level
  - Range: 0.0 to 1.0
  - Default: 0.9
  - Example: `--credible-level 0.95`

- `--max-genes <int>`
  - Maximum number of genes in any causal configuration
  - Default: 3
  - Set to 0 for no limit
  - Example: `--max-genes 5`

##### Technical Parameters

- `--ridge <float>`
  - Ridge regularization parameter for LD matrix
  - Default: 0.1
  - Example: `--ridge 0.05`

- `--intercept`
  - Estimate TWAS intercept to account for pleiotropy
  - Default: False (flag)

- `--heterogeneity`
  - Model heterogeneity in TWAS effects
  - Default: False (flag)

##### Output Options

- `--plot`
  - Generate visualization plots
  - Creates scatter plots and correlation heatmaps
  - Default: False (flag)

- `--plot-format <string>`
  - Plot output format
  - Options: png, pdf, svg
  - Default: png
  - Example: `--plot-format pdf`

#### Examples

**Basic fine-mapping:**
```bash
focus finemap gwas_summary.txt 1000G_EUR weights.db --chr 1 --out results
```

**Fine-mapping with tissue prioritization:**
```bash
focus finemap gwas.txt ldref weights.db \
  --tissue "Liver" \
  --prior-prob 0.01 \
  --credible-level 0.95 \
  --plot
```

**Fine-mapping specific region:**
```bash
focus finemap gwas.txt ldref weights.db \
  --chr 6 \
  --start 25000000 \
  --stop 35000000 \
  --max-genes 5
```

#### Output Files

- `<prefix>.tsv`: Main results table with TWAS statistics and PIPs
- `<prefix>.log`: Detailed log file
- `<prefix>_plot.png`: Visualization (if --plot specified)

---

### `focus munge`

Clean and format GWAS summary statistics for use with FOCUS.

#### Syntax

```bash
focus munge <input> [options]
```

#### Required Arguments

1. **input** (string)
   - Path to raw GWAS summary statistics file
   - Tab or space-delimited text file
   - Supports compressed files

#### Options

##### Column Mapping

- `--snp <string>`
  - Column name for SNP identifier
  - Default: Auto-detect from common names
  - Example: `--snp "rsid"`

- `--chr <string>`
  - Column name for chromosome
  - Example: `--chr "chromosome"`

- `--bp <string>`
  - Column name for base pair position
  - Example: `--bp "position"`

- `--a1 <string>`
  - Column name for effect allele
  - Example: `--a1 "effect_allele"`

- `--a2 <string>`
  - Column name for other allele
  - Example: `--a2 "other_allele"`

##### Effect Size Columns

- `--p <string>`
  - Column name for p-value
  - Example: `--p "pvalue"`

- `--beta <string>`
  - Column name for effect size (beta)
  - Example: `--beta "effect"`

- `--or <string>`
  - Column name for odds ratio
  - Example: `--or "odds_ratio"`

- `--z <string>`
  - Column name for z-score
  - Example: `--z "zscore"`

##### Sample Size

- `--n <int>`
  - Total sample size (if constant)
  - Example: `--n 50000`

- `--n-col <string>`
  - Column name for sample size (if variable)
  - Example: `--n-col "sample_size"`

- `--n-cas <int>`
  - Number of cases (case-control studies)
  - Example: `--n-cas 10000`

- `--n-con <int>`
  - Number of controls (case-control studies)
  - Example: `--n-con 40000`

##### Quality Control

- `--info-min <float>`
  - Minimum imputation INFO score
  - Range: 0.0 to 1.0
  - Default: 0.6
  - Example: `--info-min 0.8`

- `--maf-min <float>`
  - Minimum minor allele frequency
  - Range: 0.0 to 0.5
  - Default: 0.01
  - Example: `--maf-min 0.05`

- `--merge-alleles <file>`
  - File with reference allele information
  - Used to harmonize alleles across datasets
  - Example: `--merge-alleles reference_alleles.txt`

#### Examples

**Basic munging:**
```bash
focus munge raw_gwas.txt --out cleaned_gwas
```

**Case-control study:**
```bash
focus munge gwas.txt \
  --n-cas 5000 \
  --n-con 15000 \
  --info-min 0.8 \
  --out cleaned
```

**Custom column mapping:**
```bash
focus munge gwas.txt \
  --snp "variant_id" \
  --chr "chrom" \
  --bp "pos" \
  --a1 "ref" \
  --a2 "alt" \
  --p "p_value" \
  --out cleaned
```

#### Output Files

- `<prefix>.sumstats.gz`: Cleaned summary statistics
- `<prefix>.log`: Processing log

---

### `focus import`

Import molecular QTL weights from external tools (FUSION, PrediXcan).

#### Syntax

```bash
focus import <method> <input> [options]
```

#### Required Arguments

1. **method** (string)
   - Import method: "fusion" or "predixcan"
   - Determines input file format expectations

2. **input** (string)
   - Path to weights directory or file
   - For FUSION: directory containing .RDat files
   - For PrediXcan: path to .db file

#### Options

##### Database Information

- `--name <string>`
  - Reference panel name
  - Example: `--name "GTEx_v8"`

- `--tissue <string>`
  - Tissue or cell type name
  - Example: `--tissue "Liver"`

- `--assay <string>`
  - Assay type
  - Example: `--assay "RNA-seq"`

##### FUSION-specific Options

- `--use-ens-id`
  - Use Ensembl gene IDs as primary identifiers
  - Default: Use gene symbols (flag)

- `--from-gencode`
  - Import gene annotations from GENCODE
  - Default: False (flag)

##### PrediXcan-specific Options

- `--method <string>`
  - Prediction method used
  - Example: `--method "ElasticNet"`

#### Examples

**Import FUSION weights:**
```bash
focus import fusion /path/to/fusion/weights/ \
  --tissue "Adipose_Subcutaneous" \
  --name "GTEx_v7" \
  --use-ens-id \
  --out imported_weights.db
```

**Import PrediXcan weights:**
```bash
focus import predixcan gtex_v8_liver.db \
  --tissue "Liver" \
  --method "ElasticNet" \
  --out combined_weights.db
```

#### Output Files

- `<prefix>.db`: SQLite database with imported weights
- `<prefix>.log`: Import log with statistics

---

## Input File Formats

### GWAS Summary Statistics

Expected format for GWAS summary statistics (after munging):

```
CHR  SNP          BP        A1  A2  Z       P         N
1    rs1234567    1000000   A   G   2.5     0.012     50000
1    rs2345678    1001000   T   C   -1.8    0.072     50000
```

Required columns:
- **CHR**: Chromosome (1-22, X, Y)
- **SNP**: SNP identifier (rsID or chr:pos format)
- **BP**: Base pair position (GRCh37/hg19)
- **A1**: Effect allele
- **A2**: Other/reference allele
- **Z**: Z-score (effect size / standard error)

Optional columns:
- **P**: P-value
- **N**: Sample size
- **INFO**: Imputation quality score
- **FRQ**: Allele frequency

### LD Reference Panel

PLINK binary format files:
- `.bed`: Binary genotype file
- `.bim`: Variant information file
- `.fam`: Sample information file

The `.bim` file should contain:
```
1  rs1234567  0  1000000  A  G
1  rs2345678  0  1001000  T  C
```

### Weights Database

SQLite database with the following tables:
- **refpanel**: Reference panel metadata
- **model**: Prediction model information
- **molecularfeature**: Gene/feature annotations
- **weight**: SNP weights for each model
- **modelattribute**: Model performance metrics

## Output Formats

### Fine-mapping Results

Main results file (`<prefix>.tsv`):

```
ens_gene_id    mol_name    chrom  txstart    txstop     twas_z    pip       in_cred_set
ENSG00000001   GENE1       1      1000000    1010000    2.5       0.85      1
ENSG00000002   GENE2       1      1020000    1030000    1.2       0.10      0
```

Columns:
- **ens_gene_id**: Ensembl gene identifier
- **mol_name**: Gene symbol/name
- **chrom**: Chromosome
- **txstart**: Transcription start site
- **txstop**: Transcription end site
- **twas_z**: TWAS z-score
- **pip**: Posterior inclusion probability
- **in_cred_set**: Credible set membership (1/0)

## Error Codes

- **0**: Success
- **1**: General error
- **2**: Command-line argument error
- **3**: Input file error
- **4**: Data processing error
- **5**: Output writing error

## Performance Considerations

### Memory Usage

- Memory requirements scale with:
  - Number of SNPs in LD reference
  - Number of genes in weights database
  - Size of analysis region

### Runtime Optimization

- Use chromosome-specific analysis (`--chr`)
- Filter to specific tissues (`--tissue`)
- Limit analysis regions (`--start`, `--stop`)
- Use appropriate `--max-genes` setting

### Parallel Processing

For genome-wide analysis, run chromosomes in parallel:

```bash
for chr in {1..22}; do
  focus finemap gwas.txt ldref weights.db \
    --chr $chr --out results_chr${chr} &
done
wait
```

## Troubleshooting

### Common Issues

1. **"No overlapping SNPs found"**
   - Check chromosome coding (1-22 vs chr1-chr22)
   - Verify genome build consistency (GRCh37 vs GRCh38)
   - Ensure allele coding consistency

2. **"Database connection failed"**
   - Check weights database file permissions
   - Verify database file integrity
   - Ensure sufficient disk space

3. **"Memory allocation failed"**
   - Reduce analysis region size
   - Use chromosome-specific analysis
   - Increase available system memory

### Debug Mode

Enable verbose logging for detailed debugging:

```bash
focus finemap gwas.txt ldref weights.db --verbose --out debug_run
```

This creates detailed logs in `debug_run.log` for troubleshooting.