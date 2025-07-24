# FOCUS Quick Reference Guide

## Installation

```bash
pip install pyfocus --user
# or
git clone https://github.com/bogdanlab/focus.git && cd focus && python setup.py install
```

## Command Line Quick Reference

### Basic Commands

```bash
# Clean GWAS data
focus munge input.txt --out cleaned

# Import weights
focus import fusion /path/to/weights --tissue liver --out weights.db

# Fine-map
focus finemap gwas.sumstats.gz ldref weights.db --chr 1 --out results
```

### Common Options

| Option | Description | Example |
|--------|-------------|---------|
| `--chr <int>` | Chromosome to analyze | `--chr 1` |
| `--tissue <str>` | Tissue type | `--tissue "Liver"` |
| `--prior-prob <float>` | Prior gene probability | `--prior-prob 0.01` |
| `--credible-level <float>` | Credible set level | `--credible-level 0.9` |
| `--max-genes <int>` | Max causal genes | `--max-genes 3` |
| `--plot` | Generate plots | `--plot` |
| `--out <str>` | Output prefix | `--out results` |

## Python API Quick Reference

### Import and Basic Usage

```python
import pyfocus as pf

# Load data
gwas = pf.GWAS.parse_gwas('gwas.txt')
ldref = pf.LDRefPanel.parse_plink('ldref_prefix')
weights_db = pf.load_db('weights.db')

# Fine-map
results = pf.fine_map(gwas, weights, ldref)
```

### Key Functions

| Function | Purpose | Example |
|----------|---------|---------|
| `pf.fine_map()` | Main fine-mapping | `pf.fine_map(gwas, weights, ldref)` |
| `pf.GWAS.parse_gwas()` | Load GWAS data | `pf.GWAS.parse_gwas('file.txt')` |
| `pf.add_credible_set()` | Add credible sets | `pf.add_credible_set(results, 0.9)` |
| `pf.write_output()` | Save results | `pf.write_output(results, 'out.txt')` |
| `pf.focus_plot()` | Create plots | `pf.focus_plot(wcor, results)` |

### Data Classes

```python
# GWAS data
gwas = pf.GWAS.parse_gwas('file.txt')
gwas_subset = gwas.subset_by_pos(chrom=1, start=1000000, stop=2000000)

# LD reference
ldref = pf.LDRefPanel.parse_plink('prefix')
ldref_subset = ldref.subset_by_pos(chrom=1, start=1000000, stop=2000000)
```

## File Formats

### GWAS Summary Stats (Required Columns)
```
CHR  SNP        BP       A1  A2  Z      P       N
1    rs123456   1000000  A   G   2.5    0.012   50000
```

### Output Format
```
ens_gene_id    mol_name  chrom  twas_z  pip    in_cred_set
ENSG00000001   GENE1     1      2.5     0.85   1
```

## Common Workflows

### Standard Analysis
```bash
# 1. Clean data
focus munge raw_gwas.txt --out clean_gwas

# 2. Fine-map
focus finemap clean_gwas.sumstats.gz ldref weights.db \
  --chr 1 --tissue "Liver" --plot --out results
```

### Multi-chromosome Analysis
```bash
for chr in {1..22}; do
  focus finemap gwas.sumstats.gz ldref weights.db \
    --chr $chr --out results_chr${chr} &
done
wait
```

### Python Batch Processing
```python
import pyfocus as pf

# Process multiple chromosomes
for chr_num in range(1, 23):
    gwas_chr = gwas.subset_by_pos(chrom=chr_num)
    ldref_chr = ldref.subset_by_pos(chrom=chr_num)
    
    results = pf.fine_map(gwas_chr, weights, ldref_chr)
    pf.write_output(results, f'results_chr{chr_num}.tsv')
```

## Parameter Guidelines

### By Trait Type

| Trait Type | prior_prob | max_genes | Example |
|------------|------------|-----------|---------|
| Highly polygenic | 0.05-0.1 | 5-10 | Height, BMI |
| Moderately polygenic | 0.01-0.05 | 3-5 | Cholesterol |
| Oligogenic | 0.001-0.01 | 1-3 | Rare diseases |

### By Analysis Goal

| Goal | Settings | Notes |
|------|----------|-------|
| Discovery | `--credible-level 0.9` | Standard settings |
| Conservative | `--credible-level 0.95, --prior-prob 0.001` | Reduce false positives |
| Comprehensive | `--max-genes 10, --prior-prob 0.1` | Capture more genes |

## Tissue Selection Guide

| Trait | Relevant Tissues |
|-------|------------------|
| BMI/Obesity | Adipose_Subcutaneous, Adipose_Visceral, Hypothalamus |
| Cholesterol | Liver, Adipose_Subcutaneous |
| Blood Pressure | Heart, Artery, Kidney |
| Diabetes | Pancreas, Liver, Muscle_Skeletal |
| Alzheimer's | Brain_Cortex, Brain_Hippocampus |
| Height | Muscle_Skeletal, Bone |

## Troubleshooting

### Common Errors

| Error | Cause | Solution |
|-------|-------|----------|
| "No overlapping SNPs" | Chromosome mismatch | Check chr encoding (1 vs chr1) |
| "Database connection failed" | File permissions | Check file access/corruption |
| "Memory allocation failed" | Large dataset | Use chromosome-specific analysis |

### Quality Checks

```python
# Check results quality
results = pd.read_csv('results.tsv', sep='\t')

# Warning signs
if results['pip'].mean() > 0.1:
    print("High mean PIP - check priors")
    
if sum(results['in_cred_set']) > 10:
    print("Large credible set - consider stricter parameters")
```

## Performance Tips

1. **Use chromosome-specific analysis** for large datasets
2. **Filter by tissue** to reduce computation
3. **Process chromosomes in parallel**
4. **Use appropriate `--max-genes`** setting
5. **Apply quality filters** during munging

## Output Interpretation

### Key Metrics

- **PIP (Posterior Inclusion Probability)**: 0-1, higher = more likely causal
- **TWAS Z-score**: Effect size / standard error
- **Credible Set**: Genes accounting for 90% (default) of probability mass

### Significance Thresholds

- **High confidence**: PIP > 0.5
- **Moderate confidence**: PIP > 0.1
- **Credible set member**: in_cred_set = 1

## Example Results Analysis

```python
import pandas as pd

# Load and analyze results
results = pd.read_csv('results.tsv', sep='\t')

# Summary statistics
print(f"Total genes: {len(results)}")
print(f"Credible set size: {sum(results['in_cred_set'])}")
print(f"High-confidence genes (PIP>0.5): {sum(results['pip'] > 0.5)}")

# Top genes
top_genes = results.nlargest(5, 'pip')
for _, gene in top_genes.iterrows():
    print(f"{gene['mol_name']}: PIP={gene['pip']:.3f}, Z={gene['twas_z']:.2f}")
```

## Resources

- **GitHub**: https://github.com/bogdanlab/focus
- **Paper**: Mancuso et al. Nature Genetics 2019
- **Wiki**: https://github.com/bogdanlab/focus/wiki
- **Issues**: https://github.com/bogdanlab/focus/issues

## Version Info

Current version: 0.7

Check version: `focus --help` or `import pyfocus; print(pyfocus.__version__)`