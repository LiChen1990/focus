# FOCUS Comprehensive Documentation

This repository contains complete documentation for the FOCUS (Fine-mapping Of CaUsal gene Sets) package, covering all public APIs, functions, and components with detailed examples and usage instructions.

## Documentation Overview

FOCUS is a Python package for fine-mapping transcriptome-wide association study (TWAS) statistics at genomic risk regions. The software takes GWAS summary data along with eQTL weights and outputs credible sets of genes to explain observed genomic risk.

## Documentation Files

### 📚 [API Documentation](API_Documentation.md)
**Complete reference for all public APIs, functions, and components**

- **Core API**: Main fine-mapping functions and parameters
- **Data Classes**: GWAS, LDRefPanel, ExprRef classes with methods
- **Model Classes**: Database models and training functions  
- **Utility Functions**: Helper functions for data processing
- **Visualization**: Plotting and visualization capabilities
- **Examples**: Comprehensive code examples and workflows

**Key Sections:**
- Installation and setup
- Main `fine_map()` function with all parameters
- Data loading and preprocessing classes
- Database models for weight storage
- Plotting and visualization functions
- Complete workflow examples

### 🖥️ [CLI Reference](CLI_Reference.md)
**Detailed command-line interface documentation**

- **Commands**: `focus finemap`, `focus munge`, `focus import`
- **Options**: All command-line flags and parameters
- **File Formats**: Input and output format specifications
- **Examples**: Real-world usage examples
- **Troubleshooting**: Common issues and solutions

**Key Sections:**
- Complete syntax for all commands
- Parameter descriptions with examples
- Input/output file format specifications
- Performance optimization tips
- Error codes and debugging

### 📖 [Tutorial & Examples](Tutorial_Examples.md)
**Step-by-step tutorials and comprehensive examples**

- **Getting Started**: Installation and basic setup
- **Data Preparation**: GWAS munging and LD reference setup
- **Fine-mapping Analysis**: Single and multi-chromosome analysis
- **Advanced Usage**: Custom parameters and programmatic usage
- **Use Cases**: Real-world analysis scenarios
- **Best Practices**: Guidelines for optimal results

**Key Sections:**
- Complete workflow walkthroughs
- Multi-tissue and cross-ancestry analysis
- Batch processing examples
- Parameter tuning guidelines
- Result interpretation and validation

### ⚡ [Quick Reference](Quick_Reference.md)
**Concise reference for common commands and functions**

- **Command Cheat Sheet**: Most common command patterns
- **API Quick Reference**: Key functions and classes
- **Parameter Guidelines**: Settings by trait type
- **Troubleshooting**: Common errors and solutions
- **Performance Tips**: Optimization strategies

**Key Sections:**
- Essential commands and options
- Function reference table
- Parameter recommendations by trait
- Common workflow patterns
- Quality control checks

## Getting Started

### Installation

```bash
# Install from PyPI
pip install pyfocus --user

# Or from source
git clone https://github.com/bogdanlab/focus.git
cd focus
python setup.py install

# Verify installation
focus --help
```

### Quick Start

```bash
# 1. Clean GWAS summary statistics
focus munge raw_gwas.txt --out cleaned_gwas

# 2. Import molecular weights (if needed)
focus import fusion /path/to/fusion/weights --tissue liver --out weights.db

# 3. Perform fine-mapping
focus finemap cleaned_gwas.sumstats.gz 1000G_EUR weights.db \
    --chr 1 --tissue liver --out results --plot
```

## Key Features

### 🧬 **Fine-mapping Capabilities**
- Transcriptome-wide association study (TWAS) analysis
- Bayesian fine-mapping to identify causal genes
- Credible set construction with configurable coverage
- Multi-gene causal configuration modeling

### 📊 **Data Integration**
- GWAS summary statistics processing
- LD reference panel integration
- Molecular QTL weight databases
- Support for FUSION and PrediXcan formats

### 🔬 **Statistical Methods**
- Bayesian inference for gene causality
- Correlation structure estimation
- Pleiotropy adjustment options
- Multiple testing considerations

### 📈 **Visualization**
- TWAS z-score scatter plots
- Local correlation heatmaps
- Posterior inclusion probability visualization
- Publication-ready figures

## Documentation Structure

```
FOCUS Documentation/
├── API_Documentation.md      # Complete API reference
├── CLI_Reference.md         # Command-line interface guide
├── Tutorial_Examples.md     # Step-by-step tutorials
├── Quick_Reference.md       # Concise cheat sheet
└── README_Documentation.md  # This overview file
```

## Usage Scenarios

### 🏥 **Medical Genetics**
- Disease gene identification
- Drug target prioritization
- Therapeutic pathway analysis
- Precision medicine applications

### 🧪 **Research Applications**
- Complex trait analysis
- Multi-tissue comparison
- Cross-ancestry studies
- Method development

### 📚 **Educational Use**
- Learning TWAS methodology
- Understanding fine-mapping
- Bioinformatics training
- Statistical genetics education

## Key Functions Overview

| Function | Purpose | Documentation |
|----------|---------|---------------|
| `pyfocus.fine_map()` | Main fine-mapping analysis | [API Docs](API_Documentation.md#main-fine-mapping-function) |
| `pyfocus.GWAS.parse_gwas()` | Load GWAS data | [API Docs](API_Documentation.md#gwas-class) |
| `pyfocus.focus_plot()` | Create visualizations | [API Docs](API_Documentation.md#visualization) |
| `focus finemap` | CLI fine-mapping | [CLI Reference](CLI_Reference.md#focus-finemap) |
| `focus munge` | Clean GWAS data | [CLI Reference](CLI_Reference.md#focus-munge) |

## Common Workflows

### Standard Analysis Pipeline
1. **Data Preparation** → [Tutorial](Tutorial_Examples.md#data-preparation)
2. **Weight Import** → [CLI Reference](CLI_Reference.md#focus-import)  
3. **Fine-mapping** → [API Docs](API_Documentation.md#core-api)
4. **Result Interpretation** → [Tutorial](Tutorial_Examples.md#interpretation-of-results)

### Advanced Usage Patterns
- **Multi-tissue Analysis** → [Tutorial](Tutorial_Examples.md#multi-tissue-analysis)
- **Batch Processing** → [Tutorial](Tutorial_Examples.md#batch-processing-multiple-chromosomes)
- **Custom Parameters** → [API Docs](API_Documentation.md#supporting-functions)
- **Programmatic Usage** → [Tutorial](Tutorial_Examples.md#programmatic-usage)

## Parameter Guidance

### By Trait Type
| Trait Characteristic | Recommended Settings | Example Traits |
|---------------------|---------------------|----------------|
| **Highly Polygenic** | `prior_prob=0.05-0.1, max_genes=5-10` | Height, BMI |
| **Moderately Polygenic** | `prior_prob=0.01-0.05, max_genes=3-5` | Cholesterol |
| **Oligogenic** | `prior_prob=0.001-0.01, max_genes=1-3` | Rare diseases |

### By Analysis Goal
| Goal | Parameter Settings | Use Case |
|------|-------------------|----------|
| **Discovery** | Standard defaults | Initial screening |
| **Conservative** | Lower prior_prob, higher credible_level | Publication |
| **Comprehensive** | Higher max_genes, prior_prob | Method comparison |

## Quality Control Guidelines

### Input Data Quality
- **GWAS QC**: INFO > 0.8, MAF > 0.01, genomic inflation λ < 1.1
- **LD Reference**: Population-matched, high-quality genotypes
- **Weights**: Validated prediction models, appropriate tissue selection

### Result Validation
- **PIP Distribution**: Mean PIP should be reasonable (typically < 0.1)
- **Credible Sets**: Size should be manageable (typically < 10 genes)
- **Z-scores**: Check for extreme values indicating data issues

## Troubleshooting Resources

### Common Issues
- **Data Alignment**: Chromosome encoding, genome build consistency
- **Memory Problems**: Use chromosome-specific analysis
- **No Results**: Check data overlap and quality filters

### Getting Help
- **Documentation**: Start with [Quick Reference](Quick_Reference.md)
- **Examples**: See [Tutorial](Tutorial_Examples.md) for workflows
- **Issues**: GitHub repository for bug reports
- **Community**: Discussion forums and user groups

## Citation

If you use FOCUS in your research, please cite:

> Mancuso, N., Freund, M.K., Johnson, R. et al. Probabilistic fine-mapping of transcriptome-wide association studies. Nat Genet 51, 675–682 (2019). https://doi.org/10.1038/s41588-019-0367-1

## Version Information

- **Current Version**: 0.7
- **Python Compatibility**: 3.6+
- **Dependencies**: numpy, pandas, scipy, matplotlib, seaborn, sqlalchemy

## Additional Resources

- **GitHub Repository**: https://github.com/bogdanlab/focus
- **Original Paper**: https://www.nature.com/articles/s41588-019-0367-1
- **Wiki**: https://github.com/bogdanlab/focus/wiki
- **Issues & Support**: https://github.com/bogdanlab/focus/issues

---

## Document Navigation

- **🏠 Start Here**: [Quick Reference](Quick_Reference.md) for immediate use
- **📚 Complete Reference**: [API Documentation](API_Documentation.md) for all functions
- **🖥️ Command Line**: [CLI Reference](CLI_Reference.md) for terminal usage
- **📖 Learn by Example**: [Tutorial & Examples](Tutorial_Examples.md) for guided learning

This documentation is designed to be comprehensive yet accessible, providing both quick answers and detailed explanations for users at all levels of expertise with FOCUS.