# PyFOCUS Documentation Index

This directory contains comprehensive documentation for the PyFOCUS (Fine-mapping Of CaUsal gene Sets) package.

## Documentation Files

### 1. [API_DOCUMENTATION.md](API_DOCUMENTATION.md)
Complete API reference for all public functions, classes, and components in PyFOCUS. Includes:
- Detailed function signatures and parameters
- Usage examples for each component
- Command-line interface documentation
- Complete workflow examples

### 2. [QUICK_REFERENCE.md](QUICK_REFERENCE.md)
Concise quick-start guide for common PyFOCUS operations. Includes:
- Installation instructions
- Basic command-line usage
- Python API quick start
- Key functions and classes reference
- Common parameters and file formats

### 3. [README.md](README.md)
Original project README with:
- Project overview and citation
- Basic installation and usage
- Links to external resources

## Module Structure

```
pyfocus/
├── __init__.py          # Package initialization
├── finemap.py           # Core fine-mapping functions
├── io.py                # Input/output utilities
├── util.py              # General utilities
├── viz.py               # Visualization functions
├── data/
│   ├── __init__.py
│   ├── alleles.py       # Allele handling functions
│   ├── exprref.py       # Expression reference class
│   ├── gwas.py          # GWAS data classes
│   └── ldref.py         # LD reference panel classes
└── models/
    ├── __init__.py
    ├── convert.py       # Import/export functions
    ├── db.py            # Database models
    └── train.py         # Model training functions
```

## Key Features

- **Fine-mapping**: Probabilistic fine-mapping of TWAS signals
- **Model Training**: Train expression prediction models (GBLUP, LASSO, Elastic Net)
- **Data Import/Export**: Support for FUSION and PrediXcan formats
- **Visualization**: Generate plots of fine-mapping results
- **Database Storage**: SQLite-based storage for expression weights

## Getting Started

1. Install PyFOCUS: `pip install pyfocus --user`
2. Check installation: `focus --help`
3. See [QUICK_REFERENCE.md](QUICK_REFERENCE.md) for basic usage
4. See [API_DOCUMENTATION.md](API_DOCUMENTATION.md) for detailed reference

## Support

For questions or issues:
- Contact: nicholas.mancuso@med.usc.edu
- GitHub: https://github.com/bogdanlab/focus
- Wiki: https://github.com/bogdanlab/focus/wiki