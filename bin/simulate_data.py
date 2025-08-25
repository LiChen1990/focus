#!/usr/bin/env python3

import argparse
import gzip
import os
from dataclasses import dataclass
from typing import List, Tuple

import numpy as np
import pandas as pd


NON_AMBIGUOUS_ALLELE_PAIRS: List[Tuple[str, str]] = [
    ("A", "C"), ("A", "G"), ("C", "A"), ("C", "T"),
    ("G", "A"), ("G", "T"), ("T", "C"), ("T", "G"),
]


@dataclass
class SimulationConfig:
    num_snps: int
    num_individuals: int
    num_genes: int
    seed: int
    chrom: str
    start_bp: int
    snp_step: int


def generate_alleles(num_snps: int, rng: np.random.Generator) -> Tuple[np.ndarray, np.ndarray]:
    choices = rng.integers(0, len(NON_AMBIGUOUS_ALLELE_PAIRS), size=num_snps)
    a1 = np.array([NON_AMBIGUOUS_ALLELE_PAIRS[i][0] for i in choices], dtype=object)
    a0 = np.array([NON_AMBIGUOUS_ALLELE_PAIRS[i][1] for i in choices], dtype=object)
    return a1, a0


def simulate_genotypes(num_individuals: int, num_snps: int, rng: np.random.Generator) -> Tuple[np.ndarray, np.ndarray]:
    mafs = rng.uniform(0.05, 0.5, size=num_snps)
    geno = rng.binomial(2, mafs, size=(num_individuals, num_snps)).astype(float)
    return geno, mafs


def standardize_columns(matrix: np.ndarray) -> np.ndarray:
    mat = matrix.copy()
    mat -= np.nanmean(mat, axis=0, keepdims=True)
    std = np.nanstd(mat, axis=0, keepdims=True)
    std[std == 0] = 1.0
    mat /= std
    return mat


def simulate_trait(geno: np.ndarray, causal_snps: np.ndarray, effect_sizes: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    signal = geno[:, causal_snps].dot(effect_sizes)
    noise = rng.normal(0, 1, size=geno.shape[0])
    y = signal + noise
    y -= y.mean()
    y /= y.std() if y.std() != 0 else 1.0
    return y


def compute_zscores(geno: np.ndarray, trait: np.ndarray) -> np.ndarray:
    X = standardize_columns(geno)
    y = (trait - trait.mean()) / (trait.std() if trait.std() != 0 else 1.0)
    n = X.shape[0]
    cor = (X.T @ y) / n
    z = np.sqrt(n) * cor
    return z


def write_gwas(out_dir: str, chrom: str, snp_ids: List[str], pos: np.ndarray, a1: np.ndarray, a0: np.ndarray, z: np.ndarray, n: int) -> str:
    df = pd.DataFrame({
        "CHR": [chrom] * len(snp_ids),
        "SNP": snp_ids,
        "BP": pos.astype(int),
        "A1": a1,
        "A2": a0,
        "Z": z,
        "N": [float(n)] * len(snp_ids),
    })
    path = os.path.join(out_dir, "gwas.sumstats.gz")
    with gzip.open(path, "wt") as fh:
        df.to_csv(fh, sep="\t", index=False)
    return path


def write_ld_variant_info(out_dir: str, chrom: str, snp_ids: List[str], pos: np.ndarray, a1: np.ndarray, a0: np.ndarray) -> str:
    df = pd.DataFrame({
        "chrom": [chrom] * len(snp_ids),
        "snp": snp_ids,
        "pos": pos.astype(int),
        "a1": a1,
        "a0": a0,
        "i": np.arange(len(snp_ids), dtype=int),
    })
    path = os.path.join(out_dir, "ldref_snpinfo.tsv")
    df.to_csv(path, sep="\t", index=False)
    return path


def write_ld_blocks(out_dir: str, chrom: str, start_bp: int, stop_bp: int) -> str:
    df = pd.DataFrame({
        "chrom": [chrom],
        "start": [int(start_bp)],
        "stop": [int(stop_bp)],
    })
    path = os.path.join(out_dir, "regions.bed")
    df.to_csv(path, sep="\t", index=False)
    return path


def write_weights(out_dir: str, chrom: str, pos: np.ndarray, snp_ids: List[str], a1: np.ndarray, a0: np.ndarray, num_genes: int, rng: np.random.Generator) -> str:
    tx_starts = np.linspace(pos.min(), pos.max(), num_genes + 2, dtype=int)[1:-1]
    rows = []
    model_id = 1
    for g_idx in range(num_genes):
        tx_start = int(tx_starts[g_idx])
        tx_stop = int(tx_start + 1000)
        mask = np.abs(pos - tx_start) <= 500_000
        eligible = np.where(mask)[0]
        if len(eligible) == 0:
            eligible = np.arange(len(snp_ids))
        num_used = min(25, len(eligible))
        chosen = rng.choice(eligible, size=num_used, replace=False)
        effects = rng.normal(0, 0.1, size=num_used)
        ens_gene_id = f"ENSGSIM{g_idx:05d}"
        ens_tx_id = f"ENSTSIM{g_idx:05d}"
        mol_name = f"GENE{g_idx+1}"
        tissue = "synthetic"
        ref_name = "SYNTH"
        gene_type = "protein_coding"
        inference = "ENET"
        for j, eff in zip(chosen, effects):
            rows.append({
                "model_id": model_id,
                "ens_gene_id": ens_gene_id,
                "ens_tx_id": ens_tx_id,
                "mol_name": mol_name,
                "tissue": tissue,
                "ref_name": ref_name,
                "type": gene_type,
                "chrom": chrom,
                "tx_start": tx_start,
                "tx_stop": tx_stop,
                "inference": inference,
                "snp": snp_ids[j],
                "effect_allele": a1[j],
                "alt_allele": a0[j],
                "effect": float(eff),
            })
        model_id += 1

    df = pd.DataFrame(rows)
    path = os.path.join(out_dir, "weights.csv")
    df.to_csv(path, index=False)
    return path


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate synthetic datasets compatible with FOCUS formats.")
    parser.add_argument("--out", dest="outdir", required=True, help="Output directory for synthetic data")
    parser.add_argument("--n-snps", dest="num_snps", type=int, default=500, help="Number of SNPs")
    parser.add_argument("--n-individuals", dest="num_individuals", type=int, default=200, help="Number of individuals")
    parser.add_argument("--n-genes", dest="num_genes", type=int, default=5, help="Number of genes")
    parser.add_argument("--seed", dest="seed", type=int, default=42, help="Random seed")
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    cfg = SimulationConfig(
        num_snps=args.num_snps,
        num_individuals=args.num_individuals,
        num_genes=args.num_genes,
        seed=args.seed,
        chrom="1",
        start_bp=1_000_000,
        snp_step=100,
    )

    rng = np.random.default_rng(cfg.seed)

    positions = cfg.start_bp + np.arange(cfg.num_snps) * cfg.snp_step
    a1, a0 = generate_alleles(cfg.num_snps, rng)
    snp_ids = [f"rs{i+1}" for i in range(cfg.num_snps)]

    geno, mafs = simulate_genotypes(cfg.num_individuals, cfg.num_snps, rng)

    num_causal = max(1, cfg.num_snps // 50)
    causal_snps = rng.choice(cfg.num_snps, size=num_causal, replace=False)
    effect_sizes = rng.normal(0, 0.2, size=num_causal)
    trait = simulate_trait(geno, causal_snps, effect_sizes, rng)
    zscores = compute_zscores(geno, trait)

    gwas_path = write_gwas(args.outdir, cfg.chrom, snp_ids, positions, a1, a0, zscores, cfg.num_individuals)
    ldinfo_path = write_ld_variant_info(args.outdir, cfg.chrom, snp_ids, positions, a1, a0)
    regions_path = write_ld_blocks(args.outdir, cfg.chrom, int(positions.min()), int(positions.max()))
    weights_path = write_weights(args.outdir, cfg.chrom, positions, snp_ids, a1, a0, cfg.num_genes, rng)

    summary = {
        "gwas": gwas_path,
        "ld_variant_info": ldinfo_path,
        "regions": regions_path,
        "weights": weights_path,
        "n_snps": cfg.num_snps,
        "n_individuals": cfg.num_individuals,
        "n_genes": cfg.num_genes,
    }

    print("Synthetic data written:")
    for key, value in summary.items():
        print(f"- {key}: {value}")


if __name__ == "__main__":
    main()

