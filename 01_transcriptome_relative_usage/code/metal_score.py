"""Expression-weighted metal scores. Python 3.9+, standard library only."""

import argparse
import csv
import math
from pathlib import Path


def read_coefficients(path, metals):
    coefficients = {}
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if not {"gene_symbol", *metals}.issubset(reader.fieldnames or []):
            raise ValueError("Coefficient CSV requires gene_symbol and the selected metal columns")
        for row in reader:
            gene = row["gene_symbol"].strip()
            if not gene:
                raise ValueError("Empty gene_symbol in coefficient table")
            values = [float(row[metal]) for metal in metals]
            if any(not math.isfinite(v) or v < 0 for v in values):
                raise ValueError(f"Invalid coefficient for {gene}")
            previous = coefficients.setdefault(gene, [0.0] * len(metals))
            coefficients[gene] = [max(a, b) for a, b in zip(previous, values)]
    if not coefficients:
        raise ValueError("Coefficient table is empty")
    return coefficients


def score(expression_file, coefficient_file, metals, reference, scale="tpm"):
    """Input: wide CSV gene_symbol,sample_1,sample_2,...; duplicate genes use max."""
    if not metals or len(set(metals)) != len(metals):
        raise ValueError("Select at least one metal, without duplicates")
    if scale not in {"tpm", "log2-tpm1"}:
        raise ValueError("scale must be tpm or log2-tpm1")
    coefficients = read_coefficients(coefficient_file, metals)
    expression = {}
    with Path(expression_file).open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle)
        header = next(reader, [])
        if len(header) < 2 or header[0] != "gene_symbol":
            raise ValueError("Expression CSV must start with gene_symbol and sample columns")
        samples = header[1:]
        if any(not s.strip() for s in samples) or len(set(samples)) != len(samples):
            raise ValueError("Sample identifiers must be nonempty and unique")
        if reference not in samples:
            raise ValueError(f"Reference sample is absent: {reference}")
        for line_number, row in enumerate(reader, 2):
            if len(row) != len(header) or not row[0].strip():
                raise ValueError(f"Invalid expression row {line_number}")
            values = [float(v) for v in row[1:]]
            if any(not math.isfinite(v) or v < 0 for v in values):
                raise ValueError(f"Expression must be finite and nonnegative: row {line_number}")
            if scale == "log2-tpm1":
                values = [math.expm1(v * math.log(2)) for v in values]
                if any(not math.isfinite(v) for v in values):
                    raise ValueError(f"Expression conversion overflow: row {line_number}")
            gene = row[0].strip()
            if gene in coefficients:
                previous = expression.setdefault(gene, [0.0] * len(samples))
                expression[gene] = [max(a, b) for a, b in zip(previous, values)]
    if not expression:
        raise ValueError("No matching gene symbols; normalize identifiers before scoring")
    totals = [[math.fsum(v[j] * coefficients[g][k] for g, v in expression.items())
               for k in range(len(metals))] for j in range(len(samples))]
    baseline = totals[samples.index(reference)]
    if any(v <= 0 or not math.isfinite(v) for v in baseline):
        raise ValueError("Reference scores must be positive and finite for all selected metals")
    rows = []
    for j, sample in enumerate(samples):
        for k, metal in enumerate(metals):
            value = totals[j][k]
            if not math.isfinite(value):
                raise ValueError("Score overflow")
            rows.append(dict(sample_id=sample, metal=metal, weighted_TPM_score=value,
                             relative_to_reference_same_metal=value / baseline[k],
                             reference_sample=reference, matched_coefficient_genes=len(expression),
                             matched_positive_coefficient_genes=sum(coefficients[g][k] > 0 for g in expression)))
    return rows


def main():
    project = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--expression", type=Path, default=project / "examples/expression_tpm.csv")
    parser.add_argument("--coefficients", type=Path, default=project / "coefficients/gene_metal_coefficients_deduplicated.csv")
    parser.add_argument("--metals", nargs="+", default=["Fe", "Cu", "Zn", "Mg"])
    parser.add_argument("--reference", default="ACH-000681")
    parser.add_argument("--scale", choices=["tpm", "log2-tpm1"], default="tpm")
    parser.add_argument("--out", type=Path, default=project.parent / "generated/metal_scores.csv")
    args = parser.parse_args()
    try:
        rows = score(args.expression, args.coefficients, args.metals, args.reference, args.scale)
    except (OSError, ValueError, OverflowError) as error:
        parser.error(str(error))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Saved {len(rows)} scores to {args.out}")


if __name__ == "__main__":
    main()
