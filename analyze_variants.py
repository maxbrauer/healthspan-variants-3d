#!/usr/bin/env python3
"""
Healthspan Variant Analyzer
============================
Analyzes user genetic data (VCF or CSV) against a curated database
of healthspan-associated variants. Computes polygenic healthspan scores,
identifies actionable findings, and generates reports.

Usage:
    python analyze_variants.py --input sample.vcf --format vcf
    python analyze_variants.py --input sample.csv --format csv
    python analyze_variants.py --demo  # Run with demo data
"""

import json
import csv
import argparse
import sys
import os
from pathlib import Path
from collections import defaultdict
from dataclasses import dataclass, field, asdict
from typing import Optional


DB_PATH = Path(__file__).parent / "data" / "healthspan_variants_db.json"


@dataclass
class VariantCall:
    rsid: str
    genotype: str  # e.g. "AG", "CC", "TT"
    chromosome: str = ""
    position: int = 0

@dataclass
class AnalysisResult:
    rsid: str
    gene: str
    genotype: str
    dosage: int  # 0, 1, or 2 copies of risk/effect allele
    effect_allele: str
    effect_on_healthspan: str
    effect_size: float
    weighted_score: float
    pathway: str
    description: str
    actionability: str
    clinical_significance: str
    evidence_level: str
    associated_conditions: list = field(default_factory=list)

@dataclass
class PathwayScore:
    pathway_id: str
    pathway_name: str
    score: float
    variant_count: int
    color: str
    variants: list = field(default_factory=list)

@dataclass
class HealthspanReport:
    total_score: float
    score_interpretation: str
    variants_analyzed: int
    variants_found: int
    variants_missing: int
    pathway_scores: list = field(default_factory=list)
    results: list = field(default_factory=list)
    top_protective: list = field(default_factory=list)
    top_risk: list = field(default_factory=list)
    actionable_findings: list = field(default_factory=list)


def load_database(db_path: Path = DB_PATH) -> dict:
    with open(db_path, "r", encoding="utf-8") as f:
        return json.load(f)


def parse_vcf(filepath: str) -> dict[str, VariantCall]:
    """Parse a VCF file and extract genotypes for known rsIDs."""
    variants = {}
    with open(filepath, "r") as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.strip().split("\t")
            if len(fields) < 10:
                continue
            chrom = fields[0].replace("chr", "")
            pos = int(fields[1])
            rsid = fields[2]
            ref = fields[3]
            alt = fields[4].split(",")[0]
            # Parse genotype from sample column
            fmt = fields[8].split(":")
            sample = fields[9].split(":")
            gt_idx = fmt.index("GT") if "GT" in fmt else 0
            gt = sample[gt_idx]
            # Convert GT to allele string
            alleles = [ref] + fields[4].split(",")
            separator = "/" if "/" in gt else "|"
            indices = gt.split(separator)
            try:
                geno = "".join(alleles[int(i)] for i in indices if i != ".")
            except (ValueError, IndexError):
                continue
            variants[rsid] = VariantCall(
                rsid=rsid, genotype=geno, chromosome=chrom, position=pos
            )
    return variants


def parse_csv(filepath: str) -> dict[str, VariantCall]:
    """Parse a CSV file with columns: rsid, genotype (and optionally chromosome, position)."""
    variants = {}
    with open(filepath, "r") as f:
        reader = csv.DictReader(f)
        # Normalize headers
        for row in reader:
            row_lower = {k.lower().strip(): v.strip() for k, v in row.items()}
            rsid = row_lower.get("rsid", row_lower.get("snp", row_lower.get("variant", "")))
            genotype = row_lower.get("genotype", row_lower.get("geno", row_lower.get("call", "")))
            chrom = row_lower.get("chromosome", row_lower.get("chr", row_lower.get("chrom", "")))
            pos = row_lower.get("position", row_lower.get("pos", "0"))
            if rsid and genotype:
                variants[rsid] = VariantCall(
                    rsid=rsid,
                    genotype=genotype.replace("/", "").replace("|", ""),
                    chromosome=str(chrom).replace("chr", ""),
                    position=int(pos) if pos.isdigit() else 0,
                )
    return variants


def generate_demo_data() -> dict[str, VariantCall]:
    """Generate realistic demo genotype data for testing."""
    import random
    random.seed(42)

    db = load_database()
    variants = {}
    for var in db["variants"]:
        ref = var["ref"]
        alt = var["alt"]
        # Simulate genotypes with realistic frequencies
        freq = var.get("frequency_global", 0.3)
        r = random.random()
        if r < (1 - freq) ** 2:
            geno = ref + ref
        elif r < (1 - freq) ** 2 + 2 * freq * (1 - freq):
            geno = ref + alt
        else:
            geno = alt + alt
        variants[var["rsid"]] = VariantCall(
            rsid=var["rsid"],
            genotype=geno,
            chromosome=var["chromosome"],
            position=var["position"],
        )
    return variants


def calculate_dosage(genotype: str, effect_allele: str) -> int:
    """Count copies of the effect allele in the genotype."""
    return sum(1 for a in genotype if a == effect_allele)


def analyze(user_variants: dict[str, VariantCall], db: dict) -> HealthspanReport:
    """Run the full healthspan variant analysis."""
    results = []
    pathway_data = defaultdict(lambda: {"score": 0.0, "count": 0, "variants": []})
    total_score = 0.0
    found = 0
    missing = 0

    for db_var in db["variants"]:
        rsid = db_var["rsid"]
        if rsid not in user_variants:
            missing += 1
            continue

        found += 1
        user_var = user_variants[rsid]
        genotype = user_var.genotype

        # Determine effect allele: for positive effects it's the alt allele,
        # for negative effects it's the risk allele
        if db_var["effect_on_healthspan"] == "positive":
            effect_allele = db_var["alt"]
        else:
            effect_allele = db_var.get("risk_allele", db_var["alt"])

        dosage = calculate_dosage(genotype, effect_allele)
        weighted = db_var["effect_size"] * dosage

        result = AnalysisResult(
            rsid=rsid,
            gene=db_var["gene"],
            genotype=genotype,
            dosage=dosage,
            effect_allele=effect_allele,
            effect_on_healthspan=db_var["effect_on_healthspan"],
            effect_size=db_var["effect_size"],
            weighted_score=weighted,
            pathway=db_var["pathway"],
            description=db_var["description"],
            actionability=db_var["actionability"],
            clinical_significance=db_var["clinical_significance"],
            evidence_level=db_var["evidence_level"],
            associated_conditions=db_var.get("associated_conditions", []),
        )
        results.append(result)
        total_score += weighted

        pw = db_var["pathway"]
        pathway_data[pw]["score"] += weighted
        pathway_data[pw]["count"] += 1
        pathway_data[pw]["variants"].append(rsid)

    # Build pathway scores
    pathway_scores = []
    for pw_id, pw_data in pathway_data.items():
        pw_info = db["pathways"].get(pw_id, {})
        pathway_scores.append(PathwayScore(
            pathway_id=pw_id,
            pathway_name=pw_info.get("name", pw_id),
            score=round(pw_data["score"], 3),
            variant_count=pw_data["count"],
            color=pw_info.get("color", "#999"),
            variants=pw_data["variants"],
        ))
    pathway_scores.sort(key=lambda x: x.score)

    # Interpret score
    scoring = db["scoring"]["interpretation"]
    if total_score > 1.5:
        interpretation = scoring["high_positive"]
    elif total_score > 0.5:
        interpretation = scoring["moderate_positive"]
    elif total_score > -0.5:
        interpretation = scoring["neutral"]
    elif total_score > -1.5:
        interpretation = scoring["moderate_negative"]
    else:
        interpretation = scoring["high_negative"]

    # Sort results
    results.sort(key=lambda x: abs(x.weighted_score), reverse=True)

    # Top protective and risk
    top_protective = [r for r in results if r.weighted_score > 0][:5]
    top_risk = [r for r in results if r.weighted_score < 0][:5]

    # Actionable findings (dosage > 0 and has actionability)
    actionable = [r for r in results if r.dosage > 0 and r.actionability]
    actionable.sort(key=lambda x: abs(x.weighted_score), reverse=True)

    return HealthspanReport(
        total_score=round(total_score, 3),
        score_interpretation=interpretation,
        variants_analyzed=len(db["variants"]),
        variants_found=found,
        variants_missing=missing,
        pathway_scores=[asdict(ps) for ps in pathway_scores],
        results=[asdict(r) for r in results],
        top_protective=[asdict(r) for r in top_protective],
        top_risk=[asdict(r) for r in top_risk],
        actionable_findings=[asdict(r) for r in actionable],
    )


def print_report(report: HealthspanReport):
    """Print a formatted text report to the console."""
    print("\n" + "=" * 70)
    print("       HEALTHSPAN VARIANT ANALYSIS REPORT")
    print("=" * 70)

    print(f"\n  Variants in database: {report.variants_analyzed}")
    print(f"  Variants found:      {report.variants_found}")
    print(f"  Variants missing:    {report.variants_missing}")
    print(f"\n  HEALTHSPAN POLYGENIC SCORE: {report.total_score:+.3f}")
    print(f"  Interpretation: {report.score_interpretation}")

    print("\n" + "-" * 70)
    print("  PATHWAY BREAKDOWN")
    print("-" * 70)
    for ps in report.pathway_scores:
        bar_len = int(abs(ps["score"]) * 20)
        direction = "+" if ps["score"] >= 0 else "-"
        bar = direction * max(bar_len, 1)
        print(f"  {ps['pathway_name']:42s} {ps['score']:+.3f}  [{bar}]  ({ps['variant_count']} variants)")

    if report.top_protective:
        print("\n" + "-" * 70)
        print("  TOP PROTECTIVE VARIANTS")
        print("-" * 70)
        for r in report.top_protective:
            print(f"  {r['gene']:12s} ({r['rsid']:12s}) | Geno: {r['genotype']} | Score: {r['weighted_score']:+.3f} | {r['evidence_level']}")
            print(f"    {r['description'][:100]}...")

    if report.top_risk:
        print("\n" + "-" * 70)
        print("  TOP RISK VARIANTS")
        print("-" * 70)
        for r in report.top_risk:
            print(f"  {r['gene']:12s} ({r['rsid']:12s}) | Geno: {r['genotype']} | Score: {r['weighted_score']:+.3f} | {r['evidence_level']}")
            print(f"    {r['description'][:100]}...")

    if report.actionable_findings:
        print("\n" + "-" * 70)
        print("  ACTIONABLE FINDINGS")
        print("-" * 70)
        for r in report.actionable_findings[:10]:
            print(f"\n  [{r['gene']}] {r['rsid']} — Genotype: {r['genotype']}")
            print(f"    Action: {r['actionability']}")

    print("\n" + "=" * 70)
    print("  Note: This analysis is for research/educational purposes only.")
    print("  Consult a genetic counselor for clinical interpretation.")
    print("=" * 70 + "\n")


def export_json(report: HealthspanReport, output_path: str):
    """Export the full analysis report as JSON."""
    with open(output_path, "w", encoding="utf-8") as f:
        json.dump(asdict(report), f, indent=2, ensure_ascii=False)
    print(f"Report exported to {output_path}")


def main():
    parser = argparse.ArgumentParser(
        description="Healthspan Variant Analyzer — Analyze genetic variants associated with healthspan"
    )
    parser.add_argument("--input", "-i", help="Input file (VCF or CSV)")
    parser.add_argument("--format", "-f", choices=["vcf", "csv"], help="Input file format")
    parser.add_argument("--demo", action="store_true", help="Run analysis with demo data")
    parser.add_argument("--output", "-o", help="Output JSON report path")
    parser.add_argument("--db", help="Custom database path", default=str(DB_PATH))

    args = parser.parse_args()

    if not args.demo and not args.input:
        parser.print_help()
        print("\nError: Provide --input FILE or --demo")
        sys.exit(1)

    # Load database
    db = load_database(Path(args.db))
    print(f"Loaded {len(db['variants'])} healthspan variants from database")

    # Parse input
    if args.demo:
        print("Running with DEMO data (simulated genotypes)...")
        user_variants = generate_demo_data()
    elif args.format == "vcf" or (args.input and args.input.endswith(".vcf")):
        user_variants = parse_vcf(args.input)
    elif args.format == "csv" or (args.input and args.input.endswith(".csv")):
        user_variants = parse_csv(args.input)
    else:
        print("Error: Cannot determine file format. Use --format vcf|csv")
        sys.exit(1)

    print(f"Loaded {len(user_variants)} variants from input")

    # Analyze
    report = analyze(user_variants, db)

    # Print report
    print_report(report)

    # Export JSON if requested
    output_path = args.output or os.path.join(
        os.path.dirname(__file__), "data", "analysis_report.json"
    )
    export_json(report, output_path)

    return report


if __name__ == "__main__":
    main()
