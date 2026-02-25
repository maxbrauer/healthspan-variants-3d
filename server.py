#!/usr/bin/env python3
"""
Healthspan Variants Dashboard Server
=====================================
Flask server that serves the interactive dashboard and provides
API endpoints for variant analysis.

Usage:
    python server.py
    # Open http://localhost:5050 in your browser
"""

import json
import os
import tempfile
from pathlib import Path

from flask import Flask, jsonify, request, send_from_directory, send_file
from flask_cors import CORS
from werkzeug.utils import secure_filename

from analyze_variants import (
    load_database,
    parse_vcf,
    parse_csv,
    generate_demo_data,
    analyze,
    DB_PATH,
)
from dataclasses import asdict

app = Flask(__name__, static_folder="static")
CORS(app)

UPLOAD_FOLDER = tempfile.mkdtemp()
app.config["UPLOAD_FOLDER"] = UPLOAD_FOLDER
app.config["MAX_CONTENT_LENGTH"] = 50 * 1024 * 1024  # 50 MB max

# Load database once at startup
db = load_database()


@app.route("/")
def index():
    return send_file("index.html")


@app.route("/static/<path:filename>")
def static_files(filename):
    return send_from_directory("static", filename)


@app.route("/api/database", methods=["GET"])
def get_database():
    """Return the full variant database for the dashboard."""
    return jsonify(db)


@app.route("/api/database/summary", methods=["GET"])
def get_database_summary():
    """Return a summary of the database."""
    pathway_counts = {}
    for v in db["variants"]:
        pw = v["pathway"]
        pathway_counts[pw] = pathway_counts.get(pw, 0) + 1

    effects = {"positive": 0, "negative": 0, "mixed": 0}
    for v in db["variants"]:
        effects[v["effect_on_healthspan"]] = effects.get(v["effect_on_healthspan"], 0) + 1

    evidence = {"A": 0, "B": 0, "C": 0}
    for v in db["variants"]:
        evidence[v["evidence_level"]] = evidence.get(v["evidence_level"], 0) + 1

    genes = list({v["gene"] for v in db["variants"]})
    genes.sort()

    return jsonify({
        "total_variants": len(db["variants"]),
        "total_pathways": len(db["pathways"]),
        "total_genes": len(genes),
        "genes": genes,
        "pathway_counts": pathway_counts,
        "effect_distribution": effects,
        "evidence_distribution": evidence,
        "pathways": db["pathways"],
    })


@app.route("/api/variants", methods=["GET"])
def get_variants():
    """Return variants with optional filtering."""
    pathway = request.args.get("pathway")
    effect = request.args.get("effect")
    gene = request.args.get("gene")
    evidence = request.args.get("evidence")
    search = request.args.get("search", "").lower()

    variants = db["variants"]

    if pathway:
        variants = [v for v in variants if v["pathway"] == pathway]
    if effect:
        variants = [v for v in variants if v["effect_on_healthspan"] == effect]
    if gene:
        variants = [v for v in variants if v["gene"].lower() == gene.lower()]
    if evidence:
        variants = [v for v in variants if v["evidence_level"] == evidence]
    if search:
        variants = [
            v for v in variants
            if search in v["rsid"].lower()
            or search in v["gene"].lower()
            or search in v["description"].lower()
            or search in v.get("actionability", "").lower()
        ]

    return jsonify({"variants": variants, "count": len(variants)})


@app.route("/api/variant/<rsid>", methods=["GET"])
def get_variant(rsid):
    """Return detailed info for a single variant."""
    for v in db["variants"]:
        if v["rsid"] == rsid:
            pathway_info = db["pathways"].get(v["pathway"], {})
            v_copy = dict(v)
            v_copy["pathway_info"] = pathway_info
            return jsonify(v_copy)
    return jsonify({"error": "Variant not found"}), 404


@app.route("/api/analyze/demo", methods=["POST"])
def analyze_demo():
    """Run analysis with demo data."""
    demo_variants = generate_demo_data()
    report = analyze(demo_variants, db)
    return jsonify(asdict(report))


@app.route("/api/analyze/upload", methods=["POST"])
def analyze_upload():
    """Analyze an uploaded VCF or CSV file."""
    if "file" not in request.files:
        return jsonify({"error": "No file uploaded"}), 400

    file = request.files["file"]
    if not file.filename:
        return jsonify({"error": "Empty filename"}), 400

    filename = secure_filename(file.filename)
    filepath = os.path.join(app.config["UPLOAD_FOLDER"], filename)
    file.save(filepath)

    try:
        if filename.endswith(".vcf"):
            user_variants = parse_vcf(filepath)
        elif filename.endswith(".csv"):
            user_variants = parse_csv(filepath)
        else:
            return jsonify({"error": "Unsupported format. Use .vcf or .csv"}), 400

        report = analyze(user_variants, db)
        return jsonify(asdict(report))
    except Exception as e:
        return jsonify({"error": str(e)}), 500
    finally:
        # Clean up uploaded file
        if os.path.exists(filepath):
            os.remove(filepath)


@app.route("/api/analyze/manual", methods=["POST"])
def analyze_manual():
    """Analyze manually entered genotypes."""
    data = request.get_json()
    if not data or "genotypes" not in data:
        return jsonify({"error": "Provide JSON with 'genotypes' dict {rsid: genotype}"}), 400

    from analyze_variants import VariantCall
    user_variants = {}
    for rsid, genotype in data["genotypes"].items():
        user_variants[rsid] = VariantCall(
            rsid=rsid,
            genotype=genotype.replace("/", "").replace("|", ""),
        )

    report = analyze(user_variants, db)
    return jsonify(asdict(report))


@app.route("/api/pathways", methods=["GET"])
def get_pathways():
    """Return all pathway definitions."""
    return jsonify(db["pathways"])


if __name__ == "__main__":
    print("=" * 55)
    print("  Healthspan Variants Dashboard")
    print("  Open http://localhost:5050 in your browser")
    print("=" * 55)
    app.run(host="0.0.0.0", port=5050, debug=True)
