"""Observations publiées du ClinGen Evidence Repository et références de prédiction."""

import csv
import json
import re
import sqlite3

# Les termes servent à repérer des ressources citées, sans interpréter une règle VCEP.
TOOLS = {
    "gnomAD": "gnomAD",
    "SpliceAI": "SpliceAI",
    "REVEL": "REVEL",
    "CADD": "CADD",
    "Grantham": "Grantham",
    "PhyloP": "PhyloP",
    "phastCons": "PhastCons",
    "MaxEntScan": "MaxEntScan",
    "AlphaMissense": "AlphaMissense",
    "BayesDel": "BayesDel",
    "VEST": "dbNSFP",
    "MutationTaster": "dbNSFP",
    "MPC": "dbNSFP",
    "ClinVar": "ClinVar",
    "PolyPhen": "dbNSFP",
    "SIFT": "dbNSFP",
}


def required_tools(criterion):
    text = json.dumps(criterion, ensure_ascii=False)
    return {term: src for term, src in TOOLS.items() if re.search(r"\b" + term, text, re.I)}


def index_evidence(source, output):
    csv.field_size_limit(32 << 20)
    db = sqlite3.connect(output)
    try:
        db.execute("CREATE TABLE evidence(id TEXT,gene TEXT,observation TEXT)")
        with source.open(encoding="utf-8-sig", newline="") as src:
            reader = csv.DictReader(src, delimiter="\t")
            keys = [
                "ClinVar Variation Id",
                "HGNC Gene Symbol",
                "Disease",
                "Mondo Id",
                "Mode of Inheritance",
                "Assertion",
                "Applied Evidence Codes (Met)",
                "Applied Evidence Codes (Not Met)",
                "Summary of interpretation",
                "PubMed Articles",
                "Expert Panel",
                "Approval Date",
                "Retracted",
                "Evidence Repo Link",
            ]
            if not set(keys) <= set(reader.fieldnames or []):
                raise ValueError("Format ClinGen Evidence Repository inconnu")
            for row in reader:
                if row[keys[0]].isdecimal():
                    db.execute(
                        "INSERT INTO evidence VALUES (?,?,?)",
                        (
                            row[keys[0]],
                            row[keys[1]],
                            json.dumps({k: row[k] for k in keys}, ensure_ascii=False),
                        ),
                    )
        db.execute("CREATE INDEX variant ON evidence(id,gene)")
        db.commit()
    finally:
        db.close()


def grantham_table(path):
    text = path.read_text("utf-8").split("H GRAR740104\n", 1)[1].split("//", 1)[0]
    table = text.split("M rows = ", 1)[1].splitlines()
    letters = table[0].split(",")[0]
    values = {}
    for i, line in enumerate(table[1:]):
        for j, value in enumerate(line.split()):
            values[letters[i] + letters[j]] = values[letters[j] + letters[i]] = int(float(value))
    if len(values) != 400:
        raise ValueError("Matrice de Grantham incomplète")
    return values
