"""Conversion explicite des champs CSQ en annotations du lecteur Tandem."""

import math
from urllib.parse import unquote


def number(text):
    try:
        n = float(text)
        return n if math.isfinite(n) else None
    except (ValueError, TypeError):
        return None


def annotation(identity, csq, versions, specs, release):
    row = dict(identity, assembly="GRCh38", source="vep-rs", version=f"1.1.0 / Ensembl {release}")
    for source, target in [
        ("SYMBOL", "gene"),
        ("Feature", "transcript"),
        ("Consequence", "consequence"),
        ("HGVSc", "hgvsc"),
        ("HGVSp", "hgvsp"),
        ("ClinVar", "clinvar_id"),
        ("ClinVar_CLNSIG", "clinvar_significance"),
        ("ClinVar_CLNREVSTAT", "clinvar_review_status"),
    ]:
        if csq.get(source):
            row[target] = unquote(csq[source])
    if csq.get("MANE_SELECT"):
        row["mane"] = "MANE Select"
    elif csq.get("MANE_PLUS_CLINICAL"):
        row["mane"] = "MANE Plus Clinical"
    for src, dst, label in [
        ("REVEL", "revel", "REVEL"),
        ("am_pathogenicity", "alphamissense", "AlphaMissense"),
        ("BayesDel_noAF_score", "bayesdel", "dbNSFP"),
        ("PhyloP", "phylop", "PhyloP"),
    ]:
        value = number(csq.get(src))
        if value is not None:
            row[dst] = value
            row[dst + "_source"] = versions.get(label, label)
    if "bayesdel" in row:
        row["bayesdel_source"] = f"dbNSFP {versions.get('dbNSFP', '')} / BayesDel no-AF"
    delta = [number(csq.get("SpliceAI_pred_DS_" + k)) for k in ("AG", "AL", "DG", "DL")]
    if all(v is not None and 0 <= v <= 1 for v in delta):
        row.update(spliceai=max(delta), spliceai_source=versions.get("SpliceAI", "SpliceAI"))
    group = csq.get("gnomAD_grpmax")
    ac, an = csq.get("gnomAD_AC_grpmax", ""), csq.get("gnomAD_AN_grpmax", "")
    if group and ac.isdecimal() and an.isdecimal() and 0 <= int(ac) <= int(an) and int(an):
        row.update(
            population_source=versions["gnomAD"],
            population_group=group,
            population_ac=int(ac),
            population_an=int(an),
            population_pass=csq.get("gnomAD_FILTER") == "PASS",
        )
    faf = number(csq.get("gnomAD_fafmax_faf95_max"))
    fg = csq.get("gnomAD_fafmax_faf95_max_gen_anc", "")
    fan = csq.get("gnomAD_AN_" + fg, "")
    if faf is not None and 0 <= faf <= 1 and fg and fan.isdecimal() and int(fan) > 0:
        row.update(popmax_faf=faf, popmax_group=fg, popmax_an=int(fan))
    row["vep"] = {k: v for k, v in csq.items() if v}
    row["clingen_specifications"] = specs.get(row.get("gene"), [])
    return row
