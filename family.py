"""Observations par allèle dans un VCF familial conjoint."""

import csv
import re

ROLES = {"proband", "mother", "father"}


def pedigree(path, samples):
    if not samples or len(samples) != len(set(samples)):
        raise ValueError("Échantillons VCF absents ou dupliqués")
    if path is None:
        if len(samples) != 1:
            raise ValueError("VCF familial : fournir --family famille.tsv (voir examples)")
        return {"proband": {"sample": samples[0], "affected": "unknown"}}
    people = {}
    seen = set()
    with open(path, encoding="utf-8-sig", newline="") as src:
        reader = csv.DictReader(src, delimiter="\t")
        if not {"sample", "role", "affected"} <= set(reader.fieldnames or []):
            raise ValueError("Colonnes TSV requises : sample, role, affected")
        for row in reader:
            role, name = row["role"], row["sample"]
            if role not in ROLES or role in people or name in seen or name not in samples:
                raise ValueError(f"Nom ou rôle familial invalide ou dupliqué : {name}, {role}")
            if row["affected"] not in ("yes", "no", "unknown"):
                raise ValueError("affected doit être yes, no ou unknown")
            if row.get("parentage") not in (None, "", "confirmed", "assumed"):
                raise ValueError("parentage doit être confirmed ou assumed")
            if row.get("karyotype") not in (None, "", "XX", "XY", "unknown"):
                raise ValueError("karyotype doit être XX, XY ou unknown")
            people[role] = row
            seen.add(name)
    if "proband" not in people or seen != set(samples):
        raise ValueError("Associer chaque échantillon à un rôle, dont un proband")
    return people


def observation(data, index, nalt):
    gt = data.get("GT", ".")
    parts = re.split("[/|]", gt)
    complete = len(parts) in (1, 2) and all(v.isdecimal() and int(v) <= nalt for v in parts)
    alleles = list(map(int, parts)) if complete else []
    raw = {k: data.get(k, ".") for k in ("GT", "DP", "AD", "GQ", "FT")}
    issues = []
    if not complete:
        issues.append("GT_missing_or_complex")
    if data.get("FT", ".") not in (".", "PASS"):
        issues.append("genotype_filter")
    for key, floor in (("DP", 10), ("GQ", 20)):
        if not raw[key].isdecimal() or int(raw[key]) < floor:
            issues.append(key)
    ad = raw["AD"].split(",")
    copies = alleles.count(index)
    if len(ad) != nalt + 1 or not all(v.isdecimal() for v in ad) or not sum(map(int, ad)):
        issues.append("AD_missing")
    else:
        reads, total = int(ad[index]), sum(map(int, ad))
        if total < 10:
            issues.append("allelic_depth")
        if any(int(ad[a]) < 3 for a in set(alleles)):
            issues.append("called_allele_depth")
        if not copies and reads:
            issues.append("ALT_reads_in_noncarrier")
        if copies and (
            reads < 3
            or reads / total < 0.20
            or (len(alleles) == 2 and copies == 1 and reads / total > 0.80)
        ):
            issues.append("allele_balance")
    return dict(raw, alleles=alleles, copies=copies, issues=issues)


def parental_ploidy(chrom, start, end, karyotype, child_ploidy):
    if chrom not in ("X", "Y"):
        return {"mother": 2, "father": 2} if child_ploidy == 2 else {}
    if not start or not end or karyotype not in ("XX", "XY"):
        return {}
    # GRC GRCh38, coordonnées 1-based inclusives. Les appels PAR sont représentés sur X.
    par = ((10001, 2781479), (155701383, 156030895) if chrom == "X" else (56887903, 57217415))
    for lo, hi in par:
        if start <= hi and end >= lo:
            if chrom == "X" and lo <= start <= end <= hi and child_ploidy == 2:
                return {"mother": 2, "father": 2}
            return {}
    if karyotype == "XX" and chrom == "X" and child_ploidy == 2:
        return {"mother": 2, "father": 1}
    if karyotype == "XY" and child_ploidy == 1:
        return {"mother": 2} if chrom == "X" else {"father": 1}
    return {}


def assess(chrom, index, nalt, site_filter, data, people, start=None, end=None):
    calls = {}
    for role, person in people.items():
        call = observation(data[person["sample"]], index, nalt)
        calls[role] = dict(call, sample=person["sample"], affected=person["affected"])
    p = calls["proband"]
    context = {}
    parents = {r: c for r, c in calls.items() if r != "proband"}
    reason = "indeterminate"
    if not p["issues"] and p["copies"] and site_filter == "PASS":
        n = len(p["alleles"])
        context["zygosity"] = (
            "hemizygous"
            if n == 1 and chrom in ("X", "Y")
            else "homozygous"
            if n == 2 and p["copies"] == 2
            else "heterozygous"
        )
        if n == 1 and chrom not in ("X", "Y"):
            context.clear()
        model = parental_ploidy(chrom, start, end, people["proband"].get("karyotype"), n)
        reliable = {
            r: c
            for r, c in parents.items()
            if r in model and not c["issues"] and len(c["alleles"]) == model[r]
        }
        carriers = [r for r, c in reliable.items() if c["copies"]]
        if not model:
            reason = "review_ploidy"
        elif carriers:
            reason = "observed_in_" + "_and_".join(sorted(carriers))
        elif reliable.keys() == model.keys() and p["copies"] == 1:
            reason = "candidate_de_novo"
            confirmed = all(people[r].get("parentage") == "confirmed" for r in model)
            context["denovo"] = [
                dict(
                    case_id=p["sample"],
                    parents_tested=(len(model) == 2),
                    parental_relationships="confirmed" if confirmed else "assumed",
                    denovo_established=False,
                    reason="Candidat sur génotypes conjoints. Validation de l'observation requise.",
                    source="VEP-rust-local / GT, AD, DP, GQ, FILTER",
                )
            ]
        elif not model.keys() <= parents.keys():
            reason = "incomplete_family"
    elif p["alleles"] and not p["copies"] and not p["issues"]:
        reason = "absent_in_proband"
    return dict(origin=reason, calls=calls), context
