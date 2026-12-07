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
        if copies and (reads < 3 or reads / total < 0.20 or
                       (len(alleles) == 2 and copies == 1 and reads / total > 0.80)):
            issues.append("allele_balance")
    return dict(raw, alleles=alleles, copies=copies, issues=issues)

def assess(chrom, index, nalt, site_filter, data, people):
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
        context["zygosity"] = ("hemizygous" if n == 1 and chrom in ("X", "Y") else
                               "homozygous" if n == 2 and p["copies"] == 2 else "heterozygous")
        if n == 1 and chrom not in ("X", "Y"):
            context.clear()
        carriers = [r for r,c in parents.items() if not c["issues"] and c["copies"]]
        if chrom in ("X", "Y") or n != 2:
            reason = "review_ploidy"
        elif carriers:
            reason = "observed_in_" + "_and_".join(sorted(carriers))
        elif len(parents) == 2 and all(not c["issues"] and len(c["alleles"]) == 2 and c["copies"] == 0 for c in parents.values()) and p["copies"] == 1:
            reason = "candidate_de_novo"
            confirmed = all(people[r].get("parentage") == "confirmed" for r in parents)
            context["denovo"] = [dict(case_id=p["sample"], parents_tested=True,
                parental_relationships="confirmed" if confirmed else "assumed",
                denovo_established=False, reason="Candidat sur génotypes conjoints. Validation de l'observation requise.",
                source="VEP-rust-local / GT, AD, DP, GQ, FILTER")]
        elif len(parents) < 2:
            reason = "incomplete_family"
    elif p["alleles"] and not p["copies"] and not p["issues"]:
        reason = "absent_in_proband"
    return dict(origin=reason, calls=calls), context
