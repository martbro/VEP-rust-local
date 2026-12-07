"""Annotateur d'exomes avec vep-rs. Le seul point d'entrée réseau est setup."""

import argparse
import gzip
import json
import os
import re
import sqlite3
import subprocess
import sys
import tempfile
from collections import Counter
from contextlib import ExitStack, closing
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from export import annotation
from family import assess, pedigree
from resources import CHROMS, ENGINE, arguments, binary, digest, runtime, save, setup

VCF_HEAD = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
BASES = set("ACGT")


def vcf_reader(path):
    with path.open("rb") as f:
        gz = f.read(2) == b"\x1f\x8b"
    return (gzip.open if gz else open)(path, "rt", encoding="utf-8-sig")


def supported(ref, alt):
    if ref == alt or not set(ref + alt) <= BASES or not ref or not alt:
        return False
    if len(ref) == len(alt):
        return len(ref) == 1
    # Définition usuelle des petits indels : moins de 50 bases modifiées.
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while ref and alt and ref[0] == alt[0]:
        ref, alt = ref[1:], alt[1:]
    return max(len(ref), len(alt)) < 50


def stage(path, family, tmp, db, stats):
    db.execute("CREATE TABLE sites(n INTEGER PRIMARY KEY, line TEXT)")
    db.execute("""CREATE TABLE alleles(n INTEGER, i INTEGER, chrom TEXT, pos INTEGER, ref TEXT, alt TEXT,
                  observation TEXT, context TEXT, csq TEXT, PRIMARY KEY(n,i), UNIQUE(chrom,pos,ref,alt))""")
    headers, people = [], None
    with ExitStack() as stack:
        src = stack.enter_context(vcf_reader(path))
        handles = {}
        for n, line in enumerate(src, 1):
            if line.startswith("##"):
                if re.match(r"##INFO=<ID=(CSQ|FAM_ORIGIN),", line):
                    raise ValueError("Le VCF contient déjà CSQ ou FAM_ORIGIN")
                if line.startswith(("##reference=", "##contig=")) and re.search(
                    r"GRCh37|hg19|hs37d5", line, re.I
                ):
                    raise ValueError("Le VCF déclare une référence différente de GRCh38")
                headers.append(line)
                continue
            if line.startswith("#CHROM\t"):
                samples = line.rstrip("\r\n").split("\t")[9:]
                if family is None and len(samples) > 1 and sys.stdin.isatty():
                    family = Path(input("Chemin du fichier familial TSV : ").strip().strip('"'))
                people = pedigree(family, samples)
                headers.append(line)
                continue
            if not people:
                raise ValueError("En-tête VCF #CHROM invalide")
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) != 9 + len(samples):
                raise ValueError(f"Colonnes VCF invalides, ligne {n}")
            chrom, pos, _, ref, alternate = cols[:5]
            chrom = chrom.removeprefix("chr")
            if chrom not in CHROMS:
                stats["excluded_contig_records"] += 1
                continue
            if not pos.isdecimal() or int(pos) < 1:
                raise ValueError(f"Position invalide, ligne {n}")
            alts = alternate.split(",")
            keys = cols[8].split(":")
            calls = {sample: dict(zip(keys, v.split(":"))) for sample, v in zip(samples, cols[9:])}
            kept = False
            for i, alt in enumerate(alts, 1):
                if not supported(ref, alt):
                    stats["excluded_alts"] += 1
                    continue
                obs, ctx = assess(
                    chrom, i, len(alts), cols[6], calls, people, int(pos), int(pos) + len(ref) - 1
                )
                db.execute(
                    "INSERT INTO alleles VALUES(?,?,?,?,?,?,?,?,NULL)",
                    (n, i, chrom, int(pos), ref, alt, json.dumps(obs), json.dumps(ctx)),
                )
                if chrom not in handles:
                    f = stack.enter_context(
                        (tmp / f"{chrom}.vcf").open("w", encoding="utf-8", newline="\n")
                    )
                    f.write("##fileformat=VCFv4.2\n" + VCF_HEAD)
                    handles[chrom] = f
                handles[chrom].write(f"{chrom}\t{pos}\tv{n}_{i}\t{ref}\t{alt}\t.\t.\t.\n")
                stats["alleles"] += 1
                stats[obs["origin"]] += 1
                kept = True
            if kept:
                db.execute("INSERT INTO sites VALUES(?,?)", (n, line.rstrip("\r\n")))
    if not people:
        raise ValueError("En-tête VCF absent")
    db.commit()
    return headers, list(handles), people


def run_engine(engine, root, cfg, tmp, chrom, db, log):
    infile, outfile = tmp / f"{chrom}.vcf", tmp / f"{chrom}.annotated.vcf"
    cmd = [
        str(engine),
        "-i",
        infile.as_posix(),
        "-o",
        outfile.as_posix(),
        "--format",
        "vcf",
        "--vcf",
        "--offline",
        "--assembly",
        "GRCh38",
        "--json_cache",
        cfg["cache"],
        "--fasta",
        cfg["fasta"],
        "--fork",
        "2",
        "--buffer_size",
        "250",
        "--no_stats",
        "--safe",
        "--dir_plugins",
        tmp.as_posix(),
        "--check_ref",
        "--hgvs",
        "--hgvsg",
        "--mane",
        "--canonical",
        "--symbol",
        "--biotype",
        "--domains",
        "--protein",
        "--numbers",
        "--allele_number",
        "--transcript_version",
        "--variant_class",
        "--tsl",
        "--appris",
        *arguments(cfg, chrom),
    ]
    subprocess.run(
        cmd,
        check=True,
        cwd=root,
        stdout=log,
        stderr=log,
        env=dict(os.environ, VEP_FASTA_STORAGE="mmap", RAYON_NUM_THREADS="2"),
    )
    header = ""
    with outfile.open(encoding="utf-8") as src:
        for line in src:
            if line.startswith("##INFO=<ID=CSQ,"):
                header = line
            if line.startswith("#"):
                continue
            cols = line.rstrip("\r\n").split("\t")
            match = re.fullmatch(r"v(\d+)_(\d+)", cols[2])
            csq = next((v[4:] for v in cols[7].split(";") if v.startswith("CSQ=")), None)
            if not match or not csq:
                raise ValueError(f"Sortie VEP invalide : {cols[:5]}")
            changed = db.execute(
                "UPDATE alleles SET csq=? WHERE n=? AND i=? AND csq IS NULL AND chrom=? AND pos=? AND ref=? AND alt=?",
                (csq, *map(int, match.groups()), cols[0], int(cols[1]), cols[3], cols[4]),
            ).rowcount
            if changed != 1:
                raise ValueError("VEP a renvoyé un allèle inattendu ou dupliqué")
    if not header:
        raise ValueError("Champ CSQ absent de la sortie VEP")
    return header


def publish(tmp, db, cfg, specs, headers, csq_header, root):
    fields = csq_header.split("Format: ", 1)[1].split('"', 1)[0].split("|") if csq_header else []
    with ExitStack() as stack:
        evidence = (
            stack.enter_context(
                closing(
                    sqlite3.connect((root / cfg["erepo"]).resolve().as_uri() + "?mode=ro", uri=True)
                )
            )
            if cfg.get("erepo")
            else None
        )
        grantham = (
            json.loads((root / cfg["grantham"]).read_text("utf-8")) if cfg.get("grantham") else {}
        )

        def file(name):
            return stack.enter_context((tmp / name).open("w", encoding="utf-8", newline="\n"))

        vcf, family, all_rows = file("annote.vcf"), file("famille.jsonl"), file("annotations.jsonl")
        tandem, contexts, snvs = (
            file("tandem.annotations.jsonl"),
            file("tandem.contextes.json"),
            file("tandem.vcf"),
        )
        vcf.writelines(headers[:-1])
        vcf.write(csq_header)
        vcf.write(
            '##INFO=<ID=FAM_ORIGIN,Number=A,Type=String,Description="Observations per ALT for proband">\n'
        )
        vcf.write(headers[-1])
        snvs.write("##fileformat=VCFv4.2\n##reference=GRCh38\n")
        snvs.writelines(h for h in headers if h.startswith("##FILTER="))
        snvs.write(VCF_HEAD)
        contexts.write("{")
        separator = ""
        for n, line in db.execute("SELECT n,line FROM sites ORDER BY n"):
            cols = line.split("\t")
            origins = ["."] * len(cols[4].split(","))
            csq_records = []
            for i, chrom, pos, ref, alt, ob, ct, csqs in db.execute(
                "SELECT i,chrom,pos,ref,alt,observation,context,csq FROM alleles WHERE n=? ORDER BY i",
                (n,),
            ):
                if not csqs:
                    raise ValueError(
                        f"VEP a omis {chrom}:{pos}:{ref}:{alt}. Vérifier le FASTA et le journal VEP."
                    )
                obs, ctx = json.loads(ob), json.loads(ct)
                origins[i - 1] = obs["origin"]
                identity = dict(chrom=chrom, pos=pos, ref=ref, alt=alt)
                family.write(json.dumps(dict(**identity, **obs), ensure_ascii=False) + "\n")
                use = len(ref) == len(alt) == 1 and obs["calls"]["proband"]["copies"] > 0
                for csq in csqs.split(","):
                    values = csq.split("|")
                    if len(values) != len(fields):
                        raise ValueError("Nombre de colonnes CSQ inattendu")
                    values[fields.index("ALLELE_NUM")] = str(i)
                    csq_records.append("|".join(values))
                    row = annotation(
                        identity, dict(zip(fields, values)), cfg["versions"], specs, cfg["release"]
                    )
                    aa = row["vep"].get("Amino_acids", "").replace("/", "")
                    if aa in grantham:
                        row.update(
                            grantham=grantham[aa], grantham_source=cfg["versions"]["Grantham"]
                        )
                    if evidence and row.get("clinvar_id"):
                        observations = []
                        for vid in row["clinvar_id"].split("&"):
                            observations.extend(
                                json.loads(r[0])
                                for r in evidence.execute(
                                    "SELECT observation FROM evidence WHERE id=? AND gene=?",
                                    (vid, row.get("gene", "")),
                                )
                            )
                        if observations:
                            row["clingen_evidence"] = observations
                    record = json.dumps(row, ensure_ascii=False, separators=(",", ":")) + "\n"
                    all_rows.write(record)
                    if use:
                        tandem.write(record)
                if use:
                    snvs.write(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t{cols[5]}\t{cols[6]}\t.\n")
                    key = f"chr{chrom}:{pos}:{ref}:{alt}"
                    contexts.write(
                        separator + json.dumps(key) + ":" + json.dumps(ctx, ensure_ascii=False)
                    )
                    separator = ",\n"
            info = [] if cols[7] == "." else [cols[7]]
            cols[7] = ";".join(
                info + ["CSQ=" + ",".join(csq_records), "FAM_ORIGIN=" + ",".join(origins)]
            )
            vcf.write("\t".join(cols) + "\n")
        contexts.write("}\n")


def analyze(args):
    root, dest, engine = args.data.resolve(), args.out.resolve(), args.engine.resolve()
    if dest.exists():
        raise ValueError(f"Le dossier de sortie existe déjà : {dest}")
    cfg = runtime(root)
    version = subprocess.check_output([str(engine), "--version"], text=True)
    if f"vep {ENGINE}" not in version.splitlines():
        raise ValueError(f"Version de vep-rs inattendue : {version}")
    specs = json.loads((root / cfg["cspec"]).read_text("utf-8"))
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as temp:
        tmp = Path(temp)
        result = tmp / "result"
        result.mkdir()
        stats = Counter()
        with closing(sqlite3.connect(tmp / "variants.sqlite")) as db:
            headers, chromosomes, people = stage(args.vcf, args.family, tmp, db, stats)
            csq_header = ""
            with (result / "vep.log").open("w+", encoding="utf-8") as log:
                try:
                    for chrom in chromosomes:
                        h = run_engine(engine, root, cfg, tmp, chrom, db, log)
                        if csq_header and h != csq_header:
                            raise ValueError("Définition CSQ variable selon le chromosome")
                        csq_header = h
                    publish(result, db, cfg, specs, headers, csq_header, root)
                except (ValueError, subprocess.CalledProcessError):
                    log.flush()
                    log.seek(0)
                    print(log.read()[-8000:], file=sys.stderr)
                    raise
        save(
            result / "analyse.json",
            dict(
                engine=version.strip(),
                engine_sha256=digest(engine),
                resources=cfg,
                resource_manifest_sha256=digest(root / "resources.json"),
                input_sha256=digest(args.vcf),
                family=people,
                counts=dict(stats),
            ),
        )
        result.rename(dest)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    init = sub.add_parser("setup", help="Installer les ressources sur le SSD (Internet)")
    init.add_argument("--data", type=Path, required=True)
    init.add_argument("--builder", type=Path, default=binary("vep-cache-builder"))
    init.add_argument("--engine", type=Path, default=binary("vep"))
    init.add_argument("--extra", type=Path, help="Plugins et sources locales supplémentaires")
    init.add_argument("--genomes", action="store_true", help="Ajouter gnomAD génomes (+563 Go)")
    init.add_argument(
        "--cadd", action="store_true", help="Ajouter le jeu CADD 1.7 selon vos droits"
    )
    check = sub.add_parser("verify", help="Vérifier toutes les empreintes locales hors ligne")
    check.add_argument("--data", type=Path, required=True)
    run = sub.add_parser("annotate", help="Annoter un exome hors ligne")
    for flag in ["data", "vcf", "out"]:
        run.add_argument("--" + flag, type=Path, required=True)
    run.add_argument("--family", type=Path)
    run.add_argument("--engine", type=Path, default=binary("vep"))
    args = parser.parse_args()
    if args.action == "setup":
        setup(args.data.resolve(), args.builder, args.extra, args.genomes, args.cadd, args.engine)
    elif args.action == "verify":
        root = args.data.resolve()
        cfg = runtime(root)
        if digest(root / "sha256.json") != cfg["inventory_sha256"]:
            raise ValueError("Inventaire modifié")
        for path, sha in json.loads((root / "sha256.json").read_text("utf-8")).items():
            if digest(root / path) != sha:
                raise ValueError(f"Empreinte incorrecte : {path}")
        print("Ressources vérifiées.")
    else:
        analyze(args)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, sqlite3.Error, subprocess.CalledProcessError) as err:
        sys.exit(f"Erreur : {err}")
