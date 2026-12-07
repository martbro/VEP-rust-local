"""Installation connectée et inventaire versionné pour l'analyse hors ligne."""

import contextlib
import gzip
import hashlib
import json
import os
import re
import sqlite3
import subprocess
import tempfile
from pathlib import Path
from urllib.parse import urlsplit

from evidence import grantham_table, index_evidence, required_tools
from tracks import prepare_table

CHROMS = [str(n) for n in range(1, 23)] + ["X", "Y"]
ENGINE = "1.1.0"
RELEASE = "116"
ENSEMBL = "https://ftp.ensembl.org/pub/release-116"
GNOMAD = "https://gnomad-public-us-east-1.s3.amazonaws.com/release"
CSPEC = "https://cspec.genome.network/cspec/api/svis"
GROUPS = ["afr", "amr", "asj", "eas", "fin", "mid", "nfe", "sas", "remaining"]
HERE = Path(__file__).resolve().parent


def digest(path):
    with path.open("rb") as src:
        sha = hashlib.sha256()
        for block in iter(lambda: src.read(4 << 20), b""):
            sha.update(block)
    return sha.hexdigest()


def save(path, obj):
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(obj, ensure_ascii=False, indent=2), encoding="utf-8")
    tmp.replace(path)


def binary(name):
    return HERE / "bin" / (name + (".exe" if os.name == "nt" else ""))


def fetch(root, url, name):
    dest = root / name
    dest.parent.mkdir(parents=True, exist_ok=True)
    receipt = Path(str(dest) + ".receipt.json")
    tmp = Path(str(dest) + ".part")
    if receipt.exists():
        r = json.loads(receipt.read_text("utf-8"))
        # Une interruption peut survenir entre l’écriture du reçu et le renommage.
        candidate = dest if dest.exists() else tmp
        if (
            candidate.exists()
            and r["url"] == url
            and candidate.stat().st_size == r["bytes"]
            and digest(candidate) == r["sha256"]
        ):
            if candidate != dest:
                candidate.replace(dest)
            return dest
        raise ValueError(f"Ressource existante différente du reçu : {dest}")
    if dest.exists():
        raise ValueError(f"Ressource sans reçu : {dest}")
    print("Téléchargement", name, flush=True)
    subprocess.run(
        [
            "curl",
            "--fail",
            "--location",
            "--retry",
            "4",
            "--continue-at",
            "-",
            "--output",
            str(tmp),
            url,
        ],
        check=True,
    )
    if not tmp.stat().st_size:
        raise ValueError(f"Fichier vide : {url}")
    value = {"url": url, "bytes": tmp.stat().st_size, "sha256": digest(tmp)}
    save(receipt, value)
    tmp.replace(dest)
    return dest


def snapshot(root):
    index = json.loads(fetch(root, CSPEC, "cspec/index.json").read_text("utf-8"))
    by_gene, coverage = {}, []
    for entry in index["data"]:
        if entry.get("status") != "Released":
            continue
        url = entry["@id"]
        name = url.rsplit("/", 1)[-1]
        version = str(entry["version"])
        if (
            not re.fullmatch(r"GN\d+", name)
            or not re.fullmatch(r"[\d.]+", version)
            or urlsplit(url).hostname != "cspec.genome.network"
        ):
            raise ValueError(f"Référence ClinGen inattendue : {url}")
        key = f"{name}@{version}"
        file = f"cspec/{key}.json"
        doc = json.loads(fetch(root, f"{url}?version={version}", file).read_text("utf-8"))
        if str(doc["version"]) != version or doc["@id"] != url:
            raise ValueError(f"Version ClinGen incohérente : {key}")
        for rules in doc["ruleSets"]:
            codes = {c["label"]: required_tools(c) for c in rules.get("criteriaCodes", [])}
            for gene in rules.get("genes") or [{"label": "(non renseigné dans CSpec)"}]:
                symbol = gene["label"]
                item = dict(specification=key, source=file, diseases=gene.get("diseases", []))
                by_gene.setdefault(symbol, []).append(item)
                coverage.append(dict(gene=symbol, criteria=codes, **item))
    if not by_gene:
        raise ValueError("Aucune spécification ClinGen publiée")
    save(root / "cspec/genes.json", by_gene)
    save(root / "cspec/couverture.json", coverage)
    return "cspec/genes.json"


def setup(root, builder, extras=None, genomes=False, cadd=False, engine=None):
    root.mkdir(parents=True, exist_ok=True)
    # Le verrou SQLite est libéré par le système après une interruption.
    with contextlib.closing(sqlite3.connect(root / ".setup.lock", timeout=0)) as lock:
        lock.execute("BEGIN EXCLUSIVE")
        install(root, builder, extras, genomes, cadd, engine or binary("vep"))


def install(root, builder, extras, genomes, cadd, engine):
    root.mkdir(parents=True, exist_ok=True)
    if (root / "resources.json").exists():
        raise ValueError(
            "Ce snapshot est installé. Choisir un nouveau répertoire pour une nouvelle version."
        )
    cfg = dict(
        engine=ENGINE, assembly="GRCh38", release=RELEASE, plugins=[], custom=[], versions={}
    )
    cfg["cspec"] = snapshot(root)

    def get(url):
        return fetch(root, url, "data/" + url.rsplit("/", 1)[-1]).relative_to(root).as_posix()

    def indexed(url):
        path = get(url)
        get(url + ".tbi")
        return path

    def plugin(name, params=None, version=RELEASE):
        cfg["plugins"].append([name] + (params or []))
        cfg["versions"][name] = version

    fasta_url = ENSEMBL + "/fasta/homo_sapiens/dna_index/Homo_sapiens.GRCh38.dna.toplevel.fa.gz"
    cfg["fasta"] = get(fasta_url)
    get(fasta_url + ".fai")
    get(fasta_url + ".gzi")
    cfg["cache"] = "cache"
    if not (root / "cache/info.json").exists():
        pep = get(ENSEMBL + "/fasta/homo_sapiens/pep/Homo_sapiens.GRCh38.pep.all.fa.gz")
        gff = get(ENSEMBL + "/gff3/homo_sapiens/Homo_sapiens.GRCh38.116.gff3.gz")
        (root / "core").mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(dir=root) as tmp:
            out = Path(tmp) / "cache"
            subprocess.run(
                [
                    str(builder.resolve()),
                    "--species",
                    "homo_sapiens",
                    "--release",
                    RELEASE,
                    "--assembly",
                    "GRCh38",
                    "--gff3",
                    gff,
                    "--fasta",
                    pep,
                    "--genome-fasta",
                    cfg["fasta"],
                    "--core-dumps",
                    "core",
                    "--output-dir",
                    str(out),
                ],
                cwd=root,
                check=True,
                env=dict(os.environ, RAYON_NUM_THREADS="2", VEP_FASTA_STORAGE="mmap"),
            )
            out.rename(root / "cache")
    erepo = fetch(
        root,
        "https://erepo.clinicalgenome.org/evrepo/api/summary/classifications/download",
        "data/clingen-erepo.tsv",
    )
    cfg["erepo"] = "data/erepo.sqlite"
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        staged = Path(tmp) / "erepo.sqlite"
        index_evidence(erepo, staged)
        staged.replace(root / cfg["erepo"])
    aa = get("https://www.genome.jp/ftp/db/community/aaindex/aaindex2")
    cfg["grantham"] = "data/grantham.json"
    save(root / cfg["grantham"], grantham_table(root / aa))
    cfg["versions"]["Grantham"] = "AAindex GRAR740104 / PMID 4843792"
    matrices = "https://raw.githubusercontent.com/esebesty/maxentscan/3ba126e14ace894b9984422c3fb82bd4e3658ba4/splicemodels/"
    for name in ["me2x5", "splice5sequences"] + [f"me2x3acc{i}" for i in range(1, 10)]:
        path = "data/maxent/" + ("" if name == "me2x5" else "splicemodels/") + name
        fetch(root, matrices + name, path)
    plugin("MaxEntScan", ["data/maxent"], "Yeo & Burge / 3ba126e")
    if cadd:
        url = "https://kircherlab.bihealth.org/download/CADD/v1.7/GRCh38/"
        plugin(
            "CADD",
            [
                "snv=" + indexed(url + "whole_genome_SNVs.tsv.gz"),
                "indels=" + indexed(url + "gnomad.genomes.r4.0.indel.tsv.gz"),
            ],
            "1.7",
        )
    for p in ["NMD", "Downstream", "NearestExonJB", "Blosum62"]:
        plugin(p)
    plugin(
        "LOEUF",
        [
            "file=" + indexed(ENSEMBL + "/variation/LOEUF/loeuf_dataset_grch38.tsv.gz"),
            "match_by=gene",
        ],
    )
    splice = indexed(
        "https://ftp.ensembl.org/pub/data_files/homo_sapiens/GRCh38/variation_plugins/spliceai_scores.masked.snv.ensembl_mane_v1.4.grch38.vcf.gz"
    )
    plugin("SpliceAI", ["snv=" + splice], "MANE v1.4 masked SNV")
    gerp = get(
        ENSEMBL
        + "/compara/conservation_scores/92_mammals.gerp_conservation_score/gerp_conservation_scores.homo_sapiens.GRCh38.bw"
    )
    ancestor_url = (
        "https://personal.broadinstitute.org/konradk/loftee_data/GRCh38/human_ancestor.fa.gz"
    )
    ancestor = get(ancestor_url)
    get(ancestor_url + ".fai")
    get(ancestor_url + ".gzi")
    plugin(
        "LoFTEE", ["human_ancestor_fa=" + ancestor, "gerp_bigwig=" + gerp], "vep-rs 1.1.0 / GRCh38"
    )
    plugin(
        "LoFtool",
        [
            get(
                "https://raw.githubusercontent.com/Ensembl/VEP_plugins/release/116/LoFtool_scores.txt"
            )
        ],
    )
    for name, kind, url, version, prefix in [
        (
            "REVEL",
            "revel",
            "https://zenodo.org/records/7072866/files/revel-v1.3_all_chromosomes.zip",
            "1.3",
            "file=",
        ),
        (
            "AlphaMissense",
            "alpha",
            "https://zenodo.org/records/8208688/files/AlphaMissense_hg38.tsv.gz",
            "2023",
            "file=",
        ),
        (
            "gnomADc",
            "coverage",
            GNOMAD + "/4.0/coverage/exomes/gnomad.exomes.v4.0.coverage.summary.tsv.bgz",
            "4.0",
            "",
        ),
    ]:
        src = root / get(url)
        out = root / f"data/{kind}.indexed.tsv.gz"
        if not out.exists() or not Path(str(out) + ".tbi").exists():
            with tempfile.TemporaryDirectory(dir=root) as tmp:
                staged = Path(tmp) / out.name
                prepare_table(kind, src, staged)
                Path(str(staged) + ".tbi").replace(Path(str(out) + ".tbi"))
                staged.replace(out)
        plugin(name, [prefix + out.relative_to(root).as_posix()], version)
    fields = [
        "AC",
        "AN",
        "AF",
        "nhomalt",
        "grpmax",
        "AC_grpmax",
        "AN_grpmax",
        "AF_grpmax",
        "fafmax_faf95_max",
        "fafmax_faf95_max_gen_anc",
        "FILTER",
    ] + ["AN_" + g for g in GROUPS]
    for chrom in CHROMS:
        url = f"{GNOMAD}/4.1/vcf/exomes/gnomad.exomes.v4.1.sites.chr{chrom}.vcf.bgz"
        indexed(url)
    cfg["custom"].append(
        dict(
            name="gnomAD",
            file="data/gnomad.exomes.v4.1.sites.chr{chrom}.vcf.bgz",
            format="vcf",
            type="exact",
            fields=fields,
        )
    )
    cfg["versions"]["gnomAD"] = "gnomAD exomes 4.1"
    if genomes:
        for chrom in CHROMS:
            indexed(f"{GNOMAD}/4.1/vcf/genomes/gnomad.genomes.v4.1.sites.chr{chrom}.vcf.bgz")
        cfg["custom"].append(
            dict(
                name="gnomADg",
                file="data/gnomad.genomes.v4.1.sites.chr{chrom}.vcf.bgz",
                format="vcf",
                type="exact",
                fields=fields,
            )
        )
        cfg["versions"]["gnomADg"] = "gnomAD genomes 4.1"
    clinvar = indexed(
        "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/archive_2.0/2026/clinvar_20261122.vcf.gz"
    )
    cfg["custom"].append(
        dict(
            name="ClinVar",
            file=clinvar,
            format="vcf",
            type="exact",
            fields=["CLNSIG", "CLNREVSTAT", "CLNDN", "CLNDISDB", "ALLELEID", "CLNVC", "CLNSIGCONF"],
        )
    )
    cfg["versions"]["ClinVar"] = "2026-11-22"
    phylo = get("https://hgdownload.soe.ucsc.edu/goldenPath/hg38/phyloP100way/hg38.phyloP100way.bw")
    cfg["custom"].append(
        dict(name="PhyloP", file=phylo, format="bigwig", type="overlap", fields=[])
    )
    cfg["versions"]["PhyloP"] = "UCSC hg38 phyloP100way"
    phast = get(
        "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/phastCons100way/hg38.phastCons100way.bw"
    )
    cfg["custom"].append(
        dict(name="PhastCons", file=phast, format="bigwig", type="overlap", fields=[])
    )
    cfg["versions"]["PhastCons"] = "UCSC hg38 phastCons100way"
    if extras:
        extra = json.loads(extras.read_text("utf-8"))
        overrides = {p[0] for p in extra.get("plugins", [])}
        cfg["plugins"] = [p for p in cfg["plugins"] if p[0] not in overrides] + extra.get(
            "plugins", []
        )
        cfg["custom"].extend(extra.get("custom", []))
        cfg["versions"].update(extra["versions"])
    coverage = json.loads((root / "cspec/couverture.json").read_text("utf-8"))
    dbnsfp = next((p[1:] for p in cfg["plugins"] if p[0] == "dbNSFP"), [])
    for entry in coverage:
        for code, mentions in entry["criteria"].items():
            matches = {}
            for name, provider in mentions.items():
                supplied = provider in cfg["versions"]
                # Un fichier dbNSFP ne fournit que les colonnes demandées par le plugin.
                if provider == "dbNSFP" or name == "BayesDel":
                    from_db = any(col.lower().startswith(name.lower()) for col in dbnsfp)
                    if provider == "dbNSFP" or from_db:
                        provider, supplied = "dbNSFP", from_db
                matches[name] = {"source": provider, "configured": supplied}
            entry["criteria"][code] = matches
    save(root / "cspec/couverture.json", coverage)
    validate_sources(root, cfg, engine)
    # L'inventaire couvre également les fichiers d'index dérivés et le cache.
    inventory = {
        p.relative_to(root).as_posix(): digest(p)
        for p in sorted(root.rglob("*"))
        if p.is_file()
        and p.name not in (".setup.lock", "sha256.json")
        and not p.name.endswith((".receipt.json", ".part"))
    }
    save(root / "sha256.json", inventory)
    cfg["inventory_sha256"] = digest(root / "sha256.json")
    save(root / "resources.json", cfg)


def validate_sources(root, cfg, engine):
    """Lire un vrai SNV par chromosome avec les sources finales avant publication."""
    gnomad = next(s for s in cfg["custom"] if s["name"] == "gnomAD")
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        tmp = Path(tmp)
        for chrom in CHROMS:
            shard = root / gnomad["file"].replace("{chrom}", chrom)
            with gzip.open(shard, "rt", encoding="utf-8") as src:
                for line in src:
                    if line.startswith("#"):
                        continue
                    seq, pos, _, ref, alt = line.split("\t", 5)[:5]
                    if (
                        seq.removeprefix("chr") == chrom
                        and ref in ("A", "C", "G", "T")
                        and alt in ("A", "C", "G", "T")
                    ):
                        break
                else:
                    raise ValueError(f"Aucun SNV de contrôle dans {shard}")
            sample = tmp / "probe.vcf"
            sample.write_text(
                "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                + f"{chrom}\t{pos}\tprobe\t{ref}\t{alt}\t.\t.\t.\n",
                encoding="utf-8",
            )
            output = tmp / f"check-{chrom}.vcf"
            subprocess.run(
                [
                    str(engine.resolve()),
                    "-i",
                    sample.as_posix(),
                    "-o",
                    output.as_posix(),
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
                    "--check_ref",
                    "--safe",
                    "--dir_plugins",
                    tmp.as_posix(),
                    "--no_stats",
                    "--fork",
                    "2",
                    *arguments(cfg, chrom),
                ],
                cwd=root,
                check=True,
            )
            data = [l for l in output.read_text("utf-8").splitlines() if not l.startswith("#")]
            if len(data) != 1 or "CSQ=" not in data[0].split("\t")[7]:
                raise ValueError(f"Échec du contrôle d’installation au locus {chrom}:{pos}")


def runtime(root):
    cfg = json.loads((root / "resources.json").read_text("utf-8"))
    cache = json.loads((root / cfg["cache"] / "info.json").read_text("utf-8"))
    if (
        cfg["engine"] != ENGINE
        or cfg["assembly"] != "GRCh38"
        or cache.get("assembly") != "GRCh38"
        or str(cache.get("cache_version")) != str(cfg["release"])
        or cache.get("species") != "homo_sapiens"
    ):
        raise ValueError("Moteur, espèce, assemblage ou version de cache incohérents")
    if not (root / cfg["fasta"]).is_file():
        raise ValueError("FASTA absent")
    return cfg


def arguments(cfg, chrom):
    flags = []
    for parts in cfg["plugins"]:
        flags.extend(["--plugin", ",".join(parts)])
    for src in cfg["custom"]:
        file = src["file"].replace("{chrom}", chrom)
        option = f"file={file},short_name={src['name']},format={src['format']},type={src['type']}"
        if src["fields"]:
            option += ",fields=" + "%".join(src["fields"])
        flags += ["--custom", option]
    return flags
