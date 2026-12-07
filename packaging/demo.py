"""Construit le jeu de démonstration depuis le checkout épinglé de vep-rs."""

import json
import shutil
import sys
from pathlib import Path


def build(upstream, dest):
    fixture = upstream / "tests/golden/116/GRCh38-plugin-spliceai-fixture"
    dest.mkdir(parents=True, exist_ok=True)
    shutil.copytree(fixture / "json_cache", dest / "cache", dirs_exist_ok=True)
    shutil.copytree(fixture / "plugin_data", dest / "plugins", dirs_exist_ok=True)
    for suffix in ("", ".fai", ".gzi"):
        shutil.copyfile(fixture / ("reference.fa.gz" + suffix), dest / ("reference.fa.gz" + suffix))
    (dest / "genes.json").write_text("{}", encoding="utf-8")
    config = dict(
        engine="1.1.0",
        assembly="GRCh38",
        release="116",
        cache="cache",
        fasta="reference.fa.gz",
        cspec="genes.json",
        versions={"SpliceAI": "synthetic fixture"},
        plugins=[
            ["NMD"],
            [
                "SpliceAI",
                "snv=plugins/spliceai_scores.raw.snv.hg38.synthetic.vcf.gz",
                "indel=plugins/spliceai_scores.raw.indel.hg38.synthetic.vcf.gz",
            ],
        ],
        custom=[],
    )
    (dest / "resources.json").write_text(json.dumps(config, indent=2), encoding="utf-8")
    shutil.copyfile(upstream / "NOTICE", dest / "NOTICE")
    shutil.copyfile(upstream / "LICENSE", dest / "LICENSE")


if __name__ == "__main__":
    build(Path(sys.argv[1]), Path(sys.argv[2]))
