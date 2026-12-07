"""Préparation locale des tables ponctuelles des plugins au format BGZF + TBI."""

import csv
import gzip
import io
import sqlite3
import struct
import tempfile
import zipfile
import zlib
from pathlib import Path


def block(data):
    compressor = zlib.compressobj(5, zlib.DEFLATED, -15)
    payload = compressor.compress(data) + compressor.flush()
    return (
        bytes.fromhex("1f8b08040000000000ff060042430200")
        + struct.pack("<H", len(payload) + 25)
        + payload
        + struct.pack("<II", zlib.crc32(data), len(data))
    )


class Blocks:
    def __init__(self, stream):
        self.stream = stream
        self.pending = bytearray()

    def tell(self):
        return self.stream.tell() << 16 | len(self.pending)

    def write(self, data):
        self.pending.extend(data)
        while len(self.pending) >= 60000:
            self.stream.write(block(self.pending[:60000]))
            del self.pending[:60000]

    def finish(self):
        if self.pending:
            self.stream.write(block(self.pending))
        self.stream.write(block(b""))


def indexed_table(path, header, rows, position_column):
    sections = {}
    last_chrom, last_pos = None, 0
    with path.open("wb") as target:
        out = Blocks(target)
        out.write(header)
        for chrom, pos, line in rows:
            if chrom != last_chrom:
                if chrom in sections:
                    raise ValueError(f"Chromosome non contigu : {chrom}")
                bins, linear = {}, []
                sections[chrom] = bins, linear
                last_chrom, last_pos = chrom, 0
            if pos < 1 or pos < last_pos or pos > 2**29:
                raise ValueError(f"Position non indexable : {chrom}:{pos}")
            last_pos = pos
            window = (pos - 1) >> 14
            start = out.tell()
            out.write(line)
            if window not in bins:
                bins[window] = [start, 0]
            bins[window][1] = out.tell()
            linear.extend([0] * (window + 1 - len(linear)))
            linear[window] = bins[window][0]
        if not sections:
            raise ValueError("Table de scores vide")
        out.finish()
    with Path(str(path) + ".tbi").open("wb") as target:
        out = Blocks(target)
        names = b"".join(k.encode() + b"\0" for k in sections)
        out.write(
            b"TBI\1"
            + struct.pack(
                "<8i", len(sections), 0, 1, position_column, position_column, 35, 0, len(names)
            )
            + names
        )
        for bins, linear in sections.values():
            out.write(struct.pack("<i", len(bins)))
            for window, (start, end) in bins.items():
                out.write(struct.pack("<IIQQ", 4681 + window, 1, start, end))
            out.write(struct.pack("<i", len(linear)))
            out.write(struct.pack(f"<{len(linear)}Q", *linear))
        out.finish()


def prepare_table(kind, source, output):
    if kind == "revel":
        with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
            db = sqlite3.connect(Path(tmp) / "sort.sqlite")
            try:
                db.execute("PRAGMA temp_store=FILE")
                db.execute("CREATE TABLE scores(chr TEXT, pos INTEGER, line BLOB)")
                with zipfile.ZipFile(source) as archive:
                    names = [
                        n
                        for n in archive.namelist()
                        if "revel_with_transcript_ids" in n and not n.startswith("__MACOSX")
                    ]
                    if len(names) != 1:
                        raise ValueError(f"Archive REVEL v1.3 inattendue : {names}")
                    with archive.open(names[0]) as member:
                        reader = csv.reader(io.TextIOWrapper(member, encoding="utf-8-sig"))
                        header = next(reader)
                        if header[:5] != ["chr", "hg19_pos", "grch38_pos", "ref", "alt"]:
                            raise ValueError(f"En-tête REVEL inattendu : {header}")
                        db.executemany(
                            "INSERT INTO scores VALUES (?,?,?)",
                            (
                                (r[0], int(r[2]), ("\t".join(r) + "\n").encode())
                                for r in reader
                                if r[2] != "."
                            ),
                        )
                indexed_table(
                    output,
                    ("#" + "\t".join(header) + "\n").encode(),
                    db.execute("SELECT chr,pos,line FROM scores ORDER BY chr,pos"),
                    3,
                )
            finally:
                db.close()
    else:
        with gzip.open(source, "rb") as src:
            if kind == "coverage":
                header = next(src).replace(b"locus\t", b"#chr\tpos\t", 1)
                if not header.startswith(b"#chr\tpos\t"):
                    raise ValueError("En-tête gnomAD coverage inattendu")

                def coverage_rows():
                    for row in src:
                        locus, rest = row.split(b"\t", 1)
                        chrom, pos = locus.rsplit(b":", 1)
                        yield chrom.decode(), int(pos), chrom + b"\t" + pos + b"\t" + rest

                indexed_table(output, header, coverage_rows(), 2)
                return
            header = bytearray()
            for line in src:
                first = line.split(b"\t", 2)
                if len(first) > 1 and first[1].isdigit():
                    break
                header.extend(line if line.startswith(b"#") else b"#" + line)
            else:
                raise ValueError("Table vide")
            from itertools import chain

            def rows():
                for raw in chain([line], src):
                    chrom, pos, _ = raw.split(b"\t", 2)
                    yield chrom.decode(), int(pos), raw

            indexed_table(output, header, rows(), 2)
