#!/usr/bin/env python3
"""Fetch the four recorded public upstream TeX inputs, verifying Git blob SHA1."""
import csv
import hashlib
import pathlib
import urllib.request

HERE = pathlib.Path(__file__).resolve().parent
TARGET = HERE.parent.parent / "work/src_pack/BEAL_FOUND_SOURCE_PACK_v0.1/sources"
NAMES = {"31_Absolute_spectral_height.tex", "33_Erdos_Mollin_Walsh.tex", "Simultaneous_adelic_comparison.tex", "Beal_main.tex"}
TARGET.mkdir(parents=True, exist_ok=True)
seen = set()
with (HERE / "source_locator.tsv").open() as f:
    for row in csv.DictReader(f, delimiter="	"):
        name = row["local_file"]
        if name not in NAMES:
            continue
        if name in seen:
            raise ValueError(f"Duplicate source locator: {name}")
        source = row["original"].replace("https://github.com/openai/math/blob/main/", "https://raw.githubusercontent.com/openai/math/b114a05/")
        if not source.startswith("https://raw.githubusercontent.com/openai/math/b114a05/"):
            raise ValueError(f"Unexpected source: {source}")
        path = TARGET / name
        data = path.read_bytes() if path.exists() else urllib.request.urlopen(source, timeout=90).read()
        actual = hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest()
        if actual != row["git_blob_sha"]:
            raise ValueError(f"Source hash mismatch: {name}: {actual}")
        path.write_bytes(data)
        seen.add(name)
        print(f"{name}: verified {actual}")
if seen != NAMES:
    raise ValueError(f"Missing sources: {NAMES - seen}")
