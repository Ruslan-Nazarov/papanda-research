# PUB-007 — graph audit

From repository root, run:

```sh
python3 reproduction/PUB-007/fetch_upstream_sources.py
python3 reproduction/PUB-007/beal_pub_g01_audit.py
```

Python standard library only. The first command retrieves the four public OpenAI TeX inputs at the recorded commit b114a05 and verifies each Git blob SHA in [source_locator.tsv](source_locator.tsv); it fails closed on any mismatch. If retrieval is blocked, copy the same four hash-matching source files into work/src_pack/BEAL_FOUND_SOURCE_PACK_v0.1/sources/. The source dependency is external and not redistributed here. The original replay was performed on recovered files whose blob SHA hashes matched the locators; network retrieval in this public helper has not been tested here.

The graph script regenerates JSONL and logs under work/pub_g01/. Its S1 scenarios are replacement-accounting models, NOT end-to-end replacement proofs. S1_cand is exploratory/refuted (m0=1), not included in the accepted strict scenario. See the [historical graph diff](graph_diff_S0_to_S1.json), [import registry](import_registry.json), [replay log](replay.log). Coverage is not compression. The additional private source packs, finite C++ searches, and complete cross-audit of imported mathematical assumptions are not redistributed; this is a targeted reproducibility supplement.
