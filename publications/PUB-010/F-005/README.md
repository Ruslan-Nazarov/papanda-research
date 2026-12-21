# Papanda Research — Article 10 (F-005)

**Publication-ready preprint package, pending author's deposit.** Ruslan Nazarov · 21 December 2026.

- [English article](paper/EN.pdf) / [Русская статья](paper/RU.pdf)
- [English research supplement](paper/Research_EN.pdf) / [Русское исследовательское приложение](paper/Research.pdf)
- Markdown, LaTeX and offline HTML are provided beside each PDF.
- [Claims](registry/claims.tsv), [bibliography](paper/references.bib), [provenance](PROVENANCE.md), [review closure](REVIEW_CLOSURE.tsv).

The central theorem excludes the exact exponent profile (2,1,1) at 3,5,7 for a finite cover with distinct odd moduli greater than one. B39, B17 and B14 are additional conditional bounds. The corollary requires 315 to divide the least common multiple. L* is a technical adaptation of DLLY.

## Reproduction

Extract this version into a fresh directory on Linux x86-64 and run:

~~~bash
sha256sum -c MANIFEST.sha256
bash reproduce.sh
~~~

Requires Python 3.12+, GCC/G++ supporting signed 128-bit integers and IEEE 754 directed rounding, NumPy, SciPy, Bash, unzip and GNU coreutils. No keys or network needed. Disable fast-math, Python optimisation and NDEBUG. Never supply external pickle caches. The script creates a fresh temporary output directory, regenerates the two C211 tables, checks 7,308 integer comparisons and runs the independent B22 computation (870 rational coefficients and 44,622 bounds). See C211/run.sh and B22/run.sh for separate checks. The final external Claude review reported a fully successful clean replay (GCC 13.3, Python 3.13.18, 2 min 09 s). F-005 preserves all computational files and outputs byte for byte; no new mass computation. Historical logs in C211/fresh describe preceding runs. Use the generated logs for any fresh replay.

Rebuild the documents using bash paper/build.sh with Pandoc, XeLaTeX, Latin Modern, DejaVu fonts, fancyhdr and sectsty. Markdown is canonical. Rebuilding changes the document hashes.

## Versioned article and ongoing research

This package is an immutable Stage 28 snapshot. The continuing programme will use the existing repository [Ruslan-Nazarov/papanda-research](https://github.com/Ruslan-Nazarov/papanda-research). Suggested organisation within its Erdős 7 section:

| Area | Content |
|---|---|
| article10/releases/F-005 | Fixed publication files, witnesses and checksums |
| verified | Later independently checked results, linked to proof and audit |
| research | Open questions, candidates, conjectures and experiments |
| withdrawn | Superseded or invalid proofs with reasons |
| methodology | Versioned skill and hook developments, with status |

These paths are a proposed organisation, not a claim of existing directories. Use the actual immutable GitHub Release, commit or archive DOI in the deposited article record once assigned. Later updates cannot alter the F-005 snapshot. No identifier has been invented.

The author controls release and licence selection. Private logs and chat archives are retained separately. The paper does not claim a solution of the Erdős problem, established priority or experimentally demonstrated superiority of the methodology. Journal submission may require a more detailed mathematical exposition and a genuinely external implementation.
