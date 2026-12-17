# Release and citation workflow

- The public target is Ruslan-Nazarov/papanda-research, separate from private parser or AI/protocol repositories.
- Review author attribution, actual existing deposit licenses and code/data licenses. No repository-wide license assumed. Verify the six DOI records and compare downloaded PDFs.
- Create a tagged GitHub release only after express author authorization. Initial snapshot version: v0.1.0. Preserve SHA-256 manifest. Cite result ID and exact tag/commit together with paper DOI, not a moving branch alone. Commit time is not proof of novelty.
- Zenodo: existing paper DOIs remain paper citations. If author approves a repository archive, enable GitHub integration and create a tagged release; add the repository DOI only after it is assigned. See https://help.zenodo.org/docs/vcs/enable-repository/ and https://help.zenodo.org/docs/vcs/archive-software/vcs-upload/. Do not create duplicate paper deposits.
- arXiv: preserve LaTeX and inputs, compile cleanly, verify current category, policy and endorsement requirements before submission. No arXiv identifier assumed. Separate author consent is required.
- For an external issue, log result ID, version, issue number, mathematical disposition and correction commit. Retain old source.
- Review public allowlist and privacy before every release; no silent publication automation.
