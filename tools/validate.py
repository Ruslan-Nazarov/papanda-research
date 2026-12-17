from pathlib import Path
import json, re, hashlib
ROOT=Path(__file__).resolve().parents[1]
reg=json.loads((ROOT/'registry/results.json').read_text())
pub=json.loads((ROOT/'registry/publications.json').read_text())
ids=[r['id'] for r in reg]
assert len(ids)==len(set(ids))
for r in reg:
    for k in ('page','statement_path','proof_path'):
        assert (ROOT/r[k]).is_file(), (r['id'],k,r[k])
    assert json.loads((ROOT/r['page']).parent.joinpath('metadata.json').read_text()) == r
    assert r['publication_id'] is None or r['publication_id'] in {p['id'] for p in pub}
for p in pub:
    f=ROOT/'publications'/p['id']/'paper.pdf'
    assert hashlib.sha256(f.read_bytes()).hexdigest()==p['local_pdf_sha256']
bad=[]
for f in ROOT.rglob('*.md'):
    for link in re.findall(r'\[[^\]]+\]\(([^)]+)\)',f.read_text()):
        if link.startswith(('http:','https:','#','mailto:')):continue
        target=link.split('#')[0]
        if target and not (f.parent/target).exists():bad.append((str(f.relative_to(ROOT)),link))
assert not bad,bad
assert not any(x.is_dir() and x.name in {'internal-index','raw-transcripts','correspondence'} for x in ROOT.rglob('*'))
manifest=ROOT/'MANIFEST.sha256'
if manifest.exists():
    for line in manifest.read_text().splitlines():
        digest,name=line.split('  ',1)
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
print(f'PASS: {len(pub)} publications, {len(reg)} result IDs, local proof routes, PDF hashes, Markdown links, public manifest.')
