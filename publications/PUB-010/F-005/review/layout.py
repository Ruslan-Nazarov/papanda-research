"""Editorial comparison only. Run at the repository root."""
import re,subprocess,json
from pathlib import Path
from fractions import Fraction
def txt(p):return Path(p).read_text()
displays=[]
rows=[list(map(int,x.split())) for x in txt('C211/fresh/exact.tsv').splitlines()]
assert len(rows)==7308
worst=max(rows,key=lambda r:Fraction(*r[-2:]))
assert worst[0]==861
assert all(r[-2]<r[-1] for r in rows)
bs=json.loads(txt('B22/results/independent_exact.json'))
assert len(bs)==6 and sum(a['n'] for a in bs.values())==44622
for l in ('RU','EN','Research'):
 f='paper/'+l
 md=txt(f+'.md')
 log=txt('logs/'+l+'.log')
 assert all(t not in log for t in ['Missing character','Overfull','undefined references','Fatal error'])
 pdf=subprocess.check_output(['pdftotext',f+'.pdf','-']).decode()
 print(l,'pages',pdf.count('\f'),'text characters',len(pdf))
 if l=='Research':continue
 author,ded,abstract=('Руслан Назаров','Ясмин Назаровой','Аннотация') if l=='RU' else ('Ruslan Nazarov','Yasmin Nazarova','Abstract')
 for s in [md,txt(f+'.tex'),txt(f+'.html'),pdf]:
  assert s.index(author)<s.index(ded)<s.index(abstract)
  for num in [b['ceil15'] for b in bs.values()]+worst[-2:]:
   assert str(num) in s,(l,num)
 displays.append(re.findall(r'\$\$(.*?)\$\$',md.replace('есть','occurs'),re.S))
assert displays[0]==displays[1]
print('Equal mathematical displays',len(displays[0]),'apart from translated indicator')
print('All six B22 upper values and record 861 found in both languages, all four formats.')
print('Dedications after author and before abstract. No logged missing glyphs or overfull boxes.')
