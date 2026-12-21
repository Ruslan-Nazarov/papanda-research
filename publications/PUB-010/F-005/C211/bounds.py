from pathlib import Path
import sys
with open(sys.argv[1]) as fi:
 for s in (24,25):
  q,l,*g=map(int,fi.readline().split())
  print(s,q,l,sum(g))
  assert len(g)==589 and 0<=q<10**12 and 0<=l<15*10**12 and min(g)>=0 and sum(g)<58*10**15
N=1000000000001
B=(86400*10**12+7200*15*10**12+6600*58*10**15)*N*20*10000
print('int128 bound',B,'limit',2**127)
assert B<2**127 and 86400*N<2**63 and 600*20*10**15*N*9999<2**127
print('PASS range')
