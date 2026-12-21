# Exploratory probe: authors' own eval_exact_s9, but with the FULL 3-adic multiplicity
# m3 = 1 + 1[br=A] + 1[x=x9] (use_A=True, one boosted class) on the partitions that are
# actually possible for distinct moduli (c3,c9 in {0,1}).
import sys
sys.path.insert(0, "code")
sys.path.insert(0, "artifacts/file_generation/ttl=63d/intermediate")
import stage24_verify_n3_le3_all as S
from decimal import Decimal
V = S.V
ONE = Decimal(1)
cases = [("(0,0) [3,3,3]", [0,0,0,1,1,1,2,2,2]),
         ("(0,1) [3,3,2]", [0,0,0,1,1,1,2,2]),
         ("(1,0)/(1,1in) [3,3]", [0,0,0,1,1,1]),
         ("(1,1) [3,2]", [0,0,0,1,1])]
th = {"21-39-7DIV": (1,99,35,[300,332,315,332,360,287,400,332,350,382,350,387,415,402,365,382,445,412,395,412,500,482,470,452,445,432,500,495,475,500,490,500,500,500,500]),
      "22-17-7DIV": (2,99,13,[285,335,375,335,365,430,400,445,450,500,500,465,500]),
      "2INF-14-7DIV": (99,99,10,[300,335,375,335,410,430,400,500,500,500])}
for tid,(v5,v7,m,thv) in th.items():
    dp = V.run_dp_dec(m, thv)
    for name, br in cases:
        M = len(br); nb = max(br)+1
        p = [ONE/Decimal(M)]*M
        mx = Decimal(0); w=None
        for b15 in range(nb):
          for x45 in range(M):
            for b21 in range(nb):
              for x63 in range(M):
                v = S.eval_exact_s9(br, True, 1, v5, v7, b15, x45, b21, x63, dp, p)
                if v > mx: mx, w = v, (b15,x45,b21,x63)
        print(f"{tid:14s} {name:22s} uniform-p FULL-m3 max = {float(mx):.6f} worst={w}", flush=True)
