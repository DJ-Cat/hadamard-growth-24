import itertools
from collections import Counter
def load(fn): return [[1 if c=='+' else -1 for c in line.split()] for line in open(fn)]
def p6(H):
    n=len(H); c=Counter()
    for s in itertools.combinations(range(n),6):
        rows=[H[i] for i in s]
        c[abs(sum(rows[0][j]*rows[1][j]*rows[2][j]*rows[3][j]*rows[4][j]*rows[5][j] for j in range(n)))]+=1
    return sorted(c.items())
for fn in ["paley1_q19.txt","paley2_q9.txt","williamson5.txt"]:
    H=load(fn); HT=[list(r) for r in zip(*H)]
    print(fn, "rows", p6(H), "cols", p6(HT))
