import itertools, sys
from collections import Counter
def load(fn):
    return [[1 if c=='+' else -1 for c in line.split()] for line in open(fn)]
def inv(H):
    n=len(H)
    quads=[q for q in itertools.combinations(range(n),4) if abs(sum(H[q[0]][j]*H[q[1]][j]*H[q[2]][j]*H[q[3]][j] for j in range(n)))==12]
    tri=Counter()
    for q in quads:
        for t in itertools.combinations(q,3): tri[t]+=1
    tri_dist=Counter(tri[t] for t in itertools.combinations(range(n),3))
    pair=Counter()
    for q in quads:
        for p in itertools.combinations(q,2): pair[p]+=1
    pair_dist=Counter(pair[p] for p in itertools.combinations(range(n),2))
    # 5-profile
    p5=Counter(abs(sum(H[a][j]*H[b][j]*H[c][j]*H[d][j]*H[e][j] for j in range(n))) for a,b,c,d,e in itertools.combinations(range(n),5))
    return sorted(tri_dist.items()), sorted(pair_dist.items()), sorted(p5.items())
for fn in ["paley1_q19.txt","paley2_q9.txt","williamson5.txt"]:
    H=load(fn); HT=[list(r) for r in zip(*H)]
    print(fn); print("  rows:",inv(H)); print("  cols:",inv(HT))
