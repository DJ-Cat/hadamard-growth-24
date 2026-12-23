# Enumerate periodic complementary pairs of length 10 -> H = [[A, B], [-B^T, A^T]] (order 20)
import itertools, random, sys
L = 10
def paf(a, s): return sum(a[i] * a[(i + s) % L] for i in range(L))
seqs = [tuple(1 if (x >> i) & 1 else -1 for i in range(L)) for x in range(1 << L)]
pafv = {a: tuple(paf(a, s) for s in range(1, L)) for a in seqs}
by = {}
for a in seqs: by.setdefault(pafv[a], []).append(a)
pairs = []
for key, lst in by.items():
    neg = tuple(-x for x in key)
    if neg in by:
        for a in lst[:3]:
            for b in by[neg][:3]: pairs.append((a, b))
random.seed(1); random.shuffle(pairs)
print(len(pairs), "candidate pairs (sampled)", file=sys.stderr)
def circ(r): return [[r[(j - i) % L] for j in range(L)] for i in range(L)]
out = 0
for idx, (a, b) in enumerate(pairs[:40]):
    A, B = circ(a), circ(b)
    BT = [list(r) for r in zip(*B)]; AT = [list(r) for r in zip(*A)]
    H = [A[i] + B[i] for i in range(L)] + [[-x for x in BT[i]] + AT[i] for i in range(L)]
    ok = all(sum(H[i][k] * H[j][k] for k in range(20)) == (20 if i == j else 0) for i in range(20) for j in range(20))
    if ok:
        open(f"tc_{idx}.txt", "w").write("\n".join(" ".join("+" if x > 0 else "-" for x in r) for r in H) + "\n"); out += 1
print(out, "hadamard matrices written", file=sys.stderr)
