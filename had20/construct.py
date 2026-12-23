"""Construct Hadamard matrices of order 20 and compute an equivalence invariant (4-profile)."""
import itertools, sys, os
from collections import Counter

OUT = os.path.dirname(os.path.abspath(__file__))

def check_had(H):
    n = len(H)
    for i in range(n):
        for j in range(n):
            s = sum(H[i][k] * H[j][k] for k in range(n))
            if s != (n if i == j else 0):
                return False
    return True

# ---------- Paley I, q = 19 (q = 3 mod 4): H = I + S, S skew ----------
def paley1(q):
    sq = {(x * x) % q for x in range(1, q)}
    chi = lambda a: 0 if a % q == 0 else (1 if a % q in sq else -1)
    n = q + 1
    S = [[0] * n for _ in range(n)]
    for j in range(1, n):
        S[0][j] = 1
        S[j][0] = -1
    for i in range(q):
        for j in range(q):
            S[i + 1][j + 1] = chi(j - i)
    return [[S[i][j] + (1 if i == j else 0) for j in range(n)] for i in range(n)]

# ---------- Paley II, q = 9 (q = 1 mod 4): GF(9) = GF(3)[x]/(x^2+1) ----------
def paley2_q9():
    els = [(a, b) for a in range(3) for b in range(3)]  # a + b x
    add = lambda u, v: ((u[0] + v[0]) % 3, (u[1] + v[1]) % 3)
    neg = lambda u: ((-u[0]) % 3, (-u[1]) % 3)
    mul = lambda u, v: ((u[0] * v[0] - u[1] * v[1]) % 3, (u[0] * v[1] + u[1] * v[0]) % 3)
    zero = (0, 0)
    sq = {mul(e, e) for e in els if e != zero}
    chi = lambda e: 0 if e == zero else (1 if e in sq else -1)
    q = 9
    C = [[0] * (q + 1) for _ in range(q + 1)]
    for j in range(1, q + 1):
        C[0][j] = 1
        C[j][0] = 1
    for i, a in enumerate(els):
        for j, b in enumerate(els):
            C[i + 1][j + 1] = chi(add(b, neg(a)))
    # symmetric conference matrix C (order 10). H = C (x) [[1,1],[1,-1]] + I (x) [[1,-1],[-1,-1]]
    K1 = [[1, 1], [1, -1]]
    K2 = [[1, -1], [-1, -1]]
    n = 2 * (q + 1)
    H = [[0] * n for _ in range(n)]
    for i in range(q + 1):
        for j in range(q + 1):
            for a in range(2):
                for b in range(2):
                    H[2 * i + a][2 * j + b] = C[i][j] * K1[a][b] + (K2[a][b] if i == j else 0)
    return H

# ---------- Williamson, order 5 blocks ----------
def circ(row):
    m = len(row)
    return [[row[(j - i) % m] for j in range(m)] for i in range(m)]

def williamson5():
    A = circ([1, -1, -1, -1, -1])
    B = circ([1, -1, -1, -1, -1])
    C = circ([1, 1, -1, -1, 1])
    D = circ([1, -1, 1, 1, -1])
    negm = lambda M: [[-x for x in r] for r in M]
    blocks = [[A, B, C, D],
              [negm(B), A, negm(D), C],
              [negm(C), D, A, negm(B)],
              [negm(D), negm(C), B, A]]
    H = []
    for br in blocks:
        for r in range(5):
            H.append(sum((blk[r] for blk in br), []))
    return H

def profile4(H):
    """Multiset of |sum_j h_aj h_bj h_cj h_dj| over 4-subsets of rows (an equivalence invariant)."""
    n = len(H)
    c = Counter()
    for a, b, cc, d in itertools.combinations(range(n), 4):
        c[abs(sum(H[a][j] * H[b][j] * H[cc][j] * H[d][j] for j in range(n)))] += 1
    return tuple(sorted(c.items()))

def transpose(H):
    return [list(r) for r in zip(*H)]

if __name__ == "__main__":
    mats = {"paley1_q19": paley1(19), "paley2_q9": paley2_q9(), "williamson5": williamson5()}
    for name, H in mats.items():
        ok = check_had(H)
        pr, pc = profile4(H), profile4(transpose(H))
        print(f"{name:12s} hadamard={ok} rowprofile={pr} colprofile={pc}")
        with open(os.path.join(OUT, name + ".txt"), "w") as f:
            for r in H:
                f.write(" ".join("+" if x > 0 else "-" for x in r) + "\n")
