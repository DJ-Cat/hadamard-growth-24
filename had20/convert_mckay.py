import sys, os
src, n, outdir, prefix = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
lines = [l.split() for l in open(src) if l.strip()]
for idx, hexrows in enumerate(lines, 1):
    assert len(hexrows) == n, (idx, len(hexrows))
    H = [[1 if (int(h, 16) >> (n - 1 - j)) & 1 else -1 for j in range(n)] for h in hexrows]
    for i in range(n):
        for k in range(n):
            s = sum(H[i][j] * H[k][j] for j in range(n))
            assert s == (n if i == k else 0), f"matrix {idx} not Hadamard"
    with open(os.path.join(outdir, f"{prefix}{idx:02d}.txt"), "w") as f:
        f.write("\n".join(" ".join("+" if x > 0 else "-" for x in r) for r in H) + "\n")
print(f"{len(lines)} Hadamard matrices of order {n} verified and written")
