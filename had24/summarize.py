"""Summarize the order-24 sweep logs (robust to resumed runs: last occurrence of each level wins)."""
import re, glob, os, sys
from fractions import Fraction

S = os.path.dirname(os.path.abspath(__file__))
LEVEL = re.compile(r'level\s+(\d+) \(pivot p_\d+, m=(\d+), (\w+)\): states=(\d+) edges=(\d+) .*?peak=([\d.]+)GB t=([\d.]+)s values:(.*)')
CONV = re.compile(r'convert level\s+(\d+) \(m=(\d+)\): (\d+) RC states -> (\d+) canonical classes\s+t=([\d.]+)s')

def parse(fn):
    lv, conv = {}, {}
    for line in open(fn):
        m = LEVEL.match(line)
        if m:
            L = int(m.group(1))
            lv[L] = dict(m=int(m.group(2)), kind=m.group(3), states=int(m.group(4)), edges=int(m.group(5)),
                         peak=float(m.group(6)), t=float(m.group(7)), vals=frozenset(Fraction(x) for x in m.group(8).split()))
        m = CONV.match(line)
        if m:
            conv[int(m.group(1))] = dict(rc=int(m.group(3)), classes=int(m.group(4)), t=float(m.group(5)))
    return lv, conv

def fingerprint(lv, conv):
    # RC-level state counts + pivot sets (canonical-level counts depend on canon details; RC counts don't)
    return tuple((L, lv[L]['states'] if lv[L]['kind'] == 'RC' else conv.get(L, {}).get('rc', -1), lv[L]['vals']) for L in sorted(lv))

def main():
    n = 24
    logs = sorted(glob.glob(os.path.join(S, 'run_h24_*.log')))
    done, union, rows = [], {}, []
    for fn in logs:
        lv, conv = parse(fn)
        name = os.path.basename(fn)[4:-4]
        complete = len(lv) == n
        if not complete:
            rows.append((name, f"in progress: {len(lv)}/{n} levels")); continue
        allv = [v for L in lv for v in lv[L]['vals']]
        mx = max(allv); inner = max(v for L in lv if L < n for v in lv[L]['vals'])
        rc_states = sum(lv[L]['states'] for L in lv if lv[L]['kind'] == 'RC') + sum(c['rc'] for c in conv.values())
        t = sum(lv[L]['t'] for L in lv) + sum(c['t'] for c in conv.values())
        peak = max(lv[L]['peak'] for L in lv)
        done.append((name, lv, conv))
        for L in lv: union.setdefault(L, set()).update(lv[L]['vals'])
        rows.append((name, f"max={mx} inner_max={inner} states(RC)={rc_states:,} time={t/60:.1f}min peak={peak:.2f}GB"
                           + ("  <-- PIVOT > n !!!" if mx > n else "") + ("  <-- inner pivot > n/2" if inner > n / 2 else "")))
    for name, txt in rows: print(f"{name}: {txt}")
    print(f"\ncomplete classes: {len(done)}/60")
    if done:
        gmax = max(max(v) for v in union.values())
        print(f"global max pivot over completed classes: {gmax}  (n = {n})")
        print("distinct pivot values per level (union):", [len(union[L]) for L in sorted(union)])
        print("max per level (union):", [str(max(union[L])) for L in sorted(union)])
        fps = {}
        for name, lv, conv in done: fps.setdefault(fingerprint(lv, conv), []).append(name)
        dup = [v for v in fps.values() if len(v) > 1]
        print(f"distinct fingerprints: {len(fps)} (classes sharing a fingerprint: {dup if dup else 'none'})")
        ref = os.path.join(S, '..', 'had20', 'run4_paley1_q23.log')
        if os.path.exists(ref):
            fp = fingerprint(*parse(ref))
            print("earlier Paley q=23 run matches:", fps.get(fp, 'no completed class yet'))

if __name__ == '__main__':
    main()
