import csv, sys, re
from fractions import Fraction
from collections import defaultdict
zen = defaultdict(lambda: defaultdict(set))
with open(sys.argv[1]) as f:
    for row in csv.DictReader(f):
        zen[row['class']][int(row['pivot_level'])].add(Fraction(row['pivot_value_exact']))
def parse_log(fn):
    d = {}
    for line in open(fn):
        m = re.match(r'level\s+(\d+) .*values:(.*)', line)
        if m: d[int(m.group(1))] = {Fraction(x) for x in m.group(2).split()}
    return d
for fn in sys.argv[2:]:
    mine = parse_log(fn)
    print(f"== {fn}: levels parsed {len(mine)}")
    for cls in sorted(zen):
        diff = [L for L in range(1, 21) if L in mine and mine[L] != zen[cls][L]]
        same = [L for L in range(1, 21) if L in mine and mine[L] == zen[cls][L]]
        print(f"   vs {cls:10s}: identical levels={len(same)}  differing levels={diff}")
