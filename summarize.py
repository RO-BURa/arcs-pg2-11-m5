# Aggregate the search logs: node counts per depth and number of solutions, per implementation and case.
import glob, re, os, sys
base = sys.argv[1] if len(sys.argv) > 1 else '.'
def parse(files):
    tot = None; sols = 0; parts = []
    for fn in files:
        for line in open(fn):
            m = re.search(r'part (\d+)/(\d+) nodes:((?: \d+)+) solutions: (\d+)', line)
            if not m: continue
            v = list(map(int, m.group(3).split()))
            parts.append((int(m.group(1)), int(m.group(2))))
            tot = v if tot is None else [a + b for a, b in zip(tot, v)]
            sols += int(m.group(4))
    return tot, sols, parts
for impl in ('A', 'B'):
    for case in ('c0', 'c1'):
        files = sorted(glob.glob(os.path.join(base, 'logs', f'{impl}_case{case[1]}.txt')))
        tot, sols, parts = parse(files)
        if tot is None: continue
        npart = parts[0][1]
        complete = sorted(p for p, _ in parts) == list(range(npart))
        print(f"{impl} {case}: parts {len(parts)}/{npart} complete={complete} solutions={sols}")
        print("   nodes by depth 0..12:", " ".join(map(str, tot)), " total", sum(tot))
