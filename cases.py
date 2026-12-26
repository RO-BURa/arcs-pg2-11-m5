# Case split: orbits of PGL(2,11) on 5-subsets of the 12 points of a line of PG(2,11).
# Points of the line at infinity are labelled by slope 0..10 and 11 for the vertical direction;
# PGL(2,11) acts by t -> (a t + b)/(c t + d) with 11 playing the role of infinity.
import itertools
q = 11; INF = 11
def mob(g, t):
    a, b, c, d = g
    if t == INF: return INF if c == 0 else a * pow(c, q - 2, q) % q
    num, den = (a * t + b) % q, (c * t + d) % q
    return INF if den == 0 else num * pow(den, q - 2, q) % q
G = [g for g in itertools.product(range(q), repeat=4) if (g[0] * g[3] - g[1] * g[2]) % q]
seen, reps = set(), []
for s in itertools.combinations(range(12), 5):
    if s in seen: continue
    orb = {tuple(sorted(mob(g, t) for t in s)) for g in G}
    seen |= orb; reps.append((s, len(orb)))
print("orbits of 5-subsets:", reps, "total", sum(n for _, n in reps), "= C(12,5) =", 792)
