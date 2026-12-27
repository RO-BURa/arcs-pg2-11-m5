# Positive control for the 7-open-direction path of implementation D: a random (n,5)-arc of PG(2,11)
# (built greedily) is planted with decoy vectors for the five directions of S; the seven other directions use
# the full set of vectors.  Writes ctrl5_B.txt (smallest normal form, as B/D) and ctrl5_B_expected.txt.
import random, sys, itertools
q = 11; r = 5
random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
def norm(v):
    v = [a % q for a in v]
    for a in v:
        if a:
            iv = pow(a, q - 2, q); return tuple(x * iv % q for x in v)
pts = sorted({norm(v) for v in itertools.product(range(q), repeat=3) if any(v)})
lines = pts
inc = {(P, L): sum(a * b for a, b in zip(P, L)) % q == 0 for P in pts for L in lines}
best = None
for trial in range(200):
    order = pts[:]; random.shuffle(order); K = []; cnt = {L: 0 for L in lines}
    for P in order:
        if all(cnt[L] < r for L in lines if inc[(P, L)]):
            K.append(P)
            for L in lines:
                if inc[(P, L)]: cnt[L] += 1
    if best is None or len(K) > len(best[0]): best = (K, cnt)
K, cnt = best
n = len(K); Kset = set(K)
Linf = next(L for L in lines if cnt[L] == 5)
def det(M):
    return (M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1]) - M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0]) + M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0])) % q
M = next([list(a), list(b), list(Linf)] for a, b in itertools.product(pts, repeat=2) if det([list(a), list(b), list(Linf)]))
img = lambda P: norm([sum(M[i][j] * P[j] for j in range(3)) for i in range(3)])
K2 = {img(P) for P in K}
aff = sorted((P[0] * pow(P[2], q - 2, q) % q, P[1] * pow(P[2], q - 2, q) % q) for P in K2 if P[2] != 0)
infK = sorted(P for P in K2 if P[2] == 0)
dir_of = lambda P: 11 if P[0] == 0 else P[1]
Kdirs = sorted(dir_of(P) for P in infK)
icpt = lambda D, x, y: x % q if D == 11 else (y - D * x) % q
LO = 12 * r - n - 11; HI = LO + 11
def patterns(A):
    out = {}
    for D in range(12):
        v = [0] * q
        for (x, y) in A: v[icpt(D, x, y)] += 1
        out[D] = [r - v[c] - (1 if D in Kdirs else 0) for c in range(q)]
    return out
def apply_map(A, lam, a, b): return sorted(((lam * x + a) % q, (lam * y + b) % q) for (x, y) in A)
args = Kdirs[:]  # D uses the last argument as the first direction
D1, D2 = args[-1], args[-2]
bestA = None
for lam in range(1, q):
    for a in range(q):
        for b in range(q):
            B = apply_map(aff, lam, a, b); P = patterns(B); key = (P[D1], P[D2])
            if bestA is None or key < bestA[0]: bestA = (key, B)
A = bestA[1]; P = patterns(A)
def randcomp(total, mx):
    while True:
        v = [0] * q
        for _ in range(total): v[random.randrange(q)] += 1
        if max(v) <= mx: return v
with open('ctrl5_B.txt', 'w') as f:
    f.write(f"{r} {n}\n")
    for D in range(12):
        pats = {tuple(P[D])}
        if D in Kdirs:
            while len(pats) < 201: pats.add(tuple(randcomp(LO, min(LO, r - 1))))
        pats = sorted(pats)
        f.write(f"{D} {len(pats)} " + " ".join("".join(map(str, p)) for p in pats) + "\n")
with open('ctrl5_B_expected.txt', 'w') as f:
    f.write(" ".join(str(x * 11 + y) for (x, y) in A) + "\n")
print("n =", n, "LO,HI =", LO, HI, "K directions:", " ".join(map(str, Kdirs)), "outside:", ",".join(str(D) for D in range(12) if D not in Kdirs))
