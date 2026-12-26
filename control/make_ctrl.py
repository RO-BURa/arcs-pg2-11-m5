# Positive control: plant a known (56,6)-arc of PG(2,11) (internal points of a conic plus one conic point,
# Barlotti) into the projection search with decoy patterns, for implementation A (normalisation = largest) and
# B (normalisation = smallest).  Writes ctrl_A.txt, ctrl_B.txt and the expected affine point set.
import random, sys, itertools
q = 11; r = 6
def norm(v):
    v = [a % q for a in v]
    for a in v:
        if a:
            iv = pow(a, q - 2, q); return tuple(x * iv % q for x in v)
pts = sorted({norm(v) for v in itertools.product(range(q), repeat=3) if any(v)})
lines = pts
inc = lambda P, L: sum(a * b for a, b in zip(P, L)) % q == 0
# conic x^2 - y z = 0 ; internal point: no tangent through it  <=> x^2 - yz is a non-square (q = 11)
squares = {a * a % q for a in range(1, q)}
conic = [P for P in pts if (P[0] ** 2 - P[1] * P[2]) % q == 0]
internal = [P for P in pts if (P[0] ** 2 - P[1] * P[2]) % q not in squares and (P[0] ** 2 - P[1] * P[2]) % q != 0]
assert len(conic) == 12 and len(internal) == 55, (len(conic), len(internal))
K = set(internal) | {conic[0]}
cnt = {L: sum(inc(P, L) for P in K) for L in lines}
assert max(cnt.values()) == 6 and len(K) == 56
# choose a 6-secant as the line at infinity and a projectivity sending it to z = 0
Linf = next(L for L in lines if cnt[L] == 6)
# matrix whose third row is Linf, completed to an invertible matrix
def det(M):
    return (M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1]) - M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0]) + M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0])) % q
M = None
for a, b in itertools.product(pts, repeat=2):
    T = [list(a), list(b), list(Linf)]
    if det(T): M = T; break
img = lambda P: norm([sum(M[i][j] * P[j] for j in range(3)) for i in range(3)])
K2 = {img(P) for P in K}
aff = sorted((P[0] * pow(P[2], q - 2, q) % q, P[1] * pow(P[2], q - 2, q) % q) for P in K2 if P[2] != 0)
infK = sorted(P for P in K2 if P[2] == 0)
assert len(aff) == 50 and len(infK) == 6
def dir_of(P):   # (1,s,0) -> slope s ; (0,1,0) -> 11
    return 11 if P[0] == 0 else P[1]
Kdirs = sorted(dir_of(P) for P in infK)
def icpt(D, x, y): return x % q if D == 11 else (y - D * x) % q
LO = 12 * r - len(K) - 11; HI = LO + 11
def patterns(A):
    out = {}
    for D in range(12):
        v = [0] * q
        for (x, y) in A: v[icpt(D, x, y)] += 1
        ins = D in Kdirs
        # excess of affine line: r - (#affine points + [direction in K])
        out[D] = [r - v[c] - (1 if ins else 0) for c in range(q)]
    return out
def apply_map(A, lam, a, b): return sorted(((lam * x + a) % q, (lam * y + b) % q) for (x, y) in A)
def normalised(A, D1, D2, largest):
    # try all homothety-translations, keep the one making D1 canonical (AGL(1)) and D2 translation-canonical
    best = None
    for lam in range(1, q):
        for a in range(q):
            for b in range(q):
                B = apply_map(A, lam, a, b); P = patterns(B)
                key = (P[D1], P[D2])
                if best is None or (key > best[0] if largest else key < best[0]): best = (key, B)
    return best[1]
random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
def randcomp(total, mx):
    while True:
        v = [0] * q
        for _ in range(total): v[random.randrange(q)] += 1
        if max(v) <= mx: return v
def write(fn, A, order_note):
    P = patterns(A)
    with open(fn, 'w') as f:
        f.write(f"{r} {len(K)}\n")
        for D in range(12):
            ins = D in Kdirs
            pats = {tuple(P[D])}
            while len(pats) < 301: pats.add(tuple(randcomp(LO if ins else HI, r - 1 if ins else r)))
            pats = sorted(pats)
            f.write(f"{D} {len(pats)} " + " ".join("".join(map(str, p)) for p in pats) + "\n")
    with open(fn.replace('.txt', '_expected.txt'), 'w') as f:
        f.write(" ".join(f"({x},{y})" for (x, y) in A) + "\n")
print("K directions:", Kdirs, "LO,HI =", LO, HI)
A_A = normalised(aff, Kdirs[0], Kdirs[1], True)
A_B = normalised(aff, Kdirs[-1], Kdirs[-2], False)
write('ctrl_A.txt', A_A, 'A'); write('ctrl_B.txt', A_B, 'B')
print("args:", " ".join(map(str, Kdirs)))
