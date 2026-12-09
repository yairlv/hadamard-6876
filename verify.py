#!/usr/bin/env python3
"""Verify the Hadamard matrix of order 6876 in this folder.  Standard library only; about one minute.

Step 1  reads H6876.txt.gz and checks: 6876 lines of 6876 characters, each '+' or '-', and every two rows differ in
        exactly 3438 places (equivalently H H^T = 6876 I).
Step 2  rebuilds the matrix from base-95.json and border-36.json by the construction described in README.md and
        checks that it equals the file entry by entry.
Exit status 0 only if both steps pass."""
import gzip, hashlib, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
N, M, L = 6876, 95, 4
W = 2 * L + 1                                   # width of the lift: 9
GOLAY_A, GOLAY_B = [1, 1, 1, -1], [1, 1, -1, 1]  # a Golay pair of length 4


def rev(x):
    """x*(t) = x(-t) on Z_m"""
    return [x[(-t) % len(x)] for t in range(len(x))]


def paf(x, s):
    return sum(x[t] * x[(t + s) % len(x)] for t in range(len(x)))


def check_base(base):
    """conditions (B1)-(B5) of README.md and the sums 0, 0, 1, 0 of the u_i"""
    m = len(base[0][0]); U = [p[0] for p in base]; V = [p[1] for p in base]
    ok = all(abs(a) + abs(b) == 1 for u, v in base for a, b in zip(u, v))                      # B1
    ok &= all([abs(t) for t in U[i]] == [abs(t) for t in rev(U[i])] for i in (0, 1))           # B2
    ok &= [abs(t) for t in U[3]] == [abs(t) for t in rev(V[2])]                                # B3
    ok &= all(sum(paf(u, s) for u in U) == -2 and sum(paf(v, s) for v in V) == 0 for s in range(1, m))   # B4
    ok &= sum(abs(t) for u in U for t in u) == 2 * m - 1                                       # B5
    ok &= [sum(u) for u in U] == [0, 0, 1, 0]
    return ok


def lift(base):
    """four sign functions on Z_9 x Z_2 x Z_95, index a*190 + z*95 + t"""
    a, b = GOLAY_A, GOLAY_B
    assert all(sum(a[i] * a[i + s] + b[i] * b[i + s] for i in range(L - s)) == 0 for s in range(1, L))
    c = [-t for t in b[::-1]]; d = a[::-1]
    (u1, v1), (u2, v2), (u3, v3), (u4, v4) = base; m = len(u1)
    U = [[[0] * m for _ in range(W)] for _ in range(4)]; V = [[[0] * m for _ in range(W)] for _ in range(4)]

    def acc(T, j, pos, coef, x):
        row = T[j][pos % W]
        for t in range(m): row[t] += coef * x[t]
    for k in range(L):
        acc(U, 0, k, c[k], u3); acc(U, 0, k, a[k], rev(u4))
        acc(V, 0, L + 1 + k, b[k], rev(v3)); acc(V, 0, L + 1 + k, -d[k], v4)
        acc(U, 1, L + 1 + k, a[k], rev(u3)); acc(U, 1, L + 1 + k, -c[k], u4)
        acc(V, 1, 1 + k, -d[k], v3); acc(V, 1, 1 + k, -b[k], rev(v4))
        for j, (p, q) in ((2, (a, b)), (3, (c, d))):
            acc(U, j, 1 + k, p[k], rev(u1)); acc(V, j, 1 + k, p[k], rev(v1))
            acc(U, j, L + 2 + k, q[k], u2); acc(V, j, L + 2 + k, q[k], v2)
    acc(U, 0, L, 1, u1); acc(V, 0, L, 1, rev(v1))
    acc(U, 1, 0, 1, u2); acc(V, 1, 0, 1, rev(v2))
    acc(U, 2, L + 1, -1, u4); acc(V, 2, L + 1, 1, v4)
    acc(U, 3, L + 1, -1, rev(u3)); acc(V, 3, L + 1, 1, rev(v3))
    words = []
    for j in range(4):
        word = []
        for layer in range(W):
            word += [U[j][layer][t] + V[j][layer][t] for t in range(m)] + [U[j][layer][t] - V[j][layer][t] for t in range(m)]
        words.append(word)
    return words


def bordered_goethals_seidel(words, m, K, X, Y):
    """rows of the matrix: 36 border rows, then the Goethals-Seidel array of the four words over Z_9 x Z_2 x Z_95"""
    s = 2 * m; g = W * s; bw = 4 * W

    def gneg(x):
        a, r = divmod(x, s); z, k = divmod(r, m); return ((-a) % W) * s + z * m + ((-k) % m)

    def gadd(x, y, sign):                       # y + sign * x in the group
        a, r = divmod(x, s); z, k = divmod(r, m); a2, r2 = divmod(y, s); z2, k2 = divmod(r2, m)
        return ((a2 + sign * a) % W) * s + ((z2 + sign * z) % 2) * m + ((k2 + sign * k) % m)
    A, B, C, D = words; neg = lambda w_: [-t for t in w_]; star = lambda w_: [w_[gneg(x)] for x in range(g)]
    arr = [[A, B, C, D], [neg(B), A, star(D), neg(star(C))], [neg(C), neg(star(D)), A, star(B)], [neg(D), star(C), neg(star(B)), A]]
    rows = []
    for r in range(bw):
        row = list(K[r])
        for j in range(4):
            for a in range(W): row += [X[r][j][a]] * s
        rows.append(row)
    for i in range(4):
        for x in range(g):
            row = list(Y[i][x // s])
            for j in range(4):
                w_ = arr[i][j]; sign = -1 if i == j else 1      # block (i, i): entry at y - x; other blocks: at x + y
                row += [w_[gadd(x, y, sign)] for y in range(g)]
            rows.append(row)
    return rows


def main():
    raw = gzip.open(os.path.join(HERE, 'H6876.txt.gz'), 'rb').read()
    print('SHA-256 of the uncompressed text:', hashlib.sha256(raw).hexdigest())
    lines = raw.decode('ascii').split('\n')
    assert lines[-1] == ''; lines = lines[:-1]
    ok1 = len(lines) == N and all(len(l) == N and set(l) <= {'+', '-'} for l in lines)
    bad = 0
    if ok1:
        bits = [int(l.replace('+', '1').replace('-', '0'), 2) for l in lines]
        for i in range(N):
            bi = bits[i]
            for j in range(i + 1, N):
                if (bi ^ bits[j]).bit_count() != N // 2: bad += 1
    ok1 = ok1 and bad == 0
    print('step 1: %d rows of %d signs; row pairs that are not orthogonal: %d of %d  ->  %s' % (len(lines), N, bad, N * (N - 1) // 2, 'Hadamard' if ok1 else 'FAILED'))
    conv = {'+': 1, '-': -1, '0': 0}
    base = [[[conv[ch] for ch in x] for x in pair] for pair in json.load(open(os.path.join(HERE, 'base-95.json')))['base']]
    bd = json.load(open(os.path.join(HERE, 'border-36.json')))
    okb = len(base[0][0]) == M and check_base(base)
    rows = bordered_goethals_seidel(lift(base), M, bd['K'], bd['X'], bd['Y'])
    same = [''.join('+' if t == 1 else '-' for t in r) for r in rows] == lines
    print('step 2: base conditions hold: %s; matrix rebuilt from the base equals the file: %s' % (okb, same))
    good = ok1 and okb and same
    print('ALL OK' if good else 'FAILED'); return 0 if good else 1


if __name__ == '__main__':
    sys.exit(main())
