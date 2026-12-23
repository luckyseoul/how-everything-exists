#!/usr/bin/env python3
"""One whole in one state, and what its parts look like to each other. No pieces added."""
import itertools, math
import numpy as np
rng = np.random.default_rng(7)
def S(p):
    p = p[p > 1e-15]; return float(-(p*np.log2(p)).sum())

print("A. Equal and opposite, with no space or time assumed")
n = 10
psi = rng.normal(size=2**n)+1j*rng.normal(size=2**n); psi /= np.linalg.norm(psi)
worst = 0; cuts = 0; ent = []
T = psi.reshape((2,)*n)
for k in range(1, n):
    for A in itertools.combinations(range(n), k):
        if 0 not in A: continue
        B = [i for i in range(n) if i not in A]
        M = np.transpose(T, list(A)+B).reshape(2**k, -1)
        sa = S(np.linalg.eigvalsh(M@M.conj().T)); sb = S(np.linalg.eigvalsh(M.T@M.conj()))
        worst = max(worst, abs(sa-sb)); cuts += 1; ent.append(sa)
print(f"   a random whole of {n} two-level parts: information in the whole = {S(np.array([1.0])):.1f} bits")
print(f"   all {cuts} ways to split it: part and rest hold {min(ent):.2f} to {max(ent):.2f} bits, and match to {worst:.0e}")
print("   so 'the rest, given the part' carries minus the same amount, and the sum is zero every time")

print("\nB. Time inside a whole that never changes")
N = 64; ts = np.arange(N)
E = np.array([3, 11]); H = np.diag(E).astype(float)         # a small system with two energies (units of 2 pi/N)
clock = lambda e: np.exp(-2j*np.pi*(e*ts)/N)/math.sqrt(N)    # clock state that carries energy -e, written in clock readings
for c0 in (1.0, 0.95, 0.8, 1/math.sqrt(2)):
    amp = np.array([c0, math.sqrt(1-c0**2)])
    # whole = sum of amp_j |E_j> |clock with energy -E_j>; reading t on the clock leaves the system in amp_j exp(-iE_j t)
    W = np.stack([amp[j]*clock(E[j]) for j in range(2)], 1)  # shape (clock reading, system)
    # outside view: move everything on together (clock reading +s, system evolved by s): state must not change
    s = 5; U = np.exp(-2j*np.pi*E*s/N); W2 = np.roll(W, s, axis=0)*U[None]
    still = abs(np.vdot(W, W2))
    inside = W/np.linalg.norm(W, axis=1, keepdims=True)
    step = np.array([abs(np.vdot(inside[0], inside[t]))**2 for t in range(N)])
    law = max(np.linalg.norm(inside[t]-np.exp(-2j*np.pi*E*t/N)*inside[0]) for t in range(N))
    ee = S(np.linalg.svd(W, compute_uv=False)**2)
    print(f"   correlation {ee:.2f} bits: seen from outside, overlap with itself later = {still:.6f}; inside, biggest change = {1-step.min():.2f}; obeys the usual law to {law:.0e}")

print("\nC. Space out of fields at rest, positions thrown away")
def run(L, mass, coupled=True, seed=3):
    n = L*L; idx = lambda i, j: i*L+j
    K = np.eye(n)*mass**2
    if coupled:
        for i in range(L):
            for j in range(L):
                for di, dj in ((1, 0), (0, 1)):
                    if i+di < L and j+dj < L:
                        a, b = idx(i, j), idx(i+di, j+dj); K[a, a] += 1; K[b, b] += 1; K[a, b] -= 1; K[b, a] -= 1
    perm = np.random.default_rng(seed).permutation(n)        # scramble the labels
    K = K[np.ix_(perm, perm)]
    w, V = np.linalg.eigh(K); X = V@np.diag(.5/np.sqrt(w))@V.T; P = V@np.diag(.5*np.sqrt(w))@V.T
    def ent(I):
        nu = np.sqrt(np.clip(np.linalg.eigvals(X[np.ix_(I, I)]@P[np.ix_(I, I)]).real, .25, None))
        return float(sum((v+.5)*math.log(v+.5)-((v-.5)*math.log(v-.5) if v > .5+1e-13 else 0) for v in nu))
    s1 = [ent([i]) for i in range(n)]; MI = np.zeros((n, n))
    for a in range(n):
        for b in range(a):
            MI[a, b] = MI[b, a] = max(s1[a]+s1[b]-ent([a, b]), 0)
    pos = np.array([divmod(p, L) for p in perm], float)
    return MI, pos
from scipy.sparse.csgraph import shortest_path
for L in (12,):
    MI, pos = run(L, 0.05); n = L*L
    true = np.linalg.norm(pos[:, None]-pos[None], axis=-1)
    good = tot = 0
    for a in range(n):
        nb = set(np.nonzero(np.isclose(true[a], 1))[0]); top = set(np.argsort(-MI[a])[:len(nb)])
        good += len(nb & top); tot += len(nb)
    print(f"   {n} points: {good} of {tot} true neighbours picked out by correlation strength alone")
    # rebuild: link each point to its strongest partners, measure distance along links by correlation, then lay out flat
    D = 1/np.sqrt(np.where(MI > 0, MI, np.nan)); G = np.full((n, n), np.inf)
    for a in range(n):
        for b in np.argsort(-MI[a])[:8]:
            G[a, b] = G[b, a] = D[a, b]
    G[~np.isfinite(G)] = 0; sp = shortest_path(G, directed=False)
    J = np.eye(n)-1/n; B = -.5*J@(sp**2)@J; w, V = np.linalg.eigh(B); Y = V[:, -2:]*np.sqrt(w[-2:])
    Z = Y-Y.mean(0); Q = pos-pos.mean(0); u, s_, vt = np.linalg.svd(Z.T@Q); R = u@vt; sc = s_.sum()/(Z**2).sum(); F = sc*Z@R
    err = np.linalg.norm(F-Q, axis=1)
    rec = np.linalg.norm(Y[:, None]-Y[None], axis=-1); iu = np.triu_indices(n, 1)
    print(f"   rebuilt layout vs the real grid: distances agree with correlation {np.corrcoef(rec[iu], true[iu])[0,1]:.4f}; typical miss {np.median(err):.2f} of a grid step")
    print(f"   share of the layout captured by two dimensions: {w[-2:].sum()/w[w>0].sum():.2f}; next largest direction {w[-3]/w[-1]:.3f} of the first")
MI0, _ = run(12, 0.05, coupled=False)
print(f"   same points with the correlations switched off: strongest link {MI0.max():.1e} -> no neighbours, no map")
