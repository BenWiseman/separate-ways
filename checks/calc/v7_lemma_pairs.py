#!/usr/bin/env python3
"""Separate Ways v7, section 3.1 and Appendix A: the bound on the subsystem that holds both helicities
of a momentum pair, with the antiunitary map built explicitly and a second momentum pair traced out.

Modes of one momentum pair, in the after-region: a_h, b_h, a_-h, b_-h (momenta p and -p in each
helicity). Before-region: a_- = c a_+ + s b_+^dag, b_- = c b_+ - s a_+^dag in each helicity.
Map: Theta a_+^(h) Theta^-1 = a_-^(-h), Theta b_+^(h) Theta^-1 = -b_-^(-h); it is antiunitary,
Theta = U K, and with this choice of signs Theta^2 = 1. On a mode Theta^2 multiplies by lambda_h^* lambda_-h, where
lambda_h and mu_h = -1/lambda_h^* are the phases in place of the signs: with lambda_h = h, mu_h = -h, as for a spin-1/2
field, Theta^2 = (-1)^F.
Checked here, on 16 dimensions (one pair) and 256 (two pairs with different P):
  1. U exists, is orthogonal, reproduces the map, squares to the identity and factorises, U = U_1 (x) U_2;
  2. the reduced state of one momentum pair is invariant whenever the whole state is, for mixed
     states correlated across the two pairs, and then <S_+> = <S_-> >= 2 n_*;
  3. 2 n_* is a simple eigenvalue of Q^(h) + Q^(-h) with gap sqrt(1-P)/2, so
     1 - <psi|rho_1|psi> <= (<S_+> - 2 n_*)/gap: a pair near the bound is near the half-angle state,
     and at the bound its reduced state is pure, which forces the whole state to factorise;
  4. the reduced state of ONE helicity is not invariant, and the bound per helicity is false;
  5. the same holds when the pair is entangled with a system that is not N_1 at all, as long as the
     map acts on the two separately: the pair's reduced state is invariant and obeys the bound;
  6. with the helicity phases Theta^2 = (-1)^F, the map still acts on each pair separately, the half-angle
     state is still invariant, and 1-4 hold for its invariant states as they do for the first map.
"""
import math, sys
import numpy as np
fails = 0
def check(ok, what):
    global fails
    print("   %-88s %s" % (what, "yes" if ok else "NO  <-- FAILED")); fails += (not ok)
dag = lambda A: A.conj().T
sm = np.array([[0.0, 1.0], [0.0, 0.0]]); Zm = np.diag([1.0, -1.0]); I2 = np.eye(2)
def jw(n):
    ops = []
    for j in range(n):
        m = np.array([[1.0]])
        for k in range(n):
            m = np.kron(m, Zm if k < j else (sm if k == j else I2))
        ops.append(m)
    return ops
def build(Plist, hel_phase=False):
    n = 4*len(Plist); c = jw(n); D = 2**n; img = [None]*n; before = [None]*n
    for q, P in enumerate(Plist):
        cc, ss = math.sqrt(1 - P), math.sqrt(P)
        for hel in (0, 1):
            ia, ib = 4*q + 2*hel, 4*q + 2*hel + 1
            before[ia] = cc*c[ia] + ss*dag(c[ib]); before[ib] = cc*c[ib] - ss*dag(c[ia])
        for hel in (0, 1):
            ia, ib = 4*q + 2*hel, 4*q + 2*hel + 1; ja, jb = 4*q + 2*(1 - hel), 4*q + 2*(1 - hel) + 1
            sg = 1.0 - 2.0*hel if hel_phase else 1.0                 # lambda_h = h, mu_h = -h with the phases
            img[ia] = sg*before[ja]; img[ib] = -sg*before[jb]
    _, sv, Vt = np.linalg.svd(np.vstack(img)); omega = Vt[-1]
    assert sv[-1] < 1e-10 and sv[-2] > 1e-6          # the image operators have one common vacuum
    U = np.zeros((D, D))
    for idx in range(D):
        v = omega.copy()
        for j in reversed(range(n)):
            if (idx >> (n - 1 - j)) & 1: v = dag(img[j]) @ v
        U[:, idx] = v
    return c, before, img, U
def S_ops(after, before):
    return sum(dag(o) @ o for o in after[:4])/2, sum(dag(o) @ o for o in before[:4])/2
ptr2 = lambda rho: np.einsum("ajbj->ab", rho.reshape(16, 16, 16, 16))      # trace out the second momentum pair
ptrh = lambda rho16: np.einsum("ajbj->ab", rho16.reshape(4, 4, 4, 4))      # keep helicity h of the first

rng = np.random.default_rng(11)
for P1, P2 in ((0.37, 0.71), (0.05, 0.95), (0.80, 0.20)):
    print("=== P = %.2f for the pair studied, %.2f for the pair traced out ===" % (P1, P2))
    c, before, img, U = build([P1, P2]); D = 256
    c1, before1, img1, U1 = build([P1]); _, _, _, U2 = build([P2])
    check(np.abs(U @ U.T - np.eye(D)).max() < 1e-10 and max(np.abs(U @ c[j] @ U.T - img[j]).max() for j in range(8)) < 1e-10,
          "U is orthogonal and carries each after-operator to its image")
    check(np.abs(U @ U - np.eye(D)).max() < 1e-10, "Theta^2 = 1")
    k = np.kron(U1, U2); check(min(np.abs(U - k).max(), np.abs(U + k).max()) < 1e-10, "U = U_1 (x) U_2: the map acts on each momentum pair separately")
    Sp, Sm = S_ops(c1, before1); Q = (Sp + Sm)/2; ns = (1 - math.sqrt(1 - P1))/2
    w, V = np.linalg.eigh(Q); psi = V[:, 0]; gap = w[1] - w[0]
    check(abs(w[0] - 2*ns) < 1e-12 and abs(gap - math.sqrt(1 - P1)/2) < 1e-12, "least eigenvalue of Q^(h) + Q^(-h) is 2 n_* = %.6f, simple, gap sqrt(1-P)/2 = %.6f" % (2*ns, gap))
    c2, before2, _, _ = build([P2]); Sp2, Sm2 = S_ops(c2, before2); w2, V2 = np.linalg.eigh((Sp2 + Sm2)/2)
    sat = np.kron(psi, V2[:, 0]); rho_sat = np.outer(sat, sat)
    check(np.abs(U @ rho_sat @ U.T - rho_sat).max() < 1e-10 and abs(np.trace(ptr2(rho_sat) @ Sp) - 2*ns) < 1e-10,
          "the product of half-angle states is invariant and sits on the bound")
    par = np.diag([(-1.0)**bin(i).count("1") for i in range(D)])
    dev = bal = 0.0; low = 9.0; slack = 9.0; n_near = 0
    for trial in range(2400):
        r = int(rng.integers(1, 6)); X = rng.normal(size=(D, r)) + 1j*rng.normal(size=(D, r))
        sig = X @ dag(X); sig = (sig + par @ sig @ par)/2; sig /= np.trace(sig).real
        rho = (sig + U @ sig.conj() @ U.T)/2
        eps = 10.0**(-(trial % 8))                       # weights 1 ... 1e-7: states far from the bound and close to it
        rho = (1 - eps)*rho_sat + eps*rho
        r1 = ptr2(rho)
        dev = max(dev, np.abs(U1 @ r1.conj() @ U1.T - r1).max())
        sp, smv = np.trace(r1 @ Sp).real, np.trace(r1 @ Sm).real
        bal = max(bal, abs(sp - smv)); low = min(low, sp - 2*ns)
        slack = min(slack, (sp - 2*ns)/gap - (1 - (psi @ r1 @ psi).real))
        n_near += (sp - 2*ns) < 1e-3
    print("   2400 invariant states, mixed and correlated across the two pairs; %d of them within 1e-3 of the bound" % n_near)
    check(dev < 1e-10, "   the reduced state of the pair is invariant in every one (largest deviation %.0e)" % dev)
    check(bal < 1e-10 and low > -1e-10, "   <S_+> = <S_-> and <S_+> >= 2 n_* in every one (least excess %.1e)" % low)
    check(slack > -1e-10, "   1 - <psi|rho_1|psi> <= (<S_+> - 2 n_*)/gap in every one")
    ent = (np.kron(psi, V2[:, 0]) + np.kron(V[:, 3], V2[:, 3]))/math.sqrt(2); sig = np.outer(ent, ent)
    rho = (sig + U @ sig @ U.T)/2; r1 = ptr2(rho)
    check(np.trace(r1 @ Sp) > 2*ns + 1e-3 and np.trace(r1 @ r1) < 0.99, "a state entangled across the two pairs lies above the bound (excess %.4f, purity of the pair %.3f)" % (np.trace(r1 @ Sp) - 2*ns, np.trace(r1 @ r1)))
    # one helicity alone
    _, _, Vt = np.linalg.svd(np.vstack([c1[0], c1[1], before1[2], before1[3]])); v = Vt[-1]; r16 = np.outer(v, v)
    a2 = jw(2); Nh = (dag(a2[0]) @ a2[0] + dag(a2[1]) @ a2[1])/2
    nh = np.trace(ptrh(r16) @ Nh)
    check(np.abs(U1 @ r16 @ U1.T - r16).max() < 1e-10 and nh < ns - 1e-6 and abs(np.trace(r16 @ Sp) - P1) < 1e-10,
          "after-vacuum in h, before-vacuum in -h: invariant, <N_+^(h)> = %.3f < n_* = %.3f, <S_+> = P" % (nh, ns))
    # plants
    vac = np.zeros(D); vac[0] = 1.0; r1 = ptr2(np.outer(vac, vac))
    check(np.trace(r1 @ Sp) < 2*ns - 1e-6 and np.abs(U1 @ r1 @ U1.T - r1).max() > 1e-3, "plant: the after-vacuum is not invariant, its reduced state is not, and it breaks the bound")

# 5. the pair entangled with something else: a second system E of dimension 8 that is not N_1 at all
# (another field, the plasma, gravitons), on which the map acts by its own antiunitary W K, W W* = 1.
# The whole map is (U_1 (x) W) K. N_1's reduced state is then invariant whenever the whole state is,
# and the bound holds for it, however N_1 is entangled with E.
print("=== the pair entangled with another system ===")
for P1 in (0.37, 0.05, 0.80):
    c1, before1, img1, U1 = build([P1]); Sp, Sm = S_ops(c1, before1); ns = (1 - math.sqrt(1 - P1))/2
    w, V = np.linalg.eigh((Sp + Sm)/2); psi = V[:, 0]; gap = w[1] - w[0]; dE = 8; D = 16*dE
    Vr = np.linalg.qr(rng.normal(size=(dE, dE)) + 1j*rng.normal(size=(dE, dE)))[0]; W = Vr @ Vr.T
    check(np.abs(W @ W.conj() - np.eye(dE)).max() < 1e-12, "P = %.2f: the other system's map W K squares to one" % P1)
    UW = np.kron(U1, W); par = np.kron(np.diag([(-1.0)**bin(i).count("1") for i in range(16)]), np.eye(dE))
    ptrE = lambda rho: np.einsum("ajbj->ab", rho.reshape(16, dE, 16, dE))
    theta = lambda rho: UW @ rho.conj() @ dag(UW)
    e0 = np.linalg.eigh(W + dag(W))[1][:, 0]; rE = np.outer(e0, e0.conj()); rE = (rE + W @ rE.conj() @ dag(W))/2
    rho_sat = np.kron(np.outer(psi, psi), rE)
    dev = bal = 0.0; low = slack = 9.0; n_near = 0; ent_min = 9.0
    for trial in range(1200):
        r = int(rng.integers(1, 5)); X = rng.normal(size=(D, r)) + 1j*rng.normal(size=(D, r))
        sig = X @ dag(X); sig = (sig + par @ sig @ par)/2; sig /= np.trace(sig).real
        rho = (sig + theta(sig))/2
        eps = 10.0**(-(trial % 8)); rho = (1 - eps)*rho_sat + eps*rho
        r1 = ptrE(rho)
        dev = max(dev, np.abs(U1 @ r1.conj() @ U1.T - r1).max())
        sp, smv = np.trace(r1 @ Sp).real, np.trace(r1 @ Sm).real
        bal = max(bal, abs(sp - smv)); low = min(low, sp - 2*ns)
        slack = min(slack, (sp - 2*ns)/gap - (1 - (psi @ r1 @ psi).real)); n_near += (sp - 2*ns) < 1e-3
    print("   1200 invariant states of the pair and the other system, mixed and entangled; %d within 1e-3 of the bound" % n_near)
    check(dev < 1e-10, "   the pair's reduced state is invariant in every one (largest deviation %.0e)" % dev)
    check(bal < 1e-10 and low > -1e-10, "   <S_+> = <S_-> and <S_+> >= 2 n_* in every one (least excess %.1e)" % low)
    check(slack > -1e-10, "   1 - <psi|rho_1|psi> <= (<S_+> - 2 n_*)/gap in every one")
    # a pure state of the whole, of even fermion number, in which the pair is maximally entangled with two levels of the
    # other system: the half-angle state and the least excited even state of the pair
    par16 = np.diag([(-1.0)**bin(i).count("1") for i in range(16)])
    k_ev = next(k for k in range(1, 16) if V[:, k] @ par16 @ V[:, k] > 1 - 1e-9)
    f0, f1 = np.eye(dE)[0], np.eye(dE)[1]; ent = (np.kron(psi, f0) + np.kron(V[:, k_ev], f1))/math.sqrt(2)
    check(abs((ent.conj() @ par @ ent).real - 1) < 1e-12 and abs(w[k_ev] - 1) < 1e-12,
          "   the entangled state has even fermion number; the even state above the half-angle state lies at Q = 1")
    sig = np.outer(ent, ent.conj()); rho = (sig + theta(sig))/2; r1 = ptrE(rho)
    check(np.trace(r1 @ Sp).real > 2*ns + 1e-3 and np.trace(r1 @ r1).real < 0.99,
          "   a pair entangled with the other system is mixed and lies above the bound (excess %.4f)" % (np.trace(r1 @ Sp).real - 2*ns))
    # plants: a state that is not invariant fails the invariance test, and a map that does not act on the
    # two systems separately does not keep the pair's reduced state invariant
    X = rng.normal(size=(D, 2)) + 1j*rng.normal(size=(D, 2)); sig = X @ dag(X); sig = (sig + par @ sig @ par)/2; sig /= np.trace(sig).real
    r1 = ptrE(sig); check(np.abs(U1 @ r1.conj() @ U1.T - r1).max() > 1e-3, "   plant: a state that is not invariant has a reduced state that is not")
    G = np.linalg.qr(rng.normal(size=(D, D)))[0]; G = G @ par @ G.T                      # a real orthogonal involution that mixes the two systems
    Ubad = G                                                                           # G K is antiunitary and squares to one
    rho = (sig + Ubad @ sig.conj() @ Ubad.T)/2; r1 = ptrE(rho)
    check(np.abs(Ubad @ rho.conj() @ Ubad.T - rho).max() < 1e-10 and np.abs(U1 @ r1.conj() @ U1.T - r1).max() > 1e-3,
          "   plant: under a map that mixes the two systems, an invariant state's reduced state is not invariant")

# 6. helicity phases: Theta a_+^(h) Theta^-1 = h a_-^(-h), Theta b_+^(h) Theta^-1 = -h b_-^(-h). The map then squares
# to (-1)^F, and a state it leaves invariant commutes with fermion parity. The bound uses only <S_+> = <S_->, so it
# holds as before.
print("=== helicity phases: Theta^2 = (-1)^F ===")
for P1, P2 in ((0.37, 0.71), (0.05, 0.95), (0.80, 0.20)):
    c, before, img, U = build([P1, P2], hel_phase=True); D = 256
    _, _, _, U0 = build([P1, P2])
    c1, before1, _, U1 = build([P1], hel_phase=True); _, _, _, U2 = build([P2], hel_phase=True)
    par = np.diag([(-1.0)**bin(i).count("1") for i in range(D)])
    check(np.abs(U @ U.T - np.eye(D)).max() < 1e-10 and max(np.abs(U @ c[j] @ U.T - img[j]).max() for j in range(8)) < 1e-10
          and np.abs(U @ U - par).max() < 1e-10,
          "P = %.2f, %.2f: with the helicity phases U carries each after-operator to its image and Theta^2 = (-1)^F" % (P1, P2))
    k = np.kron(U1, U2); check(min(np.abs(U - k).max(), np.abs(U + k).max()) < 1e-10, "   it acts on each momentum pair separately")
    check(np.abs(U - U0).max() > 0.5 and np.abs(U0 @ U0 - np.eye(D)).max() < 1e-10, "   plant: the first map differs from it and squares to one")
    Sp, Sm = S_ops(c1, before1); ns = (1 - math.sqrt(1 - P1))/2
    w, V = np.linalg.eigh((Sp + Sm)/2); psi = V[:, 0]; gap = w[1] - w[0]
    c2, before2, _, _ = build([P2]); w2, V2 = np.linalg.eigh(sum(S_ops(c2, before2))/2)
    sat = np.kron(psi, V2[:, 0]); rho_sat = np.outer(sat, sat)
    check(np.abs(U @ rho_sat @ U.T - rho_sat).max() < 1e-10, "   the product of half-angle states is invariant under it")
    dev = bal = 0.0; low = slack = 9.0; n_near = 0
    for trial in range(800):
        r = int(rng.integers(1, 6)); X = rng.normal(size=(D, r)) + 1j*rng.normal(size=(D, r))
        sig = X @ dag(X); sig = (sig + par @ sig @ par)/2; sig /= np.trace(sig).real
        rho = (sig + U @ sig.conj() @ U.T)/2
        eps = 10.0**(-(trial % 8)); rho = (1 - eps)*rho_sat + eps*rho
        r1 = ptr2(rho)
        dev = max(dev, np.abs(U1 @ r1.conj() @ U1.T - r1).max())
        sp, smv = np.trace(r1 @ Sp).real, np.trace(r1 @ Sm).real
        bal = max(bal, abs(sp - smv)); low = min(low, sp - 2*ns)
        slack = min(slack, (sp - 2*ns)/gap - (1 - (psi @ r1 @ psi).real)); n_near += (sp - 2*ns) < 1e-3
    print("   800 states invariant under it, mixed and correlated across the two pairs; %d of them within 1e-3 of the bound" % n_near)
    check(dev < 1e-10 and bal < 1e-10 and low > -1e-10 and slack > -1e-10,
          "   in every one the pair's reduced state is invariant, <S_+> = <S_-> >= 2 n_*, and the inequality holds")
    X = rng.normal(size=(D, 2)) + 1j*rng.normal(size=(D, 2)); sig = X @ dag(X); sig /= np.trace(sig).real
    rho = (sig + U @ sig.conj() @ U.T)/2
    check(np.abs(U @ rho.conj() @ U.T - rho).max() > 1e-3,
          "   plant: a state that mixes fermion parities, symmetrised once, is not invariant under it")

print("\nFAILED CHECKS: %d" % fails); sys.exit(1 if fails else 0)
