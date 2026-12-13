#!/usr/bin/env python3
"""Separate Ways v7, section 3.4 and Appendix A: the operator bound for bosons, and ceilings by field.

For a bosonic pair the crossing is a_- = c a_+ + s b_+^dag, b_- = c b_+ + s a_+^dag with c = cosh r,
s = sinh r, and P_B = sinh^2 r is the occupation the full sweep gives the in-vacuum. With
K_0 = N_+ + 1/2 and K_+ = a_+^dag b_+^dag (an su(1,1) algebra), Q = (N_+ + N_-)/2 = c^2 K_0 +
(c s/2)(K_+ + K_-) - 1/2, which a squeeze turns into c K_0 - 1/2. Its lowest eigenvalue is
(cosh r - 1)/2 = sinh^2(r/2) = (sqrt(1 + P_B) - 1)/2, simple, in the sector with equal occupation.
A real scalar crossing a radiation bang obeys chi'' + (x^2 + t^2) chi = 0 and has P_B = exp(-pi x^2).
"""
import cmath, math, sys
import numpy as np
from scipy.integrate import quad, solve_ivp
fails = 0
def check(ok, what):
    global fails
    print("   %-84s %s" % (what, "yes" if ok else "NO  <-- FAILED")); fails += (not ok)
dag = lambda A: A.conj().T

print("=== the bound on a truncated two-mode Fock space ===")
for r in (0.1, 0.4, 0.8, 1.2):
    d = 61
    lo = np.diag(np.sqrt(np.arange(1, d)), 1)
    a = np.kron(lo, np.eye(d)); b = np.kron(np.eye(d), lo)
    c, s = math.cosh(r), math.sinh(r)
    am = c*a + s*dag(b); bm = c*b + s*dag(a)
    Np = (dag(a) @ a + dag(b) @ b)/2; Nm = (dag(am) @ am + dag(bm) @ bm)/2; Q = (Np + Nm)/2
    idx = [n*d + n for n in range(d)]
    w, V = np.linalg.eigh(Q[np.ix_(idx, idx)])
    target = math.sinh(r/2)**2; PB = s*s
    check(abs(w[0] - target) < 1e-8 and abs(target - (math.sqrt(1 + PB) - 1)/2) < 1e-14,
          "r = %.1f: least eigenvalue %.6f = sinh^2(r/2) = (sqrt(1 + P_B) - 1)/2, P_B = %.4f" % (r, w[0], PB))
    check(abs(w[1] - w[0] - c) < 1e-6, "r = %.1f: within the sector of equal occupation the next level is higher by cosh r = %.4f" % (r, c))
    # the difference n_a - n_b is the same operator in both regions, so invariant states live in every
    # sector of it; the sector with one more quantum in one mode starts cosh(r)/2 above the bound, and
    # that, not cosh r, is the gap of Q on the whole space
    sect = lambda m: [(n + m)*d + n for n in range(d - m)]
    lows = [np.linalg.eigvalsh(Q[np.ix_(sect(m), sect(m))])[0] for m in (1, 2, 3)]
    check(abs(lows[0] - w[0] - c/2) < 1e-6 and lows[1] > lows[0] and lows[2] > lows[1],
          "r = %.1f: the least eigenvalue is simple, and the gap of Q is cosh(r)/2 = %.4f, set by the sector with one extra quantum" % (r, c/2))
    Dp = dag(a) @ a - dag(b) @ b; Dm = dag(am) @ am - dag(bm) @ bm
    keep = [na*d + nb for na in range(20) for nb in range(20)]
    check(np.abs((Dp - Dm)[np.ix_(keep, keep)]).max() < 1e-9, "r = %.1f: n_a - n_b is the same operator before and after" % r)
    check(abs(lows[0] - w[0] - c) > 0.3, "plant r = %.1f: cosh r is not the gap on the whole space" % r)
    v = np.zeros(d*d); v[idx] = V[:, 0]
    check(abs(v @ Np @ v - target) < 1e-8 and abs(v @ Nm @ v - target) < 1e-8, "r = %.1f: the minimiser has <N+> = <N-> = sinh^2(r/2)" % r)
    vac = np.zeros(d*d); vac[0] = 1
    check(vac @ Np @ vac < target and abs(vac @ Nm @ vac - PB) < 1e-10, "plant r = %.1f: the after-vacuum, not invariant, sits below the bound" % r)

print("\n=== a real scalar across a radiation bang ===")
def beta2(x, T=40.0):
    om = lambda t: math.sqrt(x*x + t*t)
    def mode(t):
        w = om(t); wp = t/w; wpp = 1/w - t*t/w**3
        W = w*math.sqrt(1 - wpp/(2*w**3) + 3*wp*wp/(4*w**4))
        f = cmath.exp(-0.5j*(t*w + x*x*math.asinh(t/x)))/math.sqrt(2*W)
        return f, (-1j*W - wp/(2*W))*f
    f0, fp0 = mode(-T)
    sol = solve_ivp(lambda t, y: [y[1], -(x*x + t*t)*y[0]], [-T, T], [f0, fp0], rtol=1e-11, atol=1e-13, method="DOP853")
    chi, chip = sol.y[0, -1], sol.y[1, -1]; f, fp = mode(T)
    beta = -(chi*fp - chip*f)/1j; alpha = (chi*np.conj(fp) - chip*np.conj(f))/1j
    return abs(beta)**2, abs(alpha)**2 - abs(beta)**2
for x in (0.3, 0.5, 0.8, 1.0, 1.3):
    b2, norm = beta2(x)
    check(abs(b2 - math.exp(-math.pi*x*x)) < 2e-4 and abs(norm - 1) < 1e-3, "x = %.1f: full sweep gives %.6f, exp(-pi x^2) = %.6f" % (x, b2, math.exp(-math.pi*x*x)))
check(abs(beta2(0.5)[0] - 0.9*math.exp(-math.pi*0.25)) > 1e-2, "plant: a value 10 per cent off is seen")

print("\n=== ceilings by field ===")
M_STAR, I_STAR = 491.6, 0.0127596673634
nF = lambda x: 0.5*math.exp(-math.pi*x*x)/(1 + math.sqrt(1 - math.exp(-math.pi*x*x)))
nB = lambda x: 0.5*math.exp(-math.pi*x*x)/(1 + math.sqrt(1 + math.exp(-math.pi*x*x)))
I_F = quad(lambda x: x*x*nF(x), 0, 12, epsabs=1e-14)[0]/math.sqrt(math.pi)
I_B = quad(lambda x: x*x*nB(x), 0, 12, epsabs=1e-14)[0]/math.sqrt(math.pi)
check(abs(I_F - I_STAR) < 1e-10, "fermion integral I_* = %.7f" % I_F)
print("   boson integral I_B = %.7f, %.3f of I_*" % (I_B, I_B/I_F))
check(all(nB(x) < nF(x) for x in np.linspace(0.01, 3, 300)), "the boson's bound lies below the fermion's at every momentum")
print("   n a^3 = (g/2)(M a_1/pi)^(3/2) I with g internal states, so the ceiling goes as (g I)^(-2/5):")
for name, g, I in (("Majorana fermion", 2, I_F), ("Dirac fermion", 4, I_F), ("real scalar", 1, I_B), ("complex scalar", 2, I_B)):
    print("   %-18s g = %d: ceiling %.1f PeV" % (name, g, M_STAR*(2*I_STAR/(g*I))**0.4))
print("\n=== the map squares to one when its two phases multiply to -1 ===")
# Theta a_+ Theta^-1 = lam a_-, Theta b_+ Theta^-1 = mu b_-, antilinear. On the span of (a_+, b_+, a_+^dag, b_+^dag)
# Theta acts as v -> T conj(v), so Theta^2 = T conj(T). Bosons: a_- = c a_+ + s b_+^dag, b_- = c b_+ + s a_+^dag,
# c^2 - s^2 = 1. Fermions: a_- = c a_+ + s b_+^dag, b_- = c b_+ - s a_+^dag, c^2 + s^2 = 1.
def theta_sq(lam, mu, c, s, boson):
    sg = 1 if boson else -1
    T = np.array([[lam*c, 0, 0, lam*s], [0, mu*c, sg*mu*s, 0],
                  [0, np.conj(lam)*s, np.conj(lam)*c, 0], [sg*np.conj(mu)*s, 0, 0, np.conj(mu)*c]]).T
    return T @ np.conj(T)
okB = okF = badB = badF = True
for r in (0.1, 0.4, 0.8, 1.2):
    cb, sb = math.cosh(r), math.sinh(r); cf, sf = math.cos(r), math.sin(r)
    for lam, mu in ((1j, 1j), (1, -1), (cmath.exp(0.7j), -cmath.exp(-0.7j))):
        okB &= np.allclose(theta_sq(lam, mu, cb, sb, True), np.eye(4)); okF &= np.allclose(theta_sq(lam, mu, cf, sf, False), np.eye(4))
    badB &= not np.allclose(theta_sq(1, 1, cb, sb, True), np.eye(4)); badF &= not np.allclose(theta_sq(1, 1, cf, sf, False), np.eye(4))
check(okB, "bosons: Theta^2 = 1 for (lam, mu) = (i, i), (1, -1) and a general pair with lam mu = -1")
check(okF, "fermions: the same condition, lam mu = -1 (Section 3.1 takes 1 and -1)")
check(badB and badF, "plant: with lam = mu = 1 the map does not square to one, for either statistics")

print("\nFAILED CHECKS: %d" % fails); sys.exit(1 if fails else 0)
