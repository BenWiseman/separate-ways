#!/usr/bin/env python3
"""Separate Ways v7, Section 3.5: every stable particle of spin 0, 1/2 or 1 that crosses the bang freely.

The inequality of Sections 3.1 and 3.4 holds for every free field of these spins, so each stable species makes at
least its least-excited number, (g/2)(M a_1/pi)^(3/2) I_min per comoving volume, and at fixed g I its density goes
as M^(5/2). A species whose field has ceiling M_*i therefore makes at least the share (M_i/M_*i)^(5/2) of the
observed dark matter, and the shares of all such species add to at most one.

Massive vectors. On g = a^2 eta the Maxwell term does not see the expansion in four dimensions and the mass term
sees it through a^2, so a transverse mode obeys A'' + (p^2 + M^2 a^2) A = 0, the scalar's equation of Section 3.4.
For a longitudinal wave along z the field strength E = F_03 obeys E'' - 2(a'/a) E' + (p^2 + M^2 a^2) E = 0, and with
a = a_1 eta, E = u' + p^2 eta u solves it for every solution u of the transverse equation. Far from the bang this
is u's two frequency parts times factors of equal size, so the longitudinal mode has the transverse modes' P_B; in
the units of Section 3.4 its canonical variable obeys phi'' + (x^2 + t^2 + 3x^2/(x^2 + t^2)^2) phi = 0, which the
script integrates through the bang. CPT sends A_mu(x) to -A_mu(-x), squares to one and, for linear polarizations
with the same real vector at p and -p, mixes none of the three modes; both mode equations are even in eta. So every
mode obeys the bound with n_*^B, and with g = 3 a vector's ceiling is 453.1 PeV; the transverse modes alone give
532.9 PeV. The potentials diverge at the bang, A_0 as eta^-2 and A_3 as eta^-1, while E stays finite.
"""
import cmath, math, sys
import numpy as np
import sympy as sp
from scipy.integrate import quad, solve_ivp

fails = 0
def check(ok, what):
    global fails
    print("   %-96s %s" % (what, "yes" if ok else "NO  <-- FAILED")); fails += (not ok)

print("=== a massive vector in conformal time: transverse modes ===")
eta, z, p, M, a1, m = sp.symbols("eta z p M a_1 m", positive=True)
a = sp.Function("a")(eta)
f = sp.Function("f")(eta)
def proca(D, A):
    """Proca's equations d_mu(sqrt(-g) F^{mu nu}) - M^2 sqrt(-g) A^nu = 0 on g = a^2 diag(-1, 1, ..., 1), with
    coordinates (eta, z, x_1, ...); returns each component divided by e^{ipz}."""
    X = [eta, z] + [sp.Symbol("x%d" % i, real=True) for i in range(1, D - 1)]
    ginv = sp.diag(*([-1] + [1]*(D - 1)))/a**2
    sqrtg = a**D
    F = [[sp.diff(A[n], X[m_]) - sp.diff(A[m_], X[n]) for n in range(D)] for m_ in range(D)]
    out = []
    for n in range(D):
        lhs = sum(sp.diff(sqrtg*ginv[m_, m_]*ginv[n, n]*F[m_][n], X[m_]) for m_ in range(D))
        out.append(sp.simplify((lhs - M**2*sqrtg*ginv[n, n]*A[n])/sp.exp(sp.I*p*z)))
    return out
def transverse(D):
    A = [sp.Integer(0)]*D
    A[2] = f*sp.exp(sp.I*p*z)
    return proca(D, A)
r4 = transverse(4)
target = sp.diff(f, eta, 2) + (p**2 + M**2*a**2)*f
check(sp.simplify(-r4[2] - target) == 0, "four dimensions: a transverse mode obeys A'' + (p^2 + M^2 a^2) A = 0")
check(all(sp.simplify(r4[n]) == 0 for n in (0, 1, 3)), "four dimensions: the time, longitudinal and other transverse equations are left at zero")
rad = sp.simplify(target.subs(a, a1*eta).doit())
check(sp.simplify(rad - (sp.diff(f, eta, 2) + (p**2 + M**2*a1**2*eta**2)*f)) == 0,
      "with a = a_1 eta it is the scalar's chi'' + (p^2 + M^2 a_1^2 eta^2) chi = 0 of Section 3.4")
r5 = transverse(5)
extra = sp.simplify(-r5[2]/a - target)
check(sp.simplify(extra - sp.diff(a, eta)/a*sp.diff(f, eta)) == 0,
      "plant: in five dimensions the Maxwell term sees the expansion, and a friction term (a'/a) A' appears")

print("\n=== the longitudinal mode ===")
A0f, A3f = sp.Function("A0")(eta), sp.Function("A3")(eta)
# coordinates are (eta, z, x_1, x_2): the longitudinal component of a wave along z is index 1
rl = proca(4, [A0f*sp.exp(sp.I*p*z), A3f*sp.exp(sp.I*p*z), 0, 0])
check(sp.simplify(rl[2]) == 0 and sp.simplify(rl[3]) == 0 and sp.simplify(rl[1]) != 0,
      "a longitudinal wave along z: only the time and z equations are not identically zero")
rl0 = rl[0].subs(a, a1*eta).doit(); rl3 = rl[1].subs(a, a1*eta).doit()
# eliminate A0 with the time equation, form E = A3' - i p A0, and test E's equation on solutions
A0s = sp.solve(rl0, A0f)[0]
A3pp = sp.solve(rl3.subs(A0f, A0s).doit(), sp.diff(A3f, eta, 2))[0]
def on_shell(expr):
    expr = expr.doit()
    for _ in range(3):
        expr = expr.subs(sp.Derivative(A3f, (eta, 3)), sp.diff(A3pp, eta)).subs(sp.Derivative(A3f, (eta, 2)), A3pp)
    return sp.simplify(expr)
E = sp.simplify((sp.diff(A3f, eta) - sp.I*p*A0f).subs(A0f, A0s))
Eeq = on_shell(sp.diff(E, eta, 2) - 2/eta*sp.diff(E, eta) + (p**2 + M**2*a1**2*eta**2)*E)
check(Eeq == 0, "from Proca's equations, E = F_03 obeys E'' - (2/eta)E' + (p^2 + M^2 a_1^2 eta^2)E = 0")
u = sp.Function("u")(eta)
upp = -(p**2 + m**2*eta**2)*u                      # m = M a_1
def on_u(expr):
    expr = expr.doit()
    for _ in range(3):
        expr = expr.subs(sp.Derivative(u, (eta, 3)), sp.diff(upp, eta)).subs(sp.Derivative(u, (eta, 2)), upp)
    return sp.simplify(expr)
lam = sp.Symbol("lam")
Eu = lambda c: sp.diff(u, eta) + c*eta*u
Lop = lambda F_: sp.diff(F_, eta, 2) - 2/eta*sp.diff(F_, eta) + (p**2 + m**2*eta**2)*F_
check(on_u(Lop(Eu(p**2))) == 0, "E = u' + p^2 eta u solves it for every solution u of the transverse equation")
check(sp.simplify(on_u(Lop(Eu(lam))) - 2*(p**2 - lam)*u/eta) == 0, "plant: E = u' + lam eta u leaves 2(p^2 - lam)u/eta, zero only for lam = p^2")
# the potentials, from the time and z equations: A_3 = -E'/(m^2 eta^2), A_0 = -i p E/(m^2 eta^2)
A3u = on_u(-sp.diff(Eu(p**2), eta)/(m**2*eta**2)); A0u = on_u(-sp.I*p*Eu(p**2)/(m**2*eta**2))
sub = {M: m/a1}
ok0 = on_u(rl0.subs(sub).subs({A0f: A0u, A3f: A3u})) == 0
ok3 = on_u(rl3.subs(sub).subs({A0f: A0u, A3f: A3u})) == 0
check(ok0 and ok3, "A_3 = u - p^2 u'/(m^2 eta) and A_0 = -i p (u' + p^2 eta u)/(m^2 eta^2) solve Proca's equations")
print("   at the bang E -> u'(0), finite, while A_3 ~ -p^2 u'(0)/(m^2 eta) and A_0 ~ -i p u'(0)/(m^2 eta^2);")
print("   u'(0) = 0 for both modes of a pair would make their Wronskian vanish, so the potentials diverge")
Ef = sp.Function("E")
def even(op):
    """True if op[G](eta) = (op[E])(-eta) for G(eta) = E(-eta): the equation keeps its form under eta -> -eta."""
    G = Ef(-eta)
    lhs = op(G).doit()
    rhs = op(Ef(eta)).subs(eta, -eta).doit()
    return sp.simplify(lhs - rhs) == 0
Lt = lambda F_: sp.diff(F_, eta, 2) + (p**2 + m**2*eta**2)*F_
Ll = lambda F_: sp.diff(F_, eta, 2) - 2/eta*sp.diff(F_, eta) + (p**2 + m**2*eta**2)*F_
Lbad = lambda F_: sp.diff(F_, eta, 2) - 2/eta*sp.diff(F_, eta) + (p**2 + m**2*eta**2 + m**3*eta)*F_
check(even(Lt) and even(Ll), "both mode equations keep their form under eta -> -eta")
check(not even(Lbad), "plant: a term odd in eta in the frequency breaks it")

print("\n=== the longitudinal mode crosses as the transverse ones do ===")
# units of Section 3.4: t = sqrt(M a_1) eta, x = p/sqrt(M a_1). phi = (m/omega) A_3 is the canonical variable.
tt, xx = sp.symbols("t x", positive=True)
zf = tt/sp.sqrt(xx**2 + tt**2)
check(sp.simplify(sp.diff(zf, tt, 2)/zf + 3*xx**2/(xx**2 + tt**2)**2) == 0,
      "phi = (m/omega) A obeys phi'' + (x^2 + t^2 + 3x^2/(x^2 + t^2)^2) phi = 0, regular at t = 0")
def sweep(x, bump=3.0, T=40.0):
    Om2 = lambda t: x*x + t*t + bump*x*x/(x*x + t*t)**2
    def mode(t, h=1e-4):
        wt = math.sqrt(Om2(t)); wp = (math.sqrt(Om2(t + h)) - math.sqrt(Om2(t - h)))/(2*h)
        wpp = (math.sqrt(Om2(t + h)) - 2*wt + math.sqrt(Om2(t - h)))/(h*h)
        W = wt*math.sqrt(1 - wpp/(2*wt**3) + 3*wp*wp/(4*wt**4))
        ph = quad(lambda s: math.sqrt(Om2(s)), 0, t, limit=400)[0]
        f_ = cmath.exp(-1j*ph)/math.sqrt(2*W)
        return f_, (-1j*W - wp/(2*W))*f_
    f0, fp0 = mode(-T)
    sol = solve_ivp(lambda t, y: [y[1], -Om2(t)*y[0]], [-T, T], [f0, fp0], rtol=1e-11, atol=1e-13, method="DOP853")
    c, cp = sol.y[0, -1], sol.y[1, -1]; f_, fp = mode(T)
    beta = -(c*fp - cp*f_)/1j; alpha = (c*np.conj(fp) - cp*np.conj(f_))/1j
    return abs(beta)**2, abs(alpha)**2 - abs(beta)**2
worst = 0.0; worst_plant = 1e9
for x in (0.2, 0.5, 0.8, 1.2):
    b2, nrm = sweep(x); b2p, _ = sweep(x, bump=2.0); P = math.exp(-math.pi*x*x)
    worst = max(worst, abs(b2 - P), abs(nrm - 1)); worst_plant = min(worst_plant, abs(b2p - P))
    print("   x = %.1f: longitudinal full sweep %.6f, exp(-pi x^2) = %.6f; with 2x^2 in place of 3x^2: %.6f" % (x, b2, P, b2p))
check(worst < 1e-6, "the longitudinal mode's full sweep is exp(-pi x^2) to 1e-6, its norm 1 to 1e-6")
check(worst_plant > 1e-3, "plant: with 2x^2/(x^2 + t^2)^2 in its equation the agreement fails")

print("\n=== the map on a vector's modes ===")
# Theta a_+ Theta^-1 = lam a_-, Theta b_+ Theta^-1 = mu b_-, antilinear; Theta^2 = T conj(T) on (a_+, b_+, a_+^dag,
# b_+^dag). A_mu -> -A_mu(-x) multiplies a scalar's map by -1 on each mode, which leaves lam mu, and Theta^2, alone.
def theta_sq(lam_, mu_, c, s):
    T = np.array([[lam_*c, 0, 0, lam_*s], [0, mu_*c, mu_*s, 0],
                  [0, np.conj(lam_)*s, np.conj(lam_)*c, 0], [np.conj(mu_)*s, 0, 0, np.conj(mu_)*c]]).T
    return T @ np.conj(T)
ok = bad = True
for r in (0.1, 0.4, 0.8, 1.2):
    c, s = math.cosh(r), math.sinh(r)
    for lam_, mu_ in ((1j, 1j), (1, -1), (cmath.exp(0.7j), -cmath.exp(-0.7j))):
        ok &= np.allclose(theta_sq(-lam_, -mu_, c, s), np.eye(4))
        bad &= not np.allclose(theta_sq(-lam_, mu_, c, s), np.eye(4))
check(ok, "a scalar's map times -1 still squares to one")
check(bad, "plant: changing the sign of one phase alone breaks it")
# the converse, which the text uses: a map that squares to one has lam mu = -1
grid = [cmath.exp(1j*k*math.pi/12) for k in range(24)]
agree = n_one = 0
for lam_ in grid:
    for mu_ in grid:
        one = np.allclose(theta_sq(lam_, mu_, math.cosh(0.6), math.sinh(0.6)), np.eye(4))
        n_one += one; agree += (one == (abs(lam_*mu_ + 1) < 1e-9))
check(agree == len(grid)**2 and n_one == len(grid), "over 576 pairs of phases the map squares to one exactly when lam mu = -1 (%d pairs)" % n_one)

print("\n=== ceilings by field, and the largest ===")
M_STAR, I_STAR = 491.6, 0.0127596673634
nF = lambda x: 0.5*math.exp(-math.pi*x*x)/(1 + math.sqrt(1 - math.exp(-math.pi*x*x)))
nB = lambda x: 0.5*math.exp(-math.pi*x*x)/(1 + math.sqrt(1 + math.exp(-math.pi*x*x)))
I_F = quad(lambda x: x*x*nF(x), 0, 12, epsabs=1e-14)[0]/math.sqrt(math.pi)
I_B = quad(lambda x: x*x*nB(x), 0, 12, epsabs=1e-14)[0]/math.sqrt(math.pi)
check(abs(I_F - I_STAR) < 1e-10 and abs(I_B - 0.0104279) < 1e-7, "I_* = %.7f and I_B = %.7f, as in v7_bosons.py" % (I_F, I_B))
ceil = lambda g, I: M_STAR*(2*I_STAR/(g*I))**0.4
FIELDS = (("real scalar", 1, I_B), ("complex scalar", 2, I_B), ("massive vector, all three modes", 3, I_B),
          ("massive vector, transverse modes", 2, I_B), ("Majorana fermion", 2, I_F), ("Dirac fermion", 4, I_F))
for name, g, I in FIELDS:
    print("   %-34s g = %d: ceiling %.1f PeV" % (name, g, ceil(g, I)))
MS = ceil(1, I_B)
check(max(FIELDS, key=lambda t_: ceil(t_[1], t_[2]))[0] == "real scalar" and abs(MS - 703.2) < 0.05, "the largest ceiling is the real scalar's, %.1f PeV" % MS)
check(abs(ceil(3, I_B) - 453.1) < 0.05, "a massive vector, all three modes at n_*^B: 453.1 PeV")
check(abs(ceil(2, I_B) - 532.9) < 0.05, "a vector's transverse modes alone give the complex scalar's 532.9 PeV, so its ceiling is no higher")
MPROTON = 0.938272                                   # GeV
print("   %.1f PeV is %.4g proton masses, about %.0f million" % (MS, MS*1e6/MPROTON, round(MS*1e6/MPROTON/1e6, -1)))
F13 = (1e13/(MS*1e6))**2.5
print("   a stable real scalar of 1e13 GeV needs a later entropy release by F = %.3g to fit, as the ceiling goes as F^(2/5)" % F13)
check(abs(ceil(1, I_B)*F13**0.4 - 1e7) < 1e-6, "with that F the real scalar's ceiling is 1e13 GeV")
Fall = {name: (1e7/ceil(g, I))**2.5 for name, g, I in FIELDS}
print("   the factor for each field: " + ", ".join("%s %.2g" % (k, v) for k, v in Fall.items()))
check(min(Fall.values()) == F13 and F13 > 2e10, "every other field needs a larger factor, so at least 2e10 for any of them")
print("   a two-body decay into light particles puts a line at half the mass, below %.1f PeV" % (MS/2))
check(abs(MS/2 - 351.6) < 0.05, "the highest line any of them can give is 351.6 PeV")

print("\n=== least shares of the dark matter, and their sum ===")
share = lambda Mi, g, I: (Mi/ceil(g, I))**2.5
s300 = share(300.0, 2, I_F); s100 = share(100.0, 1, I_B)
print("   a stable Majorana fermion of 300 PeV makes at least %.3f of the dark matter" % s300)
print("   a stable real scalar of 100 PeV makes at least %.4f of it" % s100)
check(abs(s300 - 0.291) < 0.001, "at least 29 per cent at 300 PeV")
s440 = share(440.0, 2, I_F)
rest = 1 - s440
other = ceil(2, I_F)*rest**0.4
print("   N1 at 440 PeV, the mass a line at 220 PeV gives, makes at least %.3f; another Majorana fermion must then be below %.1f PeV" % (s440, other))
check(0.7575 < s440 < 0.7585 and 278.5 < other < 279.0, "at least 75.8 per cent at 440 PeV, and another Majorana fermion below 279 PeV")
check(abs(share(other, 2, I_F) + s440 - 1) < 1e-12, "at that mass the two least shares add to one")
pair400 = 2*share(400.0, 2, I_F); pair300 = 2*share(300.0, 2, I_F)
print("   two stable Majorana species of 400 PeV: shares sum to %.2f; of 300 PeV: %.2f" % (pair400, pair300))
check(pair400 > 1 and pair300 < 1, "the sum rule excludes the first pair and allows the second")
check(2*share(300.0, 4, I_F) > 1, "plant: counted as Dirac fermions, with twice the states, the 300 PeV pair would be excluded")

print("\nFAILED CHECKS: %d" % fails); sys.exit(1 if fails else 0)
