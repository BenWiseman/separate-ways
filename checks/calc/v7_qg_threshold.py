#!/usr/bin/env python3
"""Separate Ways v7: quadratic gravity's massive spin-2 state and the N1 pair threshold.

Quadratic gravity's propagator (Boyle, Turok and Vaibhav, their Eqs. 2 and 3) carries, beside the massless graviton,
a massive spin-2 ghost -P2/(k^2 - M2^2) of mass M2 = f2 M_P/sqrt2, and a massive spin-0 state of mass M0 = f0 M_P/sqrt2.
With L = -h T/M_P the massive spin-2 couples to T^{mu nu} as the graviton does, and the spin-0 state couples to the
trace as sigma T/(sqrt6 M_P). The published rate and ours join the limits k^2 << M2^2 and k^2 >> M2^2; neither keeps
the pole at k^2 = M2^2, which a plasma coming down from the bang passes through.

The pole is treated as an ordinary unstable particle's: the plasma makes it and it decays. The cross-section,
|1/(s - M^2 -+ i M Gamma)|^2, is the same for the anti-time-ordered ghost Boyle, Turok and Vaibhav describe; whether
the plasma treats it the same way, when it outlives the universe's age, is the assumption (section 6).

1. Widths. The width into a fermion pair is computed from Dirac traces with the massive spin-2 polarization sum and
   compared with M^3/(160 pi M_P^2) beta^3 (1 + 8r/3), r = m^2/M^2, per Dirac pair (half for a Majorana pair); the
   scalar and vector widths are computed the same way and give the ratios 1 : 6 : 12.
2. The pole's yield. In the narrow-width limit and Maxwell-Boltzmann statistics the N1 made through the pole per unit
   time and volume is 2 Gamma_N (Gamma_SM/Gamma) n_eq K1/K2; quantum statistics multiply the yield by 1.30, checked
   against the Einstein rate's own ratio of quantum to Boltzmann coefficients. In Maxwell-Boltzmann statistics the
   yield is checked against the Einstein rate alpha T^8/M_P^4 carried through the pole.
3. Just above the threshold the pole's inverse decays may make no more than the least-excited state leaves.
4. Below the threshold, M2 < 2 M_N, the pole cannot make N1 pairs. The plasma's N1 then come only from s > 4 M_N^2,
   where the spin-2 term nearly cancels the graviton, and that yield is integrated directly.
5. The spin-0 state couples to N1 through its mass, to the Higgs through (1 - 6 xi) and to the gauge fields through
   the trace anomaly; its pole is treated the same way, and below two N1 its off-shell yield is integrated with the
   full spin-0 propagator.
6. The ghost's lifetime, against Boyle, Turok and Vaibhav's statement that it decays within about a Planck time, and
   against the universe's age when the pole makes its N1.
7. Free crossing. With the state below two N1, M2 < 1e9 GeV lies far below the 1.87e13 GeV at which the crossing ends
   (H = M), so through the whole crossing the exchange has its Weyl form; the elastic collisions and annihilations the
   crossing's N1, of momentum x (M H)^(1/2), meet there are integrated.
8. If the ghost forms a population, as an ordinary particle would, the plasma also makes it by scattering far above its
   mass, at its rate for gravitons; below the threshold these ghosts decay at about 3 TeV and release entropy, and
   above it their decays add N1 and narrow the window of section 3. The entropy goes as T_max M2^(-1/2), so the
   plasma's highest temperature and the ghost's mass limit each other. The crossing makes such a ghost too: each of
   its two helicity-2 states crosses as a real scalar of mass M2, up to a factor of order one, and the inequality of
   Section 3.4 sets the least number it makes, whatever the plasma did.
9. If the ghost is not an ordinary particle. Every treatment of it (an ordinary unstable particle, the anti-time-ordered
   ghost, a fakeon) gives |1/(s - M2^2)|^2 away from the pole, and a cross-section is never negative, so the collisions
   outside a window around the pole bound every treatment's yield from below. The expansion defines a pair's energy
   only to (H M2)^(1/2), far more than the width, so the window is a few times that. The integral runs in
   sqrt s - M2, and with the Breit-Wigner across the pole it gives back the yield of section 2; the colliding pairs'
   quantum statistics enter inside the cut integral over temperature. An N1 pair made more than a few spreads from
   the pole has an invariant mass that no ghost on its pole can give it, and there a driven oscillator whose frequency
   drifts at the rate sigma^2 changes the static response by about 5 (sigma/delta)^4. Time reversal maps the retarded
   oscillator onto the advanced one, and the two differ by a free oscillation at M2, which makes pairs only on the pole.
10. The spin-0 state's quanta. The plasma makes them through the trace anomaly at an axion's rate with
   f_a = sqrt6 M_P (Salvio, Strumia and Xue; Graf and Steffen), and the crossing makes them as it makes any real
   scalar. Above two N1 their decays make N1 pairs; below, they release entropy.
11. The spin-0 field. The plasma's running couplings make eps - 3p = c eps, and a Higgs with coupling xi to R adds
   -(1 - 6 xi) H^2 <h^2> = -(1 - 6 xi)(T/M_P)^2 eps/9 as the plasma cools; the trace drives the spin-0 state as a
   field, and the Higgs term holds it near -(1 - 6 xi)(T/M_P)^2/(6 sqrt6) M_P. The vacuum's trace anomaly adds its
   Euler term, -(a/2 pi^2)(H/M_P)^2 to c, with a = 1012/360 for the model's matter, which holds the field near
   -0.17 (T/M_P)^4 M_P and dies away long before H = M0. The same anomaly carries the energy (3a/8 pi^2) H^4, which
   ends the radiation solution at 0.88 M_P; the field therefore starts at 1e18 GeV, where that energy changes H^2 by
   1.2 per cent and is kept in H. CPT fixes the motion in a radiation bang and leaves the field's starting value
   free; above 1e18 GeV that motion is an assumption about the bang. At the next order the plasmon term lowers c and
   the Higgs's thermal mass lowers <h^2>. As for N1, the least-excited value, which leaves the least oscillation,
   sets the conditions, and other values, and offsets from it, are shown beside it. Gravity's own fields, which add
   196/45 to a if they are quantised, and a = 0 move the least-excited threshold by under 0.01 per cent and the zero
   start's by tens of per cent. Its oscillation decays as the quanta do, into N1 pairs above two N1 and into entropy
   below.
12. Thermal masses. An estimate of how the Standard Model's thermal masses lower the pole's yield and the yield of
   the collisions far from it, with each channel's factor inside its own quantum-statistics integral, and how the
   far yield falls for a plasma that never passed a given temperature.
13. A dressed fakeon. Anselmi's dressed propagator for a fakeon (his Eq. 5.2), with an energy resolution dE, weighs
   the static rate by (e^2/(e^2 + dE^2/4))^2 at sqrt s = M2 + e; with dE = (H M2)^(1/2), the finest energy the
   expansion allows a pair at rest, it is summed as in section 9, with and without thermal masses. Put through the
   drift as half a retarded and half an advanced oscillator damped at dE/2, its squared response summed over the
   passage keeps the static total. A moving pair's resolution is (E/sqrt s)^(1/2) times coarser, and the plasma's
   damping of the colliding particles blurs the pair's energy further; both set dE, and with it the fakeon's yield and
   how far from the pole the treatments agree. Without a resolution, the width alone in the propagator gives half the
   pole's yield.
"""
import math, sys
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import k1, kn
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from v6_bath import MP, GSTAR, RHO_OVER_S, C
from v7_both_sources import ALPHA, M_STAR

fails = 0
def check(ok, what):
    global fails
    print("   %-104s %s" % (what, "yes" if ok else "NO  <-- FAILED")); fails += (not ok)

CH = math.sqrt(math.pi**2*GSTAR/90)            # H = CH T^2/M_P
SC = 2*math.pi**2/45*GSTAR                     # s = SC T^3;  SC*CH = C/3
HBAR, CLIGHT = 6.582119569e-25, 2.99792458e8   # GeV s, m/s
Y_NEED = lambda M: RHO_OVER_S/M
SHARE = lambda M: (M/M_STAR)**2.5              # the crossing's share in the least-excited state

print("=== 1. widths of a massive spin-2 state coupled as h T/M_P, from traces ===")
g = np.diag([1., -1., -1., -1.])
I2, Z2 = np.eye(2), np.zeros((2, 2))
pauli = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
gam = [np.block([[I2, Z2], [Z2, -I2]]).astype(complex)] + [np.block([[Z2, s], [-s, Z2]]) for s in pauli]
slash = lambda p: sum(g[m, m]*p[m]*gam[m] for m in range(4))          # gamma^mu p_mu, p with upper index
def pols(trace_plant=False):
    """Five real symmetric traceless spatial tensors, orthonormal: the spin-2 polarizations at rest (upper indices)."""
    out = []
    def up(a):
        t = np.zeros((4, 4)); t[1:, 1:] = a; return t
    a = np.zeros((3, 3)); a[0, 0], a[1, 1] = 2**-0.5, -2**-0.5; out.append(up(a))
    for i, j in ((0, 1), (0, 2), (1, 2)):
        a = np.zeros((3, 3)); a[i, j] = a[j, i] = 2**-0.5; out.append(up(a))
    out.append(up(np.eye(3)/3**0.5 if trace_plant else np.diag([1., 1., -2.])/6**0.5))
    return out
low = lambda e: g @ e @ g
def width_dirac(beta, M=1.0, trace_plant=False):
    m = 0.5*M*math.sqrt(1 - beta*beta); p = 0.5*M*beta
    p1 = np.array([M/2, 0, 0, p]); p2 = np.array([M/2, 0, 0, -p]); q = p1 - p2
    tot = 0.0
    for e in pols(trace_plant):
        el = low(e)
        G = sum(el[a, b]*(gam[a]*q[b] + gam[b]*q[a]) for a in range(4) for b in range(4))
        Gbar = gam[0] @ G.conj().T @ gam[0]
        tot += np.trace((slash(p1) + m*np.eye(4)) @ G @ (slash(p2) - m*np.eye(4)) @ Gbar).real/16
    return tot/5*beta/(16*math.pi*M)
def width_scalar(M=1.0):
    p1 = np.array([M/2, 0, 0, M/2]); p2 = np.array([M/2, 0, 0, -M/2]); tot = 0.0
    for e in pols():
        el = low(e); T = np.outer(p1, p2) + np.outer(p2, p1)
        tot += np.sum(el*T)**2
    return tot/5/(16*math.pi*M)/2
def width_vector(M=1.0):
    k1v = np.array([M/2, 0, 0, M/2]); k2v = np.array([M/2, 0, 0, -M/2]); tot = 0.0
    E = [np.array([0, 1., 0, 0]), np.array([0, 0, 1., 0])]
    for e in pols():
        el = low(e)
        for e1 in E:
            for e2 in E:
                F1 = np.outer(k1v, e1) - np.outer(e1, k1v); F2 = np.outer(k2v, e2) - np.outer(e2, k2v)
                T = F1 @ g @ F2.T + F2 @ g @ F1.T
                tot += np.sum(el*T)**2
    return tot/5/(16*math.pi*M)/2
hlz = lambda beta: beta**3*(1 + 8*(1 - beta*beta)/12)/(160*math.pi)
worst = max(abs(width_dirac(b)/hlz(b) - 1) for b in (0.05, 0.2, 0.5, 0.8, 0.999999))
check(worst < 1e-10, "Dirac pair: Gamma = M^3/(160 pi M_P^2) beta^3 (1 + 8r/3), to 1e-10 from beta = 0.05 to 1")
bad = max(abs(width_dirac(b, trace_plant=True)/hlz(b) - 1) for b in (0.2, 0.5, 0.8))
check(bad > 1e-2, "plant: with a trace part in place of one polarization the form fails")
ws, wd, wv = width_scalar(), width_dirac(1.0 - 1e-12), width_vector()
print("   massless widths x pi M_P^2/M^3: real scalar 1/%.1f, Dirac 1/%.1f, vector 1/%.1f" % (1/(ws*math.pi), 1/(wd*math.pi), 1/(wv*math.pi)))
check(abs(ws*960*math.pi - 1) < 1e-9 and abs(wv*80*math.pi - 1) < 1e-9, "real scalar M^3/(960 pi M_P^2), vector M^3/(80 pi M_P^2): the ratios 1 : 6 : 12")

A_S, A_D, A_V = 1/(960*math.pi), 1/(160*math.pi), 1/(80*math.pi)
A_SM = 4*A_S + 22.5*A_D + 12*A_V                     # 4 real scalars, 45 Weyl fermions, 12 vectors
A_N = A_D/2                                          # one Majorana N1, massless
gam2 = lambda M, a=A_SM + A_N: a*M**3/MP**2          # total width with a massless N1 (the Einstein route below)
gam_SM = lambda M: A_SM*M**3/MP**2                   # width into the Standard Model
def gam_N(M2, MN, x=None):
    """Width into an N1 pair; x = M2/(2 M_N) - 1, when given, sets beta without cancellation near the threshold."""
    b = math.sqrt(max(0.0, 1 - 4*MN*MN/(M2*M2))) if x is None else math.sqrt(2*x + x*x)/(1 + x)
    return 0.5*b**3*(1 + 8*MN*MN/(3*M2*M2))*A_D*M2**3/MP**2
gam_tot = lambda M2, MN, x=None: gam_SM(M2) + gam_N(M2, MN, x)

print("\n=== 2. N1 made on the spin-2 pole ===")
# Quantum statistics. The plasma makes the state on its pole by inverse decays a b -> X. With Bose-Einstein or
# Fermi-Dirac initial states the rate weighs <f(E_a) f(E_b)>, averaged over the decay, isotropic in the rest frame,
# E_a,b = (E_P +- P c)/2, in place of e^(-E_P/T). With u = M/T and q = P/M the yield carries
# int du u^4 int dq q^2 (1 + q^2)^(-1/2) <f f>, which is 3 pi/2 for Maxwell-Boltzmann; Q is the ratio. It depends on
# neither mass, so it multiplies every pole yield. Closed forms: f_B(x) f_B(y) = f_B(x+y) (1 + f_B(x) + f_B(y)) and
# f_F(x) f_F(y) = f_B(x+y) (1 - f_F(x) - f_F(y)).
def ff_num(a, b, sgn):
    """<f(y) f(E - y)> over the decay angle, y uniform from a to b, E = a + b (units of T); sgn +1 Bose, -1 Fermi"""
    f = lambda y: 1/(math.exp(y) - sgn)
    E, P = a + b, b - a
    return 0.5*quad(lambda c: f(0.5*(E + P*c))*f(0.5*(E - P*c)), -1, 1, epsabs=0, epsrel=1e-11)[0]
def ff_closed(a, b, sgn):
    E, P = a + b, b - a
    fB = math.exp(-E)/(-math.expm1(-E))
    if sgn == 1:
        return fB*(1 + 2/P*math.log(math.expm1(-b)/math.expm1(-a)))
    return fB*(1 - 2/P*math.log((1 + math.exp(-a))/(1 + math.exp(-b))))
worst_ff = max(abs(ff_closed(a, b, s)/ff_num(a, b, s) - 1) for a, b in ((0.1, 0.4), (0.05, 2.95), (3.0, 7.0)) for s in (1, -1))
check(worst_ff < 1e-8, "the closed forms of <f f> match the angular average to 1e-8")
def Q_stat(sgn, power=4):
    """the decaying state at rest has P = M q; its decay products carry a = u/(2(w + q)) and b = u (w + q)/2.
    power 4 weighs u = M/T as a yield from the bang down does; power 7 as the Einstein rate's alpha does (sigma ~ s)"""
    def inner(u):
        if sgn == 0:
            return quad(lambda q: q*q/math.sqrt(1 + q*q)*math.exp(-u*math.sqrt(1 + q*q)), 0, np.inf, limit=200)[0]
        def g(q):
            w = math.sqrt(1 + q*q)
            return q*q/w*ff_closed(u/(2*(w + q)), u*(w + q)/2, sgn)
        return quad(g, 0, np.inf, limit=200)[0]
    norm = quad(lambda u: u**(power - 1)*k1(u), 0, 90, limit=300, epsrel=1e-10)[0]
    return quad(lambda u: u**power*inner(u), 0, 90, limit=300, epsrel=1e-10)[0]/norm
mix = lambda qb, qf: (4*A_S*qb + 22.5*A_D*qf + 12*A_V*qb)/A_SM
Q_MB, Q_B, Q_F = Q_stat(0), Q_stat(1), Q_stat(-1)
Q_EFF = mix(Q_B, Q_F)
print("   inverse decays with quantum statistics, against Maxwell-Boltzmann: boson pairs %.4f, fermion pairs %.4f; "
      "weighted by the Standard Model's widths %.4f" % (Q_B, Q_F, Q_EFF))
check(abs(Q_MB - 1) < 1e-7, "with Maxwell-Boltzmann statistics the factor is 1")
check(1.25 < Q_EFF < 1.35, "quantum statistics raise the pole's yield %.2f times" % Q_EFF)
# the same statistics with the Einstein rate's weighting must give the ratio of its two coefficients, 1.2027e-2 with
# quantum statistics against 1.1560e-2 (v6_grav_rate.py, from helicity amplitudes)
q7 = mix(Q_stat(1, 7), Q_stat(-1, 7))
print("   with the Einstein rate's weighting the same statistics give %.5f; its coefficients give %.5f" % (q7, ALPHA/1.1560e-2))
check(abs(q7/(ALPHA/1.1560e-2) - 1) < 2e-4, "the statistics reproduce the Einstein rate's quantum-to-Boltzmann ratio")
check(abs(mix(Q_stat(0, 7), Q_stat(0, 7))/(ALPHA/1.1560e-2) - 1) > 1e-2, "plant: with Maxwell-Boltzmann pairs that ratio fails")
# Where the pole's N1 are made. With quantum pairs the yield weighs u^4 <f f> in place of u^3 K1(u). The share of it
# made where M2/T exceeds u gives the temperatures that make the yield (section 6) and the cut the expansion's spread
# puts on the integral over temperature (section 9).
def _inner_q(u, sgn):
    if sgn == 0:
        return quad(lambda q: q*q/math.sqrt(1 + q*q)*math.exp(-u*math.sqrt(1 + q*q)), 0, np.inf, limit=200)[0]
    def g(q):
        w = math.sqrt(1 + q*q)
        return q*q/w*ff_closed(u/(2*(w + q)), u*(w + q)/2, sgn)
    return quad(g, 0, np.inf, limit=200)[0]
_LV = np.linspace(math.log(1e-5), math.log(250.0), 2400)
def _above(sgn):
    fv = np.array([math.exp(l)**5*_inner_q(math.exp(l), sgn) for l in _LV])     # u^4 <f f> du = u^5 <f f> d ln u
    seg = 0.5*(fv[1:] + fv[:-1])*np.diff(_LV)
    return np.concatenate([np.cumsum(seg[::-1])[::-1], [0.0]])
_AQ = mix(_above(1), _above(-1))/(1.5*math.pi)/Q_EFF          # share of the pole's yield made where M2/T > u
_AM = _above(0)/(1.5*math.pi)                                 # the same with Maxwell-Boltzmann pairs
def W_Q(u, tab=None):
    tab = _AQ if tab is None else tab
    if u <= 1e-5: return float(tab[0])
    if u >= 250.0: return 0.0
    return float(np.interp(math.log(u), _LV, tab))
check(abs(_AQ[0] - 1) < 1e-5 and abs(_AM[0] - 1) < 1e-5, "the tables of where the yield is made add up to the whole, with quantum and with Maxwell-Boltzmann pairs")
def Y_pole(M2, MN, fakeon=False, scale=1.0, x=None, stats=True):
    """Narrow width: N1 per unit volume and time 2 Gamma_N (Gamma_SM/Gamma) 5 M2^2 T K1(M2/T)/(2 pi^2) for
    Maxwell-Boltzmann statistics, integrated with dY/dT = -R/(s H T) from the bang down:
    int T^-5 K1(M2/T) dT = (3 pi/2) M2^-4; quantum statistics multiply it by Q_EFF."""
    GN, GSM = scale*gam_N(M2, MN, x), scale*gam_SM(M2)
    y = 2*GN*(GSM/(GSM + GN))*5/(2*math.pi**2)*MP/(C/3)/M2**2*1.5*math.pi*(Q_EFF if stats else 1.0)
    return 0.5*y if fakeon else y
check(abs(quad(lambda u: u**3*k1(u), 0, 80)[0] - 1.5*math.pi) < 1e-9, "int u^3 K1(u) du = 3 pi/2")
# the same pole carried through the paper's Einstein rate: sigma_E(s) = c s/M_P^4 with alpha = 24 c/pi^4 in
# Maxwell-Boltzmann statistics (checked below), times |M2^2/(s - M2^2 + i M2 Gamma)|^2 -> pi M2^3/Gamma delta(s - M2^2).
# The vacuum cross-section is the Maxwell-Boltzmann one: v6_grav_rate.py prints alpha = 1.1560e-2 there (Table B.2),
# 1.2027e-2 with quantum statistics, which weigh u^6 K1(u) where the pole's yield weighs u^3 K1(u).
ALPHA_MB = 1.1560e-2
c_vac = ALPHA_MB*math.pi**4/24
R_E = lambda T, c=c_vac: T/(32*math.pi**4)*quad(lambda u: 2*T**2*u*(c*(T*u)**2)*(T*u)**3*k1(u), 0, 60, limit=200)[0]
check(abs(R_E(1.0)/ALPHA_MB - 1) < 1e-9, "the rate alpha T^8/M_P^4 is (T/32 pi^4) int ds sigma s^(3/2) K1 with sigma = (alpha pi^4/24) s/M_P^4")
check(abs(R_E(1.0, c=ALPHA_MB*math.pi**4/12)/ALPHA_MB - 1) > 0.5, "plant: with alpha pi^4/12 it is twice the rate")
def Y_pole_einstein(M2, scale=1.0, alpha=ALPHA_MB):
    G = scale*gam2(M2)
    return (3*alpha/C)*3*math.pi**2*M2**4/(1536*G*MP**3)
F2_PUB = 7e-5                                        # the published bound (Boyle, Turok and Vaibhav)
M2s = F2_PUB*MP/math.sqrt(2)
yb, ya = Y_pole(M2s, M_STAR, stats=False), Y_pole_einstein(M2s)
print("   f2 = 7.0e-5, the published bound: M2 = %.3e GeV, width %.3e GeV, Gamma/M %.2e, N1 pairs %.2f per cent of decays"
      % (M2s, gam_tot(M2s, M_STAR), gam_tot(M2s, M_STAR)/M2s, 100*gam_N(M2s, M_STAR)/gam_tot(M2s, M_STAR)))
print("   Maxwell-Boltzmann yield on the pole: %.5e from the widths, %.5e through the Einstein rate (ratio %.6f)" % (yb, ya, ya/yb))
check(abs(ya/yb - 1) < 1e-3, "in Maxwell-Boltzmann statistics the two routes to the pole's yield agree to 1e-3")
r_plant = Y_pole_einstein(M2s, scale=2.0)/Y_pole(M2s, M_STAR, scale=2.0, stats=False)
check(abs(r_plant/(ya/yb) - 0.25) < 1e-9 and abs(r_plant - 1) > 0.5, "plant: widths twice as large, as a coupling 2^(1/2) times too strong gives, move the routes apart by a factor 4")
yb = Y_pole(M2s, M_STAR)
print("   with quantum statistics the pole's yield is %.3e" % yb)
over = yb/Y_NEED(M_STAR)
over_mb = Y_pole(M2s, M_STAR, stats=False)/Y_NEED(M_STAR)
print("   needed at 491.6 PeV: %.3e, so the pole makes %.3e times the dark matter (%.3e in Maxwell-Boltzmann statistics)"
      % (Y_NEED(M_STAR), over, over_mb))
check(abs(over/over_mb/Q_EFF - 1) < 1e-9 and 1.0e9 < over < 1.15e9, "at the published bound, f2 = 7e-5, the pole makes 1.1e9 times the dark matter")
coef = yb/(M2s/MP)
coef_mb = Y_pole(M2s, M_STAR, stats=False)/(M2s/MP)
print("   far above threshold the yield is %.3e M2/M_P = %.3e f2 (%.3e f2 in Maxwell-Boltzmann statistics)"
      % (coef, coef/math.sqrt(2), coef_mb/math.sqrt(2)))
check(abs(coef_mb/math.sqrt(2)/1.04e-5 - 1) < 0.005 and abs(coef/coef_mb/Q_EFF - 1) < 1e-9,
      "far above threshold the pole's yield is %.2e f2 beta^3 (1 + 8 M_N^2/3 M2^2), Q times 1.04e-5" % (coef/math.sqrt(2)))
MN_fit = brentq(lambda MN: Y_pole(M2s, MN) - Y_NEED(MN)*(1 - SHARE(MN)), 1e-3, 1e8)
mass_coef = RHO_OVER_S/(coef/math.sqrt(2))
print("   where the pole makes the dark matter far above threshold, N1 weighs %.3e GeV/f2" % mass_coef)
check(abs(MN_fit/(mass_coef/F2_PUB) - 1) < 1e-3,
      "at the published bound the pole alone gives the measured abundance for an N1 of %.2f GeV, %.1e GeV/f2" % (MN_fit, mass_coef))

print("\n=== 3. just above the threshold: the largest spin-2 mass each N1 mass allows ===")
print("   (the crossing in the least-excited state makes (M/M_*)^(5/2); the pole's inverse decays must make no more than the")
print("   rest; scattering above M2, section 8, only adds N1 and narrows the window further)")
def m2_max(MN, extra=0.0):
    """extra: N1 yield per unit beta^3 (1 + 8 M_N^2/3 M2^2) from states made by scattering (section 8)"""
    need = Y_NEED(MN)*(1 - SHARE(MN))
    def f(lx):
        x = math.exp(lx); b = math.sqrt(2*x + x*x)/(1 + x)
        return math.log((Y_pole(2*MN*(1 + x), MN, x=x) + extra*b**3*(1 + 2*(1 - b*b)/3))/need)
    return 2*MN*(1 + math.exp(brentq(f, -40, 40, xtol=1e-12)))
print("   M_N (PeV)   M2 max/2M_N - 1   f2 max")
rows = {}
for MN in (1e6, 1e7, 1e8, 3e8, 4.4e8, 4.8e8):
    a = m2_max(MN)
    rows[MN] = (a,)
    print("   %-11.1f %-17.3e %-14.3e" % (MN/1e6, a/(2*MN) - 1, math.sqrt(2)*a/MP))
f_thr = lambda MN: 2*math.sqrt(2)*MN/MP
print("   threshold couplings 2 sqrt2 M_N/M_P: %.3e at 491.6 PeV, %.3e at 440 PeV" % (f_thr(M_STAR), f_thr(4.4e8)))
check(abs(f_thr(M_STAR) - 5.71e-10) < 5e-13 and abs(f_thr(4.4e8) - 5.11e-10) < 5e-13, "f2 < 5.71e-10 puts the state below two N1 at 491.6 PeV, f2 < 5.11e-10 at 440 PeV")
x440 = rows[4.4e8][0]/(2*4.4e8) - 1
check(3e-4 < x440 < 6e-4, "for a 440 PeV N1 the state may lie at most %.3f per cent above 880 PeV" % (100*x440))
I440 = (M_STAR/4.4e8)**2.5
print("   below 880 PeV the crossing must make all of a 440 PeV N1's dark matter, which takes a state with I = %.3f I_*" % I440)
check(abs(I440 - 1.32) < 0.005, "a 440 PeV N1 made by the crossing alone needs I = 1.32 I_*, a more excited state than the least")
check(abs(100*SHARE(4.4e8) - 75.8) < 0.05 and abs(Y_pole(rows[4.4e8][0], 4.4e8, x=x440)/(Y_NEED(4.4e8)*(1 - SHARE(4.4e8))) - 1) < 1e-6,
      "at the edge of the window for 440 PeV the least-excited state makes 75.8 per cent and the pole the rest")
# a check that the window is set by the p-wave threshold: with beta in place of beta^3 it would be far narrower
def m2_max_swave(MN):
    need = Y_NEED(MN)*(1 - SHARE(MN))
    def f(lx):
        x = math.exp(lx); M2 = 2*MN*(1 + x); b = math.sqrt(2*x + x*x)/(1 + x)
        return math.log(Y_pole(M2, MN, x=x)*b**-2/need)
    return 2*MN*(1 + math.exp(brentq(f, -40, 40, xtol=1e-12)))
check(m2_max_swave(4.4e8)/(2*4.4e8) - 1 < 1e-5, "plant: an s-wave decay would leave a window below 1e-5")
# the largest coupling over all N1 masses: below some mass the pole itself can make the dark matter
f2max = lambda MN: math.sqrt(2)*m2_max(MN)/MP
M_low = math.exp(brentq(lambda lm: f2max(math.exp(lm)) - f_thr(M_STAR), math.log(1e3), math.log(1e7)))
grid = np.exp(np.linspace(math.log(1.001*M_low), math.log(0.9999*M_STAR), 240))
f2_worst = max(f2max(m) for m in grid)
print("   the largest coupling exceeds 5.71e-10 only for N1 below %.3f PeV; from there to the ceiling it is at most %.4e"
      % (M_low/1e6, f2_worst))
check(f2_worst < 5.715e-10 and 0.05e6 < M_low < 0.1e6,
      "for every N1 from %.2f PeV up to the ceiling the coupling must stay below 5.71e-10" % (M_low/1e6))

print("\n=== 4. below the threshold the plasma makes almost no N1 ===")
# sigma(s) = sigma_E(s) F(s) Phi(s), F = M2^4/(s - M2^2)^2, Phi = beta^3 (1 + 8r/3) at invariant mass sqrt s; with T
# from the bang down, int T^-5 K1(sqrt s/T) dT = (3 pi/2) s^-2, so Y = (3 pi/2)/(32 pi^4 (C/3)) M_P int ds sigma s^-1/2
def Y_below(MN, M2, phi=True):
    """x = s/(4 M_N^2) = 1 + t^2 removes the (x - 1)^(-1/2) end point; the integral is split where F peaks."""
    mu2 = M2*M2/(4*MN*MN); d = 1 - mu2
    def integrand(t):
        x = 1 + t*t
        F = mu2*mu2/(t*t + d)**2
        P = (t*t/x)**1.5*(1 + 2/(3*x)) if phi else 1.0
        return math.sqrt(x)*F*P*2*t
    w = math.sqrt(d)
    edges = sorted(set([0.0] + [k*w for k in (0.1, 1, 10, 100) if k*w < 1] + [1.0]))
    J = sum(quad(integrand, lo, hi, limit=400, epsrel=1e-10)[0] for lo, hi in zip(edges[:-1], edges[1:]))
    J += quad(integrand, 1.0, np.inf, limit=400)[0]
    return 1.5*math.pi/(32*math.pi**4*(C/3))*MP*c_vac*Q_EFF/MP**4*(4*MN*MN)**1.5*J
for MN in (4.4e8, M_STAR):
    for frac in (0.5, 0.99, 0.999999):
        yb_ = Y_below(MN, frac*2*MN)
        print("   M_N %.1f PeV, M2 = %.6f x 2 M_N: plasma yield %.2e, %.1e of the dark matter" % (MN/1e6, frac, yb_, yb_/Y_NEED(MN)))
worst_b = max(Y_below(MN, fr*2*MN)/Y_NEED(MN) for MN in (1e6, 1e8, 4.4e8, M_STAR) for fr in (0.1, 0.5, 0.99, 0.999999))
check(worst_b < 1e-9, "below the threshold the plasma makes under 1e-9 of the dark matter, from 1 to 491.6 PeV (largest %.1e)" % worst_b)
j_no = Y_below(M_STAR, 0.999999*2*M_STAR, phi=False)/Y_below(M_STAR, 0.999999*2*M_STAR)
check(j_no > 1e2, "plant: without the pair's threshold factor the yield near M2 = 2 M_N grows %.0f times" % j_no)

print("\n=== 5. the spin-0 state of the R^2 term ===")
# It couples to the trace, sigma T/(sqrt6 M_P): to N1 through its mass, to the Higgs through (1 - 6 xi), and to the
# gauge fields through the trace anomaly, T = sum_i (beta_i/2 g_i) F_i^2, which gives
# Gamma = N_i b_i^2 alpha_i^2 M0^3/(1536 pi^3 M_P^2) per group (N_i vectors, beta_i = -b_i g^3/16 pi^2).
def alphas(mu):
    """one loop from M_Z: hypercharge g'^2/4 pi (b = -41/6), SU(2) (19/6), SU(3) (7)"""
    L = math.log(mu/91.1876)
    return 1/(98.38 - 41/6/(2*math.pi)*L), 1/(29.59 + 19/6/(2*math.pi)*L), 1/(1/0.1180 + 7/(2*math.pi)*L)
def gam_anom(M0):
    a1, a2, a3 = alphas(M0)
    return (1*(41/6)**2*a1**2 + 3*(19/6)**2*a2**2 + 8*7**2*a3**2)*M0**3/(1536*math.pi**3*MP**2)
def Y_scalaron(M0, MN, xi=0.0, anomaly=True):
    b = math.sqrt(max(0.0, 1 - 4*MN*MN/(M0*M0)))
    GN = MN*MN*M0*b**3/(96*math.pi*MP**2)                 # sigma -> N1 N1, Majorana
    GS = (1 - 6*xi)**2*M0**3/(48*math.pi*MP**2)            # sigma -> Higgs doublet, four real scalars
    GS += gam_anom(M0) if anomaly else 0.0
    if GS == 0.0:
        return 0.0
    return 2*GN*(GS/(GS + GN))*1/(2*math.pi**2)*MP/(C/3)/M0**2*1.5*math.pi*Q_B   # bosons on both channels
print("   trace anomaly at M0 = 1e13 GeV: Gamma = %.2e M0^3/M_P^2, against %.2e for a minimally coupled Higgs"
      % (gam_anom(1e13)/(1e39/MP**2), 1/(48*math.pi)))
M0_1 = brentq(lambda lm: math.log(Y_scalaron(math.exp(lm), M_STAR)/(0.01*Y_NEED(M_STAR))), math.log(1e9), math.log(1e18))
M0_all = brentq(lambda lm: math.log(Y_scalaron(math.exp(lm), M_STAR)/Y_NEED(M_STAR)), math.log(1e9), math.log(1e18))
print("   minimal Higgs coupling: the spin-0 pole makes 1 per cent of the dark matter at M0 = %.2e GeV (f0 = %.1e)"
      % (math.exp(M0_1), math.sqrt(2)*math.exp(M0_1)/MP))
print("   and all of it at M0 = %.2e GeV; above threshold the yield falls as 1/M0" % math.exp(M0_all))
check(abs(Y_scalaron(1e13, M_STAR)*1e13/(Y_scalaron(1e14, M_STAR)*1e14) - 1) < 2e-3, "above threshold the spin-0 yield goes as 1/M0")
share_f01 = Y_scalaron(MP/math.sqrt(2), M_STAR)/Y_NEED(M_STAR)
print("   at f0 = 1, M0 = %.2e GeV, the largest Boyle, Turok and Vaibhav allow, it makes %.2e of the dark matter" % (MP/math.sqrt(2), share_f01))
check(5e-7 < share_f01 < 2e-6, "with f0 up to 1 the spin-0 pole makes at least %.1e of the dark matter" % share_f01)
conf = [(M0, Y_scalaron(M0, M_STAR, xi=1/6)/Y_scalaron(M0, M_STAR)) for M0 in np.exp(np.linspace(math.log(1.1e11), math.log(MP/math.sqrt(2)), 60))]
print("   conformal over minimal Higgs coupling: %.3f at 1e10 GeV, %.4f at 1.1e11 GeV, %.6f at 1e14 GeV"
      % (Y_scalaron(1e10, M_STAR, xi=1/6)/Y_scalaron(1e10, M_STAR), conf[0][1], Y_scalaron(1e14, M_STAR, xi=1/6)/Y_scalaron(1e14, M_STAR)))
check(min(r for _, r in conf) > 0.98, "with the Higgs conformally coupled the anomaly keeps the yield within 2 per cent of the minimal one from 1.1e11 GeV up")
check(Y_scalaron(1e12, M_STAR, xi=1/6, anomaly=False) == 0.0, "plant: without the anomaly a conformal Higgs would leave no yield at all")
check(Y_scalaron(0.9*2*M_STAR, M_STAR) == 0.0, "on its pole, below two N1, it makes none")
# below the threshold the plasma makes N1 off the pole, s > 4 M_N^2 > M0^2; the spin-0 part of the propagator is
# (1/2) P0 [1/k^2 - 1/(k^2 - M0^2)], so far off the pole the scalaron alone overstates it by s^2/M0^4
def Y0_below(M0, MN, full=True, xmax=None):
    mu2 = M0*M0/(4*MN*MN); d = 1 - mu2
    def integrand(t):
        x = 1 + t*t; s = 4*MN*MN*x; rs = math.sqrt(s)
        Gin = s**1.5/(48*math.pi*MP**2) + gam_anom(rs)
        Gout = MN*MN*rs*(t*t/x)**1.5/(96*math.pi*MP**2)
        fac = M0**4/s**2 if full else 1.0
        return Gin*Gout/(rs*(4*MN*MN)**2*(t*t + d)**2)*fac*4*MN*MN*2*t
    w = math.sqrt(d); top = math.sqrt(xmax - 1) if xmax else None
    edges = sorted(set([0.0] + [k*w for k in (0.1, 1, 10, 100) if k*w < 1] + [1.0]))
    J = sum(quad(integrand, lo, hi, limit=400, epsrel=1e-10)[0] for lo, hi in zip(edges[:-1], edges[1:]))
    J += quad(integrand, 1.0, top if top else np.inf, limit=400)[0]
    return 1/math.pi**3*MP/(C/3)*1.5*math.pi*J*Q_B
worst0 = max(Y0_below(fr*2*MN, MN)/Y_NEED(MN) for MN in (1e6, 1e8, 4.4e8, M_STAR) for fr in (0.1, 0.5, 0.99, 0.999999))
print("   spin-0 state below two N1, minimal Higgs: the plasma makes at most %.1e of the dark matter" % worst0)
check(worst0 < 1e-15, "below two N1 the spin-0 state lets the plasma make under 1e-15 of the dark matter")
g4, g8 = Y0_below(0.99*2*M_STAR, M_STAR, full=False, xmax=1e4), Y0_below(0.99*2*M_STAR, M_STAR, full=False, xmax=1e8)
check(abs(g8/g4/100 - 1) < 0.05, "plant: with the scalaron alone the yield grows as the square root of the cut-off (ratio %.1f)" % (g8/g4))

print("\n=== 6. the ghost's lifetime ===")
T_PLANCK = 5.391247e-44                               # s, sqrt(hbar G/c^5)
for M2 in (M2s, 2*M_STAR):
    G = gam_tot(M2, M_STAR)
    print("   M2 = %.3e GeV: width %.3e GeV, lifetime %.2e s = %.1e Planck times, c tau %.2e m"
          % (M2, G, HBAR/G, HBAR/G/T_PLANCK, CLIGHT*HBAR/G))
# the universe's age when the pole makes its N1: half the yield comes from above T = M2/u_half, with quantum pairs
# (section 2; with Maxwell-Boltzmann pairs the weight is u^3 K1(u)), where the radiation era gives t = 1/(2H)
u_half_mb = brentq(lambda u: quad(lambda v: v**3*k1(v), 0, u)[0] - 0.75*math.pi, 0.5, 10.0)
u_half = math.exp(brentq(lambda l: W_Q(math.exp(l)) - 0.5, math.log(0.5), math.log(10.0), xtol=1e-12))
print("   with quantum pairs half the pole's yield is made above T = M2/%.3f; with Maxwell-Boltzmann pairs above M2/%.3f"
      % (u_half, u_half_mb))
check(u_half < u_half_mb and abs(W_Q(u_half_mb, _AM) - 0.5) < 2e-4,
      "quantum statistics make the pole's yield hotter; the Maxwell-Boltzmann table halves at u = %.3f" % u_half_mb)
outlast = {}
for M2, lab in ((M2s, "at the published bound"), (2*M_STAR, "at the threshold")):
    Th = M2/u_half; Hh = CH*Th*Th/MP
    outlast[lab] = 2*Hh/gam_tot(M2, M_STAR)
    print("   %s half the pole's N1 come from above T = M2/%.2f = %.2e GeV, where the ghost outlives the universe's age %.1e times"
          % (lab, u_half, Th, outlast[lab]))
check(1e5 < outlast["at the published bound"] < 1e6 and 1e9 < outlast["at the threshold"] < 1e11,
      "the resonance outlasts the universe's age at the temperatures that make it, 1e5-fold at the published bound")
tau_pub, tau_thr = HBAR/gam_tot(M2s, M_STAR), HBAR/gam_tot(2*M_STAR, M_STAR)
check(2.2e-29 < tau_pub < 2.5e-29, "at the published bound the ghost lives %.1e s, %.0e Planck times" % (tau_pub, tau_pub/T_PLANCK))
check(4.35e-14 < tau_thr < 4.45e-14, "at the threshold for 491.6 PeV the ghost lives %.1e s, about %.0f micrometres of light travel" % (tau_thr, 1e6*CLIGHT*tau_thr))

print("\n=== 7. the crossing is free wherever the state lies below two N1 ===")
# The crossing's N1 carry momenta p = x (M H)^(1/2), x of order one (their occupation falls as exp(-pi x^2)), and the
# crossing ends at H = M, at T_c. Graviton exchange acts on them by annihilation and by elastic scattering off the
# plasma. Gauge Debye screening does not act on gravity, and a momentum transfer below the Hubble rate does not
# resolve a collision, so elastic scattering is cut at |t| = H^2, varied by 10 either way. With the ghost the spin-2
# exchange carries F(t) = M2^4/(M2^2 + |t|)^2; on massless partners the spin-0 part meets a vanishing trace.
Z3 = 1.2020569
T_c = math.sqrt(M_STAR*MP/CH)                         # H = M at the ceiling's mass: the crossing ends
HT = lambda T: CH*T*T/MP
trap = getattr(np, "trapezoid", None) or np.trapz
G_BOS, G_FER = 28, 90                                 # Standard Model degrees of freedom
LN_U = np.linspace(math.log(1e-4), math.log(60.0), 1500)
U = np.exp(LN_U)                                      # k/T
C_GL, W_GL = np.polynomial.legendre.leggauss(64)
FB, FF = 1/np.expm1(U), 1/(np.exp(U) + 1)
STAT = G_BOS*FB*(1 + FB) + G_FER*FF*(1 - FF)          # f (1 +- f), forward scattering
def J_el(a, b, A):
    """int_a^b F(t)/t^2 dt with F = A^2/(A + t)^2, zero where b <= a; a series in A/t where A << a"""
    a, b = np.broadcast_arrays(np.asarray(a, float), np.asarray(b, float))
    out = np.zeros(a.shape)
    ok = b > a
    ser = ok & (a > 1e3*A)
    cf = ok & ~ser
    aa, bb = a[cf], b[cf]
    out[cf] = (1/aa - 1/bb) - 2/A*np.log(bb*(A + aa)/(aa*(A + bb))) + 1/(A + aa) - 1/(A + bb)
    aa, bb = a[ser], b[ser]
    acc = np.zeros(aa.shape)
    for n in range(8):
        acc += (n + 1)*(-1)**n*A**(n + 2)*(aa**-(n + 3) - bb**-(n + 3))/(n + 3)
    out[ser] = acc
    return out
jq = lambda a, b, A: quad(lambda t: A*A/(t*t*(A + t)**2), a, b, epsrel=1e-13, epsabs=0, limit=200)[0]
worst_J = max(abs(float(J_el(a, b, 1.0)[()])/jq(a, b, 1.0) - 1) for a, b in ((0.01, 50.0), (0.5, 3.0), (2e3, 1e6), (50.0, 5e4)))
check(worst_J < 1e-8, "the closed form of int F/t^2 matches direct integration to 1e-8")
def el_rate(T, MN, M2, x, cut=1.0, F_on=True, a_cut=None):
    """elastic collisions per N1 per unit time: sum_i g_i int d^3k/(2 pi)^3 f(1 +- f) v sigma, with
    dsigma/d|t| = (s - M^2)^2 F(t)/(16 pi M_P^4 t^2), the forward graviton amplitude (s - M^2)^2/(M_P^2 |t|)"""
    H = HT(T); p = x*math.sqrt(MN*H); E = math.sqrt(MN*MN + p*p)
    a = (cut*H)**2 if a_cut is None else a_cut
    k = U*T
    D = 2*k[:, None]*(E - p*C_GL[None, :])            # s - M^2
    s = MN*MN + D
    b = D*D/s                                         # largest |t|
    J = J_el(a, b, M2*M2) if F_on else np.where(b > a, 1/a - 1/b, 0.0)
    ang = (D*D/(16*math.pi*MP**4)*J*D/(2*E*k[:, None])) @ W_GL
    return trap(k**3*STAT*ang/(4*math.pi**2), LN_U)
def n_el(MN, M2, x, cut=1.0, F_on=True, top=6.0):
    Tc = math.sqrt(MN*MP/CH)
    return quad(lambda lT: el_rate(math.exp(lT), MN, M2, x, cut, F_on)/HT(math.exp(lT)), math.log(Tc), math.log(Tc) + top, limit=200)[0]
M2a = 0.999999*2*M_STAR
for x in (0.3, 1.0, 3.0):
    print("   elastic, x = %.1f: Gamma/H at T_c = %.3e, collisions per N1 from the bang to H = M: %.3e"
          % (x, el_rate(T_c, M_STAR, M2a, x)/HT(T_c), n_el(M_STAR, M2a, x)))
print("   the crossing ends at T_c = %.4e GeV, where H = M = %.4e GeV; M2 = %.4e GeV" % (T_c, HT(T_c), M2a))
nel1, nel3 = n_el(M_STAR, M2a, 1.0), n_el(M_STAR, M2a, 3.0)
check(abs(n_el(M_STAR, M2a, 1.0, top=10.0)/nel1 - 1) < 1e-4, "the elastic count is converged by 400 T_c")
cut_lo, cut_hi = n_el(M_STAR, M2a, 1.0, cut=0.1), n_el(M_STAR, M2a, 1.0, cut=10.0)
print("   with the cut at |t| = (0.1 H)^2 or (10 H)^2: %.2e or %.2e" % (cut_lo, cut_hi))
check(cut_lo < 1e-12 and cut_hi < nel1 < cut_lo, "with the cut moved tenfold either way each N1 still meets under 1e-12 elastic collisions")
g3sq_c = 4*math.pi*alphas(math.pi*T_c)[2]
n_debye = quad(lambda lT: el_rate(math.exp(lT), M_STAR, M2a, 1.0, a_cut=2*g3sq_c*math.exp(lT)**2)/HT(math.exp(lT)),
               math.log(T_c), math.log(T_c) + 6, limit=200)[0]
check(n_debye == 0.0, "plant: cut at the gluon's Debye mass instead, no transfer reaches it and the count is zero")
check(n_el(M_STAR, M2a, 1.0, F_on=False) > 2*nel1, "plant: without the ghost's factor the count is larger (%.1e)" % n_el(M_STAR, M2a, 1.0, F_on=False))
# annihilation: N1 N1 -> plasma through the graviton and the ghost, in the spin-2 Breit-Wigner form with
# energy-dependent widths, (5/4)(4 pi/p^2) 2 Gamma_N(s^1/2) Gamma_SM(s^1/2) F(s)/s, F = M2^4/(s - M2^2)^2
def sig_ann(s, MN, M2):
    p2 = np.maximum(s/4 - MN*MN, 1e-300)
    rs = np.sqrt(s)
    beta = np.sqrt(np.clip(1 - 4*MN*MN/s, 0, None))
    GN = 0.5*beta**3*(1 + 8*MN*MN/(3*s))*A_D*rs**3/MP**2
    GS = A_SM*rs**3/MP**2
    return 1.25*4*math.pi/p2*2*GN*GS*(M2**4/(s - M2*M2)**2)/s
def R_full(T, MN, M2, F_on=True):
    """N1 made per unit volume and time, Maxwell-Boltzmann, with the full spin-2 factor and the pair's threshold
    factor, s > 4 M_N^2 > M2^2; by detailed balance R/n_eq is the rate of annihilation at the equilibrium density"""
    mu2 = M2*M2/(4*MN*MN); d = 1 - mu2
    def g_t(t):
        x = 1 + t*t
        F = mu2*mu2/(t*t + d)**2 if F_on else 1.0
        P = (t*t/x)**1.5*(1 + 2/(3*x))
        return t*x**2.5*F*P*k1(2*MN*math.sqrt(x)/T)
    tmax = 30*T/MN
    w = math.sqrt(d)
    edges = sorted(set([0.0] + [k*w for k in (0.1, 1, 10) if k*w < 1] + [1.0]))
    J = sum(quad(g_t, a, b, limit=400, epsrel=1e-10)[0] for a, b in zip(edges[:-1], edges[1:]))
    lt = np.linspace(0.0, math.log(tmax), 60)
    J += sum(quad(g_t, math.exp(a), math.exp(b), limit=200, epsrel=1e-10)[0] for a, b in zip(lt[:-1], lt[1:]))
    return T/(32*math.pi**4)*256*c_vac*MN**7/MP**4*J
def removed_MB(T, MN, M2):
    """N1 removed per unit volume and time with both N1 at the Maxwell-Boltzmann equilibrium density:
    (g^2 T/32 pi^4) int ds sigma (s - 4M^2) s^1/2 K1(s^1/2/T), g = 2"""
    mu2 = M2*M2/(4*MN*MN); d = 1 - mu2
    def g_t(t):
        x = 1 + t*t; s = 4*MN*MN*x
        return float(sig_ann(np.array([s]), MN, M2)[0])*(s - 4*MN*MN)*math.sqrt(s)*k1(math.sqrt(s)/T)*4*MN*MN*2*t
    w = math.sqrt(d); tmax = 30*T/MN
    edges = sorted(set([0.0] + [k*w for k in (0.1, 1, 10) if k*w < 1] + [1.0]))
    J = sum(quad(g_t, a, b, limit=400, epsrel=1e-10)[0] for a, b in zip(edges[:-1], edges[1:]))
    lt = np.linspace(0.0, math.log(tmax), 60)
    J += sum(quad(g_t, math.exp(a), math.exp(b), limit=200, epsrel=1e-10)[0] for a, b in zip(lt[:-1], lt[1:]))
    return 4*T/(32*math.pi**4)*J
db = removed_MB(T_c, M_STAR, M2a)/R_full(T_c, M_STAR, M2a)
check(abs(db - 1) < 1e-4, "detailed balance: annihilation from the widths matches production from the rate of section 4 (ratio %.6f)" % db)
neq = lambda T: 2*0.75*Z3/math.pi**2*T**3
ann_th = lambda T, F_on=True: R_full(T, M_STAR, M2a, F_on)/neq(T)/HT(T)
closed = lambda T: ALPHA_MB*M2a**4*T**4/(192*MP**4)/neq(T)/HT(T)    # c/(8 pi^4) = alpha/192
check(abs(ann_th(T_c)/closed(T_c) - 1) < 0.01, "far above M2 the rate is the Weyl form alpha M2^4 T^4/(192 M_P^4), to 1 per cent")
fall = ann_th(10*T_c)/ann_th(T_c)
check(abs(fall - 0.1) < 0.002, "for N1 at the plasma's temperature it falls as 1/T relative to H (ratio %.4f over a factor 10)" % fall)
fall_E = ann_th(10*T_c, F_on=False)/ann_th(T_c, F_on=False)
check(abs(fall_E - 1000) < 20, "plant: without the spin-2 factor it grows as T^3 (ratio %.0f), as in Einstein gravity" % fall_E)
def ann_rate(T, MN, M2, x):
    """annihilations per N1 of momentum x (M H)^1/2 per unit time, partners at the Fermi-Dirac equilibrium density"""
    H = HT(T); p = x*math.sqrt(MN*H); E = math.sqrt(MN*MN + p*p)
    k = U*T; Ek = np.sqrt(k*k + MN*MN)
    pp = E*Ek[:, None] - p*k[:, None]*C_GL[None, :]
    s = 2*MN*MN + 2*pp
    v = np.sqrt(np.clip(pp*pp - MN**4, 0, None))/(E*Ek[:, None])
    ang = (sig_ann(s, MN, M2)*v) @ W_GL
    return trap(2*k**3/(np.exp(Ek/T) + 1)*ang/(4*math.pi**2), LN_U)
def n_ann(MN, M2, x, top=16.0):
    Tc = math.sqrt(MN*MP/CH)
    return quad(lambda lT: ann_rate(math.exp(lT), MN, M2, x)/HT(math.exp(lT)), math.log(Tc), math.log(Tc) + top, limit=200)[0]
na1, na3 = n_ann(M_STAR, M2a, 1.0), n_ann(M_STAR, M2a, 3.0)
print("   annihilations per crossing N1 from the bang to H = M, partners at the equilibrium density: %.2e (x = 1), %.2e (x = 3)" % (na1, na3))
check(abs(n_ann(M_STAR, M2a, 1.0, top=24.0)/na1 - 1) < 0.01, "the annihilation count is converged")
# the window case: a state just above two N1 adds its pole. A crossing N1 keeps its momentum p = x (M H)^(1/2), and its
# partners, in equilibrium, must bring the rest: on the narrow pole s = M2^2 fixes, at each angle, the partner's energy,
# and the angle integral leaves int dE f(E) from E_- to E_+, E_-+ = [(M2^2 - 2M^2) E_p -+ 2 p M2 p_c]/(2 M^2), p_c the N1
# momentum in the state's frame. Per N1 the rate is (5/2) Gamma_N (Gamma_SM/Gamma) M2^2/(p E_p p_c) times that integral,
# T ln[(1 + e^(-E_-/T))/(1 + e^(-E_+/T))] for Fermi-Dirac partners; averaged over an N1 from equilibrium it gives back
# the pole's rate of section 2.
def pole_rate_p(p, T, MN, M2w, GN, GSM, fd=True, pref=2.5):
    E = math.sqrt(MN*MN + p*p); pc = math.sqrt(M2w*M2w/4 - MN*MN)
    avg = (M2w*M2w - 2*MN*MN)*E/(2*MN*MN*T); dl = M2w*pc*p/(MN*MN*T)
    wm = math.exp(dl - avg); F = wm*(-math.expm1(-2*dl))
    return pref*GN*GSM/(GN + GSM)*M2w*M2w/(p*E*pc)*T*(math.log1p(F/(1 + wm*math.exp(-2*dl))) if fd else F)
def _window(MN):
    M2w = m2_max(MN)
    return M2w, gam_N(M2w, MN, M2w/(2*MN) - 1), gam_SM(M2w)
M2w_, GN_, GS_ = _window(4.4e8)
pole_th = lambda T: 2*GN_*GS_/(GS_ + GN_)*5*M2w_**2*T*k1(M2w_/T)/(2*math.pi**2)
def _p_avg(T, pref=2.5):
    mt = 4.4e8/T
    return quad(lambda u: u*u*math.exp(-math.hypot(u, mt))*pole_rate_p(u*T, T, 4.4e8, M2w_, GN_, GS_, False, pref),
                0, 60, epsabs=0, epsrel=1e-10, limit=200)[0]*T**3/math.pi**2
check(all(abs(_p_avg(T)/pole_th(T) - 1) < 1e-6 for T in (M2w_, math.sqrt(4.4e8*MP/CH))),
      "averaged over N1 and partners in Maxwell-Boltzmann equilibrium the rate per N1 gives back the pole's rate of section 2")
check(abs(_p_avg(M2w_, 5/8)/pole_th(M2w_) - 1) > 0.5, "plant: with (2J + 1)/(2 g^2) = 5/8 in place of 5/2 it misses fourfold")
def n_pole_window(MN, x=1.0):
    M2w, GN, GSM = _window(MN); Tcw = math.sqrt(MN*MP/CH)
    f = lambda lT: pole_rate_p(x*math.sqrt(MN*HT(math.exp(lT))), math.exp(lT), MN, M2w, GN, GSM)/HT(math.exp(lT))
    return quad(f, math.log(Tcw), math.log(Tcw) + 25, limit=200, epsabs=0, epsrel=1e-9)[0]
def n_pole_proxy(MN):
    """the same pole for an N1 drawn from equilibrium: the thermal rate over the equilibrium density"""
    M2w, GN, GSM = _window(MN); Tcw = math.sqrt(MN*MP/CH)
    f = lambda lT: 2*GN*GSM/(GSM + GN)*5*M2w**2*math.exp(lT)*k1(M2w/math.exp(lT))/(2*math.pi**2)/neq(math.exp(lT))/HT(math.exp(lT))
    return quad(f, math.log(Tcw), math.log(Tcw) + 25, limit=200)[0]
n_pole, n_pole3, n_prox = n_pole_window(4.4e8), n_pole_window(4.4e8, 3.0), n_pole_proxy(4.4e8)
# far above M_N the rate per N1 tends to (5/2) Gamma_N (Gamma_SM/Gamma) M2^3/(E_p M^2), with E_p = M (1 + x^2 H/M)^(1/2):
# the count is (5/2) Gamma_N (Gamma_SM/Gamma) (M2/M)^3/M int_0^inf dl e^(-2l)/(1 + x^2 e^(2l))^(1/2)
J_x = lambda x: quad(lambda l: math.exp(-2*l)/math.sqrt(1 + x*x*math.exp(2*l)), 0, 40, epsabs=0, epsrel=1e-12)[0]
n_cl = 2.5*GN_*GS_/(GN_ + GS_)*(M2w_/4.4e8)**3/4.4e8*J_x(1.0)
print("   with the state at the edge of the window for 440 PeV its pole adds %.2e annihilations per crossing N1 at x = 1 and %.2e at x = 3; an N1 from equilibrium would meet %.2e"
      % (n_pole, n_pole3, n_prox))
check(abs(n_pole/n_cl - 1) < 1e-3, "far above M_N the window's pole count matches its closed form (ratio %.5f)" % (n_pole/n_cl))
check(n_pole < 1e-20 and n_pole3 < n_pole, "the window's pole adds under 1e-20 per crossing N1, far below the elastic count")
def n_total(MN, x=3.0):
    M2e = m2_max(MN)
    return n_el(MN, M2e, x) + n_ann(MN, 0.999999*2*MN, x) + n_pole_window(MN, x)
mass_grid = [1e7, 3e7, 1e8, 2e8, 3e8, 4e8, 4.4e8, 4.8e8, 0.999*M_STAR]
tot = [(n_total(m), m) for m in mass_grid]
worst_n, worst_m = max(tot)
print("   largest over N1 from 10 PeV to the ceiling, x = 3, state up to its window's edge: %.2e interactions per N1, at %.0f PeV"
      % (worst_n, worst_m/1e6))
check(worst_n < 1e-13 and nel1 < 1e-15 and na3 < 1e-30,
      "for N1 from 10 PeV to the ceiling each crossing N1 meets under 1e-13 interactions; at x = 1 under 1e-15 elastic collisions")
def n_total_cut(MN, cut, x=3.0):
    return n_el(MN, m2_max(MN), x, cut=cut) + n_ann(MN, 0.999999*2*MN, x) + n_pole_window(MN, x)
worst_lo = max(n_total_cut(m, 0.1) for m in mass_grid)
worst_hi = max(n_total_cut(m, 10.0) for m in mass_grid)
print("   with the elastic cut moved tenfold, to (0.1 H)^2 or (10 H)^2, the largest is %.2e or %.2e interactions per N1"
      % (worst_lo, worst_hi))
check(worst_lo < 1e-11 and worst_hi < worst_n, "with the elastic cut lowered tenfold each crossing N1 still meets under 1e-11 interactions")

print("\n=== 8. if the ghost forms a population: the ghosts the plasma makes by scattering ===")
# Far above its mass the plasma makes the ghost's two helicity-2 states as it makes gravitons; its other states meet
# k_mu T^{mu nu} = 0 or the trace and drop out. Ghiglieri, Jackson, Laine and Zhu (2020) give Delta N_eff = 1e-3 from
# thermal gravitons for T_max = 2e17 GeV, linear in T_max. Delta N_eff = K r for an energy fraction r made at g_*,
# K = (8/7)(11/4)^(4/3)(g_*/2)(g_*s0/g_*)^(4/3); with the leading-log spectrum k^4 f_B per ln k (Ghiglieri and Laine
# 2015, their eq. 5.2) the mean energy is 6 zeta(4)/(2 zeta(3)) T, so the number per unit entropy is (3/4) r/<k/T>.
GS0 = 2 + 7/8*2*3*4/11
K_NEFF = 8/7*(11/4)**(4/3)*(GSTAR/2)*(GS0/GSTAR)**(4/3)
KMEAN = 6*(math.pi**4/90)/(2*Z3)
Y_X = lambda Tmax: 0.75*(1e-3/K_NEFF)/KMEAN*Tmax/2e17
print("   Delta N_eff = %.3f r; mean energy %.3f T; ghosts per unit entropy %.3e T_max/M_P" % (K_NEFF, KMEAN, Y_X(MP)))
mPl = math.sqrt(8*math.pi)*MP
def nrate_LL(T):
    """the leading-log rate of Ghiglieri and Laine (2015), eq. 5.2, integrated over k: number per volume and time"""
    a1, a2, a3 = alphas(math.pi*T)
    L = sum(d*m2*math.log(5/math.sqrt(m2)) for m2, d in ((11/6*4*math.pi*a1, 1), (11/6*4*math.pi*a2, 3), (2*4*math.pi*a3, 8)))*T*T
    return 2*T/(math.pi**2*mPl**2)*L*2*Z3*T**3
Y_LL = quad(lambda lT: nrate_LL(math.exp(lT))/((C/3)*math.exp(lT)**5/MP), math.log(1e3), math.log(1e15), limit=200)[0]
print("   the leading-log rate integrated to 1e15 GeV gives %.3e, against %.3e" % (Y_LL, Y_X(1e15)))
check(0.5 < Y_LL/Y_X(1e15) < 2, "the two routes to the ghosts' number agree within a factor 2 (ratio %.2f)" % (Y_LL/Y_X(1e15)))
from scipy.integrate import solve_ivp
def dilution(YX, M2):
    """entropy after the ghosts decay over entropy before, ghosts at rest from T_i = 300 T_d, g_* constant"""
    G = gam_SM(M2); Td = math.sqrt(G*MP/CH); Ti = 300*Td
    w0 = math.pi**2/30*GSTAR*Ti**4
    u0 = YX*M2*2*math.pi**2/45*GSTAR*Ti**3
    def rhs(N, y):
        a = math.exp(N); H = math.sqrt((y[0]/a**3 + y[1]/a**4)/(3*MP*MP))
        return [-G/H*y[0], G/H*y[0]*a]
    sol = solve_ivp(rhs, (0.0, 22.0), [u0, w0], rtol=1e-11, atol=1e-300, method="LSODA")
    return (sol.y[1, -1]/w0)**0.75, Td
M2t = 2*M_STAR
D_weak, Td_t = dilution(1e-12, M2t)
weak = math.sqrt(math.pi/2)*1e-12*M2t/Td_t
print("   M2 = 2 M_* = %.3e GeV: the ghosts decay at T_d = %.0f GeV, where Gamma = H" % (M2t, Td_t))
check(abs((D_weak - 1)/weak - 1) < 1e-3, "weak dilution matches (pi/2)^(1/2) Y M2/T_d (ratio %.6f)" % ((D_weak - 1)/weak))
D_c, _ = dilution(Y_X(T_c), M2t)
shift = D_c**0.4 - 1
print("   a plasma that reached only T_c = %.3e GeV: %.2e ghosts per unit entropy, entropy up %.3f per cent, ceiling up %.3f per cent (%.1f PeV)"
      % (T_c, Y_X(T_c), 100*(D_c - 1), 100*shift, M_STAR*D_c**0.4/1e6))
check(1e-3 < D_c - 1 < 1e-2, "even a plasma that only reached T_c leaves the ghosts %.2f per cent of the entropy to add" % (100*(D_c - 1)))
T1 = math.exp(brentq(lambda lT: dilution(Y_X(math.exp(lT)), M2t)[0] - 1.01, math.log(T_c), math.log(MP)))
T2 = math.exp(brentq(lambda lT: dilution(Y_X(math.exp(lT)), M2t)[0] - 2.0, math.log(T_c), math.log(MP)))
D_P, _ = dilution(Y_X(MP), M2t)
print("   entropy up 1 per cent, the ceiling %.1f PeV, if the plasma reached %.2e GeV; doubled at %.2e GeV; at M_P = %.3e GeV it rises %.0f times, the ceiling %.1f times"
      % (M_STAR*(1.01**0.4 - 1)/1e6, T1, T2, MP, D_P, D_P**0.4))
check(1e13 < T1 < 1e15 and 1e15 < T2 < 1e17 and D_P > 10, "the ghosts' entropy reaches 1 per cent below 1e15 GeV and doubles it below 1e17 GeV")
# The vacuum's trace anomaly ends the radiation solution at 0.88 M_P (section 11), so the hottest plasma quoted is 1e18 GeV.
D_18, _ = dilution(Y_X(1e18), M2t)
print("   a plasma that reached 1e18 GeV: the entropy rises %.0f times, the ceiling %.2f times" % (D_18, D_18**0.4))
check(1 < D_18 < D_P, "a plasma that reached 1e18 GeV raises the entropy less than one at M_P, and still %.0f-fold" % D_18)
for M2 in (1e8, 1e7):
    Dl, Tdl = dilution(Y_X(T_c), M2)
    print("   M2 = %.0e GeV (f2 = %.1e): decay at %.1f GeV, entropy up %.2f per cent with a plasma at T_c" % (M2, math.sqrt(2)*M2/MP, Tdl, 100*(Dl - 1)))
M2_bbn = brentq(lambda m: math.sqrt(gam_SM(m)*MP/CH) - 1e-3, 1e3, 1e8)
print("   below M2 = %.2e GeV, f2 = %.1e, the ghosts decay after T = 1 MeV" % (M2_bbn, math.sqrt(2)*M2_bbn/MP))
M2_low1 = math.exp(brentq(lambda lm: dilution(Y_X(T_c), math.exp(lm))[0] - 1.01, math.log(1e7), math.log(M2t), xtol=1e-6))
print("   with a plasma at T_c the ghosts keep the entropy within 1 per cent only for M2 above %.2e GeV, f2 > %.1e"
      % (M2_low1, math.sqrt(2)*M2_low1/MP))
check(5e7 < M2_low1 < 2e8, "a particle-like ghost keeps the ceiling within 2 PeV only within about ten times of the threshold")
# The ghosts' number goes as T_max and their decay temperature as M2^(3/2), so the entropy they add goes as
# T_max M2^(-1/2): the limit at 2 M_* scaled by (M2/2 M_*)^(1/2), against the limit solved at each mass.
joint = []
for fr in (1.0, 0.5, 0.2, M2_low1/M2t):
    M2j = fr*M2t
    Tj = math.exp(brentq(lambda lT: dilution(Y_X(math.exp(lT)), M2j)[0] - 1.01, math.log(1e11), math.log(MP)))
    joint.append((M2j, Tj, T1*math.sqrt(fr)))
    print("   M2 = %.3e GeV (f2 = %.2e): entropy up 1 per cent if the plasma reached %.3e GeV; %.3e (M2/2 M_*)^(1/2) gives %.3e"
          % (M2j, math.sqrt(2)*M2j/MP, Tj, T1, T1*math.sqrt(fr)))
check(all(abs(a/b - 1) < 1e-3 for _, a, b in joint),
      "a particle-like ghost needs a plasma below %.2e (M2/2 M_*)^(1/2) GeV, to 0.1 per cent from f2 = 6.7e-11 to the threshold" % T1)
check(abs(joint[-1][1]/T_c - 1) < 0.01, "at the floor's mass the limit is T_c itself, where the crossing ends")
# The crossing makes a particle-like ghost as it makes any massive field. In radiation R = 0, and each of the ghost's
# two helicity-2 states obeys the mode equation of a real scalar of mass M2, up to a factor of order one from the
# theory's fourth-order tensor equation, so by the inequality of Section 3.4 the crossing leaves at least
# (M2/703.2 PeV)^(5/2) of the dark matter's mass density in each, whatever invariant state the bang is in, and the
# plasma plays no part. A fraction Gamma_N/Gamma of their decays makes an N1 pair, so each ghost leaves
# 2 Gamma_N/Gamma of an N1 on average.
M_CAP0 = 703.2e6
def Y_xghost(M2, nhel=2):
    # ghosts per unit entropy the crossing makes at the least, in the least-excited state
    return nhel*(M2/M_CAP0)**2.5*RHO_OVER_S/M2
def share_xghost(M2, MN=M_STAR, x=None, nhel=2):
    # N1 from the decays of the crossing's ghosts, over what the dark matter needs at MN
    GN = gam_N(M2, MN, x); GS = gam_SM(M2)
    return 2*GN/(GN + GS)*Y_xghost(M2, nhel)/Y_NEED(MN)
BR_x = gam_N(M2s, M_STAR)/(gam_N(M2s, M_STAR) + gam_SM(M2s))
xg = {f2: share_xghost(f2*MP/math.sqrt(2)) for f2 in (7e-5, 3.2e-4)}
x_xg = brentq(lambda x: share_xghost(2*M_STAR*(1 + x), x=x) - 0.01, 1e-6, 10.0)
x_xg440 = brentq(lambda x: share_xghost(2*4.4e8*(1 + x), MN=4.4e8, x=x) - 0.01, 1e-6, 10.0)
print("   the crossing's ghosts, two helicity-2 states each crossing as a real scalar of mass M2; %.4f of their decays make an N1 pair"
      % BR_x)
print("   at f2 = 7e-5 they make %.2e times the dark matter, at f2 = 3.2e-4 %.2e times; 1 per cent of it at the ceiling for M2 = 2 M_* (1 + %.3f), and for 440 PeV at 2M (1 + %.3f)"
      % (xg[7e-5], xg[3.2e-4], x_xg, x_xg440))
check(abs(Y_xghost(M2t)/(0.817*2**1.5*Y_NEED(M_STAR)) - 1) < 2e-3,
      "the crossing's ghosts at 2 M_* number 0.817 (M2/M_*)^(3/2) of the N1 the dark matter needs, as a real scalar's integral gives")
check(xg[7e-5] > 1e6 and xg[3.2e-4] > xg[7e-5] and 0.05 < x_xg < 0.3,
      "a particle-like ghost heavier than two N1 by more than %.0f per cent overproduces through the crossing alone, whatever the plasma did" % (100*x_xg))
check(share_xghost(M2t, x=0.0) == 0.0, "plant: a ghost at exactly two N1 makes no N1 pairs")
# For a 440 PeV N1 the least-excited state makes SHARE of the dark matter and any other source may make the rest, the
# edge the pole's window (section 3) and the scattering ghosts' (below) take; the crossing's ghosts are made whatever
# the plasma did, so where they make the rest a line at 220 PeV bounds the ghost's mass for any plasma.
x_xg440r = brentq(lambda x: share_xghost(2*4.4e8*(1 + x), MN=4.4e8, x=x) - (1 - SHARE(4.4e8)), 1e-6, 100.0)
f2_line_any = f_thr(4.4e8)*(1 + x_xg440r)
print("   for 440 PeV the least-excited state makes %.1f per cent and the crossing's ghosts the rest at 2M (1 + %.3f), M2 = %.3e GeV, f2 = %.3e"
      % (100*SHARE(4.4e8), x_xg440r, 2*4.4e8*(1 + x_xg440r), f2_line_any))
_sx = lambda x: share_xghost(2*4.4e8*(1 + x), MN=4.4e8, x=x)
check(x_xg440 < x_xg440r and _sx(0.99*x_xg440r) < 1 - SHARE(4.4e8) < _sx(1.01*x_xg440r),
      "whatever the plasma did, a line at 220 PeV caps f2 at %.1e through the crossing's ghosts" % f2_line_any)
check(abs(brentq(lambda x: share_xghost(2*4.4e8*(1 + x), MN=4.4e8, x=x) - 0.01, 1e-6, 100.0) - x_xg440) < 1e-9,
      "plant: with 1 per cent in place of the rest the same solve gives back the smaller window")
# The pole's window needs only a plasma that made the ghost on its pole, and it barely depends on the crossing: if N1's
# crossing made nothing, the pole could make all of the dark matter, and the window would still be under 0.1 per cent.
def m2_edge(MN, Tmax=None, part=None):
    """the largest M2 at which the pole, from a plasma that never passed Tmax, makes no more than part of the dark matter
    (by default the rest the least-excited state leaves)"""
    need = Y_NEED(MN)*((1 - SHARE(MN)) if part is None else part)
    w = (lambda M2: 1.0) if Tmax is None else (lambda M2: W_Q(M2/Tmax))
    f = lambda lx: math.log(w(2*MN*(1 + math.exp(lx)))*Y_pole(2*MN*(1 + math.exp(lx)), MN, x=math.exp(lx))/need)
    return 2*MN*(1 + math.exp(brentq(f, -40, 0.0, xtol=1e-12)))
check(abs(m2_edge(4.4e8)/rows[4.4e8][0] - 1) < 1e-12, "plant: the same solve with every plasma and the rest gives back the window of section 3")
x440_9, x440_all = (m2_edge(4.4e8, Tmax=1e9)/(2*4.4e8) - 1, m2_edge(4.4e8, part=1.0)/(2*4.4e8) - 1)
x440_9all = m2_edge(4.4e8, Tmax=1e9, part=1.0)/(2*4.4e8) - 1
print("   for 440 PeV the pole's window is %.4f per cent; %.4f for a plasma that never passed 1e9 GeV (it makes %.3f of the pole's yield);"
      " %.4f if the crossing made no N1; %.4f for both; f2 < %.4e in every case" % (100*x440, 100*x440_9, W_Q(8.8e8/1e9), 100*x440_all,
      100*x440_9all, f_thr(4.4e8)*(1 + x440_9all)))
check(x440 < x440_9 < x440_9all and x440 < x440_all < x440_9all < 2e-3 and f_thr(4.4e8)*(1 + x440_9all) < 5.15e-10,
      "whatever N1's crossing does, a plasma that passed 1e9 GeV leaves a ghost below 4 M_N within 0.11 per cent of two N1")
# A plasma that never passed T_max makes the pole's N1 only through the share W_Q(M2/T_max) of its yield, so a ghost far
# heavier than T_max lies beyond its reach: at T_max = 1e9 GeV the pole overproduces only up to a largest mass, and
# heavier ghosts are allowed again. The cap on f2 therefore needs a plasma that passed the ghost's mass as well.
def m2_turnoff(MN, Tmax, part=None):
    need = Y_NEED(MN)*((1 - SHARE(MN)) if part is None else part)
    def g(l):
        w = W_Q(math.exp(l)/Tmax)
        return math.log(w*Y_pole(math.exp(l), MN)/need) if w > 0 else -50.0
    return math.exp(brentq(g, math.log(4*MN), math.log(200*Tmax), xtol=1e-10))
M2hi, M2hi_all = m2_turnoff(4.4e8, 1e9), m2_turnoff(4.4e8, 1e9, part=1.0)
print("   a plasma that never passed 1e9 GeV reaches too little of a heavier ghost's pole: for 440 PeV it excludes the ghost from the window's edge"
      " up to %.2e GeV (f2 = %.2e), or %.2e GeV (f2 = %.2e) if the crossing made no N1, and allows every heavier one"
      % (M2hi, math.sqrt(2)*M2hi/MP, M2hi_all, math.sqrt(2)*M2hi_all/MP))
yl = lambda M2, Tmax, part: W_Q(M2/Tmax)*Y_pole(M2, 4.4e8)/(Y_NEED(4.4e8)*part)
check(1e10 < M2hi_all < M2hi < 1e11 and yl(0.99*M2hi_all, 1e9, 1.0) > 1 > yl(1.01*M2hi_all, 1e9, 1.0),
      "a plasma at 1e9 GeV excludes ghosts only up to a few times 1e10 GeV; a heavier ghost's pole lies beyond it")
_lo = 2*4.4e8*(1 + x440_9all)
_grid = np.geomspace(_lo*(1 + 1e-4), MP/math.sqrt(2), 600)
_ratio = np.array([yl(M2, max(1e9, M2), 1.0) for M2 in _grid])
print("   with a plasma that passed 1e9 GeV and the ghost's mass, the pole of every ghost from the window's edge to f2 = 1 makes at least"
      " %.2f times the dark matter, and at least %.1e times from 4 M_N up" % (_ratio.min(), _ratio[_grid >= 4*4.4e8].min()))
check(_ratio.min() > 1, "whatever N1's crossing does, a line at 220 PeV caps f2 at 5.1e-10 for any plasma that passed 1e9 GeV and the ghost's mass")
check(yl(2*M2hi_all, 1e9, 1.0) < 1 < yl(2*M2hi_all, 2*M2hi_all, 1.0),
      "plant: a ghost past that reach is allowed by a plasma at 1e9 GeV and excluded by one that passed its mass")
Yx_b = Y_xghost(0.999*M2t)
D_xb, _ = dilution(Yx_b, 0.999*M2t)
print("   below two N1 they decay into the plasma: at M2 = 0.999 x 2 M_*, %.2e per unit entropy, raising the entropy %.1e" % (Yx_b, D_xb - 1))
check(D_xb - 1 < 1e-10, "below the threshold the crossing's ghosts raise the entropy by under 1e-10")
x_scat = m2_max(4.4e8, extra=A_D*Y_X(T_c)/A_SM)/(8.8e8) - 1
print("   for 440 PeV with a plasma that reached T_c, scattering narrows the window from %.2e to %.2e" % (x440, x_scat))
check(x_scat < 1e-2*x440, "with scattering at T_c the window above two N1 shrinks over a hundredfold")
# the coolest plasma an N1 mass allows reaches the temperature at which its crossing ends, H = M_N
win = {}
for MN in (4.4e8, 1e8):
    Tcm = math.sqrt(MN*MP/CH)
    x0 = m2_max(MN)/(2*MN) - 1
    M2e = m2_max(MN, extra=A_D*Y_X(Tcm)/A_SM)
    xe = M2e/(2*MN) - 1
    win[MN] = (Tcm, x0, xe, Y_pole(M2e, MN, x=xe)/Y_NEED(MN), 1 - SHARE(MN))
    print("   %.0f PeV, a plasma only up to %.3e GeV, where its crossing ends: the window narrows from %.2e to %.2e; at its edge the pole makes %.1e of the dark matter and the ghosts' decays the rest of the %.3f the least-excited state leaves"
          % (MN/1e6, Tcm, x0, xe, win[MN][3], win[MN][4]))
check(all(win[m][2] < 1e-2*win[m][1] and win[m][3] < 1e-3*win[m][4] for m in win),
      "for 440 and 100 PeV a plasma at the end of the crossing narrows the window over a hundredfold, and at its edge the ghosts' decays, not the pole, make the rest")
for Tm in (1e16, 1e18):
    yN = 2*gam_N(M2s, M_STAR)/gam_tot(M2s, M_STAR)*Y_X(Tm)
    print("   at the published bound, ghosts made by a plasma that reached %.1e GeV give %.1e times the dark matter" % (Tm, yN/Y_NEED(M_STAR)))

print("\n=== 9. if the ghost is not an ordinary particle ===")
# Every treatment of the ghost (an ordinary unstable particle, the anti-time-ordered ghost, a fakeon with its
# principal-value propagator) gives the same |1/(s - M2^2)|^2 away from the pole; they differ only within a few widths
# of it, where a fakeon's peak is uncertain by about Gamma/2. A cross-section is a modulus squared, so collisions
# inside a window |sqrt s - M2| < delta add a non-negative amount, and the yield from outside it bounds every
# treatment's from below. The integral is written in e = sqrt s - M2, so that nothing cancels near the pole or the
# threshold; with the Breit-Wigner it must give back the pole's yield of section 2.
K_S = 1.5*math.pi/(32*math.pi**4*(C/3))*c_vac*Q_EFF/MP**3      # Y = K_S int ds sqrt(s) F Phi, as in section 4
def dY_de(e, MN, x, w2=0.0):
    """K_S sqrt(s) Phi M2^4 |prop|^2 ds/de at sqrt s = M2 + e, M2 = 2 M_N (1 + x); w2 = (M2 Gamma)^2 gives the
    Breit-Wigner, 0 the propagator away from the pole"""
    M2 = 2*MN*(1 + x)
    rs = M2 + e
    a = 2*MN*x + e                                    # sqrt s - 2 M_N
    if a <= 0: return 0.0
    beta2 = a*(a + 4*MN)/(rs*rs)
    ph = beta2**1.5*(1 + 8*MN*MN/(3*rs*rs))
    d = e*(2*M2 + e)                                  # s - M2^2
    return K_S*rs*ph*M2**4/(d*d + w2)*2*rs
def _log_quad(f, a, b):
    knots = np.linspace(a, b, 2 + int((b - a)/math.log(10)))
    return sum(quad(f, p, q, limit=400, epsabs=0, epsrel=1e-11)[0] for p, q in zip(knots[:-1], knots[1:]))
def Y_out(MN, x, delta):
    """N1 from collisions with |sqrt s - M2| > delta, with the propagator every treatment shares there"""
    M2, lo = 2*MN*(1 + x), 2*MN*x
    tot = 0.0
    if lo > delta:
        tot += _log_quad(lambda u: dY_de(-math.exp(u), MN, x)*math.exp(u), math.log(delta), math.log(lo))
    return tot + _log_quad(lambda u: dY_de(math.exp(u), MN, x)*math.exp(u), math.log(delta), math.log(1e14*M2))
def Y_bw(MN, x, G):
    M2, lo = 2*MN*(1 + x), 2*MN*x
    w2, a0 = (M2*G)**2, math.log(1e-6*G)
    return sum(_log_quad(lambda u, s=s: dY_de(s*math.exp(u), MN, x, w2)*math.exp(u), a0, math.log(far))
               for s, far in ((-1, lo), (1, 1e14*M2)))
x_pub = M2s/(2*M_STAR) - 1
G_pub = gam_tot(M2s, M_STAR)
Yp_pub = Y_pole(M2s, M_STAR)
Ybw_pub = Y_bw(M_STAR, x_pub, G_pub)
print("   f2 = 7e-5: Gamma/M2 = %.3e; the Breit-Wigner integrated over s gives %.6e against the pole's %.6e (ratio %.6f)"
      % (G_pub/M2s, Ybw_pub, Yp_pub, Ybw_pub/Yp_pub))
check(abs(Ybw_pub/Yp_pub - 1) < 1e-4, "the integral over s with the Breit-Wigner gives back the pole's yield of section 2")
check(abs(Y_bw(M_STAR, x_pub, 2*G_pub)/Yp_pub - 0.5) < 1e-3, "plant: twice the width in the propagator alone halves it")
print("   delta/Gamma   delta/M2     outside/pole   Gamma/(pi delta)   / dark matter")
out = {}
for dg in (10.0, 1e3, 1e6, 1e8):
    out[dg] = Y_out(M_STAR, x_pub, dg*G_pub)
    print("   %-13.0e %-12.3e %-14.4e %-18.4e %.4e" % (dg, dg*G_pub/M2s, out[dg]/Yp_pub, 1/(math.pi*dg), out[dg]/Y_NEED(M_STAR)))
check(all(abs(out[dg]/Yp_pub*math.pi*dg - 1) < 1e-3 for dg in (10.0, 1e3, 1e6)),
      "for Gamma << delta << M2 the yield outside the window is Gamma/(pi delta) of the pole's")
# The expansion blurs each collision's energy. A pair's sqrt s redshifts at the rate H sqrt s, so a collision passes
# through the pole in a time (H M2)^(-1/2) and its energy is defined only to sigma = (H M2)^(1/2), a stationary-phase
# width known to a factor of order one. At the published coupling Gamma << H << sigma, so a window of ten widths lies
# deep inside the blur, and only collisions more than a few sigma from the pole keep the |1/(s - M2^2)|^2 that every
# treatment shares. sigma = kappa T, so at each sqrt s only plasmas cooler than |e|/(k kappa) count, and the
# T-integral behind K_S, with the pairs' quantum statistics inside it, is cut to u > sqrt s k kappa/|e|. K_S carries
# the pole's factor Q_EFF, so the cut weight is W_Q of section 2. Far from the pole the cut drops the hottest plasmas,
# where quantum statistics act most; W_T, the Maxwell-Boltzmann weight u^3 K1(u), is kept for the checks.
_lu = np.linspace(math.log(1e-4), math.log(200.0), 1400)
_Wt = np.array([quad(lambda v: v**3*k1(v), math.exp(l), np.inf, limit=200)[0] for l in _lu])/(1.5*math.pi)
def W_T(u):
    if u <= 1e-4: return 1.0
    if u >= 200.0: return 0.0
    return float(np.interp(math.log(u), _lu, _Wt))
def Y_floor(MN, x, k, W=None, Tmax=None):
    """N1 from collisions more than k sigma(T) from the pole, sigma = (H M2)^(1/2); W the cut weight, quantum pairs.
    A plasma that never passed Tmax makes the collisions at sqrt s only where sqrt s/T > sqrt s/Tmax."""
    W = W_Q if W is None else W
    M2 = 2*MN*(1 + x); kap = k*math.sqrt(CH*M2/MP); lo = 2*MN*x
    if Tmax is None: f = lambda e: dY_de(e, MN, x)*W((M2 + e)*kap/abs(e))
    else: f = lambda e: dY_de(e, MN, x)*W(max((M2 + e)*kap/abs(e), (M2 + e)/Tmax))
    up = _log_quad(lambda v: f(math.exp(v))*math.exp(v), math.log(1e-12*M2), math.log(1e14*M2))
    dn = _log_quad(lambda v: f(-math.exp(v))*math.exp(v), math.log(1e-12*M2), math.log(lo)) if lo > 1e-12*M2 else 0.0
    return up + dn
check(abs(W_Q(u_half) - 0.5) < 2e-4 and max(abs(W_Q(u, _AM) - W_T(u)) for u in (1e-3, 0.1, 1.0, 3.0, 10.0, 30.0)) < 1e-5,
      "the cut weight is one half at u = %.3f, where section 6 puts half the pole's N1; with Maxwell-Boltzmann pairs it is u^3 K1(u)'s" % u_half)
T3 = M2s/u_half; H3 = CH*T3**2/MP
print("   at the published coupling, T = M2/%.2f: Gamma/H = %.2e, sigma/M2 = %.2e, ten widths/M2 = %.1e"
      % (u_half, G_pub/H3, math.sqrt(H3*M2s)/M2s, 10*G_pub/M2s))
check(G_pub < 1e-4*H3 and H3 < 1e-2*math.sqrt(H3*M2s), "there Gamma << H << sigma, so ten widths lie deep inside the blur")
fl = {k: Y_floor(M_STAR, x_pub, k)/Y_NEED(M_STAR) for k in (1.0, 3.0, 5.0, 10.0)}
print("   at the published coupling collisions more than 3, 5 and 10 sigma from the pole make %.1f, %.1f and %.1f times the dark matter"
      % (fl[3.0], fl[5.0], fl[10.0]))
fl_mb = {k: Y_floor(M_STAR, x_pub, k, W=lambda u: W_Q(u, _AM))/Y_NEED(M_STAR)/Q_EFF for k in (3.0, 5.0, 10.0)}
Q5 = mix(Q_stat(1, 5), Q_stat(-1, 5))
print("   quantum statistics raise this yield %.3f times, where they raise the pole's %.3f times; a tail that falls as 1/T weighs u^4 K1(u), for which they give %.3f"
      % (fl[5.0]/fl_mb[5.0], Q_EFF, Q5))
check(all(abs(fl[k]/fl_mb[k]/Q5 - 1) < 0.01 for k in (3.0, 5.0, 10.0)),
      "far from the pole quantum statistics raise the yield %.2f times, as the u^4 K1(u) weight of a tail falling as 1/T gives" % Q5)
check(abs(fl[1.0]/fl[10.0]/10 - 1) < 0.03, "plant: a window still small against M2 leaves the tail Gamma/(pi delta), so ten times wider, ten times less")
check(fl[3.0] > fl[5.0] > fl[10.0] > 1, "however the ghost is treated, collisions beyond ten sigma still overproduce at the published coupling")
# An N1 pair made at sqrt s = M2 + e, |e| >> sigma, has an invariant mass no ghost on its pole can give it, so only the
# off-shell propagator makes it, and every treatment shares that. The drift of sqrt s at the rate sigma^2 = H M2 acts on
# it as on an oscillator x'' + M^2 x = cos(phi), phi' = w(t), whose drive drifts at that rate: its envelope A,
# x = Re(A e^(i phi)), obeys A'' + 2 i w A' + i w' A + (M^2 - w^2) A = 1. Started on the static response far from
# resonance, it is compared with the static 1/(M^2 - w^2) at a detuning k sigma, drifting toward resonance and away.
def chirp_dev(k, sig=1e-2, kstart=40.0, sign=1):
    w0 = 1.0 - sign*kstart*sig
    w = lambda t: w0 + sign*sig**2*t
    def rhs(t, y):
        A = y[0] + 1j*y[1]; Ad = y[2] + 1j*y[3]; ww = w(t)
        Add = 1 - (2j*ww*Ad + 1j*sign*sig**2*A + (1 - ww*ww)*A)
        return [Ad.real, Ad.imag, Add.real, Add.imag]
    D0 = 1 - w0**2
    sol = solve_ivp(rhs, (0.0, (kstart - k)/sig), [1/D0, 0.0, 2*w0*sign*sig**2/D0**2, 0.0], rtol=1e-10, atol=1e-14,
                    method="DOP853")
    A = sol.y[0, -1] + 1j*sol.y[1, -1]
    return abs(A)**2*(1 - w((kstart - k)/sig)**2)**2 - 1
dev = {(k, sg): chirp_dev(k, sign=sg) for k in (3.0, 5.0, 10.0) for sg in (1, -1)}
print("   a drive drifting at the rate sigma^2 changes the squared static response by %.1e, %.1e and %.1e at 3, 5 and 10 sigma below the resonance and %.1e, %.1e and %.1e above it; 5 (sigma/delta)^4 is %.1e, %.1e and %.1e"
      % (tuple(abs(dev[(k, sg)]) for sg in (1, -1) for k in (3.0, 5.0, 10.0)) + tuple(5/k**4 for k in (3.0, 5.0, 10.0))))
check(all(0.5 < abs(dev[(k, sg)])*k**4/5 < 2 for k in (3.0, 5.0, 10.0) for sg in (1, -1)) and max(abs(dev[(10.0, sg)]) for sg in (1, -1)) < 1e-3,
      "more than a few spreads from the pole the drift changes the static propagator's square by 5 (sigma/delta)^4 within a factor of two, under 1e-3 at 10 sigma")
check(abs(chirp_dev(10.0, kstart=10.5)) > abs(dev[(10.0, 1)]),
      "plant: started half a spread from where it is compared, the oscillator has not settled and the match is worse")
# Time reversal maps the retarded oscillator onto the advanced one. The expansion lowers w through the pole; the
# retarded response starts on the static one 40 spreads before it, the advanced one is integrated back from the static
# one 40 spreads past it. Two solutions differ by a free oscillation, of constant size (2 pi)^(1/2)/(2 sigma) by
# stationary phase, which makes pairs only on the pole; a principal value, their mean, carries half of it each side.
def chirp_pass(sig=1e-2, kstart=40.0, ks=(3.0, 5.0, 10.0)):
    w = lambda t: 1.0 + kstart*sig - sig**2*t
    def rhs(t, y):
        A = y[0] + 1j*y[1]; Ad = y[2] + 1j*y[3]; ww = w(t)
        Add = 1 - (2j*ww*Ad - 1j*sig**2*A + (1 - ww*ww)*A)
        return [Ad.real, Ad.imag, Add.real, Add.imag]
    t_end = 2*kstart/sig
    D0, D1 = 1 - w(0.0)**2, 1 - w(t_end)**2
    tb = {k: (kstart - k)/sig for k in ks}
    ta = {k: (kstart + k)/sig for k in ks}
    tt = np.unique(np.concatenate([list(tb.values()), list(ta.values()), np.linspace(0.0, t_end, 81)[1:-1]]))
    ret = solve_ivp(rhs, (0.0, t_end), [1/D0, 0.0, -2*w(0.0)*sig**2/D0**2, 0.0], t_eval=tt, rtol=1e-11, atol=1e-14,
                    method="DOP853")
    adv = solve_ivp(rhs, (t_end, 0.0), [1/D1, 0.0, -2*w(t_end)*sig**2/D1**2, 0.0], t_eval=tt[::-1], rtol=1e-11,
                    atol=1e-14, method="DOP853")
    Ar = ret.y[0] + 1j*ret.y[1]
    Aa = (adv.y[0] + 1j*adv.y[1])[::-1]
    at = lambda A, t: A[int(np.argmin(np.abs(tt - t)))]
    devb = {k: abs(at(Ar, tb[k]))**2*(1 - w(tb[k])**2)**2 - 1 for k in ks}
    deva = {k: abs(at(Aa, ta[k]))**2*(1 - w(ta[k])**2)**2 - 1 for k in ks}
    return devb, deva, np.abs(Ar - Aa)
devb, deva, dfree = chirp_pass()
a_lz = math.sqrt(2*math.pi)/(2*1e-2)
print("   advanced, integrated back from the static response 40 spreads past the pole, the oscillator changes the squared static response by %.1e, %.1e and %.1e at 3, 5 and 10 sigma past it; the retarded one, %.1e, %.1e and %.1e before it; they differ by a free oscillation of size %.2f against (2 pi)^(1/2)/(2 sigma) = %.2f, constant to %.0e"
      % (tuple(abs(deva[k]) for k in (3.0, 5.0, 10.0)) + tuple(abs(devb[k]) for k in (3.0, 5.0, 10.0))
         + (dfree.mean(), a_lz, (dfree.max() - dfree.min())/dfree.mean())))
check(max(abs(deva[k] - dev[(k, 1)]) for k in (3.0, 5.0, 10.0)) < 1e-6 and max(abs(devb[k] - dev[(k, -1)]) for k in (3.0, 5.0, 10.0)) < 1e-6,
      "time reversal: past the pole the advanced oscillator matches the static response as the retarded one does before it")
check((dfree.max() - dfree.min())/dfree.mean() < 1e-3 and abs(dfree.mean()/a_lz - 1) < 0.02,
      "the advanced and retarded responses differ by a free oscillation at M2 of constant size, (2 pi)^(1/2)/(2 sigma) to 2 per cent")
f2_any = math.exp(brentq(lambda lf: math.log(Y_floor(M_STAR, math.exp(lf)*MP/math.sqrt(2)/(2*M_STAR) - 1, 5.0)/Y_NEED(M_STAR)),
                         math.log(3e-6), math.log(3e-3), xtol=1e-5))
MN_any = math.exp(brentq(lambda lm: math.log(Y_floor(math.exp(lm), M2s/(2*math.exp(lm)) - 1, 5.0)/Y_NEED(math.exp(lm))),
                         math.log(1e5), math.log(M_STAR), xtol=1e-5))
print("   beyond 5 sigma alone the collisions make the dark matter at the ceiling's mass at f2 = %.2e, and at the published coupling they overproduce every N1 above %.0f PeV"
      % (f2_any, MN_any/1e6))
check(3e-5 < f2_any < 5e-5 and 5e7 < MN_any < 2e8, "for any treatment the coupling must stay below %.1e for N1 to weigh the ceiling's mass" % f2_any)
f2_any10 = math.exp(brentq(lambda lf: math.log(Y_floor(M_STAR, math.exp(lf)*MP/math.sqrt(2)/(2*M_STAR) - 1, 10.0)/Y_NEED(M_STAR)),
                           math.log(3e-6), math.log(3e-3), xtol=1e-5))
MN_any10 = math.exp(brentq(lambda lm: math.log(Y_floor(math.exp(lm), M2s/(2*math.exp(lm)) - 1, 10.0)/Y_NEED(math.exp(lm))),
                           math.log(1e5), math.log(M_STAR), xtol=1e-5))
print("   beyond 10 sigma alone the collisions make the dark matter at the ceiling's mass at f2 = %.2e, and at the published coupling they overproduce every N1 above %.0f PeV"
      % (f2_any10, MN_any10/1e6))
check(f2_any < f2_any10 < 7e-5 and MN_any < MN_any10 < M_STAR,
      "beyond 10 sigma the collisions still make all the dark matter below the published coupling")
f2_1pc = {k: math.exp(brentq(lambda lf: math.log(Y_floor(M_STAR, math.exp(lf)*MP/math.sqrt(2)/(2*M_STAR) - 1, k)
                                                 /(0.01*Y_NEED(M_STAR))), math.log(1e-7), math.log(3e-4), xtol=1e-5))
          for k in (3.0, 5.0, 10.0)}
print("   for 1 per cent of the dark matter at the ceiling, collisions more than 3, 5 and 10 sigma from the pole need f2 below %.2e, %.2e and %.2e"
      % (f2_1pc[3.0], f2_1pc[5.0], f2_1pc[10.0]))
check(f2_1pc[3.0] < f2_1pc[5.0] < f2_1pc[10.0] < 1e-5, "whatever the treatment, 1 per cent at the ceiling needs f2 below 1e-5")
# Below the threshold the spread cannot open the N1 channel. A ghost made on its pole is a real state that decays
# when Gamma = H, and the spread then is (H M2)^(1/2) of an energy M2 that lies below 2 M_N.
spread_d = math.sqrt(CH*Td_t**2/MP*M2t)/M2t
print("   a ghost made on its pole at M2 = 2 M_* decays at T_d = %.0f GeV, where the spread is %.1e of its mass" % (Td_t, spread_d))
check(spread_d < 1e-9, "below the threshold the spread at decay is under 1e-9 of the ghost's mass, too small to reach an N1 pair")
# Off the pole every collision below the threshold lies above it, by at least 2 M_N - M2, and only those within a few
# spreads of it can feel the expansion. With M2 just under 2 M_* (section 4's largest yield) their share of the
# flat-space yield, and the factor by which the expansion would have to raise it to reach 1e-15 of the dark matter:
x_b = -1e-6
Yb_all, Yb_far = Y_floor(M_STAR, x_b, 0.0), Y_floor(M_STAR, x_b, 10.0)
Yb_4 = Y_below(M_STAR, (1 + x_b)*2*M_STAR)
check(abs(Yb_all/Yb_4 - 1) < 1e-4, "below the threshold the integral in sqrt s - M2 gives back section 4's yield (ratio %.6f)" % (Yb_all/Yb_4))
near_b = 1 - Yb_far/Yb_all
rise_b = (1e-15*Y_NEED(M_STAR) - Yb_far)/(Yb_all - Yb_far)
print("   M2 = 0.999999 x 2 M_*: collisions within ten spreads of the pole make %.1f per cent of the plasma's yield; to bring it to 1e-15 of the dark matter the expansion would have to raise theirs %.0f-fold"
      % (100*near_b, rise_b))
check(near_b < 0.02 and rise_b > 100, "below the threshold the collisions the expansion can touch make under 2 per cent of the yield")
check(1 - Y_floor(M_STAR, x_b, 30.0)/Yb_all > near_b, "plant: thirty spreads take a larger share than ten")

print("\n=== 10. the spin-0 state as a population ===")
# The spin-0 state is an ordinary particle, so it forms a population whatever the ghost is. On shell the massless
# plasma's classical trace couples to it as M0^2 (1 - 6 xi) sigma |H|^2/(sqrt6 M_P), which does not grow with energy;
# the anomaly couples it as sigma (b_i alpha_i/8 pi) F_i F_i/(sqrt6 M_P), an axion's coupling with f_a = sqrt6 M_P
# and c_i = b_i = 7, 19/6, 41/6. At leading order the 2 -> 2 squared amplitudes of CP-even and CP-odd couplings agree,
# so the plasma makes it at the axion's rate: Salvio, Strumia and Xue, Eq. (5.1), with the HTL function
# (m/T)^2 ln(2.25 T^2/m^2), whose yield for SU(3) is Graf and Steffen's Eq. (13); Salvio et al. find the full function
# about twice as large at g_3 = 0.85. The crossing makes it as it makes any real scalar, whose ceiling is 703.2 PeV
# (v7_bosons.py), whatever the plasma's temperature. Above two N1 the decays of both populations make N1 pairs; below,
# they release entropy.
FHTL = lambda m2: m2*math.log(2.25/m2)
def rate_axion_like(T, c3, c2, c1, f, fixed_g3=None):
    """Salvio, Strumia and Xue's Eq. (5.1), gauge terms, with the HTL functions: number per unit volume and time"""
    a1_, a2_, a3_ = alphas(math.pi*T)
    if fixed_g3 is not None:
        a3_ = fixed_g3**2/(4*math.pi)
    br = (8*c3**2*a3_**2*FHTL(4*math.pi*a3_) + 3*c2**2*a2_**2*FHTL(11/12*4*math.pi*a2_)
          + c1**2*a1_**2*FHTL(11/12*4*math.pi*a1_))
    return Z3*T**6/((2*math.pi)**5*f*f)*br
rate_sigma = lambda T: rate_axion_like(T, 7.0, 19/6, 41/6, math.sqrt(6)*MP)
def Y_made(rate, Tmax, Tlo):
    """number per unit entropy made from Tmax down to Tlo, with s H = (C/3) T^5/M_P"""
    if Tmax <= Tlo: return 0.0
    return quad(lambda lT: rate(math.exp(lT))/((C/3)*math.exp(lT)**5/MP), math.log(Tlo), math.log(Tmax), limit=200)[0]
for g3 in (0.3, 0.85):
    y_ax = Y_made(lambda T: rate_axion_like(T, 1.0, 0.0, 0.0, 1e10, fixed_g3=g3), 1e10, 1e-6)
    y_gs = 18.6*g3**6*math.log(1.501/g3)*(MP/2.4e18)
    check(abs(y_ax/y_gs - 1) < 0.01, "an axion at g3 = %.2f, f_a = T_R = 1e10 GeV: Graf and Steffen's 18.6 g^6 ln(1.501/g) to 1 per cent (%.4f)"
          % (g3, y_ax/y_gs))
check(abs(2*Y_made(lambda T: rate_axion_like(T, 1.0, 0.0, 0.0, 1e10, fixed_g3=0.85), 1e10, 1e-6)
          /Y_made(lambda T: rate_axion_like(T, 1.0, 0.0, 0.0, 1e10, fixed_g3=0.85), 2e10, 1e-6) - 1) < 1e-3,
      "plant: twice the highest temperature, twice the yield")
a3_12 = alphas(1e12)[2]
check(abs(a3_12**2/(32*math.pi**3*(math.sqrt(6)*MP/7)**2)/(8*49*a3_12**2/(1536*math.pi**3*MP**2)) - 1) < 1e-9,
      "the anomaly's width into gluons is an axion's, alpha_s^2 m^3/(32 pi^3 f_a^2), with f_a = sqrt6 M_P/7")
# The vacuum's trace anomaly ends the radiation solution at 0.88 M_P (section 11), so the hottest plasma taken here and
# in section 11 is T_I = 1e18 GeV, where the anomaly's energy changes H^2 by 1.2 per cent.
T_I = 1e18
Ysig_I = Y_made(rate_sigma, T_I, 1e3)
a1I, a2I, a3I = alphas(math.pi*T_I)
partsI = (8*49*a3I**2*FHTL(4*math.pi*a3I), 3*(19/6)**2*a2I**2*FHTL(11/12*4*math.pi*a2I),
          (41/6)**2*a1I**2*FHTL(11/12*4*math.pi*a1I))
print("   the plasma makes %.3e of them per unit entropy from T_max = 1e18 GeV (%.0f per cent through SU(3), g3 = %.2f there)"
      % (Ysig_I, 100*partsI[0]/sum(partsI), math.sqrt(4*math.pi*a3I)))
check(abs(Ysig_I/Y_made(rate_sigma, T_I/2, 1e3) - 2) < 0.1, "the yield goes nearly as the highest temperature: half of it gives %.3f of the yield"
      % (Y_made(rate_sigma, T_I/2, 1e3)/Ysig_I))
def gam_sig(M0, xi, MN=M_STAR):
    b2 = 1 - 4*MN*MN/(M0*M0)
    GN = MN*MN*M0*b2**1.5/(96*math.pi*MP**2) if b2 > 0 else 0.0
    return GN, (1 - 6*xi)**2*M0**3/(48*math.pi*MP**2) + gam_anom(M0)
def dilution_G(YX, M, G):
    """entropy after the decays over entropy before, the states at rest from T_i = 300 T_d, g_* constant"""
    Td = math.sqrt(G*MP/CH); Ti = 300*Td
    w0 = math.pi**2/30*GSTAR*Ti**4
    u0 = YX*M*2*math.pi**2/45*GSTAR*Ti**3
    def rhs(N, y):
        a = math.exp(N); H = math.sqrt((y[0]/a**3 + y[1]/a**4)/(3*MP*MP))
        return [-G/H*y[0], G/H*y[0]*a]
    sol = solve_ivp(rhs, (0.0, 24.0), [u0, w0], rtol=1e-11, atol=1e-300, method="LSODA")
    return (sol.y[1, -1]/w0)**0.75, Td
Dw, Tdw = dilution_G(1e-12, 1e9, sum(gam_sig(1e9, 0.0)))
check(abs((Dw - 1)/(math.sqrt(math.pi/2)*1e-12*1e9/Tdw) - 1) < 1e-3, "weak dilution matches (pi/2)^(1/2) Y M/T_d")
def share_cross(M0, xi):
    GN, GS = gam_sig(M0, xi)
    return 2*GN/(GN + GS)*(M0/M_CAP0)**2.5*M_STAR/M0
def share_plasma(M0, xi, Tm):
    GN, GS = gam_sig(M0, xi)
    return 2*GN/(GN + GS)*Y_made(rate_sigma, Tm, M0)/Y_NEED(M_STAR)
share_pole0 = lambda M0, xi: Y_scalaron(M0, M_STAR, xi=xi)/Y_NEED(M_STAR)
print("   below two N1 their decays release entropy:")
light = {}
for xi, name in ((0.0, "minimal"), (1/6, "conformal")):
    for M0 in (0.999*2*M_STAR, 1e8, 1e7):
        G0 = sum(gam_sig(M0, xi))
        DP, Td0 = dilution_G(Y_made(rate_sigma, T_I, M0), M0, G0)
        T1 = math.exp(brentq(lambda lT: dilution_G(Y_made(rate_sigma, math.exp(lT), M0), M0, G0)[0] - 1.01,
                             math.log(10*M0), math.log(1e3*MP)))
        light[(xi, M0)] = (DP - 1, T1)
        print("   %-9s Higgs, M0 = %.3e GeV: decays at %.3e GeV; from a plasma at 1e18 GeV entropy up %.2f per cent, the ceiling %.2f per cent (%.1f PeV); up 1 per cent at T_max = %.2e GeV"
              % (name, M0, Td0, 100*(DP - 1), 100*(DP**0.4 - 1), M_STAR*(DP**0.4 - 1)/1e6, T1))
check(0.005 < light[(0.0, 0.999*2*M_STAR)][0] < 0.01 and 0.1 < light[(1/6, 0.999*2*M_STAR)][0] < 0.25,
      "just below two N1 a plasma at 1e18 GeV raises the entropy %.2f per cent (minimal Higgs) or %.0f per cent (conformal)"
      % (100*light[(0.0, 0.999*2*M_STAR)][0], 100*light[(1/6, 0.999*2*M_STAR)][0]))
check(all(light[(xi, 1e7)][0] > light[(xi, 1e8)][0] > light[(xi, 0.999*2*M_STAR)][0] for xi in (0.0, 1/6)),
      "lighter states decay later and release more")
for xi, name in ((0.0, "minimal"), (1/6, "conformal")):
    M_bbn = math.exp(brentq(lambda lm: math.sqrt(sum(gam_sig(math.exp(lm), xi))*MP/CH) - 1e-3, math.log(1e2), math.log(1e9)))
    print("   %s Higgs: below M0 = %.2e GeV the state is still decaying when the plasma cools to 1 MeV" % (name, M_bbn))
print("   above two N1 their decays make N1 pairs (shares of the dark matter at M_*):")
print("   Higgs      M0 (GeV)    pole        crossing    plasma from 1e18 GeV")
for xi, name in ((0.0, "minimal"), (1/6, "conformal")):
    for M0 in (2.0e14, 1e15, 1e16, MP/math.sqrt(2)):
        print("   %-10s %-11.2e %-11.3e %-11.3e %.3e" % (name, M0, share_pole0(M0, xi), share_cross(M0, xi), share_plasma(M0, xi, T_I)))
M_pl1 = {xi: math.exp(brentq(lambda lm: math.log(share_plasma(math.exp(lm), xi, T_I)/0.01), math.log(2e14), math.log(T_I/2)))
         for xi in (0.0, 1/6)}
tot_min = lambda M0: share_pole0(M0, 0.0) + share_cross(M0, 0.0) + share_plasma(M0, 0.0, T_I)
M_tot1 = math.exp(brentq(lambda lm: math.log(tot_min(math.exp(lm))/0.01), math.log(2e14), math.log(MP/math.sqrt(2))))
print("   from a plasma at 1e18 GeV the decays make 1 per cent of the dark matter at M0 = %.2e GeV with a minimal Higgs and %.2e GeV with a conformal one"
      % (M_pl1[0.0], M_pl1[1/6]))
print("   minimal Higgs, pole, crossing and a plasma from 1e18 GeV together: 1 per cent at M0 = %.2e GeV (f0 = %.2e)" % (M_tot1, math.sqrt(2)*M_tot1/MP))
check(3e14 < M_pl1[0.0] < 4.5e14 and 1.1e16 < M_pl1[1/6] < 1.8e16, "a plasma at 1e18 GeV needs M0 above %.1e GeV (minimal Higgs) or %.1e GeV (conformal) for 1 per cent"
      % (M_pl1[0.0], M_pl1[1/6]))
# Salvio et al.'s full rate is up to about twice the leading one: what that does to the thresholds
tot_min2 = lambda M0: (share_pole0(M0, 0.0) + share_cross(M0, 0.0) + 2*share_plasma(M0, 0.0, T_I))
M_tot1_2 = math.exp(brentq(lambda lm: math.log(tot_min2(math.exp(lm))/0.01), math.log(2e14), math.log(MP/math.sqrt(2))))
T1_2 = {}
for xi in (0.0, 1/6):
    M0 = 0.999*2*M_STAR; G0 = sum(gam_sig(M0, xi))
    T1_2[xi] = math.exp(brentq(lambda lT: dilution_G(2*Y_made(rate_sigma, math.exp(lT), M0), M0, G0)[0] - 1.01,
                               math.log(10*M0), math.log(1e3*MP)))
print("   with twice the leading rate: 1 per cent at M0 = %.2e GeV (minimal Higgs, pole, crossing and a plasma from 1e18 GeV); just below two N1 the entropy rises 1 per cent at T_max = %.2e GeV (minimal) or %.2e GeV (conformal)"
      % (M_tot1_2, T1_2[0.0], T1_2[1/6]))
check(M_tot1 < M_tot1_2 < 1.5*M_tot1 and abs(T1_2[0.0]/light[(0.0, 0.999*2*M_STAR)][1] - 0.5) < 0.05,
      "twice the rate moves the heavy threshold up by under half and halves the temperature for 1 per cent of entropy")
gridH = np.exp(np.linspace(math.log(2e14), math.log(MP/math.sqrt(2)), 60))
cr_min = max(share_cross(m, 0.0) for m in gridH)
cr_conf = min(share_cross(m, 1/6) for m in gridH)
print("   the crossing's own states: at most %.1e of the dark matter with a minimal Higgs; with a conformal one %.2f at 2e14 GeV and at least %.4f up to f0 = 1"
      % (cr_min, share_cross(2e14, 1/6), cr_conf))
check(cr_min < 1e-3, "with a minimal Higgs the crossing's own spin-0 states add under 0.1 per cent from 2e14 GeV up")
check(cr_conf > 0.01, "with a conformal Higgs they make more than 1 per cent of the dark matter for every M0 from 2e14 GeV to f0 = 1")


print("\n=== 11. the spin-0 field the plasma's trace drives ===")
# The spin-0 state couples to the trace, and the plasma's trace is not zero: its running couplings make
# eps - 3p = c eps. With tau = M0 t and v = phi/M_P the field obeys v'' + (3/2 tau) v' + v = K c/tau^2,
# K = 3/(4 sqrt6). CPT makes phi even in eta; with t ~ eta^2 the mode tau^(-1/2) ~ 1/eta is odd and absent, so near
# the bang v = 2 K c ln tau + const: CPT fixes the drift and leaves the constant free. The field starts at T = M_P,
# where the low-energy treatment ends, with v = a and the drift's velocity, and its late oscillation is affine in a.
# c comes from the pressure at order g^2, p_2 = -T^2 [sum_B nu m^2/48 + sum_F nu m^2/96] over the asymptotic masses,
# with the gauge couplings and the top Yukawa run at one loop at mu = pi T; the plasmon term p_3 = T sum_B m^3/(12 pi)
# gives the next order.
# A Higgs with coupling xi to R adds to the trace. On shell a massless scalar's trace is -(1/2)(1 - 6 xi) box h^2, which
# vanishes in a static plasma; as the plasma cools <h^2> falls, and in radiation box <h^2> = -2 H^2 <h^2>, so
# eps - 3p gains -(1 - 6 xi) H^2 <sum h^2>, with <sum h^2> = T^2/3 for the four real fields, that is
# -(1 - 6 xi)(T/M_P)^2 eps/9. It enters the source with c, and near the bang it holds the field at
# -2B/tau = -(1 - 6 xi)(T/M_P)^2/(6 sqrt6), B = (1 - 6 xi) K M0/(18 C_H M_P).
from scipy.special import jv, gamma as gamma_fn
K_TR = 3/(4*math.sqrt(6))
EPS_C = math.pi**2/30*GSTAR
_lmu = np.linspace(math.log(173.0), math.log(1e21), 4000)
def _yt_rhs(l, y):
    a1, a2, a3 = alphas(math.exp(l))
    return [y[0]/(16*math.pi**2)*(4.5*y[0]**2 - 4*math.pi*(8*a3 + 2.25*a2 + 17/12*a1))]
_YT = solve_ivp(_yt_rhs, (_lmu[0], _lmu[-1]), [0.936], t_eval=_lmu, rtol=1e-10, atol=1e-12).y[0]
def couplings(T, w=(1, 1, 1, 1)):
    """g1^2, g2^2, g3^2 and y_t^2 at mu = pi T"""
    a1, a2, a3 = alphas(math.pi*T)
    yt = float(np.interp(math.log(math.pi*T), _lmu, _YT))
    return 4*math.pi*a1*w[0], 4*math.pi*a2*w[1], 4*math.pi*a3*w[2], yt*yt*w[3]
FERM = [(6, 4/3, 3/4, 1/36), (3, 4/3, 0, 4/9), (3, 4/3, 0, 1/9), (2, 0, 3/4, 1/4), (1, 0, 0, 1)]  # Weyl components per generation, C3, C2, Y^2
def p2(gs):
    g1, g2, g3, y2 = gs
    mH = 3*g2/16 + g1/16 + y2/4
    bos = 16*g3 + 6*11/12*g2 + 2*11/12*g1 + 4*mH
    fer = 3*sum(n*2*(c3*g3 + c2*g2 + yy*g1)/4 for n, c3, c2, yy in FERM) + 6*2*y2/8 + 3*2*y2/4
    return -(bos/48 + fer/96)
def p3(gs):
    g1, g2, g3, y2 = gs
    return (8*(2*g3)**1.5 + 3*(11/6*g2)**1.5 + (11/6*g1)**1.5 + 4*max(3*g2/16 + g1/16 + y2/4, 0)**1.5)/(12*math.pi)
def c_of(T, nlo=False, w=(1, 1, 1, 1), h=0.01):
    f = lambda lT: p2(couplings(math.exp(lT), w)) + (p3(couplings(math.exp(lT), w)) if nlo else 0.0)
    return (f(math.log(T) + h) - f(math.log(T) - h))/(2*h)/EPS_C
check(abs(p2((0, 0, 1, 0)) + 7/12) < 1e-12 and abs(p2((0, 1, 0, 0)) + 43/192) < 1e-12
      and abs(p2((1, 0, 0, 0)) + 55/576) < 1e-12 and abs(p2((0, 0, 0, 1)) + 5/96) < 1e-12,
      "the pressure at order g^2 is -(7/12 g3^2 + 43/192 g2^2 + 55/576 g1^2 + 5/96 y_t^2) T^4; QCD's is (g^2/6)(1 + 5 n_f/12)")
a3_13 = alphas(math.pi*1e13)[2]
check(abs(c_of(1e13, w=(0, 0, 1, 0))/(2*7/12*7*a3_13**2/EPS_C) - 1) < 1e-4, "plant: QCD alone gives c = 2 (7/12) 7 alpha_s^2/(pi^2 g_*/30)")
_lT = np.linspace(math.log(1e2), math.log(3e19), 700)
_CLO = np.array([c_of(math.exp(l)) for l in _lT])
_CNLO = np.array([c_of(math.exp(l), nlo=True) for l in _lT])
c_lo = lambda T: float(np.interp(math.log(T), _lT, _CLO))
c_nlo = lambda T: float(np.interp(math.log(T), _lT, _CNLO))
for T in (1e13, 1e16, MP):
    print("   T = %.1e GeV: c = %.2e at leading order, %.2e with the plasmon term (%.2f of it)" % (T, c_lo(T), c_nlo(T), c_nlo(T)/c_lo(T)))
rat = [c_nlo(T)/c_lo(T) for T in (1e13, 1e16, MP)]
check(0.14 < min(rat) and max(rat) < 0.26, "the next order lowers c four- to sevenfold")
# The vacuum's trace anomaly adds the Euler density's term, eps - 3p = (a/16 pi^2) E with E = 24 H^2 (a''/a), a sign
# that gives conformal fields a positive energy in de Sitter, where E = 24 H^4. a = (N_s + 11 N_D + 62 N_V)/360 counts
# every field light compared with H: the model's matter, 4 real scalars, 45 Weyl fermions and the three N (24 Dirac
# fermions, a Weyl or Majorana field being half of one) and 12 vectors, gives a = 1012/360. Quadratic gravity's own
# fields add 196/45 if they are quantised (de Berredo-Peixoto and Shapiro, Eq. 38: the counterterm 133/20 C^2 - 196/45 E,
# in the normalisation in which a real scalar gives 1/120 C^2 - 1/360 E). In radiation E = -24 H^4, so c gains
# c_E = -(a/2 pi^2)(H/M_P)^2 = -(a C_H^2/2 pi^2)(T/M_P)^4, and in a radiation bang the field follows its particular
# solution K c_E/3, which falls as T^4.
A_MAT = (4 + 11*24 + 62*12)/360
A_GRAV = 196/45
A_EUL = A_MAT
C_EUL = A_EUL*CH**2/(2*math.pi**2)
c_E = lambda T: -C_EUL*(T/MP)**4
v_E = -C_EUL*K_TR/3
T_Ec = math.exp(brentq(lambda lT: C_EUL*(math.exp(lT)/MP)**4 - c_lo(math.exp(lT)), math.log(1e15), math.log(MP)))
print("   the vacuum's Euler term adds c_E = -(a/2 pi^2)(H/M_P)^2 = -%.2f (T/M_P)^4 to c for the model's matter, a = %.3f; it passes c at %.2e GeV and the minimal Higgs term at %.2e GeV, and holds the field at %.3f (T/M_P)^4"
      % (C_EUL, A_EUL, T_Ec, MP/math.sqrt(9*C_EUL), v_E))
check(abs(A_EUL*360 - 1012) < 1e-9 and abs((24/360/(16*math.pi**2))/4*960*math.pi**2 - 1) < 1e-12,
      "a = 1012/360 for the model's matter, and with this sign a conformal scalar in de Sitter has the energy H^4/(960 pi^2)")
# The anomaly's energy. The tensor whose trace this is, -(a/8 pi^2) (3)H_mu nu, is conserved by itself on a conformally
# flat background and has rho_E = (3a/8 pi^2) H^4 in any flat FRW; conservation gives its trace 4 rho_E (Hdot + H^2)/H^2,
# which in radiation is c_E eps, with p_E = 5 rho_E/3. The expansion obeys 3 M_P^2 H^2 = eps + rho_E, the plasma's
# eps = 3 C_H^2 T^4 falling as T^4 since that tensor is conserved apart from it. The radiation branch exists only for
# eps < 6 pi^2 M_P^4/a, where it meets the de Sitter branch and dH/dt diverges.
# A Higgs with coupling xi to R adds its curvature energy: over the conformal value that eps counts, its energy gains
# -(1 - 6 xi)(H^2 f + H fdot)/2, f = <sum h^2> = h T^2/3, which is (1 - 6 xi) h H^2 T^2/6 while f falls as 1/a^2; h is
# 1 at leading order, and the next order's thermal mass lowers it (below). With hg = (1 - 6 xi) h the expansion obeys
# (3 M_P^2 - hg T^2/6) H^2 = eps + (3a/8 pi^2) H^4, and the branch ends at T^2 = 3 M_P^2/(2 C_H (9a/8 pi^2)^(1/2) + hg/6).
def H2_bg(T, a=A_EUL, hg=0.0):
    """H^2 on the radiation branch, written so that nothing cancels when the anomaly's energy is small"""
    eps = 3*CH**2*T**4
    B_ = 3*MP**2 - hg*T*T/6
    disc = B_*B_ - 4*(3*a/(8*math.pi**2))*eps
    return 2*eps/(B_ + math.sqrt(disc)) if disc >= 0 else float("nan")
def Hd_bg(T, a=A_EUL, hg=0.0):
    """dH/dt there: differentiating kap H^4 - (3 M_P^2 - G) H^2 + eps = 0 with eps ~ T^4, G = hg T^2/6 ~ T^2, T ~ 1/a"""
    eps = 3*CH**2*T**4; G = hg*T*T/6; H2 = H2_bg(T, a, hg)
    return -(2*eps + G*H2)/(3*MP**2 - G - 2*(3*a/(8*math.pi**2))*H2)
T_end = lambda a, hg=0.0: MP*math.sqrt(3/(2*CH*math.sqrt(9*a/(8*math.pi**2)) + hg/6))
rH2 = lambda T, a=A_EUL, hg=0.0: H2_bg(T, a, hg)/(CH*T*T/MP)**2
print("   the anomaly's energy (3a/8 pi^2) H^4 ends the radiation solution at %.3f M_P = %.3e GeV for the model's matter, at %.3f M_P with gravity's 196/45 added (a = %.3f), and at %.3f M_P for the Standard Model's fields alone"
      % (T_end(A_EUL)/MP, T_end(A_EUL), T_end(A_EUL + A_GRAV)/MP, A_EUL + A_GRAV, T_end(995.5/360)/MP))
print("   it raises H^2 above radiation's by %.2f per cent at 1e18 GeV (%.2f with gravity's), %.2f at M_P/2 (%.2f) and %.1f at 0.75 M_P"
      % (100*(rH2(T_I) - 1), 100*(rH2(T_I, A_EUL + A_GRAV) - 1), 100*(rH2(MP/2) - 1), 100*(rH2(MP/2, A_EUL + A_GRAV) - 1), 100*(rH2(0.75*MP) - 1)))
_Tc3 = 0.3*MP; _kapA = 3*A_EUL/(8*math.pi**2); _Hr2 = (CH*_Tc3**2/MP)**2
check(abs(-4*(_kapA*_Hr2**2/(3*MP*MP*_Hr2))/c_E(_Tc3) - 1) < 1e-12,
      "on the radiation solution the anomaly's energy is -c_E/4 of the plasma's, %.3f (T/M_P)^4 for the model's matter and %.3f for the Standard Model's fields, with p = 5 rho/3 and trace c_E eps"
      % (C_EUL/4, 995.5/360*CH**2/(8*math.pi**2)))
check(abs(3*MP**2*H2_bg(T_I) - _kapA*H2_bg(T_I)**2 - 3*CH**2*T_I**4)/(3*CH**2*T_I**4) < 1e-12,
      "the branch solves 3 M_P^2 H^2 = eps + (3a/8 pi^2) H^4")
_h = 1e-4
_Hdn = -T_I*math.sqrt(H2_bg(T_I))*(math.sqrt(H2_bg(T_I*(1 + _h))) - math.sqrt(H2_bg(T_I*(1 - _h))))/(2*_h*T_I)
check(abs(_Hdn/Hd_bg(T_I) - 1) < 1e-6 and abs(Hd_bg(1e10)/(-2*(CH*1e20/MP)**2) - 1) < 1e-9 and abs(rH2(1e10) - 1) < 1e-12,
      "dH/dt = -H T dH/dT on the branch, and far below it H and dH/dt are radiation's")
check(abs(T_end(995.5/360)/MP - 0.884) < 1e-3 and 0.87 < T_end(A_EUL)/MP < 0.89 and math.isnan(H2_bg(0.9*MP)) and rH2(T_I) > 1,
      "the radiation branch ends at 0.884 M_P for the Standard Model's a and %.3f for the model's; at 0.9 M_P there is none" % (T_end(A_EUL)/MP))
print("   at T_c = %.3e GeV, where the crossing ends, the anomaly's energy is %.1e of the plasma's" % (T_c, C_EUL/4*(T_c/MP)**4))
check(C_EUL/4*(T_c/MP)**4 < 1e-20, "where the crossing ends the anomaly's energy is under 1e-20 of the plasma's")
check(rH2(T_I) - 1 < 0.015 and rH2(T_I, A_EUL + A_GRAV) - 1 < 0.035,
      "at 1e18 GeV the anomaly's energy changes H^2 by %.1f per cent, and by %.1f per cent with gravity's fields"
      % (100*(rH2(T_I) - 1), 100*(rH2(T_I, A_EUL + A_GRAV) - 1)))

# At the next order, where the plasmon term enters c, the Higgs's thermal mass m_H = mu_H T, with mu_H^2 =
# 3 g2^2/16 + g1^2/16 + y_t^2/4 as in p2, lowers <h^2>: each real field holds a free quasiparticle's
# (1/2 pi^2) int k^2 dk n_B(w)/w, w^2 = k^2 + m_H^2, against the massless T^2/12.
def h2_frac(mu):
    """a real scalar's <phi^2> at mass mu T, over the massless T^2/12"""
    f = lambda x: x*x/math.sqrt(x*x + mu*mu)/math.expm1(math.sqrt(x*x + mu*mu))
    return 6/math.pi**2*quad(f, 0, 80, limit=400)[0]
def mu_H(T):
    g1, g2, g3, y2 = couplings(T)
    return math.sqrt(3*g2/16 + g1/16 + y2/4)
_HN = np.array([h2_frac(mu_H(math.exp(l))) for l in _lT])
h_nlo = lambda T: float(np.interp(math.log(T), _lT, _HN))
check(abs(h2_frac(0.0) - 1) < 1e-9 and abs(h2_frac(0.01) - (1 - 0.03/math.pi)) < 2e-4,
      "a real scalar's <phi^2> is T^2/12 when massless, and falls by m T/(4 pi) for m << T")
print("   at the next order the Higgs's thermal mass, %.2f T at M_P and %.2f T at 1e16 GeV, lowers <h^2> to %.3f and %.3f of T^2/12"
      % (mu_H(MP), mu_H(1e16), h_nlo(MP), h_nlo(1e16)))
# A minimally coupled Higgs's curvature energy in the expansion: it ends the branch lower and raises H^2 further. The
# next order's h varies slowly with T; dH/dt takes it as constant, which moves dH/dt by about 1e-5 of itself.
T_eh = T_end(A_EUL, 1.0)
T_ehn = brentq(lambda T: T - T_end(A_EUL, h_nlo(T)), 0.5*MP, MP, xtol=1e-6)
H_end = lambda a, hg=0.0: math.sqrt(6*CH**2*T_end(a, hg)**4/(3*MP**2 - hg*T_end(a, hg)**2/6))
print("   a minimally coupled Higgs's curvature energy, (1 - 6 xi) h H^2 T^2/6, ends the branch at %.4f M_P (%.4f with the next order's <h^2>), against %.4f for a conformal Higgs; with the anomaly's energy it raises H^2 above radiation's by %.2f per cent at 1e18 GeV (%.2f at the next order) and %.2f at M_P/2"
      % (T_eh/MP, T_ehn/MP, T_end(A_EUL)/MP, 100*(rH2(T_I, A_EUL, 1.0) - 1), 100*(rH2(T_I, A_EUL, h_nlo(T_I)) - 1), 100*(rH2(MP/2, A_EUL, 1.0) - 1)))
print("   where the branch ends H = %.2f M_P, %.2f times the temperature, for a conformal Higgs and %.2f M_P, %.2f times it, for a minimal one: the expansion outruns the plasma's temperature before the branch ends"
      % (H_end(A_EUL)/MP, H_end(A_EUL)/T_end(A_EUL), H_end(A_EUL, 1.0)/MP, H_end(A_EUL, 1.0)/T_eh))
_H2h = H2_bg(T_I, A_EUL, 1.0)
check(abs(3*MP**2*_H2h - _kapA*_H2h**2 - 3*CH**2*T_I**4 - _H2h*T_I**2/6)/(3*CH**2*T_I**4) < 1e-12,
      "with a minimal Higgs the branch solves 3 M_P^2 H^2 = eps + (3a/8 pi^2) H^4 + H^2 T^2/6")
_Hdh = -T_I*math.sqrt(_H2h)*(math.sqrt(H2_bg(T_I*(1 + _h), A_EUL, 1.0)) - math.sqrt(H2_bg(T_I*(1 - _h), A_EUL, 1.0)))/(2*_h*T_I)
_Hd_no = -2*3*CH**2*T_I**4/(3*MP**2 - T_I**2/6 - 2*_kapA*_H2h)
check(abs(_Hdh/Hd_bg(T_I, A_EUL, 1.0) - 1) < 1e-6 and abs(_Hdh/_Hd_no - 1) > 1e-3,
      "with it dH/dt is still -H T dH/dT on the branch; plant: without the Higgs's term in the numerator it is not")
check(T_eh < T_ehn < T_end(A_EUL) and math.isnan(H2_bg(1.0001*T_eh, A_EUL, 1.0)) and not math.isnan(H2_bg(0.9999*T_eh, A_EUL, 1.0))
      and abs(H_end(A_EUL)**2/H2_bg(T_end(A_EUL)*(1 - 1e-13), A_EUL) - 1) < 1e-5,
      "a minimal Higgs ends the branch at %.3f M_P, below the conformal Higgs's %.3f" % (T_eh/MP, T_end(A_EUL)/MP))
check(H_end(A_EUL) > 4*T_end(A_EUL) and H_end(A_EUL, 1.0) > 4*T_eh and 0.015 < rH2(T_I, A_EUL, 1.0) - 1 < 0.025,
      "where the branch ends H exceeds four times the temperature; at 1e18 GeV a minimal Higgs raises H^2 %.1f per cent with the anomaly" % (100*(rH2(T_I, A_EUL, 1.0) - 1)))
# The field. Above T_s = 3e16 GeV, with the anomaly's energy and the Higgs's curvature energy in H (bg), the friction is
# 3H/M0 and the sources carry the branch's a''/a = dH/dt + H^2: the Higgs term (1 - 6 xi)(a''/a)<h^2>, from box f =
# 2 (a''/a) f for f ~ 1/a^2, and the Euler term 4 rho_E (a''/a)/H^2; below T_s the anomaly's energy is about 1e-8 of the
# plasma's and the Higgs's about 1e-5, the expansion is radiation's, and tau = M0 t runs on with radiation's value at
# T_s. Without a radiation bang above T_i, CPT does not fix the field's velocity there; the field takes the velocity of
# the forced path. To first order in the shares of H^2, delta_E the anomaly's, falling as T^4, and delta_h the Higgs's,
# falling as T^2, delta their sum, that path is the Higgs term's -(1 - 6 xi)(T/M_P)^2/(6 sqrt6), exact in any expansion,
# the Euler term's v_E (T/M_P)^4 (1 + delta_E/2 + 2 delta_h/3), and the drift, whose velocity in tau is H/H_rad times
# radiation's, times (1 + delta) for the Euler term and (1 - delta_E/3) for the drift; vel_rad keeps radiation's velocity
# instead.
def run_field(M0, a, src_on=True, cf=c_lo, tau_end=4000.0, Ti=MP, rest=False, xi=None, euler=True, bg=False, a_an=None,
              vel_rad=False, Ts=3e16):
    """the field from T_i with v = a; velocity 0 (rest) or the forced path's; xi None leaves the Higgs's curvature term
    out, a number puts in a Higgs with that coupling to R, with <h^2> at the order of cf; the Euler term with
    coefficient a_an (A_EUL if None, 0 if euler is False); bg puts the anomaly's energy into H above T_s;
    returns (v - v_forced, v'), T, sol"""
    aa = (A_EUL if a_an is None else a_an) if euler else 0.0
    CE_ = aa*CH**2/(2*math.pi**2)
    cE = lambda T: -CE_*(T/MP)**4
    tau_ri = M0*MP/(2*CH*Ti*Ti)
    Tof = lambda tau: math.sqrt(M0*MP/(2*CH*tau))
    hf = 0.0 if xi is None else 1 - 6*xi
    hm = h_nlo if cf is c_nlo else (lambda T: 1.0)
    c_h = lambda T: -hf*hm(T)*(T/MP)**2/9
    hg = lambda T: hf*hm(T)                              # the Higgs's curvature energy in H, as H2_bg takes it
    B = hf*hm(Ti)*K_TR*M0/(18*CH*MP)
    SE = -CE_*K_TR*(M0/(2*CH*MP))**2                   # the Euler term's source is SE/tau^4 in radiation
    use_bg = bg and (aa > 0 or hf != 0.0) and Ti > Ts
    if use_bg:
        lTg = np.linspace(math.log(Ts), math.log(Ti), 4001)
        Tg = np.exp(lTg)
        Hg = np.sqrt([H2_bg(T, aa, hg(T)) for T in Tg]); Hrg = CH*Tg**2/MP
        dd = M0*(1/Hrg - 1/Hg)                          # d tau/d ln T = -M0/H, against radiation's
        corr = np.concatenate([[0.0], np.cumsum(0.5*(dd[1:] + dd[:-1])*np.diff(lTg))])
        taug = M0*MP/(2*CH*Tg**2) + corr
        ltg, lTr = np.log(taug)[::-1], lTg[::-1]
        ls_s, tau_i = ltg[-1], taug[-1]
    else:
        ls_s, tau_i = -np.inf, tau_ri
    def rhs(sl, y):
        tau = math.exp(sl)
        if sl < ls_s:
            T_ = math.exp(float(np.interp(sl, ltg, lTr)))
            H2 = H2_bg(T_, aa, hg(T_)); Hr2 = (CH*T_*T_/MP)**2
            q = Hd_bg(T_, aa, hg(T_)) + H2
            fr = 3*math.sqrt(H2)/M0
            S_ = (4*K_TR*Hr2/M0**2*(cf(T_) - c_h(T_)*q/Hr2 + 3*aa/(2*math.pi**2)*H2*q/(3*CH**2*T_**4))
                  if src_on else 0.0)
        else:
            T_ = Tof(tau); fr = 1.5/tau
            S_ = K_TR*(cf(T_) + c_h(T_) + cE(T_))/tau**2 if src_on else 0.0
        return [tau*y[1], tau*(S_ - fr*y[1] - y[0])]
    if rest or not src_on:
        v1 = 0.0
    elif use_bg and not vel_rad:
        dI, dE_ = rH2(Ti, aa, hg(Ti)) - 1, rH2(Ti, aa) - 1
        v1 = math.sqrt(1 + dI)*((1 - dE_/3)*2*K_TR*cf(Ti)/tau_ri + 2*B/tau_ri**2 - (1 + dI)*2*SE/(3*tau_ri**3))
    else:
        v1 = 2*K_TR*cf(Ti)/tau_ri + 2*B/tau_ri**2 - 2*SE/(3*tau_ri**3)
    sol = solve_ivp(rhs, (math.log(tau_i), math.log(tau_end)), [a, v1], method="DOP853", rtol=1e-10, atol=1e-18,
                    dense_output=True)
    Te = Tof(tau_end)
    vf = K_TR*(cf(Te) + c_h(Te) + cE(Te))/tau_end**2 if src_on else 0.0
    return np.array([sol.y[0, -1] - vf, sol.y[1, -1]]), Te, sol
def path_bg(Ti, xi=0.0, aa=A_EUL, hmT=1.0):
    """the forced path's value at T_i with the anomaly's and the Higgs's energies in H, to first order in their shares
    of H^2, delta_E and delta_h"""
    hf = 0.0 if xi is None else 1 - 6*xi
    vE_ = -aa*CH**2/(2*math.pi**2)*K_TR/3
    dE_ = rH2(Ti, aa) - 1 if aa > 0 else 0.0
    dh_ = rH2(Ti, aa, hf*hmT) - 1 - dE_
    return -hf*hmT/(6*math.sqrt(6))*(Ti/MP)**2 + vE_*(Ti/MP)**4*(1 + dE_/2 + 2*dh_/3)
Y_field = lambda X, T, M0: 0.5*float(X @ X)*M0*MP*MP/(SC*T**3)       # n = rho/M0 = M0 M_P^2 |X|^2/2
_, _, sf = run_field(1e14, 1e-3, src_on=False, tau_end=50.0, Ti=1e18)
tt = np.array([0.5, 3.0, 20.0, 49.0])
check(np.max(np.abs(sf.sol(np.log(tt))[0] - 1e-3*gamma_fn(1.25)*(2/tt)**0.25*jv(0.25, tt))) < 1e-9,
      "plant: without the source a frozen field follows Gamma(5/4) (2/tau)^(1/4) J_(1/4)(tau)")
cfix = lambda T: 1.0e-4
ti_ = 2e14/(2*CH*MP)
_, _, sr = run_field(2e14, 0.0, cf=cfix, rest=True, tau_end=1e-2, euler=False)
check(abs(sr.y[0, -1]/(2*K_TR*1e-4*(math.log(1e-2/ti_) - 2 + 2*math.sqrt(ti_/1e-2))) - 1) < 2e-3,
      "plant: from rest with constant c the field follows 2 K c [ln(tau/tau_i) - 2 + 2 (tau_i/tau)^(1/2)]")
_, _, sc_ = run_field(2e14, 0.0, cf=cfix, tau_end=1e-2, euler=False)
check(abs(sc_.y[0, -1]/(2*K_TR*1e-4*math.log(1e-2/ti_)) - 1) < 2e-3, "with the drift's velocity it follows 2 K c ln(tau/tau_i), with no odd mode")
X2, T2e, _ = run_field(2e14, 0.0, euler=False, Ti=T_I)
Toc = math.sqrt(2e14*MP/CH)
A2 = math.sqrt(float(X2 @ X2))*4000.0**0.75/c_lo(Toc)
check(abs(Y_field(X2, T2e, 2e14)/(0.5*c_lo(Toc)**2*A2**2*(2*CH)**1.5*(MP/2e14)**0.5/SC) - 1) < 1e-9,
      "the quanta per unit entropy are (1/2) c^2 A^2 (2 C_H)^(3/2) (M_P/M0)^(1/2)/s_c, A = %.2f at 2e14 GeV for the field zero at 1e18 GeV" % A2)
# checks of the anomaly's background in the solver: with a vanishing anomaly it is radiation's, and with the anomaly
# the frozen field, started at rest at 1e18 GeV, barely moves at late times
Xr_, _, _ = run_field(2e15, 1e-3, src_on=False, Ti=T_I)
Xb_, _, _ = run_field(2e15, 1e-3, src_on=False, Ti=T_I, bg=True, a_an=1e-9)
check(np.max(np.abs(Xb_ - Xr_)) < 1e-12, "plant: with a vanishing anomaly the background solver gives back radiation's field")
Xg_, _, _ = run_field(2e15, 1e-3, src_on=False, Ti=T_I, bg=True)
check(0 < np.max(np.abs(Xg_ - Xr_))/np.max(np.abs(Xr_)) < 1e-3,
      "with the anomaly's energy the frozen field's late oscillation moves by %.1e of itself" % (np.max(np.abs(Xg_ - Xr_))/np.max(np.abs(Xr_))))
def best_value(M0, cf=c_lo, xi=0.0, Ti=T_I, euler=True, bg=True, a_an=None, vel_rad=False):
    """the starting value that leaves the least oscillation, and the oscillations from zero and from the unit value"""
    X0, Te, _ = run_field(M0, 0.0, cf=cf, xi=xi, Ti=Ti, euler=euler, bg=bg, a_an=a_an, vel_rad=vel_rad)
    Xh, _, _ = run_field(M0, 1.0, src_on=False, Ti=Ti, euler=euler, bg=bg, a_an=a_an)
    return -float(X0 @ Xh)/float(Xh @ Xh), X0, Xh, Te
def family(M0, cf=c_lo, xi=0.0, euler=True, Ti=T_I, bg=True, a_an=None, vel_rad=False):
    """quanta per unit entropy with the field at zero when the plasma was at T_i, and with the best starting value;
    xi the Higgs's coupling to R (None leaves its term out)"""
    ast, X0, Xh, Te = best_value(M0, cf, xi, Ti, euler, bg, a_an, vel_rad)
    return Y_field(X0, Te, M0), Y_field(X0 + ast*Xh, Te, M0)
# Checks of the Higgs term. Alone, with c = 0 and the field started on it, the field follows -2B/tau while tau << 1.
# A conformal Higgs, xi = 1/6, leaves it out. The least-excited start sits on the path it sets.
c_zero = lambda T: 0.0
v_h = -1/(6*math.sqrt(6))
_, _, sh_ = run_field(1e15, v_h, cf=c_zero, xi=0.0, tau_end=1e-2, euler=False)
tau_i15 = 1e15/(2*CH*MP)
check(abs(sh_.y[0, -1]/(v_h*tau_i15/1e-2) - 1) < 1e-3,
      "with c = 0 the Higgs term alone holds the field at -(T/M_P)^2/(6 sqrt6), -0.0680 at M_P, while tau << 1")
check(family(1e15, xi=1/6) == family(1e15, xi=None), "a conformal Higgs adds no term")
_, _, sh2 = run_field(1e15, 0.0, cf=c_zero, xi=0.0, tau_end=1e-2, euler=False)
check(abs(sh2.y[0, -1]/(v_h*tau_i15/1e-2) - 1) > 0.5, "plant: started at zero, off that path, the field does not follow it")
_, _, se_ = run_field(1e15, v_E, cf=c_zero, xi=None, tau_end=1e-2)
check(abs(se_.y[0, -1]/(v_E*(tau_i15/1e-2)**2) - 1) < 1e-3,
      "with c = 0 and no Higgs term the Euler term alone holds the field at %.3f (T/M_P)^4 while tau << 1" % v_E)
_, _, se2 = run_field(1e15, 0.0, cf=c_zero, xi=None, tau_end=1e-2)
check(abs(se2.y[0, -1]/(v_E*(tau_i15/1e-2)**2) - 1) > 0.5, "plant: started at zero, off the Euler term's path, the field does not follow it")
# The same with the anomaly's energy in H, from 1e18 GeV: started on the first-order path, the field follows it; started
# at radiation's value it carries a constant offset of -v_E (T_i/M_P)^4 delta/2 for good.
path_I = path_bg(T_I)
v_hI, v_EI = v_h*(T_I/MP)**2, v_E*(T_I/MP)**4
T_01 = math.sqrt(1e15*MP/(2*CH*1e-2))
v_end = path_bg(T_01)
_, _, sb_ = run_field(1e15, path_I, cf=c_zero, xi=0.0, tau_end=1e-2, Ti=T_I, bg=True)
_, _, sb2 = run_field(1e15, v_hI + v_EI, cf=c_zero, xi=0.0, tau_end=1e-2, Ti=T_I, bg=True)
dev_b, dev_b2 = sb_.y[0, -1]/v_end - 1, sb2.y[0, -1]/v_end - 1
print("   with the anomaly's energy in H, started at 1e18 GeV on the path to first order the field follows it to %.1e by tau = 0.01 (T = %.2e GeV); started at radiation's value, %.4f M_P, it misses by %.3f"
      % (abs(dev_b), T_01, v_hI + v_EI, abs(dev_b2)))
check(abs(dev_b) < 1e-2, "with the anomaly's energy in H the field started on the first-order path follows it to %.0e" % abs(dev_b))
off_I = path_I - (v_hI + v_EI)
check(abs(dev_b2) > 0.03 and abs((sb2.y[0, -1] - sb_.y[0, -1])/(-off_I) - 1) < 0.05,
      "plant: started at radiation's value it keeps the offset -v_E (T_i/M_P)^4 (delta_E/2 + 2 delta_h/3) = %.1e M_P" % (-off_I))
T_hc = {nm: math.exp(brentq(lambda lT: (math.exp(lT)/MP)**2/9*hm(math.exp(lT)) - cf(math.exp(lT)), math.log(1e14), math.log(MP)))
        for nm, cf, hm in (("lo", c_lo, lambda T: 1.0), ("nlo", c_nlo, h_nlo))}
print("   a minimally coupled Higgs adds -(T/M_P)^2/9 to c, -0.111 at M_P; it passes c at %.2e GeV (leading order) and %.2e GeV (next order, with its thermal mass)"
      % (T_hc["lo"], T_hc["nlo"]))
check(1e16 < T_hc["nlo"] < T_hc["lo"] < 2e17, "the Higgs term outweighs c above about 1e17 GeV")
def BRN(M0, xi):
    GN, GS = gam_sig(M0, xi)
    return GN/(GN + GS) if GN > 0 else 0.0
needS = Y_NEED(M_STAR)
fam = {}
print("   above two N1, shares of the dark matter at M_*; 'zero' starts the field at zero when the plasma was at 1e18 GeV, 'best' at the value that leaves least")
print("   M0 (GeV)   minimal Higgs: quanta zero  best     shares zero  best        conformal: quanta zero  best     shares zero  best")
famC = {}
for M0 in (2e14, 1e15, 4e15, 1e16, 5e16, MP/math.sqrt(2)):
    fam[M0] = family(M0)
    famC[M0] = family(M0, xi=1/6)
    Y0, Yb = fam[M0]
    Z0, Zb = famC[M0]
    print("   %-10.2e %-11.3e %-11.3e %-11.3e %-11.3e %-11.3e %-11.3e %-11.3e %.3e" % (M0, Y0, Yb, 2*BRN(M0, 0)*Y0/needS,
          2*BRN(M0, 0)*Yb/needS, Z0, Zb, 2*BRN(M0, 1/6)*Z0/needS, 2*BRN(M0, 1/6)*Zb/needS))
def thr_field(xi, best, cf=c_lo, extra=lambda M0: 0.0, **kw):
    f = lambda lm: math.log((2*BRN(math.exp(lm), xi)*family(math.exp(lm), cf, xi, **kw)[best]/needS + extra(math.exp(lm)))/0.01)
    return math.exp(brentq(f, math.log(2e14), math.log(MP/math.sqrt(2)), xtol=1e-5))
others = lambda M0: share_pole0(M0, 0.0) + share_cross(M0, 0.0) + share_plasma(M0, 0.0, T_I)
Mf = {(xi, b): thr_field(xi, b) for xi, b in ((0.0, 0), (0.0, 1), (1/6, 1))}
sh_c0 = 2*BRN(MP/math.sqrt(2), 1/6)*famC[MP/math.sqrt(2)][0]/needS
# CPT leaves the field's constant free in a radiation bang, and nothing fixes it above 1e18 GeV. As for N1, the ceiling
# takes the least-excited state: the constant that leaves the least oscillation ('best'). The field zero at 1e18 GeV,
# or at 0.1 M_P, shows how far other values move the threshold.
M_all = thr_field(0.0, 1, extra=others)
M_all_nlo = thr_field(0.0, 1, cf=c_nlo, extra=others)
M_zero = thr_field(0.0, 0, extra=others)
M_zero_nlo = thr_field(0.0, 0, cf=c_nlo, extra=others)
print("   the field alone makes 1 per cent at M0 = %.2e GeV with a minimal Higgs from zero, and with a conformal one from zero %.2e of the dark matter at f0 = 1; from the best start 1 per cent at %.2e or %.2e GeV"
      % (Mf[(0.0, 0)], sh_c0, Mf[(0.0, 1)], Mf[(1/6, 1)]))
print("   minimal Higgs, field least excited, pole, crossing and a plasma from 1e18 GeV together: 1 per cent at M0 = %.3e GeV (f0 = %.2e); with the next-order c %.2e GeV (f0 = %.2e)"
      % (M_all, math.sqrt(2)*M_all/MP, M_all_nlo, math.sqrt(2)*M_all_nlo/MP))
print("   with the field zero when the plasma was at 1e18 GeV: %.3e GeV (f0 = %.2e), or %.3e GeV with the next-order c"
      % (M_zero, math.sqrt(2)*M_zero/MP, M_zero_nlo))
check(1.4e15 < M_all < 1.9e15 and M_all_nlo < M_all < M_zero and M_zero_nlo < M_zero,
      "with a minimal Higgs and the field least excited every source together stays under 1 per cent above %.1e GeV; a zero start needs more" % M_all)
a_best = best_value(M_all)[0]
a_best0 = best_value(M_all, euler=False)[0]
pE_I = path_I - v_hI
print("   at M0 = %.3e GeV the least-excited value is %.4f M_P when the plasma was at 1e18 GeV, %.1e M_P from the path the Higgs and Euler terms set, %.4f M_P; without the Euler term %.4f and %.4f M_P"
      % (M_all, a_best, path_I - a_best, path_I, a_best0, v_hI))
check(abs(a_best - path_I) < 1e-3 and abs(a_best0 - v_hI) < 1e-3,
      "the least-excited start lies within 1e-3 M_P of the path the Higgs and Euler terms set, and without the Euler term of the Higgs term's")
check(abs(a_best - a_best0 - pE_I) < 1e-5, "the Euler term moves the least-excited value by its own path's value at 1e18 GeV, %.4f M_P" % pE_I)
# At 1e18 GeV the field is a small part of the energy: on its path v falls as a^-2 (Higgs term) and a^-4 (Euler term), so
# dv/dt = -H (2 v_h + 4 v_E) and its kinetic energy is (2 v_h + 4 v_E)^2/6 of the plasma's 3 M_P^2 H^2; its mass term is
# (M0/H)^2 smaller still, and the factor between the frames, exp((2/3)^(1/2) phi/M_P), stays near one.
kin_I = (2*v_hI + 4*v_EI)**2/6
kin_MP = (2*v_h + 4*v_E)**2/6
conf_I = math.exp(math.sqrt(2/3)*a_best)
print("   at 1e18 GeV the field on its path carries %.1e of the plasma's energy, and the factor between the frames, exp((2/3)^(1/2) phi/M_P), is %.3f at the least-excited start"
      % (kin_I, conf_I))
check(kin_I < 1e-3 and abs(conf_I - 1) < 0.02, "from 1e18 GeV the field changes the expansion by under 0.1 per cent and the couplings linear in it by under 2 per cent")
check(abs(kin_MP - 0.11) < 0.01, "plant: on radiation's path at M_P the field would carry %.2f of the plasma's energy" % kin_MP)
M_all0 = thr_field(0.0, 1, extra=others, euler=False)
M_zero0 = thr_field(0.0, 0, extra=others, euler=False)
print("   without the Euler term the least-excited threshold is %.3e GeV and the zero start's %.3e GeV" % (M_all0, M_zero0))
check(abs(M_all0/M_all - 1) < 1e-3 and M_zero0 < M_zero,
      "the Euler term dies away long before H = M0: it leaves the least-excited threshold in place and moves a zero start further off")
# The threshold does not depend on a, nor on the anomaly's energy in H, nor on the starting velocity's factors.
M_all_g = thr_field(0.0, 1, extra=others, a_an=A_EUL + A_GRAV)
M_all_tr = thr_field(0.0, 1, extra=others, bg=False)
M_all_vr = thr_field(0.0, 1, extra=others, vel_rad=True)
M_zero_g = thr_field(0.0, 0, extra=others, a_an=A_EUL + A_GRAV)
print("   least-excited threshold %.4e GeV; with gravity's 196/45 in a %.4e, with a = 0 %.4e, without the anomaly's energy in H %.4e, with radiation's starting velocity %.4e"
      % (M_all, M_all_g, M_all0, M_all_tr, M_all_vr))
print("   the zero start's threshold: %.3e GeV; with a = 0 %.3e, with gravity's fields %.3e" % (M_zero, M_zero0, M_zero_g))
spread_a = max(abs(m/M_all - 1) for m in (M_all_g, M_all0, M_all_tr))
vr_shift = M_all_vr/M_all - 1
check(spread_a < 1e-3, "the least-excited threshold moves by under 0.1 per cent (%.3f) with a and with the anomaly's energy in H" % (100*spread_a))
# It does depend on the velocity at 1e18 GeV: a velocity off the forced path excites the mode that CPT removes in a
# radiation bang, which no choice of the starting value can absorb, and the least-excited oscillation, a cancellation
# by four orders of magnitude, feels it.
check(0.01 < abs(vr_shift) < 0.1, "it depends on the field's velocity at 1e18 GeV: radiation's in place of the forced path's moves it %.1f per cent" % (100*vr_shift))
def family_from(M0, Ti, cf=c_lo, xi=0.0):
    """as family, with the field started at T_i"""
    ast, X0, Xh, Te = best_value(M0, cf, xi, Ti=Ti)
    return Y_field(X0, Te, M0), Y_field(X0 + ast*Xh, Te, M0)
agree01 = family_from(M_all, 0.1*MP)[1]/family(M_all)[1] - 1
M_zero01 = math.exp(brentq(lambda lm: math.log((2*BRN(math.exp(lm), 0.0)*family_from(math.exp(lm), 0.1*MP)[0]/needS
                                                + others(math.exp(lm)))/0.01), math.log(2e14), math.log(MP/math.sqrt(2)), xtol=1e-5))
print("   started at 0.1 M_P the least-excited value leaves the same quanta to %.1e; the field zero there puts the threshold at %.3e GeV"
      % (abs(agree01), M_zero01))
check(abs(agree01) < 0.02 and M_all < M_zero01, "the least-excited value does not depend on where the field starts, and a zero start there needs more too")
others5 = lambda M0: share_pole0(M0, 0.0) + share_cross(M0, 0.0) + 5*share_plasma(M0, 0.0, T_I)
M_all5 = thr_field(0.0, 1, extra=others5)
print("   with the plasma's rate five times the leading one, every source together makes 1 per cent at M0 = %.3e GeV" % M_all5)
check(M_all <= M_all5 < 2*M_all, "a plasma rate up to five times the leading one moves that threshold by under a factor of two")
# above two N1 the state's decays into the plasma release entropy too, after the crossing has made its N1
Ytot_all = (family(M_all)[1] + Y_made(rate_sigma, T_I, M_all) + RHO_OVER_S*M_all**1.5/M_CAP0**2.5)
D_all, Td_all = dilution_G(Ytot_all, M_all, sum(gam_sig(M_all, 0.0)))
print("   at M0 = %.3e GeV the field's, the plasma's and the crossing's quanta, %.2e per unit entropy, decay at %.1e GeV and raise the entropy %.4f per cent"
      % (M_all, Ytot_all, Td_all, 100*(D_all - 1)))
check(D_all - 1 < 1e-3, "above that threshold the spin-0 state's decays raise the entropy by under 0.1 per cent, which moves the ceiling under 0.2 PeV, a tenth of its uncertainty")
# The least-excited value is a choice, and the threshold is sensitive to it: a start d away leaves X_best + d Xh.
def thr_off(d, cf=c_lo, oth=None, **kw):
    oth = others if oth is None else oth
    def tot(M0):
        ast, X0, Xh, Te = best_value(M0, cf, 0.0, **kw)
        return 2*BRN(M0, 0.0)*Y_field(X0 + (ast + d)*Xh, Te, M0)/needS + oth(M0)
    return math.exp(brentq(lambda lm: math.log(tot(math.exp(lm))/0.01), math.log(2e14), math.log(MP/math.sqrt(2)), xtol=1e-5))
M_off = {d: thr_off(d) for d in (1e-4, 1e-3, 0.5)}
print("   a start 1e-4, 1e-3 and 0.5 M_P from the least-excited value puts the threshold at %.2e, %.2e and %.2e GeV (f0 = %.2e, %.2e, %.2f)"
      % (M_off[1e-4], M_off[1e-3], M_off[0.5], math.sqrt(2)*M_off[1e-4]/MP, math.sqrt(2)*M_off[1e-3]/MP, math.sqrt(2)*M_off[0.5]/MP))
check(M_all < M_off[1e-4] < M_off[1e-3] < M_zero < M_off[0.5] < MP/math.sqrt(2),
      "the threshold rises with the start's distance from the least-excited value, and any start within 0.5 M_P leaves room below f0 = 1")
check(abs(thr_off(-1e-3)/M_off[1e-3] - 1) < 1e-3, "plant: a start on the other side of the least-excited value, as far, gives the same threshold")
M_both = thr_off(1e-4, oth=others5)
M_off4_g = thr_off(1e-4, a_an=A_EUL + A_GRAV)
M_off4_vr = thr_off(1e-4, vel_rad=True)
print("   a start 1e-4 M_P away with the plasma's rate five times the leading one: %.3e GeV; that start with gravity's 196/45 in a %.3e GeV, with radiation's starting velocity %.3e GeV"
      % (M_both, M_off4_g, M_off4_vr))
check(M_off[1e-4] < M_both < 1.3*M_off[1e-4] and abs(M_off4_g/M_off[1e-4] - 1) < 0.01 and 0.01 < abs(M_off4_vr/M_off[1e-4] - 1) < 0.1,
      "both together need %.2e GeV; the 1e-4 M_P start's threshold, %.4e GeV, moves %.2f per cent with gravity's fields in a and %.1f per cent with radiation's velocity"
      % (M_both, M_off[1e-4], 100*(M_off4_g/M_off[1e-4] - 1), 100*(M_off4_vr/M_off[1e-4] - 1)))
# A start on the path holds a fixed value when the plasma was at 1e18 GeV, while the least-excited value moves with M0,
# as the drift that c gives the field before H = M0 does; so the start is fixed and the distance found at each M0.
def thr_abs(a0, cf=c_lo, **kw):
    def tot(M0):
        _, X0, Xh, Te = best_value(M0, cf, 0.0, **kw)
        return 2*BRN(M0, 0.0)*Y_field(X0 + a0*Xh, Te, M0)/needS + others(M0)
    return math.exp(brentq(lambda lm: math.log(tot(math.exp(lm))/0.01), math.log(2e14), math.log(MP/math.sqrt(2)), xtol=1e-5))
check(abs(thr_abs(0.0)/M_zero - 1) < 1e-3, "plant: a fixed start at zero gives back the zero start's threshold")
d_path = path_I - a_best
M_path = thr_abs(path_I)
M_path0 = thr_abs(v_hI, euler=False)
d_path_at = path_I - best_value(M_path)[0]
print("   started on the path the Higgs and Euler terms set, %.4f M_P, %.1e M_P from the least-excited value at %.2e GeV, every source together makes 1 per cent at %.2e GeV, where it lies %.1e M_P from it; on the Higgs term's path without the Euler term, at %.2e GeV"
      % (path_I, d_path, M_all, M_path, d_path_at, M_path0))
check(1e-4 < abs(d_path_at) < abs(d_path) < 1e-3 and M_off[1e-4] < M_path < M_off[1e-3],
      "a start on that path lies between 1e-4 and 1e-3 M_P from the least-excited value, closer at higher M0, and its threshold lies between theirs")
# A start away from the least-excited value leaves more quanta, and above two N1 their decays release entropy as well,
# with the plasma's and the crossing's quanta, as at the least-excited threshold above.
def ent_at(M0, Yf):
    return dilution_G(Yf + Y_made(rate_sigma, T_I, M0) + RHO_OVER_S*M0**1.5/M_CAP0**2.5, M0, sum(gam_sig(M0, 0.0)))
def Yf_off(d, M0, cf=c_lo):
    ast, X0, Xh, Te = best_value(M0, cf, 0.0)
    return Y_field(X0 + (ast + d)*Xh, Te, M0)
check(abs(ent_at(M_all, family(M_all)[1])[0]/D_all - 1) < 1e-12, "plant: at the least-excited threshold the same sum gives back its entropy")
# Entropy lifts the ceiling only where it comes after the crossing has made its N1. The crossing's yield per unit entropy
# depends only on N1's mass (section 3.2) and is fixed where H falls to M, at T_c, so entropy released before T_c
# reheats a plasma whose N1 the crossing has yet to make and leaves their yield, and the ceiling, as they are. The quanta
# decay as exp(-Gamma t), with Gamma = H(T_d) and t = 1/2H in radiation, so a share exp(-(T_d/T_c)^2/2) of them
# decays after T_c, and only that share's entropy lifts the ceiling.
after_Tc = lambda Td: math.exp(-0.5*(Td/T_c)**2)
lift_after = lambda D, Td: (1 + after_Tc(Td)*(D - 1))**0.4 - 1
check(abs(lift_after(1.01, 1e-3*T_c)/(1.01**0.4 - 1) - 1) < 1e-6 and lift_after(1.01, 10*T_c) < 1e-20,
      "plant: decays long after the crossing ends lift the ceiling fully, 2 PeV at 1 per cent, and decays long before it not at all")
ent_off = {d: ent_at(M_off[d], Yf_off(d, M_off[d])) for d in M_off}
ent_zero = ent_at(M_zero, family(M_zero)[0])
for d in sorted(M_off):
    print("   at that threshold for a start %.0e M_P away the quanta decay at %.1e GeV and raise the entropy %.4f per cent, the ceiling %.4f per cent"
          % (d, ent_off[d][1], 100*(ent_off[d][0] - 1), 100*lift_after(*ent_off[d])))
print("   at the zero start's threshold, %.3e GeV, they decay at %.1e GeV and raise the entropy %.4f per cent, the ceiling %.4f per cent"
      % (M_zero, ent_zero[1], 100*(ent_zero[0] - 1), 100*lift_after(*ent_zero)))
# The entropy the quanta release would lift the ceiling, by 2 PeV at 1 per cent, if it all came after the crossing ends;
# the timing is checked at the end. The entropy falls with M0, so f0 = 1 gives the largest start that keeps it within
# 1 per cent.
M1_ = MP/math.sqrt(2)
def ent_d(d, M0, b=None, cf=c_lo):
    ast, X0, Xh, Te = best_value(M0, cf, 0.0) if b is None else b
    return ent_at(M0, Y_field(X0 + (ast + d)*Xh, Te, M0))[0] - 1
_b1 = best_value(M1_)
ez_f = lambda M0, cf=c_lo: ent_at(M0, family(M0, cf)[0])[0] - 1
ez = [(M0, ez_f(M0)) for M0 in (M_zero, M1_)]
ez_nlo = ez_f(M1_, c_nlo)
d_max = math.exp(brentq(lambda ld: math.log(ent_d(math.exp(ld), M1_, b=_b1)/0.01), math.log(1e-4), math.log(1.0), xtol=1e-6))
print("   the field zero when the plasma was at 1e18 GeV, %.4f M_P from the least-excited value, raises the entropy %.3f per cent at its threshold, %.3e GeV, and %.3f per cent at %.2e GeV (f0 = 1); %.3f per cent there at the next order"
      % (abs(a_best), 100*ez[0][1], ez[0][0], 100*ez[1][1], ez[1][0], 100*ez_nlo))
print("   at f0 = 1 the quanta raise the entropy 1 per cent for a start %.4f M_P from the least-excited value" % d_max)
both = {}
for d in (1e-3, 3e-3, 1e-2):
    if d >= d_max: continue
    MN_ = thr_off(d); e_ = ent_d(d, MN_)
    ME_ = MN_ if e_ <= 0.01 else math.exp(brentq(lambda lm: math.log(ent_d(d, math.exp(lm))/0.01), math.log(MN_), math.log(M1_), xtol=1e-5))
    both[d] = (MN_, e_, ME_)
    print("   a start %.0e M_P away: 1 per cent of the dark matter at %.3e GeV, entropy there %.3f per cent; both within 1 per cent above %.3e GeV (f0 = %.2e)"
          % (d, MN_, 100*e_, max(MN_, ME_), math.sqrt(2)*max(MN_, ME_)/MP))
check(1e-3 < d_max < 0.1 and abs(ent_d(d_max, M1_, b=_b1) - 0.01) < 1e-6,
      "at f0 = 1 only a start within %.3f M_P of its least-excited value keeps the quanta's entropy within 1 per cent" % d_max)
# the zero start passes at f0 = 1 only if it lies within d_max of the least-excited value; if so, the mass above which
# both its N1 and its entropy stay within 1 per cent
check((abs(a_best) < d_max) == (ez[1][1] < 0.01), "the zero start keeps the entropy within 1 per cent at f0 = 1 exactly when it lies within that distance (%s)" % (abs(a_best) < d_max))
if ez[0][1] <= 0.01:
    M_zero_both = M_zero
elif ez[1][1] < 0.01:
    M_zero_both = math.exp(brentq(lambda lm: math.log(ez_f(math.exp(lm))/0.01), math.log(M_zero), math.log(M1_), xtol=1e-5))
else:
    M_zero_both = float("nan")
print("   with the field zero when the plasma was at 1e18 GeV both its N1 and its entropy stay within 1 per cent above %.3e GeV (f0 = %.2f)"
      % (M_zero_both, math.sqrt(2)*M_zero_both/MP))
# The same largest start at f0 = 1/2; BTV need f0 below about 1 to keep gravitons out of equilibrium.
_M05 = 0.5*MP/math.sqrt(2); _b05 = best_value(_M05)
d_05 = math.exp(brentq(lambda ld: math.log(ent_d(math.exp(ld), _M05, b=_b05)/0.01), math.log(1e-6), math.log(1.0), xtol=1e-6))
print("   the largest start that keeps the entropy within 1 per cent: %.4f M_P at f0 = 0.5, %.4f at f0 = 1" % (d_05, d_max))
check(d_05 < d_max, "a lighter state allows a smaller start, so f0 = 1 gives the largest")
e01 = ent_at(M_zero01, family_from(M_zero01, 0.1*MP)[0])[0] - 1
print("   with the field zero when the plasma was at 0.1 M_P, at its threshold %.3e GeV the quanta raise the entropy %.3f per cent" % (M_zero01, 100*e01))
check(e01 < 0.01, "a field zero at 0.1 M_P leaves the entropy within 1 per cent at its threshold")
tot_f01 = others(M1_) + 2*BRN(M1_, 0.0)*fam[M1_][1]/needS
tot_f01z = others(M1_) + 2*BRN(M1_, 0.0)*fam[M1_][0]/needS
print("   at f0 = 1, minimal Higgs: pole %.2e, crossing %.2e, plasma from 1e18 GeV %.2e, field least excited %.2e (zero start %.2e); together %.2e of the dark matter (%.2e)"
      % (share_pole0(M1_, 0.0), share_cross(M1_, 0.0), share_plasma(M1_, 0.0, T_I), 2*BRN(M1_, 0.0)*fam[M1_][1]/needS,
         2*BRN(M1_, 0.0)*fam[M1_][0]/needS, tot_f01, tot_f01z))
check(tot_f01 < 1e-4 and tot_f01 < tot_f01z, "at f0 = 1 with a minimal Higgs and the field least excited every source together makes under 1e-4 of the dark matter, less than from zero")
print("   below two N1 the field's decays release entropy; ceiling factors, entropy^(2/5):")
lightf = {}
for M0 in (0.999*2*M_STAR, 1e8):
    for xi, name in ((0.0, "minimal"), (1/6, "conformal")):
        Ys = {"lo": family(M0, xi=xi), "nlo": family(M0, c_nlo, xi=xi)}
        G0 = sum(gam_sig(M0, xi))
        fac = {(o, b): dilution_G(Ys[o][b], M0, G0)[0]**0.4 for o in ("lo", "nlo") for b in (0, 1)}
        lightf[(M0, xi)] = fac
        print("   M0 = %.3e GeV, %-9s Higgs: x %.1f (zero), x %.1f (best); next-order c: x %.1f, x %.1f"
              % (M0, name, fac[("lo", 0)], fac[("lo", 1)], fac[("nlo", 0)], fac[("nlo", 1)]))
worst_light = min(min(f.values()) for f in lightf.values())
check(worst_light > 2.0 and all(lightf[(1e8, xi)][k] > lightf[(0.999*2*M_STAR, xi)][k] for xi in (0.0, 1/6) for k in lightf[(1e8, xi)]),
      "below two N1 the field raises the ceiling at least %.1f times, whatever its start, and lighter states raise it more" % (math.floor(10*worst_light)/10))
conf_more = all(lightf[(M0, 1/6)][k] > lightf[(M0, 0.0)][k] for M0 in (0.999*2*M_STAR, 1e8) for k in lightf[(M0, 0.0)])
conf_more_best = all(lightf[(M0, 1/6)][(o, 1)] > lightf[(M0, 0.0)][(o, 1)] for M0 in (0.999*2*M_STAR, 1e8) for o in ("lo", "nlo"))
print("   a conformal Higgs raises every factor more: %s; from the least-excited start: %s" % (conf_more, conf_more_best))
# A plasma that began cooler drives the field for less time. The light state's least factor, over both Higgs couplings,
# both orders of c and both starts, for a plasma that began at 1e14 GeV and at T_c, where the crossing ends.
cool = {}
for Ti in (1e14, T_c):
    cool[Ti] = min(dilution_G(family_from(M0, Ti, cf, xi)[b], M0, sum(gam_sig(M0, xi)))[0]**0.4
                   for M0 in (0.999*2*M_STAR, 1e8) for xi in (0.0, 1/6) for cf in (c_lo, c_nlo) for b in (0, 1))
print("   from a plasma that began at 1e14 GeV the light state raises the ceiling at least %.2f times; from one that began at T_c, %.2f times"
      % (cool[1e14], cool[T_c]))
check(min(cool.values()) > 2.0, "below two N1 the field raises the ceiling at least twice, even for a plasma that began where the crossing ends")

print("\n=== 12. thermal masses in the pole's yield: an estimate ===")
# The ghost forms from Standard Model pairs at the rate Gamma_SM(T) and decays at T << M2 with the vacuum's branching
# ratio, so thermal masses act through Gamma_SM(T) alone. Each channel carries its vacuum pair factor with m = mu T:
# scalars beta^5, Dirac fermions beta^3 (1 + 8r/3), and for the vectors the massive vector's beta (1 + 56r/13 +
# 48r^2/13), or beta^3 or beta^5, since the plasma's transverse gauge modes are not massive vectors. A Dirac pair takes
# the mean of its two Weyl components' asymptotic masses. Each channel's factor sits inside that channel's own integral
# over u = M2/T, u^4 <f f> du with its quantum statistics (section 2), which gives the bosons, and with them the vectors'
# large thermal masses, more weight than Maxwell-Boltzmann pairs do; far from the pole the cut of section 9 acts on the
# same integrals.
def channels(T):
    g1, g2, g3, y2 = couplings(T)
    Q = (4/3*g3 + 3/4*g2 + g1/36)/4; U = (4/3*g3 + 4/9*g1)/4; D = (4/3*g3 + g1/9)/4; L = (3/4*g2 + g1/4)/4; E = g1/4
    ch = [("s", 4*A_S, 3*g2/16 + g1/16 + y2/4)]
    for gen in range(3):
        qy, uy = (y2/8, y2/4) if gen == 2 else (0.0, 0.0)
        ch += [("f", 3*A_D, (Q + qy + U + uy)/2), ("f", 3*A_D, (Q + D)/2), ("f", A_D, (L + E)/2), ("f", A_D/2, L)]
    return ch + [("v", 8*A_V, g3), ("v", 3*A_V, 11/12*g2), ("v", A_V, 11/12*g1)]
def pair_factor(kind, r, vec):
    b2 = 1 - 4*r
    if b2 <= 0: return 0.0
    b = math.sqrt(b2)
    if kind == "s": return b**5
    if kind == "f": return b**3*(1 + 8*r/3)
    return {"massive": b*(1 + 56*r/13 + 48*r*r/13), "b3": b**3, "b5": b**5}[vec]
check(abs(sum(w for _, w, _ in channels(1e13))/A_SM - 1) < 1e-12, "the channels' widths add up to the Standard Model's")
_IQ = {sg: np.array([_inner_q(math.exp(l), sg) for l in _LV]) for sg in (1, -1)}
_UL = np.exp(_LV)
def th_table(M2, vec="massive", allb5=False, stats=True, bare=False):
    """the share of the vacuum pole yield made where M2/T > u, with each channel's pair factor inside its own
    u^4 <f f> du (Maxwell-Boltzmann u^3 K1(u) du if stats is False; no thermal masses if bare), summed from the top
    as W_Q's table is"""
    num, den = np.zeros_like(_UL), np.zeros_like(_UL)
    for i, u in enumerate(_UL):
        for k_, w, m2 in channels(M2/u):
            ff = w*(_IQ[-1 if k_ == "f" else 1][i] if stats else k1(u)/u)
            pf = 1.0 if bare else (math.sqrt(max(1 - 4*m2/u**2, 0))**5 if allb5 else pair_factor(k_, m2/u**2, vec))
            num[i] += ff*pf; den[i] += ff
    seg = lambda a: 0.5*(a[1:] + a[:-1])*np.diff(_LV)
    sn, sd = seg(_UL**5*num), seg(_UL**5*den)
    return np.concatenate([np.cumsum(sn[::-1])[::-1], [0.0]])/sd.sum()
check(np.max(np.abs(th_table(M2s, bare=True) - _AQ)) < 1e-4, "with no thermal masses the channel tables give back the cut weight of section 9")
check(np.max(np.abs(th_table(M2s, bare=True, stats=False) - _AQ)) > 1e-3, "plant: built with Maxwell-Boltzmann pairs they miss it")
VARS = (("massive", False), ("b3", False), ("massive", True))   # massive-vector factor, vectors beta^3, every channel beta^5
for M2, name in ((M2s, "published coupling"), (2*M_STAR, "threshold, M2 = 2 M_*")):
    Rs = tuple(th_table(M2, v, a)[0] for v, a in VARS)
    print("   %s: the yield falls to %.3f (massive-vector factor), %.3f (vectors beta^3), %.3f (every channel beta^5); the window widens %.2f to %.2f times"
          % (name, Rs[0], Rs[1], Rs[2], Rs[0]**(-2/3), Rs[2]**(-2/3)))
    check(1 > Rs[0] > Rs[1] > Rs[2] > 0.4, "thermal masses lower the pole's yield by %.0f to %.0f per cent there" % (100*(1 - Rs[0]), 100*(1 - Rs[2])))
R_mb, R_q = th_table(2*M_STAR, allb5=True, stats=False)[0], th_table(2*M_STAR, allb5=True)[0]
check(R_q < R_mb < 1, "plant: with Maxwell-Boltzmann pairs in every channel the bosons weigh less, and the yield falls only to %.3f" % R_mb)
# Far from the pole: the yield of section 9 with each channel table in place of W_Q.
fl10_th = {v: Y_floor(M_STAR, x_pub, 10.0, W=lambda u, t=th_table(M2s, *v): W_Q(u, t))/Y_NEED(M_STAR)
           for v in VARS + (("b5", False),)}
fl10_lo, fl10_hi = fl10_th[("massive", True)], fl10_th[("massive", False)]
print("   far from the pole, at the published coupling, beyond 10 sigma the collisions make %.2f times the dark matter with the massive-vector factor, %.2f with vectors beta^3, %.2f with vectors beta^5 and %.2f with every channel beta^5, against %.2f without thermal masses"
      % (fl10_hi, fl10_th[("b3", False)], fl10_th[("b5", False)], fl10_lo, fl[10.0]))
print("   thermal masses lower that yield by %.0f to %.0f per cent" % (100*(1 - fl10_hi/fl[10.0]), 100*(1 - fl10_lo/fl[10.0])))
def _far_th(f2, tg):
    M2 = f2*MP/math.sqrt(2)
    tab = th_table(M2, allb5=True)
    return math.log(Y_floor(M_STAR, M2/(2*M_STAR) - 1, 10.0, W=lambda u: W_Q(u, tab))/(tg*Y_NEED(M_STAR)))
f2_th = {tg: math.exp(brentq(lambda lf: _far_th(math.exp(lf), tg), math.log(1e-6), math.log(3e-4), xtol=1e-5)) for tg in (1.0, 0.01)}
print("   with every channel beta^5 the collisions beyond 10 sigma make all the dark matter at the ceiling at f2 = %.1e and 1 per cent of it at f2 = %.1e"
      % (f2_th[1.0], f2_th[0.01]))
check(1.3 < fl10_lo < fl10_hi < fl[10.0] and f2_any10 < f2_th[1.0] < 7e-5 and f2_1pc[10.0] < f2_th[0.01] < 1.2e-5,
      "with the largest thermal masses the collisions beyond 10 sigma still make %.2f times the dark matter at the published coupling" % fl10_lo)
# A plasma that never passed T_max makes these collisions only below it: at each sqrt s the cut stops at sqrt s/T_max.
tab_lo = th_table(M2s, allb5=True)
check(abs(Y_floor(M_STAR, x_pub, 10.0, Tmax=1e40)/Y_NEED(M_STAR)/fl[10.0] - 1) < 1e-9,
      "plant: a plasma that never passed 1e40 GeV gives back the yield of section 9")
kfl = {k: (k*fl[k], k*Y_floor(M_STAR, x_pub, k, W=lambda u: W_Q(u, tab_lo))/Y_NEED(M_STAR)) for k in (3.0, 5.0, 10.0)}
print("   k times the yield beyond k sigma: %.1f, %.1f and %.1f at k = 3, 5 and 10 without thermal masses; %.1f, %.1f and %.1f with every channel beta^5"
      % (tuple(kfl[k][0] for k in (3.0, 5.0, 10.0)) + tuple(kfl[k][1] for k in (3.0, 5.0, 10.0))))
check(all(abs(kfl[k][j]/kfl[10.0][j] - 1) < 0.01 for k in (3.0, 5.0) for j in (0, 1)),
      "the yield beyond k sigma falls as 1/k: %.0f/k times the dark matter, %.1f/k with every channel beta^5" % (kfl[10.0][0], kfl[10.0][1]))
far_T = {Tm: (Y_floor(M_STAR, x_pub, 10.0, Tmax=Tm)/Y_NEED(M_STAR),
              Y_floor(M_STAR, x_pub, 10.0, W=lambda u: W_Q(u, tab_lo), Tmax=Tm)/Y_NEED(M_STAR))
         for Tm in (1e15, 1e14, 5e13, 4e13, 3e13, T_c)}
for Tm, (a_, b_) in far_T.items():
    print("   a plasma that never passed %.2e GeV: beyond 10 sigma %.2f times the dark matter, %.2f with every channel beta^5" % (Tm, a_, b_))
check(far_T[1e14][1] > 1.3 and far_T[1e15][0] > 0.99*fl[10.0] and far_T[T_c][0] < 1,
      "the far yield needs a plasma that passed about 1e14 GeV, as a radiation bang's does; from T_c alone it stays under the dark matter")

print("\n=== 13. a fakeon dressed with an energy resolution ===")
# Anselmi's dressed fakeon (his Eq. 5.2, with m_ph = m) has the propagator x/[x(x + i M2 Gamma) + M2^2 dE^2],
# x = s - M2^2, where dE is an energy resolution that must exceed Gamma/2 and that he leaves open. Its square
# integrates over the peak to the Breit-Wigner's times Gamma/(4 dE^2 + Gamma^2)^(1/2). Against the static 1/x^2 it
# weighs (e^2/(e^2 + dE^2/4))^2 at sqrt s = M2 + e, e << M2. With dE = sigma(T) = (H M2)^(1/2), the finest energy a
# collision has in the expanding plasma, the weight acts at each e on each plasma's share of the yield, through the
# table of where the yield is made, as the cut of section 9 does.
fk_int = {d: quad(lambda y: y*y/((y*y + d*d)**2 + y*y), -np.inf, np.inf, limit=400)[0]/math.pi for d in (0.5, 3.0, 100.0)}
check(all(abs(fk_int[d]*math.sqrt(4*d*d + 1) - 1) < 1e-6 for d in fk_int),
      "the dressed fakeon's propagator squared integrates to the Breit-Wigner's times Gamma/(4 dE^2 + Gamma^2)^(1/2): %.4f at dE = Gamma/2" % fk_int[0.5])
_ULm = np.exp(0.5*(_LV[1:] + _LV[:-1]))
fake_w = lambda r: (r*r/(r*r + 0.25))**2
def Y_fake(MN, x, tab=None, dE=1.0, w=fake_w, Tmax=None):
    """N1 through a fakeon dressed with energy resolution dE sigma(T), sigma = (H M2)^(1/2): the static rate at
    sqrt s = M2 + e times w(|e|/(dE sigma)), summed over where the yield is made; a plasma that never passed Tmax
    makes it at sqrt s only where sqrt s/T > sqrt s/Tmax"""
    tab = _AQ if tab is None else tab
    dW = tab[:-1] - tab[1:]
    M2 = 2*MN*(1 + x); kap = dE*math.sqrt(CH*M2/MP); lo = 2*MN*x
    if Tmax is None:
        f = lambda e: dY_de(e, MN, x)*float(np.dot(dW, w(abs(e)*_ULm/((M2 + e)*kap))))
    else:
        f = lambda e: dY_de(e, MN, x)*float(np.dot(dW*(_ULm > (M2 + e)/Tmax), w(abs(e)*_ULm/((M2 + e)*kap))))
    up = _log_quad(lambda v: f(math.exp(v))*math.exp(v), math.log(1e-12*M2), math.log(1e14*M2))
    dn = _log_quad(lambda v: f(-math.exp(v))*math.exp(v), math.log(1e-12*M2), math.log(lo)) if lo > 1e-12*M2 else 0.0
    return up + dn
Yfk = {nm: Y_fake(M_STAR, x_pub, tab=t)/Y_NEED(M_STAR) for nm, t in (("bare", None), ("b5", tab_lo))}
print("   with dE = sigma a fakeon makes %.1f times the dark matter at the published coupling, %.1f with every channel beta^5; (pi/2) 10 times the yield beyond 10 sigma is %.1f and %.1f"
      % (Yfk["bare"], Yfk["b5"], 5*math.pi*fl[10.0], 5*math.pi*kfl[10.0][1]/10))
check(abs(Yfk["bare"]/(5*math.pi*fl[10.0]) - 1) < 0.01 and abs(Yfk["b5"]/(0.5*math.pi*kfl[10.0][1]) - 1) < 0.01,
      "with dE = sigma the dressed fakeon makes (pi/2) k times the yield beyond k sigma, as its weight's integral against 1/e^2 gives")
check(abs(Y_fake(M_STAR, x_pub, w=lambda r: (r > 10.0).astype(float))/Y_NEED(M_STAR)/fl[10.0] - 1) < 0.01,
      "plant: a sharp cut at 10 sigma in place of the fakeon's weight gives back the yield beyond 10 sigma")
Yfk3 = Y_fake(M_STAR, x_pub, dE=3.0)/Y_NEED(M_STAR)
check(abs(3*Yfk3/Yfk["bare"] - 1) < 0.01, "a resolution three times coarser lowers the fakeon's yield three times")
# Through the drift: the dressed propagator is half a retarded and half an advanced oscillator, damped at g = dE/2
# (its poles sit at sqrt s - M2 = +-i dE/2). The drive of section 9 passes the pole; the retarded one starts on the
# static response 40 spreads before it, the advanced one is integrated back from it 40 spreads after. The squared
# response summed over the passage is compared with the static one: the drift moves the resonant part into a ring-down
# after the pole (before it, for the advanced half) but keeps its total.
def fake_pass(g, sig=1e-2, kstart=40.0, n=160001):
    w = lambda t: 1.0 + kstart*sig - sig**2*t
    t_end = 2*kstart/sig
    def rhs_s(sg):
        def rhs(t, y):
            A = y[0] + 1j*y[1]; Ad = y[2] + 1j*y[3]; ww = w(t)
            Add = 1 - ((2j*ww + 2*sg*g)*Ad + (-1j*sig**2 + 2j*sg*g*ww + 1 - ww*ww)*A)
            return [Ad.real, Ad.imag, Add.real, Add.imag]
        return rhs
    def stat(t, sg):
        ww = w(t); D = 1 - ww*ww + 2j*sg*g*ww
        return 1/D, -(-2*ww + 2j*sg*g)*(-sig**2)/D**2
    tt = np.linspace(0.0, t_end, n)
    A0, Ad0 = stat(0.0, 1); A1, Ad1 = stat(t_end, -1)
    r = solve_ivp(rhs_s(1), (0.0, t_end), [A0.real, A0.imag, Ad0.real, Ad0.imag], t_eval=tt, rtol=1e-11, atol=1e-14, method="DOP853")
    a = solve_ivp(rhs_s(-1), (t_end, 0.0), [A1.real, A1.imag, Ad1.real, Ad1.imag], t_eval=tt[::-1], rtol=1e-11, atol=1e-14, method="DOP853")
    pv = 0.5*((r.y[0] + 1j*r.y[1]) + (a.y[0] + 1j*a.y[1])[::-1])
    spv = np.array([0.5*(stat(t, 1)[0] + stat(t, -1)[0]) for t in tt])
    return float(np.trapezoid(np.abs(pv)**2, tt)/np.trapezoid(np.abs(spv)**2, tt))
fpass = {gs: fake_pass(gs*1e-2) for gs in (0.5, 0.05)}
print("   through the drift the dressed fakeon's squared response, summed over the passage, is %.5f of the static one at dE = sigma and %.4f at dE = sigma/10, where exp(-4) of its ring-down falls past the window"
      % (fpass[0.5], fpass[0.05]))
check(abs(fpass[0.5] - 1) < 1e-3, "through the drift the dressed fakeon makes, at dE = sigma, the yield its static weight gives")
check(abs(fpass[0.05] - (1 - math.exp(-4))) < 2e-3, "plant: at dE = sigma/10 the ring-down past the window, exp(-2 g 40/sigma) = exp(-4) of it, is missing")
def _fk(f2, th):
    M2 = f2*MP/math.sqrt(2)
    tab = th_table(M2, allb5=True) if th else None
    return math.log(Y_fake(M_STAR, M2/(2*M_STAR) - 1, tab=tab)/(0.01*Y_NEED(M_STAR)))
f2_fk = {th: math.exp(brentq(lambda lf: _fk(math.exp(lf), th), math.log(3e-7), math.log(3e-5), xtol=1e-5)) for th in (False, True)}
print("   with dE = sigma a fakeon makes 1 per cent of the dark matter at f2 = %.1e, %.1e with every channel beta^5"
      % (f2_fk[False], f2_fk[True]))
check(f2_fk[False] < f2_fk[True] < f2_th[0.01] and f2_fk[False] < f2_1pc[10.0],
      "a fakeon dressed with dE = sigma keeps 1 per cent of the dark matter only below f2 = %.1e, under the far collisions' bound" % f2_fk[True])

print("\n=== 13b. the energy resolution: the pair's motion and the plasma's damping ===")
# A pair's sqrt s falls at the rate H sqrt s whatever its motion, but its own clock runs E/sqrt s times slower, so a
# moving pair passes the pole in (sqrt s/E)^(1/2) (H M2)^(-1/2) of its own time, and its energy is defined only to
# sigma (E/sqrt s)^(1/2). The colliding particles are damped too: a hard particle of charge C_R under a gauge group of
# coupling g is damped at gamma = (g^2 C_R T/4 pi) ln(1/g) at leading log (Burgess and Marini; Pisarski writes it
# (g^2 C_R T/8 pi) ln(1/g^2)), the amplitude's rate, the term of order g^2 T being as large at these couplings; a pair has dE =
# 2 (E/sqrt s)(gamma_1 + gamma_2) in sqrt s, as shown below. Both blur the pair's energy; the expansion's alone gives
# the finest resolution, and the sum of the two, dE = D sigma, a coarse one, the lower bound on the yield. In the
# pole's yield a pair with P = M2 q has E/sqrt s = w = (1 + q^2)^(1/2) and weight q^2 <f f>/w in each u^4 du
# (section 2); the dressed fakeon's yield, with dE proportional to T, weighs each plasma u times more. Its yield goes
# as 1/dE pair by pair (section 13), and its weight keeps (r^2/(r^2 + D^2/4))^2 of the static rate r sigma from the
# pole. The channels keep their vacuum widths, which give the most damped pairs, gluons, their largest share.
_LVd = np.linspace(math.log(1e-4), math.log(80.0), 301)
def _inner_X(u, sgn, X):
    if sgn == 0:
        return quad(lambda q: q*q/math.sqrt(1 + q*q)*math.exp(-u*math.sqrt(1 + q*q))*X(math.sqrt(1 + q*q)), 0, np.inf, limit=200)[0]
    def g(q):
        w = math.sqrt(1 + q*q)
        return q*q/w*ff_closed(u/(2*(w + q)), u*(w + q)/2, sgn)*X(w)
    return quad(g, 0, np.inf, limit=200)[0]
def _uavg(sgn, Xu, p=5):
    """int d ln u u^p int dq q^2 <f f> X(w)/w on the grid, with X = Xu(u) a function of w: p = 5 weighs the pole's
    yield, p = 6 the dressed fakeon's, since its resolution kappa T makes each plasma's share go as u"""
    fv = np.array([math.exp(l)**p*_inner_X(math.exp(l), sgn, Xu(math.exp(l))) for l in _LVd])
    return float(np.trapezoid(fv, _LVd))
_one = lambda u: (lambda w: 1.0)
n_pair = {sg: _uavg(sg, _one) for sg in (0, 1, -1)}
check(abs(n_pair[0]/(1.5*math.pi) - 1) < 1e-3 and abs(n_pair[1]/(1.5*math.pi*Q_B) - 1) < 1e-3 and abs(n_pair[-1]/(1.5*math.pi*Q_F) - 1) < 1e-3,
      "on the grid the pairs' weights give 3 pi/2 and the quantum factors of section 2, to 1e-3")
w_mb = _uavg(0, lambda u: (lambda w: w))/n_pair[0]
check(abs(w_mb/(16/(3*math.pi)) - 1) < 1e-3, "plant: with Maxwell-Boltzmann pairs <E/sqrt s> = int u^3 K2/int u^3 K1 = 16/(3 pi) (%.4f)" % w_mb)
n6 = {sg: _uavg(sg, _one, 6) for sg in (0, 1, -1)}
w_mb6 = _uavg(0, lambda u: (lambda w: w), 6)/n6[0]
check(abs(n6[0]/16 - 1) < 1e-3 and abs(w_mb6/(15*math.pi/32) - 1) < 1e-3,
      "plant: weighted as the dressed fakeon's yield, int u^4 K1 = 16 and <E/sqrt s> = int u^4 K2/int u^4 K1 = 15 pi/32 (%.4f)" % w_mb6)
WB, WF = 4*A_S + 12*A_V, 22.5*A_D
mix_avg = lambda xb, xf: (WB*xb + WF*xf)/(WB*n6[1] + WF*n6[-1])
F_mov = mix_avg(_uavg(1, lambda u: (lambda w: w**-0.5), 6), _uavg(-1, lambda u: (lambda w: w**-0.5), 6))
D_mov = mix_avg(_uavg(1, lambda u: (lambda w: w**0.5), 6), _uavg(-1, lambda u: (lambda w: w**0.5), 6))
print("   over the dressed fakeon's yield a moving pair's resolution averages %.3f sigma, and the yield, which goes as its inverse, %.3f of that at dE = sigma"
      % (D_mov, F_mov))
check(0.75 < F_mov < 0.9 and 1.1 < D_mov < 1.35, "the pairs' motion coarsens the finest resolution by %.0f per cent on average and lowers the fakeon's yield to %.2f" % (100*(D_mov - 1), F_mov))
def gam_hat(T):
    """leading-log damping rates over T, (g^2 C_R/4 pi) ln(1/g) summed over the gauge groups each species feels"""
    g1, g2, g3, _ = couplings(T)
    l = lambda gg: gg*math.log(1/math.sqrt(gg))/(4*math.pi)
    l1, l2, l3 = l(g1), l(g2), l(g3)
    return {"Q": 4/3*l3 + 3/4*l2 + l1/36, "U": 4/3*l3 + 4/9*l1, "D": 4/3*l3 + l1/9, "L": 3/4*l2 + l1/4, "E": l1,
            "H": 3/4*l2 + l1/4, "g": 3*l3, "W": 2*l2, "B": 0.0}
_g1, _g2, _g3, _ = couplings(M2s/u_half)
check(abs(gam_hat(M2s/u_half)["g"]/(3*_g3*math.log(1/math.sqrt(_g3))/(4*math.pi)) - 1) < 1e-12
      and abs(gam_hat(M2s/u_half)["E"]/(_g1*math.log(1/math.sqrt(_g1))/(4*math.pi)) - 1) < 1e-12,
      "a gluon is damped at N_c g^2 T ln(1/g)/(4 pi) and a right-handed electron at g'^2 T ln(1/g')/(4 pi), as Burgess and Marini give")
# A B boson carries no charge, so no soft gauge boson damps it. Compton scattering and pair annihilation, with their
# collinear forms, do, as they damp a photon in a plasma of quarks, whose emission rate Arnold, Moore and Yaffe give at
# leading order: (2 pi)^3 dGamma/d^3k = A(k)[ln(T/m) + C_tot(k/T)], A(k) = 2 alpha [d_F sum_s q_s^2](m^2/k) n_f(k) over
# Dirac flavours, m^2 = C_F g^2 T^2/4. Detailed balance gives the amplitude's damping, (2 pi)^3 dGamma/d^3k/(4 n_B(k)):
# gamma_B = (alpha_Y/4) sum over Weyl species of d Y^2 (m^2/k) tanh(k/2T) [ln(T/m) + C_tot(k/T)], each species' m^2
# from every group it feels and the top's Yukawa coupling, as in the pressure above, and C_tot from their fits for six
# flavours, held at its value at k/T = 0.2 below the fits' range; for leptons the constants are approximate. The Higgs
# doublet would add about 7 per cent to the sum and is left out. A pair's two bosons share its energy as
# (w u/2)(1 +- beta cos theta), averaged over the angle.
def C_tot(x):
    x = max(x, 0.2)
    return (0.5*math.log(2*x) + 0.041/x - 0.3615 + 1.01*math.exp(-1.35*x)
            + math.sqrt(2.0)*(0.548*math.log(12.28 + 1/x)/x**1.5 + 0.133*x/math.sqrt(1 + x/16.27)))
def B_sums(gs, species=None):
    """(alpha_Y/4) sum d Y^2 (m^2/T^2) ln(T/m) and (alpha_Y/4) sum d Y^2 m^2/T^2"""
    g1, g2, g3, y2 = gs
    if species is None:
        species = [(n*yy, (c3*g3 + c2*g2 + yy*g1)/4 + (gen == 2)*(y2/8 if i == 0 else y2/4 if i == 1 else 0.0))
                   for gen in range(3) for i, (n, c3, c2, yy) in enumerate(FERM)]
    a4 = g1/(4*math.pi)/4
    return a4*sum(d*m2*math.log(1/math.sqrt(m2)) for d, m2 in species), a4*sum(d*m2 for d, m2 in species)
gamB_hat = lambda x, S: math.tanh(x/2)/x*(S[0] + C_tot(x)*S[1])
_aem, _as = 1/137.036, 0.3
_Sq = B_sums((4*math.pi*_aem, 0, 4*math.pi*_as, 0), [(6*4/9, 4*math.pi*_as/3), (6*1/9, 4*math.pi*_as/3)])
_amy = lambda x: 40*math.pi/9*_aem*_as/(math.exp(x) + 1)/x*(math.log(1/math.sqrt(4*math.pi*_as/3)) + C_tot(x))
check(all(abs(4/math.expm1(x)*gamB_hat(x, _Sq)/_amy(x) - 1) < 1e-12 for x in (0.5, 3.0, 10.0)),
      "plant: for a photon in two-flavour QCD, 4 n_B gamma gives back Arnold, Moore and Yaffe's (40 pi T^2/9) alpha alpha_s n_f(k)/k [ln(T/m) + C_tot]")
check(abs(C_tot(50.0) - 0.5*math.log(100.0) - 0.041/50 + 0.3615 - math.sqrt(2.0)*(0.548*math.log(12.30)/50**1.5 + 0.133*50/math.sqrt(1 + 50/16.27))) < 1e-9
      and abs((0.041/1e4 - 0.3615 + 1.01*math.exp(-1.35e4)) + 0.3615) < 1e-5, "C_2<->2 tends to -0.3615 for hard photons, as Arnold, Moore and Yaffe give")
_SB_half = B_sums(couplings(M2s/u_half))
print("   a hard B is damped at %.4f T at k = 3T and %.4f T at k = T, against %.4f T for a gluon"
      % (gamB_hat(3.0, _SB_half), gamB_hat(1.0, _SB_half), gam_hat(M2s/u_half)["g"]))
check(gamB_hat(3.0, _SB_half) < 0.2*gam_hat(M2s/u_half)["g"] < gamB_hat(0.2, _SB_half), "a hard B is damped far more slowly than a gluon, a soft one faster")
# A pair damped at gamma_1 + gamma_2 has its sqrt s spread over a Lorentzian of half-width (E/sqrt s)(gamma_1 + gamma_2).
# A principal value averaged over a Lorentzian of half-width G is Anselmi's dressed form with dE = 2 G, the oscillator
# damped at dE/2 of section 13, so the damping gives dE = 2 (E/sqrt s)(gamma_1 + gamma_2).
# split at |y| = 1: one cauchy-weighted rule over the whole range does not converge
_Lor = lambda y: 1/(math.pi*((y - 0.7)**2 + 1))
_pvL = (quad(_Lor, -1.0, 1.0, weight="cauchy", wvar=0.0)[0]
        + sum(quad(lambda y: _Lor(y)/y, a, b, limit=400, epsabs=0, epsrel=1e-13)[0] for a, b in ((-1e6, -1.0), (1.0, 1e6))))
check(abs(_pvL/(0.7/(0.49 + 1)) - 1) < 1e-6 and abs(_pvL/(0.7/(0.49 + 0.25)) - 1) > 0.3,
      "a principal value averaged over a Lorentzian of half-width G gives the dressed form with dE = 2 G, not dE = G")
# The pairs that make the pole, with their widths (section 12's channels, each Weyl species on its own) and the damping
# of the two particles, the B's as above.
PAIRS = [("Higgs", 1, 4*A_S, "H"), ("Q", -1, 9*A_D, "Q"), ("U", -1, 4.5*A_D, "U"), ("D", -1, 4.5*A_D, "D"),
         ("L", -1, 3*A_D, "L"), ("E", -1, 1.5*A_D, "E"), ("gluons", 1, 8*A_V, "g"), ("W", 1, 3*A_V, "W"), ("B", 1, A_V, "B")]
check(abs(sum(p[2] for p in PAIRS)/A_SM - 1) < 1e-12, "the pairs' widths add up to the Standard Model's")
sig_pub = math.sqrt(CH*M2s/MP)
gh_half = gam_hat(M2s/u_half)
print("   at the published coupling sigma = %.4f T; at T = M2/%.2f the leading-log damping is %.4f T for gluons, %.4f for W, %.4f for left-handed quarks, %.4f for left-handed leptons and the Higgs, %.4f for right-handed electrons"
      % (sig_pub, u_half, gh_half["g"], gh_half["W"], gh_half["Q"], gh_half["L"], gh_half["E"]))
_cgl, _wgl = np.polynomial.legendre.leggauss(12)
_cgl, _wgl = 0.5*(_cgl + 1), 0.5*_wgl
def Dfun(u, sp, m=1.0, M2=None, sig=None):
    """dE/sigma for a pair with E/sqrt s = w at T = M2/u: the motion's w^(1/2) plus 2 w m (gamma_1 + gamma_2)/sigma"""
    M2 = M2s if M2 is None else M2
    sig = sig_pub if sig is None else sig
    if sp == "B":
        S = B_sums(couplings(M2/u))
        def D(w):
            b = math.sqrt(max(1 - 1/(w*w), 0.0))
            g12 = sum(wt*(gamB_hat(u*w/2*(1 + b*c), S) + gamB_hat(u*w/2*(1 - b*c), S)) for c, wt in zip(_cgl, _wgl))
            return math.sqrt(w) + 2*w*m*g12/sig
        return D
    G = 4*m*gam_hat(M2/u)[sp]/sig
    return lambda w: math.sqrt(w) + w*G
acc = {"inv": [0.0, 0.0], "D": [0.0, 0.0], "D2": [0.0, 0.0], "inv2": [0.0, 0.0]}
D_ch, inv_ch = {}, {}
for name, sg, A_, sp in PAIRS:
    i1 = _uavg(sg, lambda u, sp=sp: (lambda w, f=Dfun(u, sp): 1/f(w)), 6)
    i2 = _uavg(sg, lambda u, sp=sp: Dfun(u, sp), 6)
    i3 = _uavg(sg, lambda u, sp=sp: (lambda w, f=Dfun(u, sp): f(w)**2), 6)
    i4 = _uavg(sg, lambda u, sp=sp: (lambda w, f=Dfun(u, sp, 2.0): 1/f(w)), 6)
    D_ch[name] = (i2/n6[sg], Dfun(u_half, sp)(1.0))
    inv_ch[name] = A_*i1
    for k_, v_ in (("inv", i1), ("D", i2), ("D2", i3), ("inv2", i4)):
        acc[k_][0] += A_*v_; acc[k_][1] += A_*n6[sg]
F_damp, D_mean, D_rms = acc["inv"][0]/acc["inv"][1], acc["D"][0]/acc["D"][1], math.sqrt(acc["D2"][0]/acc["D2"][1])
F_damp2 = acc["inv2"][0]/acc["inv2"][1]
B_part = inv_ch["B"]/acc["inv"][0]
print("   with the damping: dE averages %.1f sigma (rms %.1f), %.1f for gluon pairs, %.1f for W pairs, %.1f for left-handed quark pairs, %.1f for Higgs pairs and %.2f for B pairs; at rest at T = M2/%.2f a gluon pair has %.1f"
      % (D_mean, D_rms, D_ch["gluons"][0], D_ch["W"][0], D_ch["Q"][0], D_ch["Higgs"][0], D_ch["B"][0], u_half, D_ch["gluons"][1]))
print("   the fakeon's yield, going as 1/dE, falls to %.3f of its value at dE = sigma, %.3f with the damping doubled; the B pairs, the least damped, give %.0f per cent of it"
      % (F_damp, F_damp2, 100*B_part))
D_B0 = _uavg(1, lambda u: (lambda w: w**0.5), 6)/n6[1]
check(D_B0 < D_ch["B"][0] < D_ch["Higgs"][0],
      "the B pairs, damped by the fermions they meet, lie between the motion's resolution, %.2f sigma, and the Higgs pairs'" % D_B0)
check(F_damp2 < F_damp < F_mov and D_mov < D_mean < D_rms, "the damping coarsens the resolution further and lowers the fakeon's yield to %.2f" % F_damp)
Yfk20 = Y_fake(M_STAR, x_pub, dE=20.0)/Y_NEED(M_STAR)
print("   a resolution twenty times coarser than sigma lowers the fakeon's yield %.2f times" % (Yfk["bare"]/Yfk20))
check(abs(20*Yfk20/Yfk["bare"] - 1) < 0.05, "the fakeon's yield still goes as 1/dE at dE = 20 sigma, to %.1f per cent" % (100*abs(20*Yfk20/Yfk["bare"] - 1)))
# The dressed fakeon far from the pole with one resolution for every pair: its weight beyond 10 sigma, with dE = D sigma,
# against the static rate there, in a plasma whose highest temperature was 1e14 GeV, with the largest thermal masses
# (section 12's 1.31).
sharp10 = lambda r: (r > 10.0).astype(float)
Yd0 = Y_fake(M_STAR, x_pub, tab=tab_lo, w=sharp10, Tmax=1e14)/Y_NEED(M_STAR)
check(abs(Yd0/far_T[1e14][1] - 1) < 0.01, "plant: a sharp cut at 10 sigma with the mask of a plasma that never passed 1e14 GeV gives back section 12's %.2f (%.3f)"
      % (far_T[1e14][1], Yd0))
wD = lambda D: (lambda r: (r > 10.0)*(r*r/(r*r + D*D/4))**2)
R_tail = lambda D: 10*(math.pi/(2*D) - math.atan(20/D)/D + 10/(2*(100 + D*D/4)))
Yd = {D: Y_fake(M_STAR, x_pub, tab=tab_lo, w=wD(D), Tmax=1e14)/Y_NEED(M_STAR) for D in (3.0, 10.0)}
Yd_rms = Y_fake(M_STAR, x_pub, tab=tab_lo, w=wD(D_rms), Tmax=1e14)/Y_NEED(M_STAR)
print("   beyond 10 sigma, with one resolution for every pair, the dressed fakeon keeps %.3f and %.3f of the static yield at dE = 3 and 10 sigma (a 1/r^2 tail keeps %.3f and %.3f)"
      % (Yd[3.0]/Yd0, Yd[10.0]/Yd0, R_tail(3.0), R_tail(10.0)))
check(all(abs(Yd[D]/Yd0/R_tail(D) - 1) < 0.01 for D in (3.0, 10.0)),
      "beyond 10 sigma the dressed weight keeps 10 int r^2/(r^2 + D^2/4)^2 dr of a 1/r^2 tail, about 1 - D^2/600 for small D")
Yfk14 = Y_fake(M_STAR, x_pub, tab=tab_lo, Tmax=1e14)/Y_NEED(M_STAR)
print("   in a plasma whose highest temperature was 1e14 GeV, with every channel beta^5, the whole dressed fakeon makes %.1f times the dark matter at dE = sigma"
      % Yfk14)
# Without a resolution the fakeon's propagator with its width is x/(x^2 + M2^2 Gamma^2), whose square integrates to half
# the Breit-Wigner's: half the pole's yield, and a window above two N1 that p-wave production widens 2^(2/3) times.
half_int = quad(lambda y: y*y/(y*y + 1)**2, -np.inf, np.inf)[0]/math.pi
check(abs(half_int - 0.5) < 1e-9, "the width-only propagator's square integrates to half the Breit-Wigner's")
def m2_max_half(MN):
    need = Y_NEED(MN)*(1 - SHARE(MN))
    f = lambda lx: math.log(Y_pole(2*MN*(1 + math.exp(lx)), MN, fakeon=True, x=math.exp(lx))/need)
    return 2*MN*(1 + math.exp(brentq(f, -40, 40, xtol=1e-12)))
x440_half = m2_max_half(4.4e8)/(2*4.4e8) - 1
print("   read as x/(x^2 + M2^2 Gamma^2) the fakeon makes %.2e times the dark matter at the published coupling; for 440 PeV the window above two N1 is %.4f per cent against %.4f"
      % (0.5*over, 100*x440_half, 100*x440))
check(abs(x440_half/x440/2**(2/3) - 1) < 0.01, "half the yield widens the window above two N1 2^(2/3) times")

# The leading logarithm and what it leaves out. At T = M2/2.63 ln(1/g) is about 0.58 for gluons, and g^2 ln(1/g) sits
# near its largest value, so the terms of order g^2 T that the leading logarithm drops are as large as it. Every rate
# enters Delta E with a positive sign, so more damping lowers the fakeon's yield at every coupling, and the yield with
# every rate four times the leading-log one bounds it from below for any damping up to that.
lg3 = 0.5*math.log(1/_g3)
gl_max = 3*math.exp(-1)*0.5/(4*math.pi)
print("   at T = M2/%.2f ln(1/g) is %.2f for gluons, and their leading-log rate %.4f T lies %.1f per cent below the largest that 3 g^2 ln(1/g)/4 pi reaches, %.4f T at g = e^(-1/2)"
      % (u_half, lg3, gam_hat(M2s/u_half)["g"], 100*(1 - gam_hat(M2s/u_half)["g"]/gl_max), gl_max))
check(lg3 < 1 and gam_hat(M2s/u_half)["g"] < gl_max, "at the published coupling the leading logarithm is under one, so the terms it leaves out are as large as it")
print("\n=== 13c. each pair's own resolution inside its own channel's yield ===")
# The dressed weight acts on the static rate at each sqrt s = M2 + e, pair by pair. A pair of species c made at
# T = M2/u with E/sqrt s = w has dE = D_c(u, w) sigma(T) and weighs (r^2/(r^2 + D^2/4))^2 at r = |e|/sigma(T). The yield
# is the integral over e of the static rate times, summed over species and over u, each species' share of the pole's
# yield there, with its own pair factor (beta^5 in every channel for the largest thermal masses of section 12), the
# mask of a plasma whose highest temperature was T_max, and the weight averaged over the pairs' motion with that
# species' statistics. Each Weyl species' pairs carry the mean mass of the Dirac pair section 12 puts them in. For each
# u the integral over e is tabulated in D and interpolated; the motion takes 32 nodes in rapidity. Far from the pole,
# where the weight is near one, the yield does not go as 1/dE, and the integral keeps that part as it is.
def sub_channels(T):
    """each Weyl species' pairs: (damping species, statistics, width, m^2/T^2 of their Dirac pair)"""
    g1, g2, g3, y2 = couplings(T)
    Q = (4/3*g3 + 3/4*g2 + g1/36)/4; U = (4/3*g3 + 4/9*g1)/4; D = (4/3*g3 + g1/9)/4; L = (3/4*g2 + g1/4)/4; E = g1/4
    up, up3, dn, lc = (Q + U)/2, (Q + y2/8 + U + y2/4)/2, (Q + D)/2, (L + E)/2
    return [("H", 1, 4*A_S, 3*g2/16 + g1/16 + y2/4), ("Q", -1, 3*A_D, up), ("Q", -1, 1.5*A_D, up3), ("Q", -1, 4.5*A_D, dn),
            ("U", -1, 3*A_D, up), ("U", -1, 1.5*A_D, up3), ("D", -1, 4.5*A_D, dn), ("L", -1, 1.5*A_D, lc),
            ("L", -1, 1.5*A_D, L), ("E", -1, 1.5*A_D, lc), ("g", 1, 8*A_V, g3), ("W", 1, 3*A_V, 11/12*g2), ("B", 1, A_V, 11/12*g1)]
_b5 = lambda m2, u: math.sqrt(max(1 - 4*m2/u**2, 0.0))**5
_sc = sub_channels(1e13)
check(abs(sum(c[2] for c in _sc)/A_SM - 1) < 1e-12 and all(abs(sum(c[2] for c in _sc if c[0] == sp)/A_ - 1) < 1e-12 for _, _, A_, sp in PAIRS),
      "the species' pairs carry the widths of section 13b's pairs and add up to the Standard Model's")
def _sum_sub(u, own=False):
    g1, _, g3, _ = couplings(M2s/u)
    return sum(A_*_b5((4/3*g3 + 4/9*g1)/4 if (own and sp == "U") else m2, u) for sp, _, A_, m2 in sub_channels(M2s/u))
_sum_ch = lambda u: sum(w*_b5(m2, u) for _, w, m2 in channels(M2s/u))
check(all(abs(_sum_sub(u)/_sum_ch(u) - 1) < 1e-12 for u in (0.7, 2.0, 6.0)), "with beta^5 they give section 12's channels' sum at every u")
check(abs(_sum_sub(2.0, own=True)/_sum_ch(2.0) - 1) > 1e-3, "plant: with the right-handed up quarks at a mass of their own the sum misses (%.4f)" % (_sum_sub(2.0, own=True)/_sum_ch(2.0)))
def ff_vec(a, b, sgn):
    E_, P_ = a + b, b - a
    fB = np.exp(-E_)/(-np.expm1(-E_))
    if sgn == 1:
        return fB*(1 + 2/P_*np.log(np.expm1(-b)/np.expm1(-a)))
    return fB*(1 - 2/P_*np.log((1 + np.exp(-a))/(1 + np.exp(-b))))
def C_tot_v(x):
    x = np.maximum(x, 0.2)
    return (0.5*np.log(2*x) + 0.041/x - 0.3615 + 1.01*np.exp(-1.35*x)
            + math.sqrt(2.0)*(0.548*np.log(12.28 + 1/x)/x**1.5 + 0.133*x/np.sqrt(1 + x/16.27)))
check(all(abs(float(ff_vec(np.array([a]), np.array([b]), s)[0])/ff_closed(a, b, s) - 1) < 1e-12
          for a, b in ((0.1, 0.4), (0.05, 2.95), (3.0, 7.0)) for s in (1, -1))
      and all(abs(float(np.tanh(x/2)/x*(_SB_half[0] + C_tot_v(np.array([x]))[0]*_SB_half[1]))/gamB_hat(x, _SB_half) - 1) < 1e-13
              for x in (0.05, 0.5, 3.0, 40.0)),
      "the array forms of <f f> and of the B's damping are the closed forms")
_tn, _tw = np.polynomial.legendre.leggauss(32)
_tn, _tw = 0.5*(_tn + 1), 0.5*_tw
_KJ = np.nonzero((_ULm > 0.02) & (_ULm < 60.0))[0]
_UJ = _ULm[_KJ]
_TX = np.arccosh(1 + 50/_UJ)                                   # <f f> falls by e^(-50) there
_TJ = _TX[:, None]*_tn[None, :]
_WJ, _QJ = np.cosh(_TJ), np.sinh(_TJ)
_PJ, _IJ = {}, {}
for _sg in (1, -1):
    _pw = _TX[:, None]*_tw[None, :]*_QJ**2*ff_vec(_UJ[:, None]*np.exp(-_TJ)/2, _UJ[:, None]*np.exp(_TJ)/2, _sg)
    _IJ[_sg] = _pw.sum(axis=1)
    _PJ[_sg] = _pw/_IJ[_sg][:, None]
_iq = (0, len(_UJ)//4, len(_UJ)//2, 3*len(_UJ)//4, len(_UJ) - 1)
check(all(abs(_IJ[sg][i]/_inner_q(_UJ[i], sg) - 1) < 1e-7 for sg in (1, -1) for i in _iq),
      "32 nodes in rapidity give the pairs' weight int dq q^2 <f f>/w to 1e-7 from u = 0.02 to 60")
def dY_de_v(e, MN, x):
    M2 = 2*MN*(1 + x); rs = M2 + e; a = 2*MN*x + e
    ok = a > 0
    a = np.where(ok, a, 1.0)
    ph = (a*(a + 4*MN)/(rs*rs))**1.5*(1 + 8*MN*MN/(3*rs*rs))
    d = e*(2*M2 + e)
    return np.where(ok, K_S*rs*ph*M2**4/(d*d)*2*rs, 0.0)
check(all(abs(float(dY_de_v(np.array([e]), M_STAR, x_pub)[0])/dY_de(e, M_STAR, x_pub) - 1) < 1e-12
          for e in (-0.5*M2s, -1e-6*M2s, 1e-9*M2s, 3.0*M2s)), "the array form of the static rate is dY_de")
_gle, _gwe = np.polynomial.legendre.leggauss(8)
_gle, _gwe = 0.5*(_gle + 1), 0.5*_gwe
def _side_nodes(lo, hi, npan=60):
    """|e| and its weights from lo to hi (arrays over u): 60 panels of 8 Gauss points in ln|e|"""
    a, b = np.log(lo), np.log(hi)
    h = (b - a)/npan
    s = (np.arange(npan)[:, None] + _gle[None, :]).ravel()
    e = np.exp(a[:, None] + h[:, None]*s[None, :])
    return e, np.tile(_gwe, npan)[None, :]*h[:, None]*e
_DG = np.exp(np.linspace(0.0, math.log(1e7), 401))             # resolutions, in units of sigma
_LDG = np.log(_DG); _hD = _LDG[1] - _LDG[0]
def J_table(MN, x, Tmax=None, tail=False):
    """for each u: int de (static rate) (r^2/(r^2 + D^2/4))^2 at every D of the grid, r = |e|/sigma(T), T = (M2 + e)/u;
    Tmax drops the plasmas hotter than Tmax, tail keeps only r > 10"""
    M2 = 2*MN*(1 + x); sig = math.sqrt(CH*M2/MP); lo_e = 2*MN*x; u = _UJ
    a = np.full(len(u), 1e-12*M2); b = np.full(len(u), 1e14*M2)      # above the pole: r = e u/((M2 + e) sigma)
    c = np.full(len(u), 1e-12*M2); d = np.full(len(u), lo_e)         # below it, down to the threshold
    if Tmax is not None:
        b = np.minimum(b, u*Tmax - M2); c = np.maximum(c, M2 - u*Tmax)
    if tail:
        a = np.maximum(a, np.where(u > 10*sig, 10*sig*M2/np.maximum(u - 10*sig, 1e-300), np.inf))
        c = np.maximum(c, 10*sig*M2/(u + 10*sig))
    J = np.zeros((len(u), len(_DG)))
    for sg_e, lo_, hi_ in ((1, a, b), (-1, c, d)):
        ok = hi_ > lo_*(1 + 1e-12)
        if not ok.any():
            continue
        e, de = _side_nodes(np.where(ok, lo_, 1.0), np.where(ok, hi_, 2.0))
        g = dY_de_v(sg_e*e, MN, x)*de*ok[:, None]
        r2 = (e*u[:, None]/((M2 + sg_e*e)*sig))**2
        for j0 in range(0, len(_DG), 8):
            rr = r2[:, :, None]/(_DG[None, None, j0:j0 + 8]**2)
            J[:, j0:j0 + 8] += np.einsum("ij,ijk->ik", g, (rr/(rr + 0.25))**2)
    return J
def J_at(J, D):
    """J at resolutions D (an array over u and the motion's nodes): D J interpolated quadratically in ln D"""
    y = _DG[None, :]*J
    t = (np.log(D) - _LDG[0])/_hD
    k = np.clip(np.rint(t).astype(int), 1, len(_DG) - 2)
    f = t - k
    ym, y0, yp = (np.take_along_axis(y, k + s, axis=1) for s in (-1, 0, 1))
    return (y0 + 0.5*f*(yp - ym) + 0.5*f*f*(yp - 2*y0 + ym))/D
def joint_setup(M2):
    """the species' shares of the bare pole yield per u (with and without beta^5), and their damping at each u"""
    subs = [sub_channels(M2/u) for u in _UL]
    den = np.array([sum(A_*_IQ[sg][i] for _, sg, A_, _ in subs[i]) for i in range(len(_UL))])
    seg = lambda v: 0.5*(_UL[1:]**5*v[..., 1:] + _UL[:-1]**5*v[..., :-1])*np.diff(_LV)
    norm = float(seg(den).sum())
    dW = {}
    for b5 in (False, True):
        val = np.array([[A_*_IQ[sg][i]*(_b5(m2, _UL[i]) if b5 else 1.0) for _, sg, A_, m2 in subs[i]] for i in range(len(_UL))]).T
        dW[b5] = seg(val)[:, _KJ]/norm
    gh = [gam_hat(M2/u) for u in _UJ]
    G = {sp: np.array([g_[sp] for g_ in gh]) for sp in ("H", "Q", "U", "D", "L", "E", "g", "W")}
    SB = np.array([B_sums(couplings(M2/u)) for u in _UJ])
    bb = np.sqrt(np.maximum(1 - 1/_WJ**2, 0.0))[:, :, None]
    xc = _UJ[:, None, None]*_WJ[:, :, None]/2
    gB = lambda xx: np.tanh(xx/2)/xx*(SB[:, 0, None, None] + C_tot_v(xx)*SB[:, 1, None, None])
    g12 = np.sum(_wgl[None, None, :]*(gB(xc*(1 + bb*_cgl[None, None, :])) + gB(xc*(1 - bb*_cgl[None, None, :]))), axis=2)
    return dict(M2=M2, sig=math.sqrt(CH*M2/MP), dW=dW, G=G, g12=g12, sp=[c_[0] for c_ in subs[0]], sg=[c_[1] for c_ in subs[0]])
def D_arrays(S, m, mB):
    """dE/sigma at each u and node: the motion's w^(1/2) plus 2 w (gamma_1 + gamma_2)/sigma, the leading-log rates
    times m and the B's leading-order rate times mB"""
    out = {sp: np.sqrt(_WJ) + _WJ*4*m*S["G"][sp][:, None]/S["sig"] for sp in S["G"]}
    out["B"] = np.sqrt(_WJ) + 2*_WJ*mB*S["g12"]/S["sig"]
    return out
def Y_joint(S, J, m=1.0, mB=None, b5=True, only=None, D_all=None):
    """N1 per unit entropy over the dark matter's at M_*: every pair at its own resolution (or at D_all sigma)"""
    Ds = D_arrays(S, m, m if mB is None else mB) if D_all is None else None
    tot = 0.0
    for c_, (sp, sg) in enumerate(zip(S["sp"], S["sg"])):
        if only is not None and sp not in only:
            continue
        D = np.full(_WJ.shape, float(D_all)) if D_all is not None else Ds[sp]
        tot += float(np.sum(S["dW"][b5][c_][:, None]*_PJ[sg]*J_at(J, D)))
    return tot/Y_NEED(M_STAR)
S_pub = joint_setup(M2s)
_k0, _i0 = len(_UJ)//2, 7
check(all(abs(D_arrays(S_pub, mm, mB)[sp][_k0, _i0]/Dfun(_UJ[_k0], sp, mm if sp != "B" else mB)(_WJ[_k0, _i0]) - 1) < 1e-12
          for sp in ("H", "Q", "g", "B") for mm, mB in ((1.0, 1.0), (3.0, 1.0), (2.0, 2.0))),
      "the array resolutions are section 13b's, for the B held or scaled")
J14, J14t, Jw = J_table(M_STAR, x_pub, Tmax=1e14), J_table(M_STAR, x_pub, Tmax=1e14, tail=True), J_table(M_STAR, x_pub)
_pl1 = Y_joint(S_pub, J14, D_all=1.0)/(Y_fake(M_STAR, x_pub, tab=tab_lo, Tmax=1e14)/Y_NEED(M_STAR))
_pl3 = Y_joint(S_pub, Jw, D_all=3.0, b5=False)/(Y_fake(M_STAR, x_pub, tab=th_table(M2s, bare=True), dE=3.0)/Y_NEED(M_STAR))
_plt = Y_joint(S_pub, J14t, D_all=D_rms)/Yd_rms
print("   plants: at dE = sigma with every channel beta^5 and T_max = 1e14 GeV the joint integral gives %.7f of section 13's yield, at dE = 3 sigma without thermal masses %.7f, and beyond 10 sigma at dE = %.1f sigma %.7f"
      % (_pl1, _pl3, D_rms, _plt))
check(abs(_pl1 - 1) < 1e-5 and abs(_pl3 - 1) < 1e-5 and abs(_plt - 1) < 1e-4,
      "plant: with one resolution for every pair the joint integral gives back the yields of sections 13 and 13b")
check(abs(Y_joint(S_pub, J14, D_all=1.0, b5=False)/(Y_fake(M_STAR, x_pub, tab=tab_lo, Tmax=1e14)/Y_NEED(M_STAR)) - 1) > 0.1,
      "plant: without the pair factors it misses that yield")
check(max(float(np.max(v)) for v in D_arrays(joint_setup(2e-6*MP/math.sqrt(2)), 4.0, 4.0).values()) < _DG[-1],
      "the resolutions stay inside the table's range down to f2 = 2e-6 with every rate four times larger")
_ms = (1.0, 1.5, 2.0, 3.0, 4.0)
Yj14 = {mm: Y_joint(S_pub, J14, mm) for mm in (0.0,) + _ms}
Yj14B = {mm: Y_joint(S_pub, J14, mm, mB=1.0) for mm in _ms}
YjB = Y_joint(S_pub, J14, 1.0, only=("B",))
Yjt = Y_joint(S_pub, J14t, 1.0)
Ywj = {(mm, b5): Y_joint(S_pub, Jw, mm, b5=b5) for mm in (0.0, 1.0, 2.0) for b5 in (False, True)}
Yw1 = {b5: Y_joint(S_pub, Jw, D_all=1.0, b5=b5) for b5 in (False, True)}
print("   in a plasma whose highest temperature was 1e14 GeV, with every channel beta^5, each pair at its own resolution, the dressed fakeon makes %.2f times the dark matter at the motion's resolution; with every damping rate 1, 1.5, 2, 3 and 4 times its leading-log value, the B's leading-order rate with them, %.3f, %.3f, %.3f, %.3f and %.3f"
      % ((Yj14[0.0],) + tuple(Yj14[mm] for mm in _ms)))
print("   with the B's leading-order rate held and the other rates 1.5, 2, 3 and 4 times theirs: %.3f, %.3f, %.3f and %.3f; the B pairs alone make %.3f, %.0f per cent of the yield at the leading-log rates"
      % (tuple(Yj14B[mm] for mm in _ms[1:]) + (YjB, 100*YjB/Yj14[1.0])))
print("   beyond 10 sigma, each pair at its own resolution, the collisions make %.3f times the dark matter, %.3f of the static yield there, %.2f"
      % (Yjt, Yjt/Yd0, Yd0))
print("   for the whole plasma without thermal masses: %.1f times the dark matter at the motion's resolution and %.2f with the damping, %.3f and %.3f of the yield at dE = sigma, %.3f with the damping doubled; with every channel beta^5, %.1f at the motion's resolution and %.2f with the damping"
      % (Ywj[(0.0, False)], Ywj[(1.0, False)], Ywj[(0.0, False)]/Yw1[False], Ywj[(1.0, False)]/Yw1[False], Ywj[(2.0, False)]/Yw1[False],
         Ywj[(0.0, True)], Ywj[(1.0, True)]))
check(Yj14B[4.0] > Yj14[4.0] > 0.5 and Yj14[1.0] > 1.0 and all(Yj14[a] > Yj14[b] for a, b in zip((0.0,) + _ms, _ms))
      and all(Yj14B[a] > Yj14B[b] > YjB for a, b in zip(_ms, _ms[1:])),
      "more damping lowers the dressed fakeon's yield; with every rate four times its value it still makes %.2f of the dark matter in a plasma that reached 1e14 GeV, and the B pairs alone %.2f" % (Yj14[4.0], YjB))
check(Yjt < Yd0 and Yjt < Yj14[1.0], "the weight lowers even the collisions beyond 10 sigma, to %.3f times the dark matter" % Yjt)
# the coupling at which the dressed fakeon makes 1 per cent: the joint integral's share of the yield at dE = sigma, on a
# grid in f2, times section 13's yield there, each read where the product is 1 per cent and checked there
_F2G = (2e-6, 3e-6, 5e-6, 7e-6, 1e-5, 1.3e-5, 1.7e-5, 2.2e-5, 3e-5, 4e-5)
_MV = (0.0,) + _ms
_Fj = {}
for f2 in _F2G:
    _M2 = f2*MP/math.sqrt(2); _x = _M2/(2*M_STAR) - 1
    _S = joint_setup(_M2); _J = J_table(M_STAR, _x)
    for b5 in (False, True):
        y1 = Y_joint(_S, _J, D_all=1.0, b5=b5)
        for mm in _MV:
            _Fj[(f2, mm, None, b5)] = Y_joint(_S, _J, mm, b5=b5)/y1
        _Fj[(f2, 4.0, 1.0, b5)] = Y_joint(_S, _J, 4.0, mB=1.0, b5=b5)/y1
_lf2g = np.log(_F2G)
def f2_joint(mm, b5, mB=None):
    lF = np.log([_Fj[(f2, mm, mB, b5)] for f2 in _F2G])
    return math.exp(brentq(lambda lf: _fk(math.exp(lf), b5) + float(np.interp(lf, _lf2g, lF)), math.log(2e-6), math.log(4e-5), xtol=1e-6))
f2_j = {(mm, b5): f2_joint(mm, b5) for mm in _MV for b5 in (False, True)}
f2_jB = f2_joint(4.0, True, 1.0)
print("   with the damping the yield is %.3f and %.3f of its value at dE = sigma at f2 = 5e-6 and 1e-5, without thermal masses"
      % (_Fj[(5e-6, 1.0, None, False)], _Fj[(1e-5, 1.0, None, False)]))
for mm in _MV:
    print("   %s the dressed fakeon makes 1 per cent of the dark matter at f2 = %.2e, %.2e with every channel beta^5"
          % ("at the motion's resolution alone" if mm == 0 else "with every damping rate %.1f times its leading-log value" % mm, f2_j[(mm, False)], f2_j[(mm, True)]))
print("   with the B's leading-order rate held and the others four times theirs, at f2 = %.2e with every channel beta^5" % f2_jB)
_ver = []
for mm, mB, b5, f2 in [(mm, None, b5, f2) for (mm, b5), f2 in sorted(f2_j.items())] + [(4.0, 1.0, True, f2_jB)]:
    _M2 = f2*MP/math.sqrt(2)
    _ver.append(Y_joint(joint_setup(_M2), J_table(M_STAR, _M2/(2*M_STAR) - 1), mm, mB=mB, b5=b5)/0.01)
print("   at each of those couplings the joint integral itself gives %.4f to %.4f of 1 per cent" % (min(_ver), max(_ver)))
check(max(abs(v - 1) for v in _ver) < 3e-3, "read off the grid, each 1 per cent coupling holds in the joint integral to 3e-3")
check(all(f2_j[(a, True)] < f2_j[(b, True)] and f2_j[(a, False)] < f2_j[(b, False)] for a, b in zip(_MV, _MV[1:])) and f2_j[(4.0, True)] < 2e-5,
      "for any damping up to four times its leading-log value the dressed fakeon makes 1 per cent of the dark matter below f2 = %.2e" % f2_j[(4.0, True)])

# Where each start's quanta pass, they decay before the crossing ends unless the start lies within about 1e-3 M_P of the
# least-excited value, and there they raise the entropy by under 0.13 per cent.
Td_of = lambda M0: math.sqrt(sum(gam_sig(M0, 0.0))*MP/CH)
M_Tc = math.exp(brentq(lambda lm: math.log(Td_of(math.exp(lm))/T_c), math.log(1e14), math.log(MP), xtol=1e-10))
check(abs(Td_of(M_Tc)/T_c - 1) < 1e-6 and abs(dilution_G(1e-12, M_Tc, sum(gam_sig(M_Tc, 0.0)))[1]/T_c - 1) < 1e-6,
      "plant: this decay temperature is the one the entropy calculation uses")
print("   spin-0 quanta heavier than %.2e GeV (f0 = %.2e) decay before the crossing ends at T_c = %.3e GeV" % (M_Tc, math.sqrt(2)*M_Tc/MP, T_c))
_rows = [("a start 1e-04 M_P away", M_off[1e-4], ent_off[1e-4]), ("a start 1e-03 M_P away", M_off[1e-3], ent_off[1e-3])]
for _d in (3e-3, 1e-2):
    _M = both[_d][0]
    _rows.append(("a start %.0e M_P away" % _d, _M, ent_at(_M, Yf_off(_d, _M))))
_rows += [("the field zero at 1e18 GeV", M_zero, ent_zero), ("a start 5e-01 M_P away", M_off[0.5], ent_off[0.5])]
for _n, _M, (_D, _Td) in _rows:
    print("   %s passes at M0 = %.3e GeV (f0 = %.2e): its quanta decay at %.1e GeV, a share %.1e of them after T_c, raise the entropy %.4f per cent and lift the ceiling %.5f per cent"
          % (_n, _M, math.sqrt(2)*_M/MP, _Td, after_Tc(_Td), 100*(_D - 1), 100*lift_after(_D, _Td)))
check(all(lift_after(_D, _Td) < 5e-4 for _n, _M, (_D, _Td) in _rows),
      "where each start passes, the entropy its quanta release after the crossing ends lifts the ceiling by under 0.05 per cent")
check(all(after_Tc(_Td) < 1e-6 for _n, _M, (_D, _Td) in _rows[3:]),
      "from a start 1e-2 M_P away outward the quanta decay before the crossing ends, so their entropy leaves the ceiling where it is")
check(M_zero > M_Tc and M_off[0.5] < MP/math.sqrt(2) and M_off[0.5] > M_zero,
      "every start within 0.5 M_P of the least-excited value passes below f0 = 1, the farthest at f0 = %.2f" % (math.sqrt(2)*M_off[0.5]/MP))
print("\nFAILED CHECKS: %d" % fails); sys.exit(1 if fails else 0)
