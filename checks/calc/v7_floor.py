#!/usr/bin/env python3
"""Separate Ways v7, section 3.3: where warm-dark-matter and phase-space limits stop the fall of the mass.

The family of section 3.3 has occupation 1 - n_* below x_c and n_* above it. For x_c >> 1 it is a
filled Fermi sea: occupation one in both helicities up to the comoving momentum x_c. Its number
density today is rho_DM/M = p_F^3/(3 pi^2) (two helicities), so the sea is fixed by the mass alone.
 1. Phase space: the sea is at the Pauli limit, the case the model-independent bound of Alvey et al.
    (2021), m >= 0.13 keV at 95 per cent from dwarf spheroidals, addresses directly.
 2. Free streaming: match the sea's mean (or rms) velocity today to that of a thermal relic at the
    Lyman-alpha limit of Irsic et al. (2017), 5.3 keV (3.5 keV with a freer thermal history).
The matching by velocity is the usual first estimate for a non-thermal distribution. The script then
matches the half-mode of the free-streaming transfer function, the Fourier transform of the
distribution of streaming lengths, which uses the whole distribution.
"""
import math, sys
from scipy.integrate import quad
from scipy.optimize import brentq
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from v6_bath import MP, CH, GSTAR
fails = 0
def check(ok, what):
    global fails
    print("   %-84s %s" % (what, "yes" if ok else "NO  <-- FAILED")); fails += (not ok)

RHO = 9.7e-48                      # GeV^4, the paper's dark-matter density
T_GAMMA = 2.7255*8.617333e-14      # GeV
GS0 = 43/11
M_STAR, I_STAR = 4.916e8, 0.0127596673634
ZETA3 = 1.2020569031595943

def nmin(x):
    u = math.exp(-math.pi*x*x); return u/(2*(1 + math.sqrt(1 - u)))
def I_state(xc):
    if xc > 12:                                  # n_* is below 1e-190 there: I = x_c^3/(3 sqrt(pi)) - I_*
        return xc**3/(3*math.sqrt(math.pi)) - I_STAR
    lo = quad(lambda x: x*x*(1 - nmin(x)), 0, xc, limit=400)[0]
    hi = quad(lambda x: x*x*nmin(x), xc, 12.0, limit=400)[0]
    return (lo + hi)/math.sqrt(math.pi)
def mass_of_xc(xc): return M_STAR*(I_STAR/I_state(xc))**0.4

# thermal relic of mass m (two helicities) making all the dark matter
def thermal(m):
    T = (RHO/(m*3*ZETA3/(2*math.pi**2)))**(1/3)
    return 3.15137*T/m, 3.59714*T/m          # mean and rms velocity today
# filled sea of mass M
def sea(M):
    pF = (3*math.pi**2*RHO/M)**(1/3)
    return 0.75*pF/M, math.sqrt(0.6)*pF/M, pF

print("=== the family's large-x_c limit is a filled sea fixed by the mass ===")
for M_keV in (0.26, 1.0, 3.0):
    M = M_keV*1e-6
    xc = brentq(lambda lx: math.log(mass_of_xc(math.exp(lx))/M), math.log(10.0), math.log(1e15))
    xc = math.exp(xc)
    kappa = 1/math.sqrt(CH*M/MP)                                  # x = kappa p/T at production
    pF_from_x = xc/kappa*T_GAMMA*(GS0/GSTAR)**(1/3)               # today's Fermi momentum from the paper's variables
    pF = sea(M)[2]
    print("   M = %.2f keV: x_c = %.3e; Fermi momentum today %.3e eV from x_c, %.3e eV from rho/M" % (M_keV, xc, pF_from_x*1e9, pF*1e9))
    check(abs(pF_from_x/pF - 1) < 2e-3, "   the two agree (the family at this mass is the filled sea)")
    if M_keV == 0.26:
        ratio = 0.75*xc/kappa
        print("   at 0.26 keV the mean momentum at production is %.2f of the plasma temperature" % ratio)
        check(abs(ratio - 1) < 0.03, "   the paper's statement: the two are equal at 0.26 keV")

print("\n=== free streaming: velocity matched to a thermal relic at the Lyman-alpha limit ===")
for m_th, label in ((5.3e-6, "5.3 keV (Irsic et al., 95 per cent)"), (3.5e-6, "3.5 keV (their freer thermal history)")):
    vm, vr = thermal(m_th)
    Mm = brentq(lambda M: sea(M)[0] - vm, 1e-9, 1e-3); Mr = brentq(lambda M: sea(M)[1] - vr, 1e-9, 1e-3)
    print("   thermal relic at %s: mean velocity today %.3e c" % (label, vm))
    print("      the sea matches it at M = %.2f keV by mean velocity, %.2f keV by rms velocity" % (Mm*1e6, Mr*1e6))
vm, _ = thermal(5.3e-6)
check(sea(1e-6)[0] > vm and sea(5e-6)[0] < vm, "plant: a 1 keV sea streams faster than the limit and a 5 keV sea slower")

# Free streaming as a transfer function. A collisionless particle whose velocity today is u (in units of c,
# u = q/m with a = 1 today) has streamed the comoving distance
#     lam(u) = Int da / (a^2 H(a)) * u / sqrt(u^2 + a^2)
# since the bang, and a density perturbation of wavenumber k in such particles, with no gravity of their own, is
# damped by the Fourier transform of the distribution of streaming lengths:
#     K(k) = Int d^3q f(q) j0(k lam(u)) / Int d^3q f(q).
# The Lyman-alpha limit is a limit on a thermal relic's transfer function. So the sea is matched to the thermal
# relic at the wavenumber where K falls to one half (the half-mode), not by a single velocity moment. The
# particles' own gravity, which a Boltzmann code adds, acts on both species alike and is left out of both.
import numpy as np
H_LITTLE, OM_M, OM_R = 0.674, 0.315, 4.18e-5/0.674**2          # flat LCDM; photons and three massless neutrinos
HUBBLE_MPC = 2997.92458/H_LITTLE                                 # c/H0 in Mpc
def lam(u, a_end=1.0):
    """comoving streaming length in Mpc for velocity today u"""
    f = lambda la: (lambda a: 1/(a*math.sqrt(OM_R/a**4 + OM_M/a**3 + 1 - OM_M - OM_R))*u/math.sqrt(u*u + a*a))(math.exp(la))
    return HUBBLE_MPC*quad(f, math.log(u) - 25, math.log(a_end), limit=400, points=[math.log(u)])[0]
GL_X, GL_W = np.polynomial.legendre.leggauss(400)
def kernel(k, us, ws, lams):
    z = k*lams
    return float(np.sum(ws*np.sinc(z/math.pi))/np.sum(ws))
def nodes_thermal(m, a_end=1.0, linear=None):
    T = (RHO/(m*3*ZETA3/(2*math.pi**2)))**(1/3)
    x = 0.5*(GL_X + 1)*40.0; w = GL_W*x*x/(np.exp(x) + 1); u = x*T/m
    return u, w, np.array([linear*v if linear else lam(v, a_end) for v in u])
def nodes_sea(M, a_end=1.0, linear=None):
    pF = sea(M)[2]
    y = 0.5*(GL_X + 1); w = GL_W*y*y; u = y*pF/M
    return u, w, np.array([linear*v if linear else lam(v, a_end) for v in u])
def k_at(level, nodes):
    us, ws, lams = nodes
    k0 = 1e-3/np.sqrt(np.sum(ws*lams**2)/np.sum(ws))             # far below any damping
    ks = k0*np.exp(np.linspace(0, math.log(1e5), 4000))
    vals = np.array([kernel(k, us, ws, lams) for k in ks])
    i = int(np.argmax(vals < level))                             # first crossing from above
    return brentq(lambda k: kernel(k, us, ws, lams) - level, ks[i - 1], ks[i])
def sea_match(m_th, level=0.5, a_end=1.0, linear=None):
    kt = k_at(level, nodes_thermal(m_th, a_end, linear))
    return brentq(lambda lM: math.log(k_at(level, nodes_sea(math.exp(lM), a_end, linear))/kt), math.log(0.5e-6), math.log(20e-6), xtol=1e-5), kt

print("\n=== free streaming as a transfer function: the half-mode of the streaming-length distribution ===")
lM, kt = sea_match(5.3e-6); M_half = math.exp(lM)
print("   thermal relic at 5.3 keV: streaming length at its mean velocity %.3f Mpc, half-mode k = %.1f /Mpc" % (lam(thermal(5.3e-6)[0]), kt))
print("   the sea has the same half-mode at M = %.2f keV" % (M_half*1e6))
lM35, kt35 = sea_match(3.5e-6); M_half35 = math.exp(lM35)
print("   against the 3.5 keV limit the sea has the same half-mode at M = %.2f keV" % (M_half35*1e6))
lM2, _ = sea_match(5.3e-6, level=math.sqrt(0.5)); lM3, _ = sea_match(5.3e-6, a_end=OM_R/OM_M)
print("   matched where the power is halved instead: %.2f keV; with streaming counted only to equality: %.2f keV" % (math.exp(lM2)*1e6, math.exp(lM3)*1e6))
check(1.69e-6 < M_half35 < M_half and 2.0e-6 < M_half < 3.0e-6, "the half-mode match lies in the 2 to 3 keV the paper quotes")
check(abs(math.exp(lM2)/M_half - 1) < 0.05 and abs(math.exp(lM3)/M_half - 1) < 0.05, "it moves by under 5 per cent with the level matched or the epoch streaming is counted to")
# absolute check: for a streaming length linear in the velocity and a vanishing suppression, K = 1 - k^2 <lam^2>/6,
# so the match must return the rms-velocity match printed above
lMs, _ = sea_match(5.3e-6, level=1 - 1e-4, linear=1.0e6)
vr = thermal(5.3e-6)[1]; Mr = brentq(lambda M: sea(M)[1] - vr, 1e-9, 1e-3)
print("   check: linear streaming length, suppression 1e-4: %.3f keV; the rms-velocity match is %.3f keV" % (math.exp(lMs)*1e6, Mr*1e6))
check(abs(math.exp(lMs)/Mr - 1) < 2e-3, "in that limit the kernel match is the rms-velocity match")
# identity and plants
kt_same = k_at(0.5, nodes_thermal(5.3e-6)); kt_light = k_at(0.5, nodes_thermal(2.65e-6))
check(kt_light < 0.5*kt_same, "plant: a thermal relic of half the mass has its half-mode at under half the wavenumber")
kn = k_at(0.5, nodes_sea(M_half))
us, ws, lams = nodes_sea(M_half)
check(abs(kernel(kn, us, ws, lams) - 3*(math.sin(kn*lams[-1]) - kn*lams[-1]*math.cos(kn*lams[-1]))/(kn*lams[-1])**3) > 1e-3,
      "plant: the closed form for a length linear in velocity, 3 j1(z)/z, is not the sea's kernel with the true lengths")
usl, wsl, lamsl = nodes_sea(M_half, linear=1.0e6); zF = 2.5*1.0; kl = 2.4978/ (1.0e6*sea(M_half)[2]/M_half)
check(abs(kernel(kl, usl, wsl, lamsl) - 0.5) < 1e-3, "with a length linear in velocity the sea's kernel is 3 j1(z)/z, one half at z = 2.498")


# The plasma's N1 are warm too. Where the plasma makes nearly all the dark matter the mass is M_* (T_star/T_max)^3,
# keV-scale if the plasma reached the Planck scale, and the N1 keep the momenta the collision term gave them:
# u = p/T at production, the same whenever they are made, so today p = u T_gamma (g_s0/g_*)^(1/3). Their spectrum
# is sampled as in v7_plasma_spectrum.py (thermal pair, weight s^2/(E1 E2), spin-2 angular shape of the channel)
# and the three channels are mixed by their shares of alpha. The same three matches as for the sea then give the
# least mass the Lyman-alpha limits allow, and through the two-source equation the highest temperature.
from v7_both_sources import mass as mass_two_sources, T_cap, T_star, ALPHA
SHAPES = {"scalar": (lambda c: c**2*(1 - c**2), -1),
          "fermion": (lambda c: (1 + c)**2*(2*c - 1)**2 + (1 - c)**2*(2*c + 1)**2, +1),
          "vector": (lambda c: (1 - c**2)*(1 + c**2), -1)}
# shares of alpha by incoming pair: 4 real scalars, 22.5 Dirac fermions, 12 gauge bosons (Table B.1's last column)
SHARE = {"scalar": 1.91e-4, "fermion": 4.95e-3, "vector": 6.89e-3}
def sample_u(g, sgn, nev=6_000_000, seed=11):
    r = np.random.default_rng(seed)
    E1 = r.gamma(3.0, 1.0, nev); E2 = r.gamma(3.0, 1.0, nev)
    wt = 1/((1 + sgn*np.exp(-E1))*(1 + sgn*np.exp(-E2)))
    c12 = r.uniform(-1, 1, nev); s12 = np.sqrt(1 - c12**2)
    p1 = np.zeros((nev, 3)); p1[:, 2] = E1
    p2 = np.stack([E2*s12, np.zeros(nev), E2*c12], axis=1)
    sm = 2*E1*E2*(1 - c12); wt = wt*sm**2/(E1*E2)
    beta = (p1 + p2)/(E1 + E2)[:, None]; b2 = np.sum(beta**2, axis=1); gam = 1/np.sqrt(np.clip(1 - b2, 1e-300, None))
    bp = np.sum(beta*p1, axis=1)
    p1s = p1 + ((gam - 1)*bp/np.clip(b2, 1e-300, None) - gam*E1)[:, None]*beta
    ax = p1s/np.linalg.norm(p1s, axis=1)[:, None]
    cth = r.uniform(-1, 1, nev); ph = r.uniform(0, 2*math.pi, nev); wt = wt*g(cth)
    tmp = np.where(np.abs(ax[:, [0]]) < 0.9, np.array([[1.0, 0, 0]]), np.array([[0, 1.0, 0]]))
    e1 = np.cross(ax, tmp); e1 /= np.linalg.norm(e1, axis=1)[:, None]; e2 = np.cross(ax, e1)
    n3 = cth[:, None]*ax + np.sqrt(1 - cth**2)[:, None]*(np.cos(ph)[:, None]*e1 + np.sin(ph)[:, None]*e2)
    return gam*np.sqrt(sm)/2*(1 + np.sum(beta*n3, axis=1)), wt
U_EDGES = np.logspace(-2.5, 2.2, 301); U_MID = np.sqrt(U_EDGES[1:]*U_EDGES[:-1])
hist = np.zeros(len(U_MID)); means = {}
for name, (g, sgn) in SHAPES.items():
    u, wt = sample_u(g, sgn)
    means[name] = float(np.sum(wt*u)/np.sum(wt))
    hist += SHARE[name]/sum(SHARE.values())*np.histogram(u, bins=U_EDGES, weights=wt)[0]/np.sum(wt)
keep = hist > 0; U_N, W_N = U_MID[keep], hist[keep]
u_mean = float(np.sum(W_N*U_N)/np.sum(W_N)); u_rms = math.sqrt(float(np.sum(W_N*U_N**2)/np.sum(W_N)))
P0_PER_U = T_GAMMA*(GS0/GSTAR)**(1/3)                             # today's momentum per unit u, GeV
def nodes_plasma(M, a_end=1.0, linear=None):
    v = U_N*P0_PER_U/M
    return v, W_N, np.array([linear*x if linear else lam(x, a_end) for x in v])
def plasma_match(m_th, level=0.5):
    kt = k_at(level, nodes_thermal(m_th))
    return math.exp(brentq(lambda lM: math.log(k_at(level, nodes_plasma(math.exp(lM)))/kt), math.log(2e-6), math.log(200e-6), xtol=1e-5))

print("\n=== the plasma's N1 are warm: the least mass, and the highest temperature, the Lyman-alpha limits allow ===")
print("   mean p/T by incoming pair: fermion %.2f, scalar %.2f, gauge boson %.2f; mixed by their shares of alpha: mean %.2f, rms %.2f"
      % (means["fermion"], means["scalar"], means["vector"], u_mean, u_rms))
check(abs(means["fermion"] - 4.11) < 0.02 and abs(means["scalar"] - 3.83) < 0.02 and abs(means["vector"] - 3.83) < 0.02,
      "the three means are those of v7_plasma_spectrum.py (4.11, 3.83, 3.83)")
check(abs(sum(SHARE.values())/ALPHA - 1) < 2e-3, "the three shares add to alpha")
M_PLANCK = mass_two_sources(MP)
print("   a plasma that reached M_P = %.4e GeV gives M = %.1f keV; at 1e17 GeV, %.2f MeV" % (MP, M_PLANCK*1e6, mass_two_sources(1e17)*1e3))
rows = {}
for m_th, label in ((5.3e-6, "5.3 keV"), (3.5e-6, "3.5 keV")):
    vm, vr = thermal(m_th)
    Mm, Mr, Mk = u_mean*P0_PER_U/vm, u_rms*P0_PER_U/vr, plasma_match(m_th)
    rows[label] = (Mm, Mr, Mk)
    print("   against the %s relic the plasma's N1 need M >= %.1f keV by mean velocity, %.1f keV by rms velocity, %.1f keV by the half-mode"
          % (label, Mm*1e6, Mr*1e6, Mk*1e6))
    print("      at the half-mode value the plasma's highest temperature is at most %.2e GeV = %.2f M_P" % (T_cap(Mk), T_cap(Mk)/MP))
Mk53, Mk35 = rows["5.3 keV"][2], rows["3.5 keV"][2]
print("   the mass a plasma at M_P gives, %.1f keV, is %.2f of the least mass against 5.3 keV and %.2f of that against 3.5 keV"
      % (M_PLANCK*1e6, M_PLANCK/Mk53, M_PLANCK/Mk35))
check(abs(mass_two_sources(T_cap(Mk53))/Mk53 - 1) < 1e-6, "round trip: the cap for the least mass, put back in, returns that mass")
# The vacuum's trace anomaly carries energy (3a/8 pi^2) H^4, which ends the radiation branch of the semiclassical
# equations where it meets the de Sitter branch, at 0.88 M_P for the model's matter, a = 1012/360 (v7_qg_threshold.py,
# section 11); a minimally coupled Higgs's curvature energy, H^2 T^2/6 at leading order, ends it at 0.86 M_P. There H
# exceeds T, so the end marks where the treatment fails; nothing shows that the plasma stops there. Along the
# branch both energies raise H and lower the plasma's yield, Y/Y_rad = (3/T_max^3) int_0^T_max T^2 (H_rad/H) dT, so the
# mass the radiation rate gives at the end is the least.
A_MAT = 1012/360
KAP = 3*A_MAT/(8*math.pi**2)
def H2_bg(T, hg=0.0, kap=KAP):
    eps = 3*CH**2*T**4; B_ = 3*MP**2 - hg*T*T/6; disc = B_*B_ - 4*kap*eps
    return 2*eps/(B_ + math.sqrt(disc)) if disc >= 0 else float("nan")
T_end_h = lambda hg: MP*math.sqrt(3/(2*CH*math.sqrt(3*KAP) + hg/6))
T_END, T_END_H = T_end_h(0.0), T_end_h(1.0)
def yield_ratio(Tmax, hg=0.0, kap=KAP):
    """the plasma's yield with the branch's H over the radiation rate's, for a plasma whose highest temperature was Tmax"""
    f = lambda T: T*T*(CH*T*T/MP)/math.sqrt(H2_bg(min(T, Tmax*(1 - 1e-15)), hg, kap))
    return 3/Tmax**3*quad(f, 0, Tmax, epsabs=0, epsrel=1e-11, limit=400, points=[0.5*Tmax, 0.9*Tmax, 0.99*Tmax])[0]
YR_E, YR_H = yield_ratio(T_END), yield_ratio(T_END_H, 1.0)
check(abs(yield_ratio(T_END, 0.0, 1e-30) - 1) < 1e-9 and abs(yield_ratio(1e17) - 1) < 1e-4 and yield_ratio(1e18) < 1,
      "plant: with no anomaly the yield is the radiation rate's, and far below the end it barely moves")
check(abs(H2_bg((1 - 1e-7)*T_END_H, 1.0)/(CH*((1 - 1e-7)*T_END_H)**2/MP)**2/(6*MP**2/(3*MP**2 - ((1 - 1e-7)*T_END_H)**2/6)) - 1) < 2e-3
      and math.isnan(H2_bg(1.0001*T_END_H, 1.0)), "at the end H^2 = 6 M_P^2 H_rad^2/(3 M_P^2 - T^2/6), and past it there is no branch")
M_END = mass_two_sources(T_END)
M_END_E = mass_two_sources(T_END, alpha=ALPHA*YR_E)
M_END_H = mass_two_sources(T_END_H, alpha=ALPHA*YR_H)
print("   the radiation branch ends at %.3f M_P = %.3e GeV, where the radiation rate gives M = %.1f keV, %.2f of the least mass against 5.3 keV and %.2f of that against 3.5 keV"
      % (T_END/MP, T_END, M_END*1e6, M_END/Mk53, M_END/Mk35))
print("   with the anomaly's energy in H the plasma's yield there is %.4f of the radiation rate's and M = %.2f keV; a minimal Higgs ends the branch at %.4f M_P, where the yield is %.4f of it and M = %.2f keV"
      % (YR_E, M_END_E*1e6, T_END_H/MP, YR_H, M_END_H*1e6))
check(abs(T_END/2.143e18 - 1) < 1e-3 and M_END > Mk53 and T_END < T_cap(Mk53),
      "a plasma no hotter than the branch's end, 0.88 M_P, meets the 5.3 keV limit at the radiation rate")
check(Mk53 < M_END < M_END_E < M_END_H and T_END_H < T_END and YR_H < YR_E < 1,
      "the anomaly's and the Higgs's energies raise H and only raise that least mass, to %.1f and %.1f keV" % (M_END_E*1e6, M_END_H*1e6))
# Boyle and Turok's 36 dimension-zero scalars cancel a for the 12 vectors and 48 Weyl fermions (arXiv:2110.06258):
# 11*24 + 62*12 = 1008 = 36*28 in units of 1/360. With an elementary Higgs a = 4/360 is left; quadratic gravity's own
# fields, if quantised, add 196/45. The same branch condition gives where the radiation solution then ends.
T_end = lambda a: (9*MP**4/(4*(3*a/(8*math.pi**2))*3*CH**2))**0.25
A_D0, A_GRAV = 4/360, 196/45
print("   with Boyle and Turok's dimension-zero scalars a = 4/360, the Higgs's alone, and the radiation solution ends at %.2f M_P, or %.2f M_P with gravity's 196/45"
      % (T_end(A_D0)/MP, T_end(A_D0 + A_GRAV)/MP))
check(11*24 + 62*12 == 36*28 and abs(T_end(A_MAT)/T_END - 1) < 1e-12 and T_end(A_D0) > MP > T_cap(Mk53) > T_end(A_D0 + A_GRAV),
      "11 x 24 + 62 x 12 = 36 x 28: with those scalars the radiation solution passes M_P, and the 5.3 keV limit then caps the plasma; with gravity's fields as well it ends below that cap")
check(Mk35 < Mk53 and rows["5.3 keV"][1] < rows["5.3 keV"][0], "a looser limit asks for less mass; the rms match asks for less than the mean, as for the sea")
# absolute check: a thermal relic's own momenta put through the plasma's pipeline must return the relic's mass
T53 = (RHO/(5.3e-6*3*ZETA3/(2*math.pi**2)))**(1/3)
xs = 0.5*(GL_X + 1)*40.0; ws = GL_W*xs*xs/(np.exp(xs) + 1)
def nodes_fake(M):
    v = xs*T53/M
    return v, ws, np.array([lam(x) for x in v])
kt = k_at(0.5, nodes_thermal(5.3e-6))
M_back = math.exp(brentq(lambda lM: math.log(k_at(0.5, nodes_fake(math.exp(lM)))/kt), math.log(2e-6), math.log(20e-6), xtol=1e-6))
print("   check: the relic's own momenta through the same match return %.3f keV" % (M_back*1e6))
check(abs(M_back/5.3e-6 - 1) < 1e-3, "a thermal relic's momenta through the plasma's pipeline return its mass, 5.3 keV")
check(plasma_match(5.3e-6, level=0.5) > 3*5.3e-6, "plant: the plasma's N1, hotter and less diluted than a relic, need several times the relic's mass")

print("\n=== phase space ===")
print("   the sea is at the Pauli limit by construction; Alvey et al.'s bound for any fermion is 0.13 keV (95 per cent),")
print("   below the free-streaming limit, so free streaming sets the floor")
print("\nFAILED CHECKS: %d" % fails); sys.exit(1 if fails else 0)
