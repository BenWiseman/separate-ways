#!/usr/bin/env python3
"""The keV floor from a Boltzmann code: the filled sea's linear transfer function against a thermal relic's.

v7_floor.py matches the sea to the Lyman-alpha forest's thermal-relic limits by velocity and by a
free-streaming kernel that leaves out the particles' own gravity. Here CLASS (classy 3.4.5.0) evolves both
species with their full momentum distributions, no fluid approximation, and the dark matter made of that
species alone:

  thermal relic  Fermi-Dirac, two spin states, temperature set by the abundance;
  filled sea     occupation one up to the Fermi momentum for two spin states, entered as a Fermi-Dirac
                 distribution with chemical potential K T, which tends to the sharp sea as K grows. Its
                 temperature is set by the abundance, so K T = p_F up to the Sommerfeld correction.

  plasma's N1    where the plasma makes nearly all the dark matter: the occupation the collision term gives,
                 in q = p/T at production, the same whenever they are made, so today q = p/T_N with
                 T_N = T_gamma (g_s0/g_*)^(1/3). The three channels are mixed by their shares of alpha and
                 written to a file that CLASS reads.

The transfer function is T(k) = sqrt(P/P_CDM) at z = 0 against cold dark matter of the same density. The
sea's mass is found at which T falls to one half at the same wavenumber as the relic's (and to 1/sqrt 2
for the half-power match), and so is the plasma's. Checks: CLASS's own densities against the target; the
relic put through the sea's pipeline (K = 0, one state per spin) must return the relic's mass; the result
must not move with K, the momentum bins or the multipole cut; and a sea with half the occupation must move
the mass by 2^(1/4). For the plasma's N1: each channel's occupation integrates to one and has the mean
momenta of v7_plasma_spectrum.py; a Fermi-Dirac file put through the same pipeline must return the relic;
the match must not move with more momentum bins and multipoles; and it must agree with v7_floor.py's kernel.

Constants are those of v7_floor.py. Runs in parallel processes; about twenty minutes on 32 cores.
"""
import math, os, sys
os.environ.setdefault("OMP_NUM_THREADS", "4")
import warnings
warnings.filterwarnings("ignore")
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, root_scalar
from concurrent.futures import ProcessPoolExecutor

RHO = 9.7e-48                      # GeV^4, the paper's dark-matter density
T_GAMMA = 2.7255*8.617333e-14      # GeV
ZETA3 = 1.2020569031595943
RHOC_H2 = 8.0992e-47               # GeV^4, critical density over h^2
H_LITTLE, OMEGA_B = 0.674, 0.02237
OMEGA_DM = RHO/RHOC_H2
KMAX = 150.0                       # 1/Mpc
BASE = {"output": "mPk", "h": H_LITTLE, "omega_b": OMEGA_B, "T_cmb": 2.7255, "N_ur": 3.044, "P_k_max_1/Mpc": KMAX}

def lcdm():
    from classy import Class
    c = Class(); c.set(dict(BASE, omega_cdm=OMEGA_DM)); c.compute(); return c

def omega_of(c):
    bg = c.get_background()
    return bg["(.)rho_ncdm[0]"][-1]/bg["(.)rho_crit"][-1]*H_LITTLE**2

def thermal(m_keV, extra=None):
    from classy import Class
    T = (RHO/(m_keV*1e-6*3*ZETA3/(2*math.pi**2)))**(1/3)
    p = dict(BASE, omega_cdm=1e-10, N_ncdm=1, m_ncdm=m_keV*1e3, T_ncdm=T/T_GAMMA, deg_ncdm=1.0, ncdm_fluid_approximation=3)
    if extra: p.update(extra)
    c = Class(); c.set(p); c.compute(); return c

def fermi_integral(K):
    """Int q^2 [1/(e^(q-K)+1) + 1/(e^(q+K)+1)] dq, CLASS's distribution for chemical potential K T."""
    f = lambda q: q*q*(1/(math.exp(min(q - K, 700.0)) + 1) + 1/(math.exp(min(q + K, 700.0)) + 1))
    return quad(f, 0, K + 60, points=[K] if K > 0 else None, limit=400)[0]

def sea(M_keV, K, bins, deg=2.0, extra=None):
    from classy import Class
    T = (RHO/(M_keV*1e-6*deg*fermi_integral(K)/(2*math.pi**2)))**(1/3)
    p = dict(BASE, omega_cdm=1e-10, N_ncdm=1, m_ncdm=M_keV*1e3, T_ncdm=T/T_GAMMA, deg_ncdm=deg, ksi_ncdm=float(K),
             ncdm_quadrature_strategy=3, ncdm_N_momentum_bins=bins, ncdm_maximum_q=K + 15.0, ncdm_fluid_approximation=3)
    if extra: p.update(extra)
    c = Class(); c.set(p); c.compute(); return c

def transfer(c, ref, k):
    return math.sqrt(c.pk_lin(k, 0.0)/ref.pk_lin(k, 0.0))

def k_at(c, ref, level):
    """first wavenumber, 1/Mpc, at which the transfer function falls to level"""
    ks = np.logspace(0.3, math.log10(0.98*KMAX), 90)
    t = np.array([transfer(c, ref, k) for k in ks])
    i = int(np.argmax(t < level))
    if t[i] >= level: raise RuntimeError("transfer function stays above %.2f up to %.0f/Mpc" % (level, KMAX))
    return math.exp(brentq(lambda lk: transfer(c, ref, math.exp(lk)) - level, math.log(ks[i - 1]), math.log(ks[i]), xtol=1e-7))

def release(c):
    c.struct_cleanup(); c.empty()

def job(spec):
    """one match: the sea's mass whose transfer function reaches level at the relic's wavenumber"""
    name, m_th, level, K, bins, deg, extra, guess = spec
    ref = lcdm()
    w = thermal(m_th, extra); k_th = k_at(w, ref, level); om_th = omega_of(w); release(w)
    seen = {}
    def g(lM):
        s = sea(math.exp(lM), K, bins, deg, extra)
        k = k_at(s, ref, level); seen[lM] = (k, omega_of(s)); release(s)
        return math.log(k/k_th)
    sol = root_scalar(g, method="secant", x0=math.log(guess), x1=math.log(1.06*guess), xtol=2e-4, maxiter=12)
    M = math.exp(sol.root)
    k_sea, om_sea = seen[min(seen, key=lambda x: abs(x - sol.root))]
    # the two transfer functions further down, at the relic's quarter mode: how alike the shapes are
    w = thermal(m_th, extra); s = sea(M, K, bins, deg, extra)
    k_quarter = k_at(w, ref, level/2)
    shape = transfer(s, ref, k_quarter)/transfer(w, ref, k_quarter)
    release(w); release(s); release(ref)
    return name, dict(M=M, k_th=k_th, k_sea=k_sea, om_th=om_th, om_sea=om_sea, runs=len(seen), shape=shape, k_quarter=k_quarter)

# The plasma's N1. For a pair of plasma particles making an N1 of momentum q and a partner of momentum r at
# relative angle arccos(a), the pair's total momentum is P = (q^2 + r^2 + 2 q r a)^(1/2) and, at polar
# cosine b about it, the incoming energies are (q + r +- P b)/2. The spin-2 law of each channel is averaged
# over the azimuth through <cos^2> = h^2 + d/2 and <cos^4> = h^4 + 3 h^2 d + 3 d^2/8, with h = x b,
# d = (1 - x^2)(1 - b^2) and x = (q - r)/P. Gauss-Laguerre nodes in r carry e^(-r) r^3, Gauss-Legendre nodes
# carry a and b; each channel is normalised so that int q^2 f dq = 1 for quantum statistics.
from scipy.special import roots_genlaguerre, roots_legendre
GS0, GSTAR = 43/11, 106.75
T_N = (GS0/GSTAR)**(1/3)                  # the plasma N1's momentum scale today, over T_gamma
WCH = {"scalar": 1/162000, "fermion": 49/307200, "gauge": 1/4500}   # each channel's share of alpha (Appendix B)
_tw = sum(WCH.values()); WCH = {k: v/_tw for k, v in WCH.items()}
J3 = math.pi**4/15
def plasma_occupation(q, n=38, stats=True):
    r, wr = roots_genlaguerre(n, 3); r = r[:, None, None]
    a, wa = roots_legendre(n); a = a[None, :, None]
    b, wb = roots_legendre(n); b = b[None, None, :]
    w = wr[:, None, None]*wa[None, :, None]*(1 - a)**2*wb[None, None, :]*(3/16)
    P = np.sqrt(q*q + r*r + 2*q*r*a); x = (q - r)/P
    h = x*b; d = (1 - x*x)*(1 - b*b)
    c2 = h*h + d/2; c4 = h**4 + 3*h*h*d + 3*d*d/8
    e1 = (q + r + P*b)/2; e2 = (q + r - P*b)/2
    fb = 1/(np.expm1(-e1)*np.expm1(-e2)) if stats else 1.0
    ff = 1/((1 + np.exp(-e1))*(1 + np.exp(-e2))) if stats else 1.0
    e = q*math.exp(-q)
    return {"scalar": float((w*fb*(c2 - c4)*7.5).sum())*e/J3**2,
            "fermion": float((w*ff*(4*c4 - 3*c2 + 1)*1.25).sum())*e/(J3*7/8)**2,
            "gauge": float((w*fb*(1 - c4)*1.25).sum())*e/J3**2}
Q_GRID = np.concatenate([[0.0], np.geomspace(1e-5, 0.1, 40), np.arange(0.12, 36.0, 0.04)])
PSD_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "logs", "v7_floor_transfer_plasma_psd.dat")
FD_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "logs", "v7_floor_transfer_fd_psd.dat")
def psd_run(M_keV, path, T_ratio, norm, bins, lmax):
    """a species whose occupation has the file's shape in q = p/(T_ratio T_gamma), scaled to the dark matter's density.
    CLASS takes a file's values as its f0, which carries the phase-space factor 1/(2 pi)^3 (its own Fermi-Dirac f0
    does), so the occupation's scale over (2 pi)^3 goes into deg_ncdm"""
    from classy import Class
    T = T_ratio*T_GAMMA
    deg = RHO/(M_keV*1e-6*T**3*norm/(2*math.pi**2))/(2*math.pi)**3
    p = dict(BASE, omega_cdm=1e-10, N_ncdm=1, m_ncdm=M_keV*1e3, T_ncdm=T_ratio, deg_ncdm=deg,
             use_ncdm_psd_files=1, ncdm_psd_filenames=path, ncdm_quadrature_strategy=3,
             ncdm_N_momentum_bins=bins, ncdm_maximum_q=30.0, l_max_ncdm=lmax, ncdm_fluid_approximation=3)
    c = Class(); c.set(p); c.compute(); return c
PLASMA_NORM = None                        # int q^2 f dq of the mixed file, set in main before the pool starts

fails = 0
def check(ok, what):
    global fails
    print("   %-108s %s" % (what, "yes" if ok else "NO  <-- FAILED"))
    if not ok: fails += 1

HALF, HALF_POWER = 0.5, 1/math.sqrt(2)
SPECS = [
    ("main 5.3",  5.3, HALF, 40, 220, 2.0, None, 2.8),
    ("main 3.5",  3.5, HALF, 40, 220, 2.0, None, 1.86),
    ("power 5.3", 5.3, HALF_POWER, 40, 220, 2.0, None, 2.7),
    ("K 20",      5.3, HALF, 20, 140, 2.0, None, 2.8),
    ("K 80",      5.3, HALF, 80, 380, 2.0, None, 2.8),
    ("bins",      5.3, HALF, 40, 330, 2.0, None, 2.8),
    ("l_max",     5.3, HALF, 40, 220, 2.0, {"l_max_ncdm": 35}, 2.8),
    ("relic",     5.3, HALF, 0, 60, 1.0, None, 5.0),
    ("half sea",  5.3, HALF, 40, 220, 1.0, None, 3.3),
]

def job_plasma(spec):
    """the plasma N1's mass whose transfer function reaches level at the relic's wavenumber; with no guess, the
    relic's own Fermi-Dirac occupation put through the same file pipeline"""
    name, m_th, level, bins, lmax, guess, norm = spec
    ref = lcdm()
    w = thermal(m_th); k_th = k_at(w, ref, level); om_th = omega_of(w); release(w)
    if guess is None:
        T_rel = (RHO/(m_th*1e-6*3*ZETA3/(2*math.pi**2)))**(1/3)/T_GAMMA
        s = psd_run(m_th, FD_PATH, T_rel, norm, bins, lmax)
        k = k_at(s, ref, level); om = omega_of(s); release(s); release(ref)
        return name, dict(k_th=k_th, k=k, om_th=om_th, om=om)
    seen = {}
    def g(lM):
        s = psd_run(math.exp(lM), PSD_PATH, T_N, norm, bins, lmax)
        k = k_at(s, ref, level); seen[lM] = (k, omega_of(s)); release(s)
        return math.log(k/k_th)
    sol = root_scalar(g, method="secant", x0=math.log(guess), x1=math.log(1.03*guess), xtol=2e-4, maxiter=12)
    M = math.exp(sol.root)
    k_p, om_p = seen[min(seen, key=lambda x: abs(x - sol.root))]
    release(ref)
    return name, dict(M=M, k_th=k_th, k=k_p, om_th=om_th, om=om_p, runs=len(seen))

def any_job(spec):
    return job_plasma(spec) if spec[0].startswith("plasma") else job(spec)

def write_psd():
    """each channel's occupation on Q_GRID, its integral and mean, the mixture written for CLASS, and the
    relic's Fermi-Dirac occupation on the same grid"""
    F = {k: np.array([plasma_occupation(q)[k] if q > 0 else 0.0 for q in Q_GRID]) for k in WCH}
    norm = {k: float(np.trapezoid(Q_GRID**2*F[k], Q_GRID)) for k in WCH}
    mean = {k: float(np.trapezoid(Q_GRID**3*F[k], Q_GRID))/norm[k] for k in WCH}
    mix = sum(WCH[k]*F[k] for k in WCH)
    n_mix = float(np.trapezoid(Q_GRID**2*mix, Q_GRID))
    m_mix = float(np.trapezoid(Q_GRID**3*mix, Q_GRID))/n_mix
    r_mix = math.sqrt(float(np.trapezoid(Q_GRID**4*mix, Q_GRID))/n_mix)
    os.makedirs(os.path.dirname(PSD_PATH), exist_ok=True)
    np.savetxt(PSD_PATH, np.c_[Q_GRID, mix])
    fd = 1/(np.exp(Q_GRID) + 1)
    np.savetxt(FD_PATH, np.c_[Q_GRID, fd])
    n_fd = float(np.trapezoid(Q_GRID**2*fd, Q_GRID))
    mb = {k: v for k, v in zip(WCH, (None,)*3)}
    qs = np.linspace(0.02, 36.0, 1800)
    for k in WCH:
        g = np.array([plasma_occupation(q, stats=False)[k] for q in qs])
        mb[k] = float(np.trapezoid(qs**3*g, qs)/np.trapezoid(qs**2*g, qs))
    return norm, mean, n_mix, m_mix, r_mix, n_fd, mb

if __name__ == "__main__":
    pnorm, pmean, n_mix, m_mix, r_mix, n_fd, mb = write_psd()
    PSPECS = [
        ("plasma 5.3",       5.3, HALF,       90, 17, 24.2, n_mix),
        ("plasma 3.5",       3.5, HALF,       90, 17, 13.9, n_mix),
        ("plasma power 5.3", 5.3, HALF_POWER, 90, 17, 23.9, n_mix),
        ("plasma fine 5.3",  5.3, HALF,      160, 25, 24.2, n_mix),
        ("plasma fd 5.3",    5.3, HALF,       90, 17, None, n_fd),
    ]
    with ProcessPoolExecutor(max_workers=len(SPECS) + len(PSPECS)) as pool:
        R = dict(pool.map(any_job, SPECS + PSPECS))
    a, b, c = R["main 5.3"], R["main 3.5"], R["power 5.3"]
    print("=== the filled sea against a thermal relic in CLASS: full momentum distributions, no fluid approximation ===")
    print("   dark-matter density Omega h^2 = %.5f; h = %.3f, omega_b = %.5f; transfer function against cold dark matter at z = 0"
          % (OMEGA_DM, H_LITTLE, OMEGA_B))
    print("   5.3 keV relic: transfer function at one half at k = %.1f /Mpc; the sea's is there too when M = %.2f keV" % (a["k_th"], a["M"]))
    print("   3.5 keV relic: transfer function at one half at k = %.1f /Mpc; the sea's is there too when M = %.2f keV" % (b["k_th"], b["M"]))
    print("   5.3 keV relic, half power (T^2 = 1/2) at k = %.1f /Mpc: the sea matches at M = %.2f keV" % (c["k_th"], c["M"]))
    print("   at the relic's quarter mode, k = %.1f /Mpc, the matched sea's transfer function is %.2f of the relic's" % (a["k_quarter"], a["shape"]))
    print("   v7_floor.py's kernel, without the particles' gravity, gave 2.81, 1.86 and 2.69 keV: CLASS over the kernel %.3f, %.3f, %.3f"
          % (a["M"]/2.81, b["M"]/1.86, c["M"]/2.69))
    print("=== checks ===")
    oms = [r[key] for n, r in R.items() if not n.startswith("plasma") for key in ("om_th", "om_sea")]
    print("   CLASS's own Omega h^2 for the %d species run: %.5f to %.5f" % (len(oms), min(oms), max(oms)))
    check(all(abs(o/OMEGA_DM - 1) < 1.5e-3 for o in oms), "CLASS's density for every relic and every sea is the target to 0.15 per cent")
    print("   the relic through the sea's pipeline (K = 0, one state per spin, trapezoidal momenta) returns %.3f keV" % R["relic"]["M"])
    check(abs(R["relic"]["M"]/5.3 - 1) < 3e-3, "a thermal relic put through the sea's pipeline returns its own mass, 5.3 keV")
    print("   with K = 20, 40, 80: %.3f, %.3f, %.3f keV; with half as many bins again %.3f; with l_max 35 for 17, %.3f"
          % (R["K 20"]["M"], a["M"], R["K 80"]["M"], R["bins"]["M"], R["l_max"]["M"]))
    check(abs(R["K 20"]["M"]/a["M"] - 1) < 0.02 and abs(R["K 80"]["M"]/a["M"] - 1) < 0.01, "the mass moves by under 2 per cent from K = 20 and under 1 per cent to K = 80")
    check(abs(R["bins"]["M"]/a["M"] - 1) < 5e-3 and abs(R["l_max"]["M"]/a["M"] - 1) < 5e-3, "it moves by under 0.5 per cent with more momentum bins or more multipoles")
    ratio = R["half sea"]["M"]/a["M"]
    print("   plant: a sea with half the occupation matches at %.3f keV, %.3f times the filled sea's; 2^(1/4) = %.3f" % (R["half sea"]["M"], ratio, 2**0.25))
    check(abs(ratio/2**0.25 - 1) < 0.03 and ratio > 1.1, "plant: halving the occupation moves the mass by 2^(1/4), so the match feels the distribution's height")
    check(abs(a["M"]/2.81 - 1) < 0.05 and abs(b["M"]/1.86 - 1) < 0.05 and abs(c["M"]/2.69 - 1) < 0.05, "CLASS and the kernel agree to 5 per cent")
    fa, fb = a["M"]/5.3, b["M"]/3.5
    print("   the floor over the relic limit: %.2f/5.3 = %.3f and %.2f/3.5 = %.3f" % (a["M"], fa, b["M"], fb))
    check(abs(fa - fb) < 0.01 and 0.50 < fa < 0.56, "the floor is the same fraction of either relic limit, about 0.53")

    pa, pb, pc, pf, pd = (R[k] for k in ("plasma 5.3", "plasma 3.5", "plasma power 5.3", "plasma fine 5.3", "plasma fd 5.3"))
    print("=== the plasma's N1 in CLASS, where the plasma makes nearly all the dark matter ===")
    print("   each channel's occupation integrates to one within %.1e; mean q %.3f, %.3f, %.3f for scalar, fermion and gauge-boson pairs; mixed by their shares of alpha: mean %.3f, rms %.3f"
          % (max(abs(v - 1) for v in pnorm.values()), pmean["scalar"], pmean["fermion"], pmean["gauge"], m_mix, r_mix))
    check(all(abs(v - 1) < 1e-4 for v in pnorm.values()), "each channel's occupation integrates to one")
    check(abs(pmean["scalar"] - 3.83) < 0.01 and abs(pmean["fermion"] - 4.11) < 0.01 and abs(pmean["gauge"] - 3.83) < 0.01
          and abs(m_mix - 3.94) < 0.01 and abs(r_mix - 4.42) < 0.01,
          "the means are those of v7_plasma_spectrum.py and v7_floor.py: 3.83, 4.11, 3.83; mixed 3.94, rms 4.42")
    print("   plant: with Maxwell-Boltzmann pairs the means would be %.3f, %.3f and %.3f" % (mb["scalar"], mb["fermion"], mb["gauge"]))
    check(all(abs(mb[k]/pmean[k] - 1) > 0.01 for k in WCH), "plant: Maxwell-Boltzmann pairs move every channel's mean by over 1 per cent, so the means feel the statistics")
    print("   5.3 keV relic: transfer function at one half at k = %.1f /Mpc; the plasma's N1 are there too when M = %.2f keV" % (pa["k_th"], pa["M"]))
    print("   3.5 keV relic: transfer function at one half at k = %.1f /Mpc; the plasma's N1 are there too when M = %.2f keV" % (pb["k_th"], pb["M"]))
    print("   5.3 keV relic, half power (T^2 = 1/2) at k = %.1f /Mpc: the plasma's N1 match at M = %.2f keV" % (pc["k_th"], pc["M"]))
    print("   v7_floor.py's kernel, without the particles' gravity, gave 24.2 and 13.9 keV: CLASS over the kernel %.3f and %.3f"
          % (pa["M"]/24.2, pb["M"]/13.9))
    pom = [r[k] for r in (pa, pb, pc, pf, pd) for k in ("om_th", "om")]
    print("   CLASS's own Omega h^2 for the plasma's runs: %.5f to %.5f" % (min(pom), max(pom)))
    check(all(abs(o/OMEGA_DM - 1) < 1.5e-3 for o in pom), "CLASS's density for every plasma run is the target to 0.15 per cent")
    print("   the relic's own Fermi-Dirac occupation through the plasma's file pipeline: k = %.3f /Mpc against %.3f, ratio %.5f"
          % (pd["k"], pd["k_th"], pd["k"]/pd["k_th"]))
    check(abs(pd["k"]/pd["k_th"] - 1) < 3e-3, "plant: the file pipeline returns the relic's own half-mode to 0.3 per cent")
    print("   with 160 momentum bins and l_max 25 in place of 90 and 17: %.3f keV against %.3f" % (pf["M"], pa["M"]))
    check(abs(pf["M"]/pa["M"] - 1) < 2e-3, "the plasma's match moves by under 0.2 per cent with more momentum bins and multipoles")
    check(abs(pa["M"]/24.2 - 1) < 0.02 and abs(pb["M"]/13.9 - 1) < 0.02, "CLASS and the kernel agree to 2 per cent for the plasma's N1")
    print("\nFAILED CHECKS: %d" % fails); sys.exit(1 if fails else 0)
