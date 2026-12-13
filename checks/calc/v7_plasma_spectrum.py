#!/usr/bin/env python3
"""Separate Ways v7, section 5: the momenta of the N1 the plasma makes, against the modes the crossing fills.

A pair of plasma particles with thermal momenta annihilates through an s-channel graviton, at a rate
weighted by s^2/(E_1 E_2), into an N1 pair whose direction in the centre-of-mass frame follows the
spin-2 distribution of the channel (fermion, scalar or gauge-boson pair in). The N1's momentum in the
plasma frame is p; u = p/T. In the paper's comoving variable x = kappa u with kappa = 1/sqrt(C_H M/M_P),
the same at every temperature, so the plasma's N1 have one spectrum in x whenever they are made.
Normalising to the crossing's abundance at the ceiling (T_max = T_star), the plasma's occupation per
mode and helicity is f(x) = A phi(x/kappa), A = sqrt(pi) I_*/kappa^3, with int u^2 phi du = 1.
Kinematics force s = 2 P.p for a massless pair, so a soft N1 needs a nearly collinear incoming pair,
whose rate goes as s^2: phi falls towards small u. The Monte Carlo measures that fall.
"""
import math, sys
import numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from v6_bath import MP, CH
fails = 0
def check(ok, what):
    global fails
    print("   %-84s %s" % (what, "yes" if ok else "NO  <-- FAILED")); fails += (not ok)
M_STAR, I_STAR = 4.916e8, 0.0127596673634
kappa = 1/math.sqrt(CH*M_STAR/MP); A = math.sqrt(math.pi)*I_STAR/kappa**3
print("kappa = %.4e; A = %.3e" % (kappa, A))
shapes = {"fermion pair in": (lambda c: (1 + c)**2*(2*c - 1)**2 + (1 - c)**2*(2*c + 1)**2, +1),
          "scalar pair in":  (lambda c: c**2*(1 - c**2), -1),
          "gauge-boson pair in": (lambda c: (1 - c**2)*(1 + c**2), -1)}
edges = np.logspace(-3, 2, 51); mid = np.sqrt(edges[1:]*edges[:-1]); du = np.diff(edges)
def spectrum(g, sgn, nev=40_000_000, chunk=4_000_000, seed=5, flat=False):
    hist = np.zeros(len(edges) - 1); tot = 0.0; s1 = 0.0; r = np.random.default_rng(seed)
    for _ in range(nev//chunk):
        E1 = r.gamma(3.0, 1.0, chunk); E2 = r.gamma(3.0, 1.0, chunk)
        wt = 1/((1 + sgn*np.exp(-E1))*(1 + sgn*np.exp(-E2)))
        c12 = r.uniform(-1, 1, chunk); s12 = np.sqrt(1 - c12**2)
        p1 = np.zeros((chunk, 3)); p1[:, 2] = E1
        p2 = np.stack([E2*s12, np.zeros(chunk), E2*c12], axis=1)
        s = 2*E1*E2*(1 - c12); wt = wt*(np.ones(chunk) if flat else s**2/(E1*E2))
        beta = (p1 + p2)/(E1 + E2)[:, None]; b2 = np.sum(beta**2, axis=1); gam = 1/np.sqrt(np.clip(1 - b2, 1e-300, None))
        bp = np.sum(beta*p1, axis=1)
        p1s = p1 + ((gam - 1)*bp/np.clip(b2, 1e-300, None) - gam*E1)[:, None]*beta
        ax = p1s/np.linalg.norm(p1s, axis=1)[:, None]
        cth = r.uniform(-1, 1, chunk); ph = r.uniform(0, 2*math.pi, chunk); wt = wt*g(cth)
        tmp = np.where(np.abs(ax[:, [0]]) < 0.9, np.array([[1.0, 0, 0]]), np.array([[0, 1.0, 0]]))
        e1 = np.cross(ax, tmp); e1 /= np.linalg.norm(e1, axis=1)[:, None]; e2 = np.cross(ax, e1)
        n3 = cth[:, None]*ax + np.sqrt(1 - cth**2)[:, None]*(np.cos(ph)[:, None]*e1 + np.sin(ph)[:, None]*e2)
        E3 = gam*np.sqrt(s)/2*(1 + np.sum(beta*n3, axis=1))
        hist += np.histogram(E3, bins=edges, weights=wt)[0]; tot += wt.sum(); s1 += (wt*E3).sum()
    return hist/tot, s1/tot
res = {}
for name, (g, sgn) in shapes.items():
    h, mean = spectrum(g, sgn); phi = h/(du*mid**2)
    lo = (mid > 0.02) & (mid < 0.3) & (h > 0); slope = np.polyfit(np.log(mid[lo]), np.log(phi[lo]), 1)[0]
    res[name] = (h, mean, phi, slope)
    print("   %-20s mean p/T = %.2f (x = %.2e); share below p/T = 0.1: %.1e; phi ~ u^%.2f for 0.02 < u < 0.3" % (name, mean, kappa*mean, h[edges[1:] <= 0.1001].sum(), slope))
    check(slope > 0.5, "   %s: phi falls towards small momenta" % name)
h, mean, phi, slope = res["fermion pair in"]
i0 = int(np.argmin(np.abs(mid - 0.03))); cap = A*max(phi[mid <= mid[i0]].max(), phi[i0])
nstar = lambda x: 0.5*math.exp(-math.pi*x*x)/(1 + math.sqrt(1 - math.exp(-math.pi*x*x)))
print("   largest phi measured at or below u = %.3f: %.2e, so the plasma's occupation of any mode with x < %.0f is below %.1e" % (mid[i0], cap/A, kappa*mid[i0], cap))
for x in (0.5, 1.0, 2.0, 3.0):
    print("     x = %.1f: the crossing's n_* = %.2e; the plasma's, continued as u^%.2f, %.0e" % (x, nstar(x), slope, A*phi[i0]*(x/kappa/mid[i0])**slope))
check(cap < 1e-17, "wherever the crossing's occupation exceeds 1e-13 (x < 3) the plasma's is below 1e-17")
# plant: with a rate that does not vanish at small s the soft tail is far larger, and the measurement sees it
hf, mf = spectrum(shapes["fermion pair in"][0], +1, nev=8_000_000, flat=True)
check(hf[edges[1:] <= 0.1001].sum() > 30*h[edges[1:] <= 0.1001].sum(), "plant: without the s^2 weight the share below p/T = 0.1 is %.1e, far larger" % hf[edges[1:] <= 0.1001].sum())

# Soft modes, sampled where they come from. An N1 of momentum p needs s <= 2p(P0 + |P|) and, in the pair's
# centre of mass, b = 1 + cos(angle to the boost) <= 2p/|P|, since p = [s/(P0 + |P|) + |P| b]/2 exactly.
# So the run below draws w = 1 - cos(theta_12) and b half uniformly and half log-uniformly down to 1e-14
# and 1e-16 and divides each weight by the density it was drawn from. Everything is computed from the
# scalars E1, E2, w, b and the azimuth: cos(chi) = (E1 - E2)/|P| is the angle of the collision axis to
# the boost in the centre of mass, and c = cos(theta_b) cos(chi) + sin(theta_b) sin(chi) cos(phi) is the
# angle the spin-2 law needs. With sum|M|^2 ~ s^2 the rate into modes below p goes as p^4 and the
# occupation per mode, phi, as p; a rate flat in s gives phi ~ 1/p, which the plant below checks.
edges_f = np.logspace(-8, 2, 101); mid_f = np.sqrt(edges_f[1:]*edges_f[:-1]); du_f = np.diff(edges_f)
def spectrum_is(g, sgn, nev=24_000_000, chunk=3_000_000, seed=11, flat=False, w0=1e-14, b0=1e-16):
    hist = np.zeros(len(edges_f) - 1); tot = 0.0; s1 = 0.0; r = np.random.default_rng(seed)
    Lw = math.log((2 + w0)/w0); Lb = math.log((2 + b0)/b0)
    for _ in range(nev//chunk):
        E1 = r.gamma(3.0, 1.0, chunk); E2 = r.gamma(3.0, 1.0, chunk)
        wt = 1/((1 + sgn*np.exp(-E1))*(1 + sgn*np.exp(-E2)))
        w = np.where(r.random(chunk) < 0.5, 2*r.random(chunk), w0*((2 + w0)/w0)**r.random(chunk) - w0)
        wt = wt*0.5/(0.25 + 0.5/((w + w0)*Lw))
        s = 2*E1*E2*w
        wt = wt*(np.ones(chunk) if flat else s**2/(E1*E2))
        P0 = E1 + E2; P = np.sqrt(np.clip(P0**2 - s, 0, None))
        cchi = np.clip(np.where(P > 0, (E1 - E2)/np.where(P > 0, P, 1), 0.0), -1, 1); schi = np.sqrt(1 - cchi**2)
        b = np.where(r.random(chunk) < 0.5, 2*r.random(chunk), b0*((2 + b0)/b0)**r.random(chunk) - b0)
        wt = wt*0.5/(0.25 + 0.5/((b + b0)*Lb))
        ph = r.uniform(0, 2*math.pi, chunk)
        c = (b - 1)*cchi + np.sqrt(np.clip(b*(2 - b), 0, None))*schi*np.cos(ph)
        wt = wt*g(c)
        E3 = 0.5*(s/(P0 + P) + P*b)
        hist += np.histogram(E3, bins=edges_f, weights=wt)[0]; tot += wt.sum(); s1 += (wt*E3).sum()
    return hist/tot, s1/tot
def loglog(u, mid, phi):
    k = phi > 0
    return float(np.exp(np.interp(np.log(u), np.log(mid[k]), np.log(phi[k]))))
print("\n=== soft modes, sampled where they come from ===")
WCH = {"fermion pair in": 49/307200, "scalar pair in": 1/162000, "gauge-boson pair in": 1/4500}   # each channel's share of alpha (Appendix B)
tw = sum(WCH.values()); WCH = {k: v/tw for k, v in WCH.items()}
soft = {}; phi_tot = np.zeros(len(mid_f)); h_share_is = {}
for name, (g, sgn) in shapes.items():
    h_is, mean_is = spectrum_is(g, sgn); phi_is = h_is/(du_f*mid_f**2)
    h, mean, phi, slope = res[name]
    lo = (mid_f > 1e-7) & (mid_f < 1e-4) & (phi_is > 0)
    law = np.polyfit(np.log(mid_f[lo]), np.log(phi_is[lo]), 1)[0]
    C = float(np.median(phi_is[lo]/mid_f[lo]))
    share_is = h_is[edges_f[1:] <= 0.1001].sum(); h_share_is[name] = share_is
    dev = max(abs(loglog(u, mid_f, phi_is)/loglog(u, mid, phi) - 1) for u in (0.03, 0.1, 0.3, 1.0, 3.0))
    soft[name] = (law, C); phi_tot += WCH[name]*phi_is
    print("   %-20s share of alpha %.3f; mean p/T %.2f (plain run %.2f); share below p/T = 0.1: %.2e (plain %.1e)" % (name, WCH[name], mean_is, mean, share_is, h[edges[1:] <= 0.1001].sum()))
    print("   %-20s phi against the plain run at p/T = 0.03 to 3: largest difference %.1f per cent" % ("", 100*dev))
    print("   %-20s for 1e-7 < p/T < 1e-4: phi ~ u^%.3f, phi/u = %.3e" % ("", law, C))
    check(abs(mean_is/mean - 1) < 0.01 and dev < 0.08, "   %s: the two samplings agree where both have events" % name)
    check(abs(law - 1) < 0.03, "   %s: in soft modes the occupation goes as p" % name)
k = (mid_f > 1e-7) & (mid_f < 1e-4)
law_t = np.polyfit(np.log(mid_f[k]), np.log(phi_tot[k]), 1)[0]; C_t = float(np.median(phi_tot[k]/mid_f[k]))
print("   all three channels, weighted by their shares of alpha: phi ~ u^%.3f, phi = %.3e u for p/T < 1e-4" % (law_t, C_t))
for x in (0.5, 1.0, 2.0, 3.0):
    u = x/kappa
    print("     x = %.1f (p/T = %.1e): the crossing's n_* = %.2e; the plasma's at T_max = T_star, computed, %.1e (the law gives %.1e)" % (x, u, nstar(x), A*loglog(u, mid_f, phi_tot), A*C_t*u))
k3 = mid_f <= 0.0282
print("   all three channels: largest occupation at or below p/T = 0.028 (x < %.0f): %.1e" % (kappa*0.0282, A*phi_tot[k3].max()))
check(all(A*loglog(x/kappa, mid_f, phi_tot) < 1e-19 for x in (0.5, 1.0, 2.0, 3.0)), "where the crossing's occupation exceeds 1e-13 (x < 3) the plasma's, computed, is below 1e-19")
# plant: a rate flat in s has phi ~ 1/p in soft modes; the same sampling must find it
h_fl, _ = spectrum_is(shapes["fermion pair in"][0], +1, nev=6_000_000, flat=True, seed=3); phi_fl = h_fl/(du_f*mid_f**2)
kf = (mid_f > 1e-7) & (mid_f < 1e-4) & (phi_fl > 0)
law_fl = np.polyfit(np.log(mid_f[kf]), np.log(phi_fl[kf]), 1)[0]
print("   plant: with a rate flat in s, phi ~ u^%.3f in soft modes" % law_fl)
check(abs(law_fl + 1) < 0.05, "plant: a rate flat in s gives phi ~ 1/p, so the sampling sees the power of s")

print("\n=== the soft tail by quadrature ===")
# The same rates integrated without sampling. With P0 = E1 + E2, s = 2 E1 E2 (1 - cos theta_12), P = (P0^2 - s)^(1/2)
# and c_chi = (E1 - E2)/P, the measure dE1 dE2 dw E1^2 E2^2 f1 f2 s^2/(E1 E2), w = 1 - cos theta_12, becomes
# (P s^2/4) f1 f2 dP0 ds dc_chi. An N1 at angle theta_b to the boost, in the pair's frame, has p = (P0 + P cos theta_b)/2,
# so p < u means 1 + cos theta_b < e_u = (2u - (P0 - P))/P. The share below u integrates the spin-2 law, averaged over
# the azimuth, up to e_u; the spectrum is its derivative, (s^2/4) f1 f2 times the averaged law at e_u. The law is written
# with q = 1 - c^2, the squared sine of the angle to the collision axis, so that nothing cancels where pairs are collinear.
_y3x, _y3w = np.polynomial.legendre.leggauss(3); _y3x, _y3w = 0.5*(_y3x + 1), 0.5*_y3w
def _nodes(ed):
    ed = np.asarray(ed, float); a, b = ed[:-1], ed[1:]
    return (a[:, None] + (b - a)[:, None]*_gx).ravel(), ((b - a)[:, None]*_gw).ravel()
def _set_order(n):
    """n Gauss-Legendre points a panel; the panels in 1 + c_chi and in s are graded towards the ends"""
    global _gx, _gw, _tau, _wtau, _sfr, _wsfr
    _gx, _gw = np.polynomial.legendre.leggauss(n); _gx, _gw = 0.5*(_gx + 1), 0.5*_gw
    _tau, _wtau = _nodes(np.concatenate([[0.0], np.logspace(-18, 0, 37)]))   # 1 + c_chi, on [-1, 0]; the law is even in c_chi
    _sfr, _wsfr = _nodes(np.concatenate([[0.0], np.logspace(-8, -1, 8), [0.3, 0.6], 1 - np.logspace(-1, -12, 12), [1.0]]))   # s over its upper limit
_set_order(8)
_P0_fixed = np.concatenate([np.logspace(-7, math.log10(4.0), 61), np.arange(8.0, 84.0, 4.0)])
GBAR_SPHERE = {"fermion pair in": 8/5, "scalar pair in": 2/15, "gauge-boson pair in": 4/5}
def _gbar(e, C, S, ch):
    """the spin-2 law averaged over the azimuth at 1 + cos theta_b = e, for c_chi^2 = C, 1 - c_chi^2 = S"""
    r2 = e*(2 - e); a2 = (1 - e)**2*S; b2 = r2*C
    q1 = a2 + r2*(1 + C)/2
    q2 = a2*a2 + 3*a2*b2 + 0.375*b2*b2 + r2*a2 + r2*b2/4 + 0.375*r2*r2
    if ch == "fermion pair in": return 4 - 10*q1 + 8*q2
    return q1 - q2 if ch == "scalar pair in" else 2*q1 - q2
def _rate_below(ch, u, dens=False, stats=None):
    """the rate into N1 below p/T = u (dens: its derivative in u), in the measure above"""
    sgn = shapes[ch][1] if stats is None else stats
    F = (lambda E: 1/np.expm1(E)) if sgn == -1 else (lambda E: 1/(np.expm1(E) + 2))
    lo = u if dens else 0.0
    ed = np.unique(np.concatenate([[lo], _P0_fixed[_P0_fixed > lo], [x for x in (u, 2*u) if lo < x < 80.0]]))
    tot = 0.0
    for P0, wP in zip(*_nodes(ed)):
        s_hi = 4*u*(P0 - u) if (dens or P0 >= 2*u) else P0*P0
        if s_hi <= 0: continue
        sv = s_hi*_sfr[:, None]; ws = s_hi*_wsfr[:, None]
        P = np.sqrt(P0*P0 - sv); dl = sv/(P0 + P)                               # P0 - P without cancelling
        t = _tau[None, :]; C = (1 - t)**2; S = t*(2 - t)
        E1 = (dl + P*t)/2; E2 = P0 - E1
        e_u = np.minimum((2*u - dl)/P, 2.0)
        if dens:
            val = sv*sv/4*F(E1)*F(E2)*_gbar(e_u, C, S, ch)
        else:
            G = sum(wk*_gbar(e_u*xk, C, S, ch) for xk, wk in zip(_y3x, _y3w))*e_u/2
            val = P*sv*sv/4*F(E1)*F(E2)*G
        tot += wP*2*float(np.sum(ws*_wtau[None, :]*val))
    return tot
I3 = {+1: 7*math.pi**4/120, -1: math.pi**4/15}
ex = {}
for name in shapes:
    sgn = shapes[name][1]
    Ntot = _rate_below(name, 1e3); Ncl = GBAR_SPHERE[name]*32/3*I3[sgn]**2
    sh = _rate_below(name, 0.1)/Ntot; sh5 = _rate_below(name, 0.05)/Ntot
    dsh = sum(w_*_rate_below(name, u_, dens=True) for u_, w_ in zip(*_nodes([0.05, 0.1])))/Ntot
    phi_ex = lambda u_, n=name, N=Ntot: _rate_below(n, u_, dens=True)/(N*u_*u_)
    ex[name] = (sh, phi_ex, Ntot)
    print("   %-20s quadrature of the whole rate over its closed form %.10f; share below p/T = 0.1: %.4e (sampled %.2e)" % (name, Ntot/Ncl, sh, h_share_is[name]))
    check(abs(Ntot/Ncl - 1) < 1e-7 and abs((sh - sh5)/dsh - 1) < 1e-7,
          "   %s: the quadrature gives the whole rate, and its spectrum integrates to its shares" % name)
    check(abs(sh/h_share_is[name] - 1) < 0.05, "   %s: the sampled share below p/T = 0.1 agrees to 5 per cent" % name)
check(abs(GBAR_SPHERE["fermion pair in"]*32/3*I3[-1]**2/_rate_below("fermion pair in", 1e3) - 1) > 0.1,
      "plant: fermion pairs with Bose-Einstein statistics in the closed form miss the quadrature")
_set_order(12)
_sh12 = _rate_below("scalar pair in", 0.1)/_rate_below("scalar pair in", 1e3); _ph12 = _rate_below("scalar pair in", 3/kappa, dens=True)
_set_order(8)
print("   with 12 points a panel in place of 8 the scalar share below p/T = 0.1 moves by %.1e and its occupation at x = 3 by %.1e"
      % (_sh12/ex["scalar pair in"][0] - 1, _ph12/_rate_below("scalar pair in", 3/kappa, dens=True) - 1))
check(abs(_sh12/ex["scalar pair in"][0] - 1) < 1e-6 and abs(_ph12/_rate_below("scalar pair in", 3/kappa, dens=True) - 1) < 1e-6,
      "the quadrature has converged to 1e-6")
phi_ex_tot = lambda u_: sum(WCH[k]*ex[k][1](u_) for k in shapes)
C_ex = phi_ex_tot(1e-7)/1e-7
print("   all three channels, weighted by their shares of alpha: phi = %.4e u as p -> 0 (sampled %.3e); share below p/T = 0.1 at most %.3e"
      % (C_ex, C_t, max(ex[k][0] for k in shapes)))
for x in (0.5, 1.0, 2.0, 3.0):
    u = x/kappa
    print("     x = %.1f (p/T = %.1e): the plasma's occupation at T_max = T_star by quadrature %.3e (sampled %.1e)" % (x, u, A*phi_ex_tot(u), A*loglog(u, mid_f, phi_tot)))
print("   by quadrature the largest occupation at or below p/T = 0.028 (x < %.0f), at its top: %.1e (%.3e)" % (kappa*0.0282, A*phi_ex_tot(0.0282), A*phi_ex_tot(0.0282)))
check(all(phi_ex_tot(0.0282*f_) < phi_ex_tot(0.0282) for f_ in (0.9, 0.5, 0.1, 1e-3)) and abs(phi_ex_tot(1e-6)/(C_ex*1e-6) - 1) < 1e-3
      and abs(C_ex/C_t - 1) < 0.1,
      "by quadrature the occupation rises as p in soft modes, as sampled, and is largest below p/T = 0.028 at its top")
check(all(A*phi_ex_tot(x/kappa) < 1e-19 for x in (0.5, 1.0, 2.0, 3.0)), "where the crossing's occupation exceeds 1e-13 (x < 3) the plasma's, by quadrature, is below 1e-19")
np.savez(__file__.rsplit("/", 1)[0] + "/logs/v7_plasma_spectrum_hist.npz", mid=mid_f, phi_tot=phi_tot, A=A, kappa=kappa,
         **{k.split()[0]: WCH[k] for k in WCH})
print("\nFAILED CHECKS: %d" % fails); sys.exit(1 if fails else 0)
