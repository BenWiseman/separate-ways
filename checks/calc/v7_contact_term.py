#!/usr/bin/env python3
"""The Einstein-Cartan contact term, helicity amplitude by helicity amplitude.

With minimally coupled fermions, eliminating torsion leaves L = -(3/16) A.A/M_P^2, A the axial current
of all fermions. The term that joins a Standard Model Dirac fermion f to N1 is the cross term,
-(3/8) A_f.A_N/M_P^2. This script checks, on explicit helicity spinors (those of v6_grav_rate.py):

 1. of the sixteen helicity amplitudes of f fbar -> N Nbar four are non-zero, with moduli
    (3/4) d^1_{1,1} = (3/8)(1 + c) and (3/4) d^1_{1,-1} = (3/8)(1 - c), in units of s/M_P^2;
 2. the graviton's four are (1/4) d^2_{1,1} and (1/4) d^2_{1,-1};
 3. the spin sums, (9/8)(t^2 + u^2) and (1/16)(4c^4 - 3c^2 + 1) s^2, and their angular integrals, 3 pi and pi/5;
 4. the interference vanishes after the angular integral for each helicity combination separately;
 5. the Majorana field directly: with v = C ubar^T and the current (1/2) Nbar gamma^mu gamma^5 N, the two
    contractions add, the amplitude equals the Dirac one, and with 1/2 for the identical pair and two N1
    per event the number rate of N1 equals the Dirac-pair event rate. A vector current gives zero;
 6. the thermal average: 15 x 49 pi^3/6912000 per Dirac fermion, 7.42e-2 for 22.5, 6.17 alpha.
"""
import math, sys
import numpy as np
from scipy.integrate import quad
from v6_grav_rate import (G, ETA, bar, dot, kin, u_spinor, v_spinor, T_fermion_annihilate, T_fermion_create, amp)

fails = 0
def check(ok, what):
    global fails
    print("   %-104s %s" % (what, "yes" if ok else "NO  <-- FAILED")); fails += (not ok)

G5 = 1j*G[0] @ G[1] @ G[2] @ G[3]
AX = [G[m] @ G5 for m in range(4)]
S = 1.0
HEL = [(a, b, c3, c4) for a in (1, -1) for b in (1, -1) for c3 in (1, -1) for c4 in (1, -1)]
d1 = {+1: lambda c: (1 + c)/2, -1: lambda c: (1 - c)/2}
d2 = {+1: lambda c: (1 + c)*(2*c - 1)/2, -1: lambda c: (1 - c)*(2*c + 1)/2}

def amps(c, gam=AX):
    """Contact and graviton amplitudes for each helicity combination, in units of s/M_P^2 (s = 1)."""
    p1, p2, p3, p4 = kin(S, c)
    out = {}
    for (a, b, c3, c4) in HEL:
        Ji = np.array([bar(v_spinor(p2, b)) @ gam[m] @ u_spinor(p1, a) for m in range(4)])
        Jf = np.array([bar(u_spinor(p3, c3)) @ gam[m] @ v_spinor(p4, c4) for m in range(4)])
        Mc = 0.375*dot(Ji, Jf)
        Mg = amp(T_fermion_annihilate(p1, a, p2, b), T_fermion_create(p3, c3, p4, c4), S)
        out[(a, b, c3, c4)] = (Mc, Mg)
    return out

print("=== 1, 2. helicity amplitudes, units of s/M_P^2 ===")
CS = (-0.9, -0.35, 0.2, 0.6, 0.95)
ok_zero = ok_c = ok_g = True; nonzero = set()      # read off below, not assumed
for c in CS:
    A = amps(c)
    for h, (Mc, Mg) in A.items():
        if abs(Mc) > 1e-12: nonzero.add(h)
# which labels are non-zero is read off, not assumed
print("   non-zero contact amplitudes (h_f, h_fbar, h_N, h_Nbar):", sorted(nonzero))
check(len(nonzero) == 4, "four of the sixteen contact amplitudes are non-zero")
check(all(h[0] == -h[1] and h[2] == -h[3] for h in nonzero), "they have opposite helicities in each pair (a chirality-conserving vertex)")
for c in CS:
    A = amps(c)
    row = []
    for h in sorted(nonzero):
        Mc, Mg = A[h]
        same = +1 if h[0] == h[2] else -1          # same or opposite helicity of f and N
        ok_c &= abs(abs(Mc) - 0.75*abs(d1[same](c))) < 1e-12
        ok_g &= abs(abs(Mg) - 0.25*abs(d2[same](c))) < 1e-12
        row.append("%.4f/%.4f" % (abs(Mc), abs(Mg)))
    print("   c = %+.2f: |contact|/|graviton| for the four: %s" % (c, "  ".join(row)))
    for h, (Mc, Mg) in A.items():
        if h not in nonzero: ok_zero &= abs(Mc) < 1e-12 and abs(Mg) < 1e-12
check(ok_c, "contact: |M| = (3/4) d^1_{1,+-1} = (3/8)(1 +- c), J = 1")
check(ok_g, "graviton: |M| = (1/4) d^2_{1,+-1}, J = 2")
check(ok_zero, "the other twelve vanish for both")

print("\n=== 3. spin sums and angular integrals ===")
xs, ws = np.polynomial.legendre.leggauss(24)
ang = lambda fn: 2*math.pi*sum(w*fn(x) for x, w in zip(xs, ws))
con = lambda c: sum(abs(m[0])**2 for m in amps(c).values())
gra = lambda c: sum(abs(m[1])**2 for m in amps(c).values())
t = lambda c: -(1 - c)/2
u = lambda c: -(1 + c)/2
check(all(abs(con(c) - 9/8*(t(c)**2 + u(c)**2)) < 1e-12 for c in CS), "contact spin sum = (9/8)(t^2 + u^2) = (9/16)(1 + c^2) s^2")
check(all(abs(gra(c) - (4*c**4 - 3*c*c + 1)/16) < 1e-12 for c in CS), "graviton spin sum = (1/16)(4c^4 - 3c^2 + 1) s^2")
Ac, Ag = ang(con), ang(gra)
print("   angular integrals: contact %.6f (3 pi = %.6f), graviton %.6f (pi/5 = %.6f), ratio %.4f" % (Ac, 3*math.pi, Ag, math.pi/5, Ac/Ag))
check(abs(Ac/(3*math.pi) - 1) < 1e-10 and abs(Ag/(math.pi/5) - 1) < 1e-10 and abs(Ac/Ag - 15) < 1e-8, "3 pi against pi/5: a factor fifteen")
check(abs(9/8*(8*math.pi/3) - 3*math.pi) < 1e-12, "by hand: (9/8) x 2 pi x int (1 + c^2)/2 dc = (9/8)(8 pi/3) = 3 pi")
# plant: a coefficient 3/16 in the amplitude (the diagonal term's, not the cross term's) would give a quarter
check(abs(ang(lambda c: con(c)/4)/Ag - 3.75) < 1e-8, "plant: with 3/16 in place of the cross term's 3/8 the ratio is 3.75, not 15")

print("\n=== 4. interference, helicity by helicity ===")
worst = 0; fixed = 0
for h in sorted(nonzero):
    I = ang(lambda c: (amps(c)[h][0]*amps(c)[h][1].conjugate()).real)
    worst = max(worst, abs(I)); fixed = max(fixed, abs((amps(0.5)[h][0]*amps(0.5)[h][1].conjugate()).real))
print("   largest angle-integrated interference of one helicity combination %.1e; at c = 0.5 it is %.4f" % (worst, fixed))
check(worst < 1e-12, "each helicity combination's interference integrates to zero (d^1 and d^2 are orthogonal)")
check(fixed > 1e-2, "plant: at fixed angle it is not zero")

print("\n=== 5. the Majorana field directly ===")
# charge conjugation in the chiral basis: C = i gamma^2 gamma^0, v = C ubar^T
C = 1j*G[2] @ G[0]
check(np.allclose(C.T, -C) and all(np.allclose(C @ G[m].T @ np.linalg.inv(C), -G[m]) for m in range(4)), "C^T = -C and C gamma^mu^T C^-1 = -gamma^mu")
check(all(np.allclose(C @ AX[m].T @ np.linalg.inv(C), AX[m]) for m in range(4)), "C (gamma^mu gamma^5)^T C^-1 = +gamma^mu gamma^5")
vM = lambda p, h: C @ bar(u_spinor(p, h))
def majorana(c, gam, coef=0.375):
    """Amplitudes with the Majorana current (1/2) Nbar Gamma N: both contractions, v = C ubar^T."""
    p1, p2, p3, p4 = kin(S, c)
    tot = 0; rel = []
    for a in (1, -1):
        for b in (1, -1):
            Ji = np.array([bar(v_spinor(p2, b)) @ AX[m] @ u_spinor(p1, a) for m in range(4)])
            for c3 in (1, -1):
                for c4 in (1, -1):
                    first = np.array([bar(u_spinor(p3, c3)) @ gam[m] @ vM(p4, c4) for m in range(4)])
                    second = np.array([bar(u_spinor(p4, c4)) @ gam[m] @ vM(p3, c3) for m in range(4)])
                    M = coef*dot(Ji, 0.5*(first - second))
                    tot += abs(M)**2
                    rel.append(np.abs(first + second).max() if gam is AX else np.abs(first - second).max())
    return tot, max(rel)
okM = True; okV = True
for c in CS:
    tot, rel = majorana(c, AX); okM &= abs(tot - con(c)) < 1e-12 and rel < 1e-12
    totV, relV = majorana(c, G); okV &= totV < 1e-24 and relV < 1e-12
check(okM, "axial: the two contractions add, and the Majorana spin sum equals the Dirac pair's")
check(okV, "plant: for a vector current the two contractions cancel (a Majorana field has no vector current)")
print("   so Majorana events = 1/2 (identical pair) x the Dirac-pair event rate, with two N1 each: the number rate of N1")
print("   equals the Dirac-pair event rate. Initial state: f and fbar are distinct, no factor; a Weyl fermion")
print("   supplies one of the Dirac pair's two non-zero helicity combinations, so 45 Weyl count as 22.5 Dirac.")
w = [sum(abs(amps(c)[h][0])**2 for h in nonzero if h[0] == a) for a in (1, -1) for c in (0.3,)]
check(abs(w[0] - w[1]) < 1e-12 and abs(w[0] + w[1] - con(0.3)) < 1e-12, "each incoming helicity combination carries half the Dirac spin sum")

print("\n=== 6. thermal average ===")
# R = (1024 pi^6)^-1 int f_a f_b E_a E_b dE_a dE_b dcos int sum|M|^2 dOmega, sum|M|^2 integrated = A s^2,
# s^2 = 4 E_a^2 E_b^2 (1 - cos)^2
JF = quad(lambda E: E**3/(math.exp(E) + 1), 0, 80)[0]
check(abs(JF/(7/8*math.pi**4/15) - 1) < 1e-9, "Fermi-Dirac third moment = (7/8) pi^4/15")
per = lambda A: A*4*(8/3)*JF**2/(1024*math.pi**6)
# the closed form of the collision term: R = S_i S_f A (pi^2/21600) (7/8)^(2 n_F) T^8/M_P^4
closed = lambda Si, A, nF: Si*A*math.pi**2/21600*(7/8)**(2*nF)
JB = math.pi**4/15
perB = lambda A: 0.5*A*4*(8/3)*JB**2/(1024*math.pi**6)
check(abs(closed(1, Ag, 1)/per(Ag) - 1) < 1e-9 and abs(closed(0.5, math.pi/15, 0)/perB(math.pi/15) - 1) < 1e-12
      and abs(closed(0.5, math.pi/15, 0)/(math.pi**3/648000) - 1) < 1e-12 and abs(closed(0.5, 4*math.pi/5, 0)/(math.pi**3/54000) - 1) < 1e-12
      and abs(closed(1, math.pi/10, 1)/(49*math.pi**3/13824000) - 1) < 1e-12,
      "R = S A pi^2/21600 (7/8)^(2 n_F): pi^3/648000, 49 pi^3/6912000, 49 pi^3/13824000 and pi^3/54000")
check(abs(closed(1, math.pi/15, 0)/(math.pi**3/648000) - 2) < 1e-12, "plant: without S_i = 1/2 the scalar's rate doubles")
check(abs(per(Ag)/(49*math.pi**3/6912000) - 1) < 1e-9, "graviton, per Dirac fermion: 49 pi^3/6912000")
check(abs(per(Ac)/(49*math.pi**3/460800) - 1) < 1e-9, "contact, per Dirac fermion: 15 x 49 pi^3/6912000 = 49 pi^3/460800")
ALPHA = math.pi**3*(1/162000 + 49/307200 + 1/4500)
a_ec = 22.5*per(Ac)
print("   alpha = %.4e; alpha_EC = 22.5 x %.4e = %.4e = %.3f alpha (closed form 49 pi^3/20480 = %.4e)"
      % (ALPHA, per(Ac), a_ec, a_ec/ALPHA, 49*math.pi**3/20480))
check(abs(a_ec/(49*math.pi**3/20480) - 1) < 1e-9, "alpha_EC = 49 pi^3/20480 = 7.42e-2")
check(abs(a_ec/ALPHA - 6.168) < 2e-3, "6.17 times alpha")
print("   the plasma's temperature for a given yield falls by (1 + %.3f)^(1/3) = %.3f, a factor %.3f"
      % (a_ec/ALPHA, (1 + a_ec/ALPHA)**(1/3), (1 + a_ec/ALPHA)**(-1/3)))
check(abs(per(Ac/4)*22.5/ALPHA - 6.168/4) < 1e-3, "plant: the quarter-size amplitude would give 1.54 alpha")
print("\nFAILED CHECKS: %d" % fails)
sys.exit(1 if fails else 0)
