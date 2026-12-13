#!/usr/bin/env python3
"""Separate Ways v7, section 5: the mass when the crossing and the plasma both make N1, and the
highest plasma temperature a given mass allows.

Crossing: Y_cross = K M^(3/2) I, with K fixed by M_*^(5/2) K I_* = rho/s (section 3.2).
Plasma:   Y_grav = alpha (T_max/M_P)^3 / C (v6_bath.py), independent of M for M << T.
The mass solves M (Y_cross + Y_grav) = rho/s. With y = M/M_* and tau = T_max/T_star this is
    y^(5/2) (I/I_*) + y tau^3 = 1,
whose left side rises with y, so the root is unique. Read backwards, a mass M < M_* fixes
tau^3 = (1 - y^(5/2) I/I_*)/y, which falls as I rises above I_* and as alpha rises, so the half-angle
state with graviton exchange alone gives the HIGHEST plasma temperature a mass allows.
"""
import math, sys
from scipy.optimize import brentq
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from v6_bath import Y_grav, MP, C, RHO_OVER_S
fails = 0
def check(ok, what):
    global fails
    print("   %-78s %s" % (what, "yes" if ok else "NO  <-- FAILED")); fails += (not ok)

ALPHA, ALPHA_EC = 1.2027e-2, 1.2027e-2 + 7.42e-2
M_STAR, I_STAR = 4.916e8, 0.0127596673634
K = RHO_OVER_S/(M_STAR**2.5*I_STAR)
def T_star(alpha=ALPHA): return MP*((RHO_OVER_S/M_STAR)*C/alpha)**(1/3)
def mass(Tmax, alpha=ALPHA, I=I_STAR):
    return brentq(lambda M: M*(K*M**1.5*I + Y_grav(Tmax, alpha)) - RHO_OVER_S, 1e-9, 1e10, xtol=1e-18, rtol=1e-13)
def T_cap(M, alpha=ALPHA, I=I_STAR):
    y = M/M_STAR; t3 = (1 - y**2.5*I/I_STAR)/y
    return T_star(alpha)*t3**(1/3) if t3 > 0 else 0.0

if __name__ == "__main__":
    Ts = T_star()
    print("T_star = %.3e GeV (the plasma alone makes the whole abundance at M_*)" % Ts)
    print("\n=== the mass with both sources, half-angle state ===")
    print("   T_max/T_star   T_max (GeV)   M (PeV)   plasma's share")
    for tau in (0.25, 0.5, 0.75, 1.0, 1.5, 2.0):
        M = mass(tau*Ts)
        print("   %-14.2f %-13.2e %-9.1f %.3f" % (tau, tau*Ts, M/1e6, M*Y_grav(tau*Ts, ALPHA)/RHO_OVER_S))
    M1 = mass(Ts); y1 = M1/M_STAR
    print("   at T_max = T_star: y = %.4f, M = %.1f PeV, the plasma makes %.1f per cent" % (y1, M1/1e6, 100*y1))
    check(abs(y1**2.5 + y1 - 1) < 1e-10, "y^(5/2) + y = 1 at T_max = T_star")
    yh = 0.5**0.4; tauh = (0.5/yh)**(1/3)
    print("   the two sources are equal at T_max = %.3f T_star = %.2e GeV, where M = %.1f PeV" % (tauh, tauh*Ts, yh*M_STAR/1e6))
    check(abs(mass(tauh*Ts)/M_STAR - yh) < 1e-9, "equal shares: y = 2^(-2/5), tau^3 = 2^(-3/5)")
    M16 = mass(1e16)
    print("   T_max = 1e16 GeV: M = %.0f GeV" % M16)
    check(abs(M16 - 252) < 1, "the plasma-dominated example of section 5 (252 GeV) is the same equation's large-tau limit")
    check(abs(RHO_OVER_S/Y_grav(Ts, ALPHA) - M_STAR) < 1 and M1 < 0.7*M_STAR,
          "plant: the plasma-only equation at T_star returns M_*, the full equation does not")

    print("\n=== a mass, or a line at E = M/2, caps the plasma's highest temperature ===")
    print("   E (PeV)   M (PeV)   cap on T_max (GeV)   in T_star   with the Einstein-Cartan term")
    for E in (240.0, 220.0, 200.0, 150.0, 100.0):
        M = 2e6*E
        print("   %-9.0f %-9.0f %-20.2e %-11.2f %.2e" % (E, M/1e6, T_cap(M), T_cap(M)/Ts, T_cap(M, ALPHA_EC)))
    check(abs(mass(T_cap(4.4e8))/4.4e8 - 1) < 1e-9, "round trip: the cap for 440 PeV, put back in, returns 440 PeV")
    check(T_cap(4.4e8, I=1.2*I_STAR) < T_cap(4.4e8), "a state that makes more than the half-angle state lowers the cap")
    check(T_cap(4.4e8, ALPHA_EC) < T_cap(4.4e8), "a channel added to graviton exchange lowers the cap")
    check(T_cap(4.4e8, I=1.9*I_STAR) == 0.0, "a state with I above (M_*/M)^(5/2) I_* leaves no room for the plasma at all")
    print("   the cap goes as alpha^(-1/3): a rate 4.27 times too high would put it %.2f times too low" % 4.27**(1/3))
    print("   cap for a line at 220 PeV: %.1fe13 GeV; with the 4.27-times rate: %.1fe13 GeV" % (T_cap(4.4e8)/1e13, T_cap(4.4e8, 4.27*ALPHA)/1e13))
    # how fast the cap moves with the line's energy: d ln(cap)/d ln E = [-(5/2) y^(5/2)/(1 - y^(5/2)) - 1]/3,
    # from tau^3 = (1 - y^(5/2))/y with y = 2E/M_*, against a finite difference of T_cap itself
    def dlog_closed(M):
        y52 = (M/M_STAR)**2.5
        return (-2.5*y52/(1 - y52) - 1)/3
    def dlog_fd(M, h=1e-5):
        return (math.log(T_cap(M*(1 + h))) - math.log(T_cap(M*(1 - h))))/(math.log(1 + h) - math.log(1 - h))
    for E in (240.0, 220.0, 200.0, 100.0):
        M = 2e6*E
        print("   line at %.0f PeV: d ln(cap)/d ln E = %.3f (closed form %.3f)" % (E, dlog_fd(M), dlog_closed(M)))
    print("   so near 220 PeV a line known to 1 per cent gives the cap to %.1f per cent" % abs(dlog_fd(4.4e8)))
    check(abs(dlog_fd(4.4e8) - dlog_closed(4.4e8)) < 1e-6 and abs(dlog_fd(2e8) - dlog_closed(2e8)) < 1e-6,
          "the cap's sensitivity to the line's energy: finite difference and closed form agree")
    check(abs(dlog_fd(4.4e8) - dlog_fd(2e8)) > 0.5, "plant: the sensitivity depends on the energy (220 against 100 PeV)")

    # Quadratic gravity. There the bang has no highest temperature: the Weyl term softens the rate above
    # T_x, and the plasma's yield goes as f2^3 (v6_grav_rate.py: its share of the abundance at M_* is
    # (f2/f2_star)^3, f2_star = 1.0e-4 the corrected bound). So tau = f2/f2_star in the same equation,
    # and a mass, or a line, caps the Weyl coupling by the same factor that caps T_max.
    F2_STAR = 1.0e-4
    print("\n=== quadratic gravity: tau = f2/f2_star, f2_star = %.1e, and a line caps the Weyl coupling ===" % F2_STAR)
    for E in (240.0, 220.0, 200.0):
        M = 2e6*E; fac = T_cap(M)/Ts
        print("   line at %.0f PeV: f2 <= %.2f f2_star = %.1e" % (E, fac, fac*F2_STAR))
    y = 4.4e8/M_STAR; fac = T_cap(4.4e8)/Ts
    check(abs(y**2.5 + y*fac**3 - 1) < 1e-10, "at the cap the crossing's share and the plasma's add to one")
    check(abs((0.01)**(1/3)*F2_STAR - 2.15e-5) < 1e-7, "the same cubic law gives the 2.15e-5 at which the plasma makes one per cent")
    check(abs(T_cap(4.4e8, I=1.3*I_STAR)/Ts - fac) > 1e-3 and T_cap(4.4e8, I=1.3*I_STAR) < T_cap(4.4e8), "plant: a state above the bound lowers the cap on f2 too")

    # f2_star from the two limits of the rate. Below T_x the rate is alpha T^8/M_P^4; above it alpha_UV f2^4 T^4,
    # with alpha_UV/alpha = (1/768)(4.272/2.558): Boyle, Turok and Vaibhav's C_UV/C_IR = 1/768, and their two
    # coefficients are 4.272 and 2.558 times ours (v6_grav_rate.py). The two meet at T_x = (alpha_UV/alpha)^(1/4)
    # f2 M_P. With dY/dT = -R/(sHT) and sHT = (C/3) T^6/M_P,
    #     Y = (3 alpha/C) (T_x/M_P)^3 J,   J = Int du u^2 r(u),   u = T/T_x,
    # where r is the rate over its Einstein form: J = 1/3 + 1 for a sharp join at T_x, pi/(2 sqrt 2) for the smooth
    # join r = 1/(1 + u^4), and 1 if the yield is read off Gamma/H at T_x, as in their estimate.
    R_IR, R_UV = 4.272, 2.558
    ALPHA_UV = ALPHA/768*R_IR/R_UV
    def f2_star(J, alpha=ALPHA, alpha_uv=ALPHA_UV, M=M_STAR):
        return ((RHO_OVER_S/M)*C/(3*J*alpha**0.25*alpha_uv**0.75))**(1/3)
    J_SHARP, J_SMOOTH = 4/3, math.pi/(2*math.sqrt(2))
    print("\n=== f2_star from the two limits of the rate ===")
    print("   alpha_UV = %.3e; T_x = %.2e GeV at f2 = 1.0e-4" % (ALPHA_UV, (ALPHA_UV/ALPHA)**0.25*1.0e-4*MP))
    print("   f2_star = %.2e joined sharply at T_x, %.2e joined smoothly, %.2e read off Gamma/H at T_x"
          % (f2_star(J_SHARP), f2_star(J_SMOOTH), f2_star(1.0)))
    from scipy.integrate import quad
    check(abs(quad(lambda u: u*u/(1 + u**4), 0, math.inf)[0] - J_SMOOTH) < 1e-9, "the smooth join's integral is pi/(2 sqrt 2)")
    their = f2_star(1.0, R_IR*ALPHA, R_IR*ALPHA/768, 4.8e8)
    print("   with their coefficients, their mass of 4.8e8 GeV and Gamma/H at T_x: %.1e (they give 7e-5)" % their)
    check(abs(their/7e-5 - 1) < 0.08, "their own bound is reproduced from their coefficients")
    # their own closing equations: n/s = 8.1e-32 (m/GeV)^(3/2) + 2.3e-6 f2^3 (Eq. 13) against 4.3e-10 (m/GeV)^-1 (Eq. 14)
    f2_eq = (4.3e-10/4.8e8/2.3e-6)**(1/3)
    m_at = brentq(lambda m: 8.1e-32*m**1.5 + 2.3e-6*7e-5**3 - 4.3e-10/m, 1e7, 1e10)
    print("   their Eqs. (12) and (14) at 4.8e8 GeV: %.2e; at f2 = 7e-5 their Eqs. (13) and (14) give a mass of %.2e GeV" % (f2_eq, m_at))
    check(abs(f2_eq - 7.3e-5) < 5e-7 and abs(m_at - 3.3e8) < 1e7, "their equations put the coupling at 7.3e-5 and, at 7e-5, the mass at 3.3e8 GeV")
    check(abs(f2_star(1.0)/their - 1.43*(4.8e8/M_STAR)**(1/3)) < 0.01, "the corrected coefficients raise it by 1.43")
    check(0.95e-4 < f2_star(J_SHARP) < f2_star(J_SMOOTH) < f2_star(1.0) < 1.07e-4, "the three joins span 0.96e-4 to 1.06e-4")
    check(abs(f2_star(J_SHARP, alpha_uv=2*ALPHA_UV)/f2_star(J_SHARP) - 2**-0.25) < 1e-12, "plant: doubling the rate above T_x lowers f2_star by 2^(-1/4)")

    # What a factor in the rate changes. Each published coefficient, taken as N1's rate, moves T_star and the
    # cap from a line as r^(-1/3), and the mass as 1/r where the plasma makes the dark matter. The factors are
    # the closed forms v6_grav_rate.py prints: Bernal et al. 11351 pi^3/331776000, Garny et al. 43/(10 pi^5),
    # 45 Dirac fermions (Clery et al.) 11351 pi^3/20736000, Boyle, Turok and Vaibhav 5.1386e-2 as printed and
    # half of it per event.
    PUBLISHED = [("Bernal et al.", 11351*math.pi**3/331776000/ALPHA),
                 ("this paper", 1.0),
                 ("Garny et al.", 43/(10*math.pi**5)/ALPHA),
                 ("45 Dirac fermions, Clery et al.", 11351*math.pi**3/20736000/ALPHA),
                 ("Boyle, Turok and Vaibhav per event", 5.1386e-2/2/ALPHA),
                 ("Boyle, Turok and Vaibhav as printed", 5.1386e-2/ALPHA)]
    T_OURS = T_star()
    print("\n=== what a factor in the rate changes (half-angle state, free crossing) ===")
    rows = {}
    for name, r in PUBLISHED:
        a = r*ALPHA
        rows[name] = (r, T_star(a), mass(T_OURS, a), mass(1e16, a), T_cap(4.4e8, a))
        print("   rate %.3f x ours (%s): T_star %.2e GeV; mass at T_max = %.1e GeV %.1f PeV, line at %.1f PeV; mass at 1e16 GeV %.0f GeV; cap for a line at 220 PeV %.2e GeV"
              % (r, name, rows[name][1], T_OURS, rows[name][2]/1e6, rows[name][2]/2e6, rows[name][3], rows[name][4]))
    ours, btv = rows["this paper"], rows["Boyle, Turok and Vaibhav as printed"]
    print("   with their rate the mass at %.1e GeV is %.2f of ours, and at 1e16 GeV %.3f of ours = 1/%.2f"
          % (T_OURS, btv[2]/ours[2], btv[3]/ours[3], ours[3]/btv[3]))
    check(abs(ours[1]/8.008e13 - 1) < 1e-3 and abs(ours[2]/1e6 - 321.5) < 0.05 and abs(ours[3] - 252) < 0.5 and abs(ours[4]/5.18e13 - 1) < 2e-3,
          "the corrected rate's row is the text's 8.0e13 GeV, 321.5 PeV, 252 GeV and 5.2e13 GeV")
    check(abs(PUBLISHED[0][1] - 0.0882) < 1e-4 and abs(PUBLISHED[2][1] - 1.168) < 1e-3 and abs(PUBLISHED[3][1] - 1.411) < 1e-3
          and abs(PUBLISHED[5][1] - 4.272) < 2e-3, "the factors are v6_grav_rate.py's 0.0882, 1.168, 1.411 and 4.272")
    for name, r in PUBLISHED:
        y = brentq(lambda y: y**2.5 + r*y - 1, 1e-6, 1.0, xtol=1e-14)
        if abs(rows[name][2]/M_STAR - y) > 1e-6: check(False, "mass at T_star for %s solves y^(5/2) + r y = 1" % name)
    check(True, "each mass at T_star solves y^(5/2) + r y = 1, found a second way")
    check(all(abs(v[3]*v[0]/ours[3] - 1) < 1e-6 for v in rows.values()), "where the plasma makes the dark matter the mass is ours over the factor")
    check(all(abs(v[4]*v[0]**(1/3)/ours[4] - 1) < 1e-9 and abs(v[1]*v[0]**(1/3)/ours[1] - 1) < 1e-9 for v in rows.values()),
          "T_star and the cap go as the factor to the power -1/3")
    check(abs(btv[2]/ours[2] - 1) > 0.5, "plant: a factor 4.27 that left the mass at T_star within a half of ours would be caught")
    print("\nFAILED CHECKS: %d" % fails); sys.exit(1 if fails else 0)
