#!/usr/bin/env python3
"""Thermal masses in the graviton-exchange rate: size of the neglected term and how much it moves
with the running couplings.

A mass m in the colliding pair changes the angle-integrated rate at relative order m^2 <1/s>, with <1/s>
the mean of 1/s over the rate's own integrand. We use each species' asymptotic thermal mass with one-loop
Standard Model couplings run from M_Z, and vary the temperature, the scale at which the couplings are
taken (T, 2 pi T, 4 pi T) and alpha_s(M_Z). The estimate is a size, not a correction: its sign needs the
full dispersion relations.
"""
import math, sys
from scipy.integrate import quad

fails = 0
def check(ok, what):
    global fails
    print("   %-96s %s" % (what, "yes" if ok else "NO  <-- FAILED")); fails += (not ok)

MZ, Z3 = 91.1876, 1.2020569031595942
PER = {"s": math.pi**3/648000, "f": 49*math.pi**3/6912000, "v": math.pi**3/54000}
ALPHA = 4*PER["s"] + 22.5*PER["f"] + 12*PER["v"]
SHARE = {"s": 4*PER["s"]/ALPHA, "f": 22.5*PER["f"]/ALPHA, "v": 12*PER["v"]/ALPHA}
print("=== shares of alpha: scalars %.4f, fermions %.4f, gauge bosons %.4f ===" % (SHARE["s"], SHARE["f"], SHARE["v"]))
check(abs(ALPHA - 1.2027e-2) < 1e-6 and abs(sum(SHARE.values()) - 1) < 1e-12, "alpha = 1.2027e-2 and the shares sum to one")
print("   contributions to alpha: 4 scalars %.2e, 22.5 Dirac (45 Weyl) fermions %.2e, 12 gauge bosons %.2e; sum %.4e"
      % (4*PER["s"], 22.5*PER["f"], 12*PER["v"], ALPHA))

# <1/s> over the rate: int f f E1 E2 s / int f f E1 E2 s^2, s = 2 E1 E2 (1 - cos)
def invs(boson):
    sg = -1 if boson else 1
    I2 = quad(lambda E: E**2/(math.exp(E) + sg), 0, 60)[0]; I3 = quad(lambda E: E**3/(math.exp(E) + sg), 0, 60)[0]
    return (I2**2*2*2)/(I3**2*4*(8/3))
IB, IF = invs(True), invs(False)
check(abs(IB - 0.375*(2*Z3/(math.pi**4/15))**2) < 1e-9 and abs(IF - 0.375*(1.5*Z3/(7*math.pi**4/120))**2) < 1e-9,
      "<1/s> = %.4f/T^2 for bosons and %.4f/T^2 for fermions, matching (3/8)(I2/I3)^2" % (IB, IF))

def couplings(mu, a3=0.1180):
    """One-loop Standard Model couplings at mu: g3^2, g2^2, g'^2 (b3 = -7, b2 = -19/6, b1 = 41/10 GUT-normalised)."""
    L = math.log(mu/MZ)
    g3 = 4*math.pi/(1/a3 + 7/(2*math.pi)*L)
    g2 = 4*math.pi/(29.6 + 19/6/(2*math.pi)*L)
    g1 = 4*math.pi/(59.0 - 4.1/(2*math.pi)*L)*3/5
    return g3, g2, g1

def shift(T, scale=1.0, a3=0.1180, yt2=0.25):
    """Relative size of the thermal-mass term in the whole rate, and in the gluon channel alone."""
    g3, g2, g1 = couplings(scale*T, a3)
    v = (8*g3 + 3*(11/12)*g2 + (11/12)*g1)/12*IB                 # gluons, W, B: asymptotic masses g^2 T^2 and (11/12) g^2 T^2
    f = (36*g3/3 + 9*(3*g2 + g1)/32)/45*IF                       # quarks g3^2 T^2/3, leptons (3 g2^2 + g'^2) T^2/32
    s = (3*g2/16 + g1/16 + yt2/4)*IB                             # Higgs doublet
    return SHARE["v"]*v + SHARE["f"]*f + SHARE["s"]*s, g3*IB, (g3, g2, g1)

print("\n=== size of the term against temperature, couplings taken at mu = T ===")
print("   %10s %8s %8s %8s %14s %12s" % ("T (GeV)", "g3^2", "g2^2", "g'^2", "gluon channel", "whole rate"))
for T in (1e13, 3e13, 8e13, 1e14, 3e14, 1e15):
    tot, glu, (g3, g2, g1) = shift(T)
    print("   %10.0e %8.3f %8.3f %8.3f %14.4f %12.4f" % (T, g3, g2, g1, glu, tot))
t14 = shift(1e14)
check(abs(t14[2][0] - 0.319) < 1e-3 and abs(t14[1] - 0.016) < 1e-3 and abs(t14[0] - 0.0102) < 1e-4,
      "at 1e14 GeV: g3^2 = 0.319, gluon channel 1.6 per cent, whole rate 1.02 per cent (as v6_grav_rate.py)")

print("\n=== spread from the choices the estimate makes, at 8e13 GeV ===")
base = shift(8e13)[0]
rows = [("couplings at mu = T", shift(8e13)[0]), ("couplings at mu = 2 pi T", shift(8e13, 2*math.pi)[0]),
        ("couplings at mu = 4 pi T", shift(8e13, 4*math.pi)[0]),
        ("alpha_s(M_Z) = 0.1171", shift(8e13, 1, 0.1171)[0]), ("alpha_s(M_Z) = 0.1189", shift(8e13, 1, 0.1189)[0]),
        ("y_t^2 = 0 in the Higgs mass", shift(8e13, 1, 0.1180, 0.0)[0]), ("y_t^2 = 0.5 in the Higgs mass", shift(8e13, 1, 0.1180, 0.5)[0])]
for name, val in rows: print("   %-30s %.4f  (%+.1f per cent of the estimate)" % (name, val, 100*(val/base - 1)))
vals = [v for _, v in rows] + [shift(T)[0] for T in (1e13, 1e15)]
lo, hi = min(vals), max(vals)
print("   over these choices and 1e13 to 1e15 GeV the term lies between %.4f and %.4f of the rate" % (lo, hi))
check(0.0095 < lo and hi < 0.011, "the term stays between 0.97 and 1.07 per cent of the rate")
print("   a change of 1 per cent in the rate moves T_star, which goes as alpha^(-1/3), by %.2f per cent, and a mass at fixed"
      " T_max where the plasma makes half the dark matter by about %.2f per cent" % (100*(1 - 1.01**(-1/3)), 100*0.01*0.5/(1 + 1.5*0.5)))
# plant: tree-level couplings at M_Z, with no running, would overstate the gluon channel
g3mz = 4*math.pi*0.1180
check(g3mz*IB > 4*t14[1], "plant: with alpha_s unrun, g3^2 = %.2f, the gluon channel would read %.3f, over four times too large" % (g3mz, g3mz*IB))
print("\nFAILED CHECKS: %d" % fails)
sys.exit(1 if fails else 0)
