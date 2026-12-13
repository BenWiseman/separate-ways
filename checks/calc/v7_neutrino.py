#!/usr/bin/env python3
"""Separate Ways v7, section 6: the neutrino masses the stabilising Z2 implies.

With N1 removed from the seesaw the light-neutrino mass matrix has rank two and the lightest neutrino is
massless (Boyle, Finn and Turok). Inputs: NuFIT 6.1 (2025), "Three-neutrino fit based on data available
in November 2025", www.nu-fit.org, parameter table v61.tbl-parameters.pdf read on 2026-12-06, lower
section (IC24 with SK atmospheric data):
   dm21 = 7.537 (+0.094, -0.10) e-5 eV^2, both orderings; 3 sigma 7.236 to 7.823
   dm31 = +2.511 (+0.021, -0.020) e-3 eV^2, normal ordering; 3 sigma 2.450 to 2.576
   dm32 = -2.483 (+-0.020) e-3 eV^2, inverted ordering; 3 sigma -2.547 to -2.421
   sin^2 theta12 = 0.3088, sin^2 theta13 = 0.02248 (normal), 0.02262 (inverted)
Upper section (IC23 without SK atmospheric data): dm31 = +2.521 (+0.026, -0.018) e-3, dm32 = -2.500.
NuFIT 6.0 (arXiv:2410.05380, Table 1, with SK): 7.49(19)e-5, +2.513(+21,-19)e-3, -2.484(20)e-3.
NuFIT 6.1 adds JUNO's 59.1-day spectrum, SNO+ and IceCube/DeepCore updates (release notes).
"""
import math, sys
fails = 0
def check(ok, what):
    global fails
    print("   %-78s %s" % (what, "yes" if ok else "NO  <-- FAILED")); fails += (not ok)

def no_sum(a, b): return math.sqrt(a) + math.sqrt(b)
def io_sum(a, b): return math.sqrt(b) + math.sqrt(b - a)
def no_band(a, ap, am, b, bp, bm):
    s = no_sum(a, b)
    up = math.hypot(no_sum(a + ap, b) - s, no_sum(a, b + bp) - s)
    dn = math.hypot(s - no_sum(a - am, b), s - no_sum(a, b - bm))
    return s*1e3, up*1e3, dn*1e3
def io_band(a, ap, am, b, e):
    s = io_sum(a, b)
    up = math.hypot(io_sum(a, b + e) - s, io_sum(a - am, b) - s)
    dn = math.hypot(s - io_sum(a, b - e), s - io_sum(a + ap, b))
    return s*1e3, up*1e3, dn*1e3

# NuFIT 6.1, with SK atmospheric data
D21, D21P, D21M = 7.537e-5, 0.094e-5, 0.10e-5
D31, D31P, D31M = 2.511e-3, 0.021e-3, 0.020e-3
D32, E32 = 2.483e-3, 0.020e-3
S12, S13 = 0.3088, 0.02248

s, up, dn = no_band(D21, D21P, D21M, D31, D31P, D31M)
si, upi, dni = io_band(D21, D21P, D21M, D32, E32)
print("NuFIT 6.1 inputs: dm21 = %.3e, dm31 = %.3e (NO), dm32 = -%.3e (IO) eV^2" % (D21, D31, D32))
print("normal ordering, m1 = 0:   m2 = %.3f meV, m3 = %.3f meV, Sum = %.2f +%.2f -%.2f meV" % (math.sqrt(D21)*1e3, math.sqrt(D31)*1e3, s, up, dn))
print("inverted ordering, m3 = 0: Sum = %.2f +%.2f -%.2f meV" % (si, upi, dni))
lo3, hi3 = no_sum(7.236e-5, 2.450e-3)*1e3, no_sum(7.823e-5, 2.576e-3)*1e3
print("normal ordering, both splittings at their 3 sigma ends: Sum from %.2f to %.2f meV" % (lo3, hi3))
s_no_sk = no_sum(D21, 2.521e-3)*1e3
print("normal ordering without SK atmospheric data (dm31 = 2.521e-3): Sum = %.2f meV" % s_no_sk)
# NuFIT 6.0, the release the submitted version used
s60, up60, dn60 = no_band(7.49e-5, 0.19e-5, 0.19e-5, 2.513e-3, 0.021e-3, 0.019e-3)
si60 = io_sum(7.49e-5, 2.484e-3)*1e3
print("NuFIT 6.0: Sum = %.2f +%.2f -%.2f meV (NO), %.2f meV (IO); the release moves the sum by %+.2f meV (NO), %+.2f meV (IO)"
      % (s60, up60, dn60, si60, s - s60, si - si60))
c13 = 1 - S13
a = math.sqrt(D21)*S12*c13*1e3; b = math.sqrt(D31)*S13*1e3
print("0nubb, NO with m1 = 0: m_bb between %.2f and %.2f meV (Majorana phases free)" % (abs(a - b), a + b))
check(abs(s60 - 58.78) < 0.01 and abs(si60 - 98.92) < 0.01, "NuFIT 6.0 inputs reproduce the submitted 58.78 and 98.92 meV")
check(abs(s - 58.79) < 0.01, "NuFIT 6.1: normal-ordering sum 58.79 meV")
check(abs(si - 98.90) < 0.01, "NuFIT 6.1: inverted-ordering sum 98.90 meV")
check(abs(s - s60) < min(up, dn), "the change of release is well inside the one-sigma error")
check(up < 0.25 and dn < 0.25, "the error is under 0.25 meV")
# plant: an IO computed with the NO splitting must differ
check(abs(io_sum(D21, D31)*1e3 - si) > 0.2, "plant: using the NO splitting for IO gives a different number")
# plant: the error must grow if the solar error is doubled
check(no_band(D21, 2*D21P, 2*D21M, D31, D31P, D31M)[1] > 1.02*up, "plant: doubling the solar error widens the band")
print("\nFAILED CHECKS: %d" % fails)
sys.exit(1 if fails else 0)
