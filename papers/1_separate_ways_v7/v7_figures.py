#!/usr/bin/env python3
"""Figure 3 of Separate Ways v7: the mass with both sources, and the cap a neutrino line sets.

fig_v7_mass_cap.png: (a) the mass that gives the observed abundance against the plasma's highest
  temperature, for the half-angle state and for the state at the upper edge of the family below
  x_c = 0.564 (Table A.1, I/I_* = 2.700), with the plasma alone for comparison; (b) the highest
  temperature the plasma may have reached if a neutrino line is seen at energy E = M/2.
Every curve comes from the functions of checks/calc/v7_both_sources.py, the script whose printed
output v7_numbers_check.py reads, so the figure adds no number.

fig_v7_plasma_spectrum.png (Figure B.1): occupation per mode and helicity against the comoving momentum x,
  for the crossing's half-angle state and for the plasma's N1 at T_max = T_star, summed over the three
  channels in their shares of alpha. The plasma's curve is the histogram checks/calc/v7_plasma_spectrum.py
  saves (logs/v7_plasma_spectrum_hist.npz) with its soft modes sampled directly, so again no new number.
"""
import math, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
CALC = os.path.join(HERE, "..", "..", "checks", "calc")
sys.path.insert(0, CALC)
from v7_both_sources import mass, T_cap, T_star, ALPHA, ALPHA_EC, M_STAR, I_STAR

sys.path.insert(0, HERE)
import v6_style as st
st.apply()

EDGE = 2.700          # I/I_* of the upper-edge state below x_c = 0.564, Table A.1
BTV = 5.1386e-2/ALPHA # Boyle, Turok and Vaibhav's Einstein-limit rate over ours, 4.27, Table B.2

def fig_mass_cap():
    Ts = T_star()
    fig, (a, b) = plt.subplots(1, 2, figsize=(st.TEXT_WIDTH, 2.9))
    # (a) mass against T_max
    tau = np.linspace(0.02, 2.5, 400)
    m_half = np.array([mass(t*Ts)/1e6 for t in tau])
    m_edge = np.array([mass(t*Ts, I=EDGE*I_STAR)/1e6 for t in tau])
    m_plasma = M_STAR/1e6*tau**-3.0
    m_btv = np.array([mass(t*Ts, BTV*ALPHA)/1e6 for t in tau])
    # every invariant state makes at least the half-angle state's particles, so no mass lies above its curve
    a.fill_between(np.concatenate([[0.0], tau]), np.concatenate([[M_STAR/1e6], m_half]), 600, color=st.SHADE, lw=0, zorder=0)
    a.text(1.72, 500, "no CPT-invariant state", ha="center", va="center", fontsize=8.0, color=st.GREY)
    a.plot(tau, m_half, color=st.BLUE, lw=1.9, label="half-angle state", zorder=3)
    a.plot(tau, m_edge, color=st.BLUE_D, lw=1.4, ls="-.", label="upper-edge state", zorder=2)
    sel = m_plasma < 600
    a.plot(tau[sel], m_plasma[sel], color=st.GREY, lw=1.2, ls=":", label="plasma alone", zorder=1)
    # the half-angle state again, with Boyle, Turok and Vaibhav's rate: same style as in panel (b)
    a.plot(tau, m_btv, color=st.PURPLE, lw=1.3, ls=":", zorder=2)
    a.text(0.46, 105, "with a rate 4.27\ntimes ours", fontsize=8.0, color=st.PURPLE, ha="center", va="center")
    t_eq = 2**(-0.2); m_eq = mass(t_eq*Ts)/1e6
    a.plot([t_eq], [m_eq], "o", color=st.ORANGE, ms=5.5, zorder=4)
    a.text(0.42, 549, "equal shares,\n372.6 PeV", fontsize=8.0, color=st.ORANGE_D, ha="center", va="center")
    a.annotate("", (t_eq, m_eq), xytext=(0.60, 512), arrowprops=dict(arrowstyle="-", color=st.ORANGE_D, lw=0.7, shrinkA=0, shrinkB=3))
    a.set_xlim(0, 2.5); a.set_ylim(0, 600)
    a.set_xlabel(r"highest temperature of the plasma, $T_{\max}/T_\star$")
    a.set_ylabel(r"dark-matter mass $M$ (PeV)")
    a.legend(loc="upper right", fontsize=7.8, bbox_to_anchor=(1.0, 0.74))
    # (b) the cap from a line
    E = np.linspace(40, 245.7, 500)
    cap = np.array([T_cap(2*e*1e6) for e in E])
    cap_ec = np.array([T_cap(2*e*1e6, ALPHA_EC) for e in E])
    cap_btv = np.array([T_cap(2*e*1e6, BTV*ALPHA) for e in E])
    b.fill_between(E, cap, 4e14, color=st.SHADE, lw=0, zorder=0)
    b.text(108, 2.5e14, "plasma would make\ntoo much dark matter", ha="center", va="center", fontsize=8.0, color=st.GREY)
    b.plot(E, cap, color=st.BLUE, lw=1.9, label="Einstein gravity, this paper's rate", zorder=3)
    b.plot(E, cap_ec, color=st.BLUE_M, lw=1.3, ls="--", label="with the Einstein-Cartan term", zorder=2)
    b.plot(E, cap_btv, color=st.PURPLE, lw=1.3, ls=":", label="with a rate 4.27 times ours", zorder=2)
    c220 = T_cap(4.4e8)
    b.plot([220], [c220], "o", color=st.ORANGE, ms=5.5, zorder=4)
    b.annotate("line at 220 PeV:\n" + r"$5.2\times10^{13}$ GeV", (220, c220), xytext=(205, 1.3e14), fontsize=8.0, color=st.ORANGE_D,
               ha="center", va="center", arrowprops=dict(arrowstyle="-", color=st.ORANGE_D, lw=0.7, shrinkA=1, shrinkB=3))
    b.axvline(M_STAR/2e6, color=st.GREY_L, lw=0.8, zorder=0)
    b.set_yscale("log"); b.set_xlim(40, 250); b.set_ylim(8e12, 4e14)
    b.set_xlabel(r"energy of the neutrino line, $E=M/2$ (PeV)")
    b.set_ylabel(r"cap on $T_{\max}$ (GeV)")
    b.legend(loc="lower left", fontsize=7.4)
    st.panel(a, "(a)"); st.panel(b, "(b)")
    fig.tight_layout(w_pad=1.6)
    fig.savefig(os.path.join(HERE, "fig_v7_mass_cap.png"))
    fig.savefig(os.path.join(HERE, "fig_v7_mass_cap.pdf"))
    plt.close(fig)
    return m_eq, mass(Ts)/1e6, c220, T_cap(4.4e8, BTV*ALPHA), mass(1e-6*Ts, I=EDGE*I_STAR)/1e6, T_cap(4.4e8, ALPHA_EC)/c220, mass(Ts, BTV*ALPHA)/1e6

def nstar(x):
    e = np.exp(-math.pi*np.asarray(x)**2)
    return 0.5*e/(1 + np.sqrt(1 - e))

def fig_plasma_spectrum():
    d = np.load(os.path.join(CALC, "logs", "v7_plasma_spectrum_hist.npz"))
    mid, phi, A, kappa = d["mid"], d["phi_tot"], float(d["A"]), float(d["kappa"])
    keep = phi > 0
    x_pl, f_pl = kappa*mid[keep], A*phi[keep]
    x = np.logspace(-2, math.log10(4.6), 400)
    fig, a = plt.subplots(1, 1, figsize=(st.TEXT_WIDTH, 2.75))
    a.plot(x, nstar(x), color=st.BLUE, lw=1.9, label="crossing, half-angle state", zorder=3)
    a.plot(x_pl, f_pl, color=st.ORANGE, lw=1.7, label=r"plasma, $T_{\max}=T_\star$, three channels", zorder=3)
    xs = np.array([0.02, 1.0]); a.plot(xs, 0.06*A*0.289*xs/kappa, color=st.GREY, lw=0.9, ls="--", zorder=2)
    a.text(1.25, 0.06*A*0.289*1.0/kappa, r"$\propto p$", color=st.GREY, fontsize=8.5, ha="left", va="center")
    a.set_xscale("log"); a.set_yscale("log")
    a.set_xlim(1e-2, 1e7); a.set_ylim(1e-24, 3)
    a.set_xlabel(r"comoving momentum $x$")
    a.set_ylabel("occupation per mode")
    top = a.secondary_xaxis("top", functions=(lambda v: v/kappa, lambda u: u*kappa))
    top.set_xlabel(r"$p/T$ when the plasma makes the $N_1$", fontsize=9.0)
    a.legend(loc="upper right", fontsize=7.8)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig_v7_plasma_spectrum.png"))
    fig.savefig(os.path.join(HERE, "fig_v7_plasma_spectrum.pdf"))
    plt.close(fig)
    f3 = float(np.exp(np.interp(math.log(3.0/kappa), np.log(mid[keep]), np.log(phi[keep]))))*A
    return float(nstar(3.0)), f3, float(x_pl.min()), float(f_pl.max())

if __name__ == "__main__":
    n3, f3, xmin, fmax = fig_plasma_spectrum()
    ok4 = abs(n3/1.31e-13 - 1) < 0.01 and abs(f3/9.9e-21 - 1) < 0.03 and xmin < 1e-2 and fmax < 1e-16
    print("plasma spectrum figure: at x = 3 the plotted occupations are %.2e (crossing) and %.1e (plasma); the plasma's curve starts at x = %.1e and peaks at %.1e: %s"
          % (n3, f3, xmin, fmax, "yes" if ok4 else "NO  <-- FAILED"))
    m_eq, m_1, c220, c220_btv, m_edge0, ec, m_btv1 = fig_mass_cap()
    print("mass and cap figure: equal shares at %.1f PeV; at T_star %.1f PeV; cap at 220 PeV %.2e GeV, %.1e with the 4.27-times rate"
          % (m_eq, m_1, c220, c220_btv))
    print("mass and cap figure: the upper-edge state starts at %.1f PeV, Table A.1's 330.4; the Einstein-Cartan term lowers the cap by %.2f"
          % (m_edge0, ec))
    ok = (abs(m_eq - 372.6) < 0.05 and abs(m_1 - 321.5) < 0.05 and abs(c220/5.18e13 - 1) < 2e-3 and abs(c220_btv/3.2e13 - 1) < 0.02
          and abs(m_edge0 - 330.4) < 0.1 and abs(ec - 0.52) < 0.005 and abs(m_btv1 - 112.2) < 0.2)
    print("mass and cap figure: with a rate 4.27 times ours the mass at T_star is %.1f PeV" % m_btv1)
    print("mass and cap figure: the drawn points are the text's 372.6, 321.5, 330.4, 112.2 PeV, 5.2e13 and 3.2e13 GeV, and 0.52: %s"
          % ("yes" if ok else "NO  <-- FAILED"))
    sys.exit(0 if (ok and ok4) else 1)
