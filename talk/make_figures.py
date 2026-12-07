"""
Figures and equation images for the results deck (talk palette, Computer
Modern type). Every figure is drawn from this repository's own code and
outputs, so re-running after an analysis change refreshes the deck's numbers.

Run from the repository root, after the analysis scripts the figures read:

    python src/compute_cross_section.py
    python src/simulate_mumu.py
    python src/pull_study.py            # 500 toys, ~5 min (pulls, afb_pull)
    python talk/make_figures.py         # all figures and equations
    python talk/make_figures.py lineshape budget   # only some

Output goes to talk/figures/ (gitignored). The closure, budget and summary
figures plot numbers quoted in README.md (MadGraph5 runs, error budget,
joint fit), typed in below with the README row they come from; update them
together with the README.
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import norm

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import afb_real_data as afb  # noqa: E402
import compute_cross_section as ccs  # noqa: E402
import simulate_mumu as sm  # noqa: E402

OUT = ROOT / "talk" / "figures"
P = ROOT / "data" / "processed"

# talk palette
CORAL, PLUM, ORANGE, WGREY, NAVY, BODY, BG, NEUT = (
    "#D63F34", "#8E3B66", "#D9822B", "#8A7F78", "#14213D", "#5F6B7A", "#F7F6F2", "#EFECE6")
DPI = 220
plt.rcParams.update({
    "mathtext.fontset": "cm", "font.family": "serif", "font.serif": ["cmr10"],
    "axes.unicode_minus": False, "axes.formatter.use_mathtext": True,
    "font.size": 21, "axes.labelsize": 23, "xtick.labelsize": 20, "ytick.labelsize": 20,
    "axes.edgecolor": WGREY, "axes.labelcolor": NAVY, "xtick.color": BODY, "ytick.color": BODY,
    "figure.facecolor": BG, "axes.facecolor": BG, "savefig.facecolor": BG,
    "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 3,
})


def save(fig, name):
    fig.tight_layout()
    fig.savefig(OUT / f"{name}.png", dpi=DPI)
    plt.close(fig)
    print("wrote", OUT / f"{name}.png")


# --- equations ----------------------------------------------------------------

EQUATIONS = {
    "eq_sigma": r"$\sigma \;=\; \dfrac{f\,N}{L}$",
    "eq_bw": r"$\sigma(\sqrt{s}) \;=\; \sigma_{\rm peak}\,\dfrac{(\Gamma_Z/2)^2}{(\sqrt{s}-M_Z)^2+(\Gamma_Z/2)^2}$",
    "eq_peak": r"$\sigma_{\rm peak} \;=\; \dfrac{12\pi}{M_Z^2}\,\dfrac{\Gamma_{ee}\,\Gamma_{\mu\mu}}{\Gamma_Z^2}$",
    "eq_isr": r"$\sigma_{\rm obs}(s) \;=\; \int_0^1 H(x)\;\sigma_{\rm Born}\left(s(1-x)\right)\,dx$",
    "eq_afb": r"$A_{\rm FB} \;=\; \dfrac{N_F-N_B}{N_F+N_B} \;=\; \dfrac{3}{8}\,\dfrac{F_2(s)}{F_1(s)}$",
    "eq_v": r"$v_\ell \;=\; -\frac{1}{2}+2\sin^2\theta_W$",
}


def equations():
    """Transparent Computer Modern PNGs, shown at half size on the slides."""
    for name, tex in EQUATIONS.items():
        fig = plt.figure(figsize=(0.01, 0.01))
        fig.text(0, 0, tex, fontsize=30, color=NAVY)
        fig.savefig(OUT / f"{name}.png", dpi=200, transparent=True, bbox_inches="tight", pad_inches=0.04)
        plt.close(fig)
        print("wrote", OUT / f"{name}.png")


# --- theory ---------------------------------------------------------------------


def theory_isr():
    x = np.linspace(87.5, 95.5, 400)
    born = ccs.breit_wigner(x, 2.0, ccs.PDG_MZ_GEV, ccs.PDG_GAMMAZ_GEV)
    obs = ccs.breit_wigner_isr(x, 2.0, ccs.PDG_MZ_GEV, ccs.PDG_GAMMAZ_GEV)
    fig, ax = plt.subplots(figsize=(9, 6.2))
    ax.plot(x, born, color=NAVY, lw=2.5, ls="--")
    ax.plot(x, obs, color=CORAL, lw=3.5)
    ax.axvline(ccs.PDG_MZ_GEV, color=WGREY, lw=1.5, ls=":")
    xp = x[np.argmax(obs)]
    ax.annotate("peak moves up", xy=(xp + 0.05, obs.max() + 0.02), xytext=(93.0, 1.45), color=CORAL,
                arrowprops=dict(arrowstyle="-", color=CORAL, lw=1.5))
    ax.text(87.6, 1.95, "Born (no radiation)", color=NAVY)
    ax.text(93.1, 0.85, "with ISR", color=CORAL)
    ax.text(93.1, 0.70, "radiative tail", color=CORAL, fontsize=17)
    ax.text(ccs.PDG_MZ_GEV + 0.08, 0.08, r"$M_Z$", color=WGREY)
    ax.set_xlabel(r"$\sqrt{s}$ (GeV)")
    ax.set_ylabel(r"$\sigma(e^+e^-\to\mu^+\mu^-)$ (nb)")
    ax.set_ylim(0, 2.25)
    save(fig, "fig_isr_theory")


def theory_afb():
    x = np.linspace(86.5, 96.0, 400)
    fig, ax = plt.subplots(figsize=(9, 6.2))
    ax.axhline(0, color=WGREY, lw=1.5)
    ax.plot(x, sm.a_fb_true(x, sin2thetaw=0.23155), color=CORAL, lw=3.5, label=r"$\sin^2\theta_W = 0.2316$")
    ax.plot(x, sm.a_fb_true(x, sin2thetaw=0.20), color=WGREY, lw=2.2, label=r"$\sin^2\theta_W = 0.20$")
    ax.legend(frameon=False, loc="lower right", fontsize=19)
    ax.axvline(ccs.PDG_MZ_GEV, color=WGREY, lw=1.5, ls=":")
    ax.text(ccs.PDG_MZ_GEV + 0.1, -0.42, r"$M_Z$", color=WGREY)
    ax.text(86.9, 0.28, "sign flips\nnear the pole", color=BODY, fontsize=19, va="top")
    ax.set_xlabel(r"$\sqrt{s}$ (GeV)")
    ax.set_ylabel(r"$A_{\rm FB}(\mu^+\mu^-)$")
    ax.set_xlim(86.5, 96.0)
    save(fig, "fig_afb_theory")


# --- results: real data -----------------------------------------------------------


def channels():
    d = pd.read_csv(P / "channel_consistency_check.csv")
    order = [(1993, "peak-2"), (1993, "peak"), (1993, "peak+2"), (1994, "peak(ab)"),
             (1995, "peak-2"), (1995, "peak"), (1995, "peak+2")]
    labels = ["'93\npeak$-$2", "'93\npeak", "'93\npeak+2", "'94\npeak", "'95\npeak$-$2", "'95\npeak", "'95\npeak+2"]
    d = d.set_index(["year", "sample"]).loc[order].reset_index()
    fig, ax = plt.subplots(figsize=(10.5, 6.2))
    ax.axhspan(-2, 2, color=NEUT, zorder=0)
    ax.axhline(0, color=WGREY, lw=1.2)
    ax.axvspan(0.55, 1.45, color="#E9D9D4", zorder=0)
    xs = np.arange(len(order))
    style = {"qq": (NAVY, "o"), "ee": (WGREY, "s"), "mumu": (CORAL, "^"), "tautau": (PLUM, "D")}
    names = {"qq": r"$q\bar q$", "ee": r"$e^+e^-$", "mumu": r"$\mu^+\mu^-$", "tautau": r"$\tau^+\tau^-$"}
    for k, (ch, (col, m)) in enumerate(style.items()):
        ax.plot(xs + (k - 1.5) * 0.12, d[ch], m, color=col, ms=13, label=names[ch], ls="none")
    ax.set_xticks(xs, labels)
    ax.set_ylabel(r"computed $-$ OPAL measured  (%)")
    ax.set_ylim(-8.5, 3)
    ax.text(6.45, 2.25, r"$\pm 2\%$", color=BODY, ha="right", fontsize=18)
    ax.legend(frameon=False, loc="lower right", ncol=4, fontsize=19, handletextpad=0.2, columnspacing=1.0)
    save(fig, "fig_channels")


def lineshape():
    mumu = pd.read_csv(P / "mumu_cross_section_computed.csv")
    bad = (mumu["year"] == 1993) & (mumu["sample"] == "peak")
    clean = mumu[~bad]
    naive = ccs.fit_breit_wigner(clean, beam_spread=True)
    isr = ccs.fit_breit_wigner_isr(clean, beam_spread=True)
    print(f"  lineshape: no ISR M_Z = {naive.values['mZ']:.4f}; ISR M_Z = {isr.values['mZ']:.4f}, "
          f"Gamma_Z = {isr.values['gammaZ']:.4f} GeV (README section 1 table)")
    x = np.linspace(88.9, 93.6, 300)
    spread = float(clean["sqrt_s_rms_GeV"].mean())
    fig, ax = plt.subplots(figsize=(9, 6.6))
    ax.axvline(ccs.PDG_MZ_GEV, color=WGREY, lw=1.5, ls=":")
    ax.plot(x, ccs.with_beam_spread(ccs.breit_wigner, spread)(x, *naive.values), color=WGREY, lw=2.5, ls="--")
    ax.plot(x, ccs.with_beam_spread(ccs.breit_wigner_isr, spread)(x, *isr.values), color=CORAL, lw=3.5)
    ax.errorbar(clean["sqrt_s_GeV"], clean["sigma_computed_nb"], yerr=clean["sigma_computed_err_nb"],
                fmt="o", color=NAVY, ms=10, elinewidth=2.5, capsize=0, zorder=5)
    b = mumu[bad]
    ax.plot(b["sqrt_s_GeV"], b["sigma_computed_nb"], "o", mfc="none", mec=WGREY, mew=2, ms=11)
    ax.text(b["sqrt_s_GeV"].iloc[0], b["sigma_computed_nb"].iloc[0] - 0.05, "'93 peak\n(excluded)",
            color=WGREY, fontsize=15, ha="center", va="top")
    ax.text(92.25, 1.50, "with ISR", color=CORAL)
    ax.text(92.25, 1.40, rf"$M_Z = {isr.values['mZ']:.4f}$ GeV", color=CORAL, fontsize=18)
    ax.text(89.0, 1.30, "no ISR", color=WGREY)
    ax.text(89.0, 1.18, rf"$M_Z = {naive.values['mZ']:.4f}$ GeV", color=WGREY, fontsize=18)
    ax.text(ccs.PDG_MZ_GEV + 0.06, 0.36, "PDG", color=WGREY, fontsize=16)
    ax.set_xlabel(r"$\sqrt{s}$ (GeV)")
    ax.set_ylabel(r"$\sigma(e^+e^-\to\mu^+\mu^-)$ (nb)")
    ax.set_ylim(0.3, 1.65)
    save(fig, "fig_lineshape")


def budget():
    # README section 1, "Error budget" table (MeV)
    rows = [("Statistics", 11.6, 18.8, NAVY),
            ("L rounding", 2.7, 4.2, NAVY),
            ("Correction factor f", 1.4, 2.9, NAVY),
            ("Channel luminosity", 6.4, 12.7, PLUM),
            ("Radiator truncation", 3.5, 4.6, ORANGE),
            ("Beam-spread uncertainty", 0.0, 0.2, ORANGE),
            ("LEP energy scale", 1.8, 1.3, WGREY)]
    fig, ax = plt.subplots(figsize=(10, 6.2))
    y = np.arange(len(rows))[::-1].astype(float)
    for yy, (_, m, g, col) in zip(y, rows):
        ax.barh(yy + 0.19, m, height=0.36, color=col)
        ax.barh(yy - 0.19, g, height=0.36, color=col, alpha=0.4)
        ax.text(m + 0.3, yy + 0.19, f"{m:.1f}", va="center", color=BODY, fontsize=19)
        ax.text(g + 0.3, yy - 0.19, f"{g:.1f}", va="center", color=BODY, fontsize=19)
    ax.set_yticks(y, [r[0] for r in rows])
    ax.set_xlim(0, 22.5)
    ax.set_xlabel("uncertainty (MeV)")
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=NAVY, label=r"$\delta M_Z$"), Patch(color=NAVY, alpha=0.4, label=r"$\delta\Gamma_Z$")],
              frameon=False, loc="lower right", fontsize=21)
    save(fig, "fig_budget")


# --- results: closure tests ---------------------------------------------------


def closure():
    # README sections 2 and 3: pulls vs generator truth (M_Z, Gamma_Z)
    tests = ["Toy MC\n(ISR in truth)", "MadGraph5\nISR off", "MadGraph5\nISR on"]
    naive = {"mZ": [18.1, 0.14, 8.2], "gZ": [10.4, 0.58, 2.9]}
    isr = {"mZ": [0.72, -8.58, 0.85], "gZ": [0.33, -5.46, -1.22]}
    fig, axes = plt.subplots(2, 1, figsize=(10, 6.2), sharex=True)
    y = np.array([2, 1, 0])
    for ax, key, lab in [(axes[0], "mZ", r"$M_Z$"), (axes[1], "gZ", r"$\Gamma_Z$")]:
        ax.axvspan(-2, 2, color=NEUT, zorder=0)
        ax.axvline(0, color=WGREY, lw=1.2)
        ax.plot(naive[key], y, "s", color=WGREY, ms=14, label="fit without ISR")
        ax.plot(isr[key], y, "o", color=CORAL, ms=15, label="fit with ISR")
        ax.set_xlim(-11, 20)
        ax.set_ylim(-0.6, 2.6)
        ax.set_yticks(y, tests, fontsize=17)
        ax.text(19.5, 2.5, lab, color=NAVY, ha="right", va="top", fontsize=24)
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", length=0)
    axes[1].set_xlabel(r"pull vs. generator truth  $(\sigma)$")
    axes[1].legend(frameon=False, loc="lower right", fontsize=18, handletextpad=0.2)
    save(fig, "fig_closure")


def pulls():
    t = pd.read_csv(P / "pull_study_toys.csv")
    fig, axes = plt.subplots(1, 2, figsize=(10, 5.8), sharey=True)
    bins = np.linspace(-4, 4, 25)
    xx = np.linspace(-4, 4, 300)
    for ax, col, lab in [(axes[0], "pull_mZ_isr", r"$M_Z$"), (axes[1], "pull_gammaZ_isr", r"$\Gamma_Z$")]:
        p = t[col]
        ax.hist(p, bins=bins, color=CORAL, alpha=0.85)
        ax.plot(xx, len(p) * (bins[1] - bins[0]) * norm.pdf(xx), color=NAVY, lw=2.5, ls="--")
        ax.text(-3.8, 92, f"mean {p.mean():+.2f}\nwidth {p.std(ddof=1):.2f}", color=NAVY, fontsize=20, va="top")
        ax.set_xlabel(f"pull of {lab}")
        ax.set_ylim(0, 96)
    axes[0].set_ylabel("toy experiments")
    axes[1].text(3.9, 92, r"$N(0,1)$", color=NAVY, ha="right", fontsize=20, va="top")
    print(f"  pulls over {len(t)} toys")
    save(fig, "fig_pulls")


def afb_pull():
    t = pd.read_csv(P / "pull_study_toys.csv")
    fig, ax = plt.subplots(figsize=(9, 6.2))
    bins = np.linspace(-4, 4, 25)
    xx = np.linspace(-4, 4, 300)
    pm, ph = t["pull_sin2w_minos"], t["pull_sin2w"]
    ax.hist(pm, bins=bins, color=PLUM, alpha=0.85, label="MINOS error")
    ax.hist(ph, bins=bins, histtype="step", color=WGREY, lw=2.5, label="Hesse error")
    ax.plot(xx, len(pm) * (bins[1] - bins[0]) * norm.pdf(xx), color=NAVY, lw=2.5, ls="--", label=r"$N(0,1)$")
    ax.text(-3.8, 100, f"MINOS: width {pm.std(ddof=1):.2f}\nHesse: width {ph.std(ddof=1):.2f}", color=NAVY, fontsize=19, va="top")
    ax.set_xlabel(rf"pull of $\sin^2\theta_W^{{\rm eff}}$  ({len(t)} toys)")
    ax.set_ylabel("toy experiments")
    ax.set_ylim(0, 106)
    ax.legend(frameon=False, loc="upper right", fontsize=18)
    save(fig, "fig_afb_pull")


def afb_result():
    """A_FB measured on the seeded toy MC scan, with the fitted and true curves."""
    scan = pd.read_csv(P / "simulated_mumu_scan.csv")
    isr = ccs.fit_breit_wigner_isr(scan)
    fit = sm.fit_afb(scan, isr.values["mZ"], isr.values["gammaZ"])
    s2w = fit.values["sin2thetaw"]
    lo, hi = fit.merrors["sin2thetaw"].lower, fit.merrors["sin2thetaw"].upper
    print(f"  toy A_FB: sin2w = {s2w:.5f} {hi:+.5f} {lo:+.5f} (README section 2)")
    x = np.linspace(87.9, 94.5, 300)
    fig, ax = plt.subplots(figsize=(9, 6.2))
    ax.axhline(0, color=WGREY, lw=1.2)
    ax.axvline(sm.TRUE_MZ_GEV, color=WGREY, lw=1.5, ls=":")
    ax.plot(x, sm.a_fb_true(x), color=WGREY, lw=2.5, ls="--", label=r"truth, $\sin^2\theta_W = 0.2316$")
    ax.plot(x, sm.a_fb_true(x, sin2thetaw=s2w, mZ=isr.values["mZ"], gammaZ=isr.values["gammaZ"]),
            color=CORAL, lw=3.5, label=rf"fit, $\sin^2\theta_W = {s2w:.4f}\,^{{+{hi:.4f}}}_{{{lo:.4f}}}$")
    ax.errorbar(scan["sqrt_s_GeV"], scan["afb_measured"], yerr=scan["afb_err"], fmt="o", color=NAVY,
                ms=10, elinewidth=2.5, capsize=0, zorder=5, label="toy MC, F/B counts")
    ax.text(sm.TRUE_MZ_GEV + 0.08, -0.33, r"$M_Z$", color=WGREY)
    ax.set_xlabel(r"$\sqrt{s}$ (GeV)")
    ax.set_ylabel(r"$A_{\rm FB}(\mu^+\mu^-)$")
    ax.set_xlim(87.9, 94.5)
    ax.legend(frameon=False, loc="upper left", fontsize=19)
    save(fig, "fig_afb_result")


def afb_real():
    """OPAL's measured lepton A_FB (Tables 22-23) with the fitted model."""
    data = afb.load_afb()
    fit = afb.fit_sin2w(data)
    born = afb.fit_sin2w(data, x_max=0.0)
    s2w = fit.values["sin2w"]
    print(f"  real A_FB: sin2w = {s2w:.5f}, chi2 = {fit.fval:.2f}; Born chi2 = {born.fval:.2f} (README section 5)")
    x = np.linspace(87.9, 94.6, 220)
    fig, ax = plt.subplots(figsize=(9, 6.2))
    ax.axhline(0, color=WGREY, lw=1.2)
    ax.plot(x, afb.afb_model(x, 0.2499, afb.MZ_LINESHAPE, afb.GZ_LINESHAPE, k=0.95, x_max=0), color=WGREY, lw=2.2,
            ls="--", label=rf"Born, no ISR: no fit ($\chi^2$/ndf = {born.fval:.0f}/{len(data) - 1})")
    ax.plot(x, afb.afb_model(x, s2w, afb.MZ_LINESHAPE, afb.GZ_LINESHAPE, k=0.95), color=CORAL, lw=3.5,
            label=rf"with ISR: $\sin^2\theta_W^{{\rm eff}} = {s2w:.4f}$")
    for ch, col, mk, dx, lab in [("mumu", NAVY, "o", -0.04, r"OPAL $\mu\mu$"), ("tautau", PLUM, "D", 0.04, r"OPAL $\tau\tau$")]:
        d = data[data.channel == ch]
        ax.errorbar(d["sqrt_s_mean_GeV"] + dx, d["afb_corrected"], yerr=d["afb_stat_err"], fmt=mk, color=col,
                    ms=8 if mk == "o" else 7, elinewidth=2, capsize=0, label=lab, zorder=5)
    ax.set_xlabel(r"$\sqrt{s}$ (GeV)")
    ax.set_ylabel(r"$A_{\rm FB}$")
    ax.set_xlim(87.9, 94.6)
    ax.set_ylim(-0.45, 0.32)
    ax.legend(frameon=False, loc="upper left", fontsize=18, handletextpad=0.4)
    save(fig, "fig_afb_real")


def summary():
    # gamma/Z model, running-width convention: README results rows 5 (mumu)
    # and 10 (joint); (central, fit error MeV, syst error MeV)
    fig, axes = plt.subplots(2, 1, figsize=(10, 6.2))
    y = np.array([1, 0])
    labels = [r"$\mu^+\mu^-$ only", r"$q\bar q + \mu\mu + \tau\tau$"]
    data = {"mZ": ([91.1853, 91.1908], [11.9, 3.5], [7.5, 4.0], ccs.PDG_MZ_GEV, ccs.PDG_MZ_ERR_GEV, r"$M_Z$ (GeV)", (91.165, 91.207)),
            "gZ": ([2.4856, 2.5065], [19.5, 5.8], [13.5, 5.0], ccs.PDG_GAMMAZ_GEV, ccs.PDG_GAMMAZ_ERR_GEV, r"$\Gamma_Z$ (GeV)", (2.44, 2.535))}
    for ax, key in [(axes[0], "mZ"), (axes[1], "gZ")]:
        val, fit, mod, pdg, pdge, lab, lim = data[key]
        ax.axvspan(pdg - pdge, pdg + pdge, color="#E9D9D4", zorder=0)
        ax.axvline(pdg, color=WGREY, lw=1.5, ls=":")
        for yy, v, f, m in zip(y, val, fit, mod):
            tot = np.hypot(f, m) / 1000
            ax.plot([v - tot, v + tot], [yy, yy], color=ORANGE, lw=12, alpha=0.35, solid_capstyle="butt")
            ax.errorbar(v, yy, xerr=f / 1000, fmt="o", color=CORAL, ms=13, elinewidth=3.5, capsize=0)
        ax.set_xlim(*lim)
        ax.set_ylim(-0.7, 1.7)
        ax.set_xlabel(lab)
        ax.set_yticks(y, labels)
        ax.text(pdg + (lim[1] - lim[0]) * 0.015, 1.45, "PDG", color=WGREY, ha="left", fontsize=19)
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", length=0)
        ax.xaxis.set_major_locator(plt.MaxNLocator(5))
    save(fig, "fig_summary")


FIGURES = {f.__name__: f for f in [equations, theory_isr, theory_afb, channels, lineshape, budget,
                                   closure, pulls, afb_pull, afb_result, afb_real, summary]}

if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    names = sys.argv[1:] or list(FIGURES)
    unknown = [n for n in names if n not in FIGURES]
    if unknown:
        sys.exit(f"unknown figure(s) {unknown}; choose from {list(FIGURES)}")
    for name in names:
        FIGURES[name]()
