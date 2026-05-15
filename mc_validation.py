"""
Monte Carlo validation of the analytical first-order error propagation
for the He VMR retrieval in Rafkin (2026).

Validates Eq. (19) of the manuscript by comparing analytical sigma_f_He
to the standard deviation of N_MC samples drawn from independent
Gaussian distributions in P, T, n_H2, n_CH4.

For the three representative cases of Table 1:
    - Lower bound  : alpha = n_He/n_H2 = 0.04
    - Central      : alpha = 0.10
    - Upper bound  : alpha = 0.19

with sounding conditions T = 200 K, P = 1e4 Pa, sigma_T = 0.1 K,
sigma_P/P = 0.001, eps_H2 = eps_CH4 = 0.0117, gamma = 0.004, beta = 0.001.

(eps_H2 reflects the Path B + Wcisło 2021 budget Eq. 49:
 sqrt(0.33% noise + 1.0% line strength + 0.1% path + 0.5% line shape) = 1.17%.
 Original draft used 0.02 throughout.)
"""

import numpy as np
import matplotlib.pyplot as plt
from scipy import stats

# ---------------------------------------------------------------------------
# Constants and nominal sounding conditions
# ---------------------------------------------------------------------------
k_B = 1.380649e-23          # J / K (CODATA)

T0       = 200.0            # K     (chamber temperature)
P0       = 1.0e4            # Pa    (regulated chamber pressure, 0.1 bar)
sigma_T  = 0.1              # K
sigma_P  = 0.001 * P0       # 0.1% fractional pressure precision
eps_H2   = 0.0117           # 1.17% total fractional H2 number density
                             # precision (Eq. 49)
eps_CH4  = 0.0117           # same; CH4 contribution negligible regardless
gamma    = 0.004            # n_CH4 / n_H2
beta     = 0.001            # trace gas VMR

# Three He-abundance cases bracketing the plausible Saturn range
alphas  = [0.04,           0.10,      0.19]
labels  = ['Lower bound', 'Central', 'Upper bound']

N_MC    = 100_000
RNG_SEED = 20260507        # reproducibility


# ---------------------------------------------------------------------------
# Analytical relations from the manuscript
# ---------------------------------------------------------------------------
def f_He_hat(P, T, n_H2, n_CH4):
    """Eq. (9): the measured (uncorrected) f_He estimate."""
    return 1.0 - (k_B * T / P) * (n_H2 + n_CH4)


def sigma_analytical(P, T, n_H2, n_CH4, sP, sT, eH2, eCH4):
    """Eq. (19): first-order propagated random uncertainty on f_He_hat."""
    S = n_H2 + n_CH4
    return (k_B * T / P) * np.sqrt(
        S * S * (sP * sP / (P * P) + sT * sT / (T * T))
        + eH2 * eH2 * n_H2 * n_H2
        + eCH4 * eCH4 * n_CH4 * n_CH4
    )


def variance_components(P, T, n_H2, n_CH4, sP, sT, eH2, eCH4):
    """Return the four variance contributions of Eqs. (20)-(23)."""
    f_H2  = k_B * T * n_H2  / P
    f_CH4 = k_B * T * n_CH4 / P
    V_P   = f_H2 ** 2 * (sP * sP) / (P * P) + f_CH4 ** 2 * (sP * sP) / (P * P)
    # NB: derivation in paper groups (n_H2 + n_CH4) under sigma_P and sigma_T.
    # Equivalent form using f_H2 + f_CH4:
    V_P   = (f_H2 + f_CH4) ** 2 * (sP * sP) / (P * P)
    V_T   = (f_H2 + f_CH4) ** 2 * (sT * sT) / (T * T)
    V_H2  = eH2 * eH2 * f_H2 * f_H2
    V_CH4 = eCH4 * eCH4 * f_CH4 * f_CH4
    return V_P, V_T, V_H2, V_CH4


# ---------------------------------------------------------------------------
# Driver: run Monte Carlo for all three cases
# ---------------------------------------------------------------------------
rng = np.random.default_rng(RNG_SEED)
results = []

for alpha, label in zip(alphas, labels):
    # Nominal n_H2 and n_CH4 from Eq. (27) and gamma definition
    n_H2_0  = P0 * (1.0 - beta) / (k_B * T0 * (1.0 + alpha + gamma))
    n_CH4_0 = gamma * n_H2_0

    # True f_He (Eq. 28) and uncorrected estimate
    f_He_true     = alpha * (1.0 - beta) / (1.0 + alpha + gamma)
    f_He_hat_nom  = f_He_hat(P0, T0, n_H2_0, n_CH4_0)

    # Analytical sigma
    sig_an = sigma_analytical(P0, T0, n_H2_0, n_CH4_0,
                              sigma_P, sigma_T, eps_H2, eps_CH4)

    # Variance components (used to confirm V_H2 dominance)
    V_P, V_T, V_H2, V_CH4 = variance_components(
        P0, T0, n_H2_0, n_CH4_0, sigma_P, sigma_T, eps_H2, eps_CH4)
    V_total = V_P + V_T + V_H2 + V_CH4

    # Monte Carlo samples
    P_s    = rng.normal(P0,    sigma_P,             N_MC)
    T_s    = rng.normal(T0,    sigma_T,             N_MC)
    nH2_s  = rng.normal(n_H2_0,  eps_H2  * n_H2_0,  N_MC)
    nCH4_s = rng.normal(n_CH4_0, eps_CH4 * n_CH4_0, N_MC)

    f_He_s = f_He_hat(P_s, T_s, nH2_s, nCH4_s)

    sig_mc   = float(np.std(f_He_s, ddof=1))
    mean_mc  = float(np.mean(f_He_s))
    skew_mc  = float(stats.skew(f_He_s))
    kurt_mc  = float(stats.kurtosis(f_He_s))   # excess kurtosis
    rel_err  = (sig_mc - sig_an) / sig_an * 100.0

    results.append(dict(
        alpha=alpha, label=label,
        n_H2=n_H2_0, n_CH4=n_CH4_0,
        f_He_true=f_He_true, f_He_hat_nom=f_He_hat_nom,
        sigma_analytical=sig_an, sigma_MC=sig_mc,
        mean_MC=mean_mc, rel_err_pct=rel_err,
        skew=skew_mc, ex_kurt=kurt_mc,
        V_P=V_P, V_T=V_T, V_H2=V_H2, V_CH4=V_CH4, V_total=V_total,
        samples=f_He_s,
    ))

# ---------------------------------------------------------------------------
# Tabular summary
# ---------------------------------------------------------------------------
print("=" * 82)
print(f"Monte Carlo validation of Eq. (19), N = {N_MC:,} trials, seed = {RNG_SEED}")
print(f"Conditions: T = {T0} K, P = {P0:.0f} Pa, sigma_T = {sigma_T} K, "
      f"sigma_P/P = {sigma_P/P0:.3f}")
print(f"            eps_H2 = {eps_H2}, eps_CH4 = {eps_CH4}, "
      f"gamma = {gamma}, beta = {beta}")
print("=" * 82)
print()
print(f"{'Case':<14} {'alpha':>6} {'f_He(true)':>11} {'sig(anal)':>11} "
      f"{'sig(MC)':>11} {'rel.err':>10} {'skew':>8} {'ex.kurt':>8}")
print("-" * 82)
for r in results:
    print(f"{r['label']:<14} {r['alpha']:>6.2f} {r['f_He_true']:>11.5f} "
          f"{r['sigma_analytical']:>11.5f} {r['sigma_MC']:>11.5f} "
          f"{r['rel_err_pct']:>+9.3f}% {r['skew']:>+8.4f} {r['ex_kurt']:>+8.4f}")
print()

# Variance budget for the central case
print("Variance budget (central case, alpha = 0.10):")
print("-" * 56)
r = results[1]
total = r['V_total']
print(f"  V_P    : {r['V_P']:.4e}   ({100*r['V_P']/total:5.2f}% of total)")
print(f"  V_T    : {r['V_T']:.4e}   ({100*r['V_T']/total:5.2f}% of total)")
print(f"  V_H2   : {r['V_H2']:.4e}   ({100*r['V_H2']/total:5.2f}% of total)")
print(f"  V_CH4  : {r['V_CH4']:.4e}   ({100*r['V_CH4']/total:5.2f}% of total)")
print(f"  Total  : {total:.4e}")
print(f"  sqrt   : {np.sqrt(total):.5f}  (cf. analytical sigma above)")
print()

# ---------------------------------------------------------------------------
# Figure: MC histograms vs Gaussian with analytical sigma
# ---------------------------------------------------------------------------
fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2), sharey=False)
for ax, r in zip(axes, results):
    ax.hist(r['samples'], bins=80, density=True,
            color='steelblue', alpha=0.55, edgecolor='none',
            label=f"MC ({N_MC:,} trials)")
    # Overlay Gaussian using analytical sigma centred on f_He_hat_nominal
    xx = np.linspace(r['f_He_hat_nom'] - 5*r['sigma_analytical'],
                     r['f_He_hat_nom'] + 5*r['sigma_analytical'], 600)
    g  = (1.0 / (r['sigma_analytical'] * np.sqrt(2*np.pi))) \
         * np.exp(-0.5 * ((xx - r['f_He_hat_nom']) / r['sigma_analytical'])**2)
    ax.plot(xx, g, color='crimson', lw=2.0,
            label=r"Gaussian($\hat f_{\rm He},\,\sigma_{\rm anal}$)")
    ax.axvline(r['f_He_true'], color='black', ls=':', lw=1.0,
               label=r"$f_{\rm He}$ (true)")
    ax.set_title(f"{r['label']}: $\\alpha$ = {r['alpha']:.2f}\n"
                 f"$\\sigma_{{\\rm anal}}$ = {r['sigma_analytical']:.5f},  "
                 f"$\\sigma_{{\\rm MC}}$ = {r['sigma_MC']:.5f}\n"
                 f"rel. err = {r['rel_err_pct']:+.3f}%",
                 fontsize=10)
    ax.set_xlabel(r"$\hat f_{\rm He}$ (uncorrected)")
    ax.set_ylabel("probability density")
    ax.legend(loc='upper left', fontsize=8, framealpha=0.85)
    ax.grid(True, alpha=0.3)

fig.suptitle("Monte Carlo validation of analytical error propagation "
             "(Rafkin 2026, Eq. 19)", fontsize=12, y=1.02)
fig.tight_layout()
out_png = "mc_validation.png"
fig.savefig(out_png, dpi=180, bbox_inches='tight')
print(f"Figure saved: {out_png}")

# ---------------------------------------------------------------------------
# Optional: text suitable for inclusion in revised Section 4.2
# ---------------------------------------------------------------------------
print()
print("Suggested text for Section 4.2 (Monte Carlo validation):")
print("-" * 72)
print(
    f"As an independent check on the linear (first-order) error propagation\n"
    f"of Eq. (19), a Monte Carlo simulation with N = {N_MC:,} trials was\n"
    f"performed for each of the three representative cases of Table 1. P, T,\n"
    f"n(H2), and n(CH4) were sampled from independent Gaussian distributions\n"
    f"at the assumed 1-sigma values. The resulting standard deviations of\n"
    f"f_He agree with the analytical values to within "
    f"{max(abs(r['rel_err_pct']) for r in results):.2f}% in relative\n"
    f"terms, the sample distributions are well approximated as Gaussian\n"
    f"(skewness < {max(abs(r['skew']) for r in results):.3f}, excess kurtosis\n"
    f"< {max(abs(r['ex_kurt']) for r in results):.3f} in all three cases),\n"
    f"and no significant non-Gaussian tails are present. The first-order\n"
    f"approximation is therefore well justified at the operating point."
)
