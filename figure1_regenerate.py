"""
Regenerate Figure 1 of Rafkin (2026), "He VMR Uncertainty vs. He Volume
Mixing Ratio". Computes both the absolute random uncertainty sigma_f_He
and the fractional error 100 * sigma_f_He / f_He directly from
Eqs. (28) and (29) of the manuscript and plots them on dual y-axes.

Conditions are those given in Figure 1's caption / annotation:
    T = 200 K, P = 1e4 Pa, sigma_T = 0.1 K, sigma_P/P = 0.001,
    eps_H2 = eps_CH4 = 0.0117, gamma = 0.004, beta = 0.001.

    (Path B + Wcisło 2021 update: eps_H2 = 0.0117, reflecting the
    Eq. 49 budget of ~1.2% after the line-shape allocation was raised
    from 0.3% to 0.5% to maintain margin above the calculated ~0.30%
    worst-case bias.)

Saves vector PDF and SVG plus a high-DPI PNG.
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter, FormatStrFormatter

# ---------------------------------------------------------------------------
# Conditions (matching Figure 1 annotation)
# ---------------------------------------------------------------------------
T0       = 200.0
P0       = 1.0e4
sigma_T  = 0.1
sigma_P_over_P = 0.001
eps_H2   = 0.0117
eps_CH4  = 0.0117
gamma    = 0.004
beta     = 0.001

# ---------------------------------------------------------------------------
# Sweep f_He over 5%-20% range (figure x-axis)
# ---------------------------------------------------------------------------
f_He = np.linspace(0.05, 0.20, 301)

# Solve Eq. (28) for alpha given f_He:
#   f_He = alpha * (1-beta) / (1 + alpha + gamma)
#   ->  alpha = f_He * (1 + gamma) / (1 - beta - f_He)
alpha = f_He * (1.0 + gamma) / (1.0 - beta - f_He)

# Eq. (29): propagated random uncertainty
prefactor = (1.0 - beta) / (1.0 + alpha + gamma)
under_sqrt = (
    (1.0 + gamma) ** 2 * (sigma_P_over_P ** 2 + (sigma_T / T0) ** 2)
    + eps_H2 ** 2
    + eps_CH4 ** 2 * gamma ** 2
)
sigma_f_He = prefactor * np.sqrt(under_sqrt)

# Fractional (percent) error
pct_err = 100.0 * sigma_f_He / f_He

# Sanity check (Path B + Wcisło 2021 update):
#   f_He = 5%  -> sigma ~ 0.0111, pct ~ 22%
#   f_He = 20% -> sigma ~ 0.0094, pct ~ 5%
print("Sanity check vs. Path B + Wcisło 2021 Table 1:")
print(f"  f_He = 5%  : sigma = {np.interp(0.05, f_He, sigma_f_He):.4f}, "
      f"pct = {np.interp(0.05, f_He, pct_err):.1f}%")
print(f"  f_He = 20% : sigma = {np.interp(0.20, f_He, sigma_f_He):.4f}, "
      f"pct = {np.interp(0.20, f_He, pct_err):.1f}%")

# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------
fig, ax_pct = plt.subplots(figsize=(7.0, 4.5))
ax_rms = ax_pct.twinx()

# % error -- blue solid (left axis)
line_pct, = ax_pct.plot(
    f_He * 100.0, pct_err / 100.0,         # convert to fraction for PercentFormatter
    color='tab:blue', lw=2.0, ls='-',
    label='% error',
)
ax_pct.set_xlabel(r'He Volume Mixing Ratio $f_{\rm He}$ (%)')
ax_pct.set_ylabel(r'% Error ($\sigma_{f_{\rm He}}/f_{\rm He}\times 100$)',
                  color='tab:blue')
ax_pct.tick_params(axis='y', labelcolor='tab:blue')
ax_pct.xaxis.set_major_formatter(PercentFormatter(xmax=100, decimals=0))
ax_pct.yaxis.set_major_formatter(PercentFormatter(xmax=1.0, decimals=1))
ax_pct.set_xlim(5, 20)
ax_pct.set_ylim(0.04, 0.24)

# RMS sigma -- red dashed (right axis)
line_rms, = ax_rms.plot(
    f_He * 100.0, sigma_f_He,
    color='tab:red', lw=2.0, ls='--',
    label=r'RMS $\sigma(f_{\rm He})$',
)
ax_rms.set_ylabel(r'RMS Uncertainty $\sigma(f_{\rm He})$', color='tab:red')
ax_rms.tick_params(axis='y', labelcolor='tab:red')
ax_rms.yaxis.set_major_formatter(FormatStrFormatter('%.4f'))
ax_rms.set_ylim(0.0090, 0.0120)

# Title
ax_pct.set_title('He VMR Uncertainty vs. He Volume Mixing Ratio')

# Combined legend
ax_pct.legend(handles=[line_pct, line_rms],
              loc='upper right', frameon=True, framealpha=0.95)

# Conditions annotation box (Path B: eps_H2 = eps_CH4 = 1.6%)
cond_text = (
    r'$T = 200$ K   $|$   $P = 1\mathrm{e}{+}04$ Pa' '\n'
    r'$\sigma_T = 0.1$ K   $|$   $\sigma_P/P = 0.1\%$' '\n'
    r'$\epsilon_{\rm H_2} = 1.2\%$   $|$   $\epsilon_{\rm CH_4} = 1.2\%$' '\n'
    r'$\gamma = 0.004$   $|$   $\beta = 0.001$'
)
ax_pct.text(
    0.97, 0.62, cond_text,
    transform=ax_pct.transAxes,
    ha='right', va='top',
    fontsize=8.5,
    bbox=dict(boxstyle='round,pad=0.4', facecolor='white',
              edgecolor='0.7', alpha=0.95),
)

ax_pct.grid(True, alpha=0.3)
fig.tight_layout()

# Save vector and raster versions
for ext in ('pdf', 'svg', 'png'):
    out = f'figure1_he_vmr_uncertainty.{ext}'
    fig.savefig(out, dpi=300, bbox_inches='tight')
    print(f'  saved: {out}')

plt.close(fig)
