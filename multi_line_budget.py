"""
Multi-line retrieval budget calculator for the H2 measurement precision in
Rafkin (2026), revised for Path B + Wcisło 2021 H2-He broadening update.

Companion to mc_validation.py and mc_covariance.py. Validates the 1.2%
single-line single-measurement total in Eq. (49) and the 0.8-1.1% M=3
range in Section 5.7.5(i) of Rafkin (2026).

Budget components per line:

    eps_total^2 = eps_noise^2 / M             noise reduces by sqrt(M)
                + eps_S^2    / M_eff_S        HITRAN line strengths;
                                              M_eff_S = M if intensities
                                              are independent across S(0),
                                              S(1), Q(1) ab initio calcs;
                                              M_eff_S = 1 if fully correlated
                + eps_L^2                     path length: shared (same cell)
                + eps_lineshape^2             line shape: shared (same
                                              atmospheric mixture)

The line-shape systematic is allocated conservatively at 0.5% in Eq. (49),
comfortably above the calculated ~0.30% worst-case bias from the Wcisło 2021
H2-He coefficient.

The M=3 range (0.8% to 1.1%) reported in the manuscript spans the two
limiting assumptions about HITRAN line-strength correlation across the
S(0), S(1), Q(1) transitions.
"""

from math import sqrt

eps_noise  = 0.33     # noise-limited per-line fractional uncertainty (%)
eps_S      = 1.0      # HITRAN line-strength systematic, code 8 (%)
eps_L      = 0.1      # path-length systematic, shared (%)
eps_LS     = 0.5      # line-shape allocation in Eq. (49) (%)
                       # (was 0.3% under Path B + 1b; raised to 0.5% to
                       # provide margin above the ~0.30% worst-case bias
                       # from Wcisło 2021 H2-He coefficient)


def quad(*terms):
    return sqrt(sum(t * t for t in terms))


def line_budget(M, N=1, eps_S_effective=None):
    """Total eps_H2 for M lines, N descent averages.

    If eps_S_effective is None, treats HITRAN line strengths as independent
    across transitions (reduces by 1/sqrt(M)).
    If eps_S_effective = eps_S, treats them as fully correlated
    (no reduction).
    """
    noise_eff = eps_noise / sqrt(M) / sqrt(N)
    if eps_S_effective is None:
        S_eff = eps_S / sqrt(M)
    else:
        S_eff = eps_S_effective
    return quad(noise_eff, S_eff, eps_L, eps_LS)


print("=" * 78)
print("Multi-line budget for H2 measurement precision")
print("Validates Eq. (49) and Section 5.7.5(i) of Rafkin (2026)")
print("Path B + Wcisło 2021 update")
print("=" * 78)
print(f"\nPer-line components: noise={eps_noise}%, line-strength={eps_S}%,")
print(f"  path={eps_L}%, line-shape allocation={eps_LS}%\n")

# Single-line baseline (Eq. 49)
single = line_budget(M=1, N=1)
print(f"Single line, single measurement (Eq. 49):  {single:.3f}%")
print(f"  Manuscript: 1.2%   "
      f"[{'OK' if abs(single - 1.17) < 0.05 else 'MISMATCH'}]\n")

# M=3 results — range across correlation assumptions
print("M = 3 lines (Section 5.7.5(i)):")
m3_indep = line_budget(M=3, eps_S_effective=None)        # independent
m3_corr  = line_budget(M=3, eps_S_effective=eps_S)        # fully correlated
print(f"  HITRAN intensities independent (lower):  {m3_indep:.3f}%")
print(f"  HITRAN intensities correlated  (upper):  {m3_corr:.3f}%")
print(f"  Manuscript range: 0.8-1.1%   "
      f"[{'OK' if m3_indep < 0.9 and m3_corr > 1.0 and m3_corr < 1.2 else 'CHECK'}]\n")

# Absolute He VMR uncertainty
f_H2 = 0.85
print("=" * 78)
print(f"Absolute He VMR uncertainty (sigma_fHe = eps_H2 * f_H2 = eps_H2 * {f_H2}):")
print("=" * 78)
print(f"  Single line, single meas (1.2%):    "
      f"sigma_fHe = {single/100*f_H2:.4f}   manuscript 0.010   "
      f"[{'OK' if abs(single/100*f_H2 - 0.010) < 0.001 else 'CHECK'}]")
print(f"  M=3 multi-line (0.8-1.1%):          "
      f"sigma_fHe = {m3_indep/100*f_H2:.4f}-{m3_corr/100*f_H2:.4f}   "
      f"manuscript 0.007-0.009   "
      f"[{'OK' if m3_indep/100*f_H2 < 0.008 and m3_corr/100*f_H2 < 0.010 else 'CHECK'}]")
print()

print("=" * 78)
print(f"Sweep: M=1..5, both correlation assumptions")
print("=" * 78)
print(f"{'M':>3}  {'indep eps':>10}  {'corr eps':>10}  "
      f"{'indep σ_fHe':>12}  {'corr σ_fHe':>12}")
print("-" * 60)
for M in range(1, 6):
    e_indep = line_budget(M=M)
    e_corr  = line_budget(M=M, eps_S_effective=eps_S)
    s_indep = e_indep/100 * f_H2
    s_corr  = e_corr/100 * f_H2
    print(f"{M:>3}  {e_indep:>9.3f}%  {e_corr:>9.3f}%  "
          f"{s_indep:>12.4f}  {s_corr:>12.4f}")
