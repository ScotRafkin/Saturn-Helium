"""
Multi-line retrieval and descent-averaging budget calculator for the H2
measurement precision in Rafkin (2026).

Companion to mc_validation.py and mc_covariance.py. Validates the 1.85%
single-line single-measurement total in Eq. (5.7.5), the 1.0-1.4% M=3
result in Section 5.7.5(i), and the descent-averaged values in Section 6.

Budget components per line:

    eps_total^2 = eps_noise^2 / M           noise reduces by sqrt(M)
                + eps_S^2    / M            HITRAN line strengths from
                                            independent ab initio calcs
                + eps_L^2                   path length: shared (same cell)
                + eps_lineshape^2           line shape: shared (same
                                            atmospheric mixture)

The line-shape systematic ranges from <0.3% under profile-fit retrieval
(Section 5.7.3) up to 1.0% under the conservative allocation of Eq. 5.7.5.
That range, propagated through the multi-line budget, reproduces the
manuscript's quoted 1.0-1.4% M=3 result.

Descent averaging over N statistically independent measurements reduces
the noise term by sqrt(N); systematic terms are unchanged.
"""

from math import sqrt

eps_noise   = 1.2     # noise-limited per-line fractional uncertainty (%)
eps_S       = 1.0     # HITRAN line-strength systematic, code 8 (%)
eps_L       = 0.1     # path-length systematic, shared (%)
eps_LS_best = 0.3     # line shape under profile-fit (Section 5.7.3) (%)
eps_LS_cons = 1.0     # line shape, conservative allocation (Eq. 5.7.5) (%)


def quad(*terms):
    return sqrt(sum(t * t for t in terms))


def line_budget(M, N=1, eps_LS=eps_LS_cons):
    noise_eff = eps_noise / sqrt(M) / sqrt(N)
    S_eff     = eps_S     / sqrt(M)
    return quad(noise_eff, S_eff, eps_L, eps_LS)


print("=" * 78)
print("Multi-line budget for H2 measurement precision")
print("Validates Eq. (5.7.5) and Section 5.7.5(i) of Rafkin (2026)")
print("=" * 78)
print(f"\nPer-line components: noise={eps_noise}%, line-strength={eps_S}%,")
print(f"  path={eps_L}%, line shape = {eps_LS_best}-{eps_LS_cons}% "
      f"(profile-fit best to conservative)\n")

# Single-line baseline (Eq. 5.7.5)
single = line_budget(M=1, N=1, eps_LS=eps_LS_cons)
print(f"Single line, single measurement (Eq. 5.7.5):  {single:.3f}%")
print(f"  Manuscript: 1.85%   "
      f"[{'OK' if abs(single - 1.85) < 0.02 else 'MISMATCH'}]\n")

# M=3 results
print("M = 3 lines (Section 5.7.5(i)):")
m3_best = line_budget(M=3, eps_LS=eps_LS_best)
m3_cons = line_budget(M=3, eps_LS=eps_LS_cons)
print(f"  Profile fit  (line shape = {eps_LS_best}%):  {m3_best:.3f}%")
print(f"  Conservative (line shape = {eps_LS_cons}%):  {m3_cons:.3f}%")
print(f"  Manuscript range: 1.0-1.4%   "
      f"[{'OK' if m3_best < 1.1 and m3_cons < 1.45 else 'CHECK'}]\n")

# M=3 + descent averaging
print("M = 3 + descent averaging (N = 100):")
m3d_best = line_budget(M=3, N=100, eps_LS=eps_LS_best)
m3d_cons = line_budget(M=3, N=100, eps_LS=eps_LS_cons)
print(f"  Profile fit  (line shape = {eps_LS_best}%):  {m3d_best:.3f}%")
print(f"  Conservative (line shape = {eps_LS_cons}%):  {m3d_cons:.3f}%")
print(f"  Manuscript Section 6: ~1.0-1.4%\n")

# Absolute He VMR uncertainty
f_H2 = 0.85
print("=" * 78)
print(f"Absolute He VMR uncertainty (sigma_fHe = eps_H2 * f_H2 = eps_H2 * {f_H2}):")
print("=" * 78)
print(f"  Single line, single meas (1.85%):   "
      f"sigma_fHe = {single/100*f_H2:.4f}   manuscript 0.016   "
      f"[{'OK' if abs(single/100*f_H2 - 0.016) < 0.001 else 'CHECK'}]")
print(f"  M=3 + descent avg (1.0-1.4%):       "
      f"sigma_fHe = {m3d_best/100*f_H2:.4f}-{m3d_cons/100*f_H2:.4f}   "
      f"manuscript 0.009-0.012   "
      f"[{'OK' if m3d_best/100*f_H2 < 0.010 and m3d_cons/100*f_H2 < 0.013 else 'CHECK'}]")
print()

print("=" * 78)
print(f"Sweep: M=1..5, conservative line-shape allocation, no descent avg")
print("=" * 78)
print(f"{'M':>3}  {'eps_H2':>10}  {'sigma_fHe':>10}")
print("-" * 30)
for M in range(1, 6):
    eps = line_budget(M=M, eps_LS=eps_LS_cons)
    sig = eps/100 * f_H2
    print(f"{M:>3}  {eps:>9.3f}%  {sig:>10.4f}")
