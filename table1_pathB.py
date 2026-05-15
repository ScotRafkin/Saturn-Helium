"""
Recompute Table 1 of Rafkin (2026) with the Path-B + Wcisło 2021 Eq. (49) budget:
ε_H2 = ε_CH4 = 0.0117 (= 1.2%; per revised Eq. 49 with 0.5% line-shape allocation),
instead of the illustrative 0.02 used in the original draft.

Uses the exact Eq. (29) propagation:
σ_fHe = (1-β)/(1+α+γ) × √[(1+γ)²(σP²/P² + σT²/T²) + ε_H2² + ε_CH4²γ²]

Conditions: T = 200 K, P = 1e4 Pa, σT = 0.1 K, σP/P = 0.001,
            γ = 0.004, β = 0.001.
"""
import math

# Path B + Wcisło 2021 values
eps_H2  = 0.0117  # was 0.020 in original Table 1; 0.011 under Path B + 1b;
                  # now 0.0117 with the line-shape allocation raised to 0.5%
                  # to accommodate the Wcisło 2021 H2-He coefficient.
eps_CH4 = 0.0117
sigT_T  = 0.1 / 200       # σT/T
sigP_P  = 0.001
gamma   = 0.004
beta    = 0.001

cases = [
    ('Lower bound', 0.04),
    ('Central',     0.10),
    ('Upper bound', 0.19),
]

print(f"{'Case':<13} {'α':>6} {'f_He':>8} {'σ_fHe':>8} {'% err':>8} {'-β':>8}")
print('-' * 60)
for name, alpha in cases:
    f_He = alpha * (1 - beta) / (1 + alpha + gamma)
    radicand = ((1+gamma)**2) * (sigP_P**2 + sigT_T**2) + eps_H2**2 + (eps_CH4**2)*(gamma**2)
    sig_fHe = (1 - beta)/(1 + alpha + gamma) * math.sqrt(radicand)
    pct_err = 100 * sig_fHe / f_He
    print(f"{name:<13} {alpha:>6.2f} {f_He:>8.4f} {sig_fHe:>8.4f} {pct_err:>7.1f}%  {-beta:>+7.3f}")

print()
print("Fixed sub-expressions under the square root (independent of α):")
print(f"  σP²/P²            = {sigP_P**2:.3e}")
print(f"  σT²/T²            = {sigT_T**2:.3e}")
print(f"  ε_H2²             = {eps_H2**2:.3e}")
print(f"  ε_CH4² · γ²       = {eps_CH4**2 * gamma**2:.3e}")
print(f"  Sum               = {sigP_P**2 + sigT_T**2 + eps_H2**2 + eps_CH4**2*gamma**2:.3e}")
print(f"  H2 variance share = {100*eps_H2**2 / (sigP_P**2 + sigT_T**2 + eps_H2**2 + eps_CH4**2*gamma**2):.2f}%")
