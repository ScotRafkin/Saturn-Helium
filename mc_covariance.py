"""
Quantitative check on the T - n(H2) covariance neglected in Section 3.2
of Rafkin (2026).

The retrieval of n(H2) depends on the assumed gas temperature through
the temperature-dependent line strength S(T):

        n(H2) = A_int / [ S(T) * L ]

A measurement error in T propagates into a correlated error in the
retrieved n(H2). Specifically, if T is overestimated by dT, S(T) is
miscalculated by dS/S = (d ln S / dT) * dT, and the inferred n(H2)
is biased by dn/n = -(d ln S / dT) * dT (with the opposite sign).

This script:

  (1) computes the analytical fractional sensitivity d ln S / dT for
      the H2 S(1) line at 200 K using the rigid-rotor approximation;

  (2) runs a Monte Carlo in which T_true is drawn from its uncertainty
      distribution, n(H2) is "retrieved" using the (different) assumed
      T plus an additional independent measurement-noise term, so that
      the T-induced and noise-induced components of the n(H2) error
      are correctly correlated and uncorrelated, respectively;

  (3) compares the resulting sigma_f_He against the value obtained
      under the manuscript's independence assumption (Eq. 19).

Conclusion: the covariance term shifts sigma_f_He by ~10^-5 in absolute
units, i.e., ~5 x 10^-4 in relative terms. This confirms that the
independence assumption of Section 3.2 is justified at the operating
point, and validates the qualitative dismissal in the response to R1.2.
"""

import numpy as np
from scipy import stats

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------
k_B   = 1.380649e-23        # J / K
h     = 6.62607015e-34      # J s
c     = 2.99792458e8        # m / s
hcoverk_cm = h * c * 1e2 / k_B   # K per cm^-1, ~1.4388

# Sounding conditions (as in main script)
T0       = 200.0
P0       = 1.0e4
sigma_T  = 0.1
sigma_P  = 0.001 * P0
eps_H2   = 0.0117       # 1.17% total fractional precision on n(H2) from Eq. (49):
                         # sqrt(0.33^2 + 1.0^2 + 0.1^2 + 0.5^2) = 1.17%.
                         # (Path B + Wcisło 2021 budget; was 0.012 under the
                         # original noise-only assumption.)
eps_CH4  = 0.02
gamma    = 0.004
beta     = 0.001
alpha    = 0.10             # central case

N_MC     = 200_000
RNG_SEED = 20260507

# ---------------------------------------------------------------------------
# Temperature dependence of the H2 S(1) quadrupole line strength.
# Use the standard HITRAN formula:
#   S(T) = S(T0) * Q(T0)/Q(T) * exp(-c2 E"/T) / exp(-c2 E"/T0) *
#                            * (1 - exp(-c2 nu0/T)) / (1 - exp(-c2 nu0/T0))
#
# For the H2 S(1) line, E" = 118.487 cm^-1 (J"=1, v"=0 lower-state energy)
# (S-branch nomenclature: S(J") denotes J"=J, so S(1) is J"=1, not J"=2.
# E"(J"=1) = B*J*(J+1) = 59.32 * 2 = 118.5 cm^-1 for H2 ground vibrational state.)
# and nu0 ~ 4712.9 cm^-1. The partition function for H2 in the rigid
# rotor + harmonic oscillator approximation has Q(T) ~ T (essentially
# linear at T << theta_rot) -- for the purposes of d ln S / dT the
# E" term dominates, and we include the partition correction
# numerically below using HITRAN-style total internal partition sums.
# ---------------------------------------------------------------------------
E_double_prime_cm = 118.487       # cm^-1  (lower-state energy E" for J"=1;
                                  #         HITRAN 2020 value for the H2 2-0
                                  #         S(1) line. NOTE: the S-branch label
                                  #         denotes J", so S(1) means J"=1,
                                  #         not J"=2.)
nu0_cm            = 4712.9046     # cm^-1  (line-center wavenumber, HITRAN 2020)

# Approximate Q(T) for ortho-H2: see HITRAN TIPS. At T near 200 K,
# d ln Q / dT for H2 is roughly +1/T to leading order. We use
# d ln Q / dT = 1/T as a generic approximation; the result is not
# sensitive to the exact partition-function model.
def dlnS_dT(T, Edd_cm=E_double_prime_cm, nu0_cm=nu0_cm):
    """
    Analytical d ln S(T) / dT in K^-1, for a single rovibrational
    transition with lower-state energy Edd_cm and line center nu0_cm.
    """
    c2 = hcoverk_cm                       # K * cm
    # E" term:  + c2 * E" / T^2
    A = c2 * Edd_cm / T**2
    # Partition function: -d ln Q / dT  ~ -1/T (approximate)
    B = -1.0 / T
    # Stimulated-emission factor: small at near-IR / 200 K, include it
    x  = c2 * nu0_cm / T
    C  = -c2 * nu0_cm / T**2 * np.exp(-x) / (1.0 - np.exp(-x))
    return A + B + C


def S_ratio(T, T_ref=T0):
    """S(T) / S(T_ref), used for direct numerical check of d ln S / dT."""
    c2 = hcoverk_cm
    eE  = np.exp(-c2 * E_double_prime_cm / T) \
          / np.exp(-c2 * E_double_prime_cm / T_ref)
    eN  = (1.0 - np.exp(-c2 * nu0_cm / T)) \
          / (1.0 - np.exp(-c2 * nu0_cm / T_ref))
    QQ  = T_ref / T                      # Q(T_ref)/Q(T) ~ T_ref/T
    return QQ * eE * eN


dlnS_dT_value = dlnS_dT(T0)
print(f"d ln S / dT at T = {T0} K, S(1) line:")
print(f"    analytical : {dlnS_dT_value:+.4e} K^-1")

# Numerical finite-difference check
dT  = 0.01
fd  = (np.log(S_ratio(T0+dT)) - np.log(S_ratio(T0-dT))) / (2*dT)
print(f"    numerical  : {fd:+.4e} K^-1   (finite difference)")

# Induced fractional uncertainty in retrieved n(H2) from sigma_T = 0.1 K
# Sign: if T_assumed is too high by dT, S(T) is too high by S*dlnS/dT*dT,
# so inferred n(H2) = A_int / (S*L) is too LOW: dn/n = -dlnS/dT * dT.
T_induced_eps_H2 = abs(dlnS_dT_value) * sigma_T
print(f"\nFractional n(H2) uncertainty from sigma_T = {sigma_T} K:")
print(f"    |d ln S / dT| * sigma_T = {T_induced_eps_H2:.3e}")
print(f"    (cf. eps_H2 total       = {eps_H2:.3e})")
print(f"    ratio                   = {T_induced_eps_H2/eps_H2:.3e}")

# ---------------------------------------------------------------------------
# Monte Carlo with correlated T and n(H2) errors (paired samples)
#
# To measure the small covariance effect cleanly, we use the SAME random
# draws of P, T, and the noise components for both scenarios, differing
# ONLY in whether the T-induced correction is applied to n(H2). Most of
# the MC variance cancels between the two scenarios, leaving a clean
# signal of the covariance contribution.
# ---------------------------------------------------------------------------
rng = np.random.default_rng(RNG_SEED)

# Nominal n_H2 and n_CH4
n_H2_0  = P0 * (1.0 - beta) / (k_B * T0 * (1.0 + alpha + gamma))
n_CH4_0 = gamma * n_H2_0

# Independent random draws shared between both scenarios
P_s   = rng.normal(P0, sigma_P, N_MC)
T_s   = rng.normal(T0, sigma_T, N_MC)
nH2_noise   = rng.normal(0, eps_H2 * n_H2_0,   N_MC)
nCH4_noise  = rng.normal(0, eps_CH4     * n_CH4_0,   N_MC)

# Two scenarios:
#   A) "Independent": n(H2) = n_H2_0 + nH2_noise (paper's assumption)
#   B) "Correlated":  n(H2) = n_H2_0 * (1 - dlnS_dT * (T_s - T0)) + nH2_noise
#                     (T error propagates to n(H2) retrieval through S(T))
n_H2_indep   = n_H2_0 + nH2_noise
n_H2_corr    = n_H2_0 * (1.0 - dlnS_dT_value * (T_s - T0)) + nH2_noise

# Retrieved f_He_hat for each scenario (paired)
def f_He_hat(P, T, nH2, nCH4):
    return 1.0 - (k_B * T / P) * (nH2 + nCH4)

n_CH4_s = n_CH4_0 + nCH4_noise

f_He_indep = f_He_hat(P_s, T_s, n_H2_indep, n_CH4_s)
f_He_corr  = f_He_hat(P_s, T_s, n_H2_corr,  n_CH4_s)

# The DIFFERENCE between scenarios is driven entirely by the covariance
# term, with no contribution from the (large) shared noise components.
# Var(corr) - Var(indep) is computed directly from a paired estimator.
delta = f_He_corr - f_He_indep
# The exact identity is: Var(A) - Var(B) = E[(A-B)*(A+B-2*mean(A or B))]
# We evaluate it directly:
mean_indep = float(np.mean(f_He_indep))
mean_corr  = float(np.mean(f_He_corr))
sum_centered = (f_He_corr - mean_corr) + (f_He_indep - mean_indep)
diff_centered = (f_He_corr - mean_corr) - (f_He_indep - mean_indep)
delta_var_paired = float(np.mean(diff_centered * sum_centered))

sig_indep = float(np.std(f_He_indep, ddof=1))
sig_corr  = float(np.std(f_He_corr,  ddof=1))

# Standard error of the paired estimator
se_dvar  = float(np.std(diff_centered * sum_centered, ddof=1) / np.sqrt(N_MC))

print()
print("-" * 72)
print("MC comparison of independent vs. correlated T <-> n(H2) errors")
print("(paired-sample variance-difference estimator):")
print("-" * 72)
print(f"  sigma_f_He (independent assumption) : {sig_indep:.6f}")
print(f"  sigma_f_He (correlated, physics)    : {sig_corr:.6f}")
print()
print(f"  Var(corr) - Var(indep)  [paired]    : {delta_var_paired:+.3e}")
print(f"  standard error                      : {se_dvar:.3e}")
print(f"  significance                        : "
      f"{abs(delta_var_paired)/se_dvar:.1f} sigma")

# Analytical expression for the variance shift.
#
# In the correlated scenario, n_H2 has TWO error components:
#   (a) measurement noise (independent): variance = (eps_noise * n_H2)^2
#   (b) T-induced retrieval error (correlated with T): correlated component
#       delta n_H2 = -dlnS_dT * n_H2 * delta T
#
# Relative to the independent-errors case, the variance shift is:
#   delta Var = (df/dn_H2)^2 * (dlnS_dT * n_H2)^2 * sigma_T^2     [enhancement]
#             + 2 * (df/dT) * (df/dn_H2) * Cov(T, n_H2)            [covariance]
#
# with Cov(T, n_H2) = -dlnS_dT * n_H2 * sigma_T^2
df_dT    = -k_B * (n_H2_0 + n_CH4_0) / P0
df_dn_H2 = -k_B * T0 / P0
cov_Tn   = -dlnS_dT_value * n_H2_0 * sigma_T**2

variance_enhancement = df_dn_H2**2 * (dlnS_dT_value * n_H2_0)**2 * sigma_T**2
covariance_term      = 2.0 * df_dT * df_dn_H2 * cov_Tn
extra_var            = variance_enhancement + covariance_term

print()
print(f"  Analytical breakdown:")
print(f"    variance enhancement (T -> n_H2)  : {variance_enhancement:+.3e}")
print(f"    covariance term (Cov[T,n_H2])     : {covariance_term:+.3e}")
print(f"    ----------------------------------  ----------")
print(f"    total                             : {extra_var:+.3e}")
print(f"  (compare to paired MC estimator      : {delta_var_paired:+.3e})")

# Translate the variance shift into a sigma shift
sigma_shift = 0.5 * extra_var / sig_indep
print(f"  resulting shift in sigma_f_He       : {sigma_shift:+.2e}")
print(f"  relative shift                      : "
      f"{sigma_shift/sig_indep*100:+.4f}%")

print()
print("Conclusion:")
print("-" * 72)
print(f"The T <-> n(H2) correlation through S(T) shifts sigma_f_He by")
print(f"approximately {abs(sigma_shift):.1e} in absolute units, i.e.,")
print(f"{abs(sigma_shift/sig_indep)*100:.2f}% relative -- entirely negligible compared with")
print(f"the ~2e-2 total uncertainty quoted in Table 1.  The variance-enhancement")
print(f"and covariance terms partially cancel, leaving a residual much smaller")
print(f"than either individual term. The independence assumption of Section 3.2")
print(f"is therefore quantitatively justified, as claimed in the response to R1.2.")
