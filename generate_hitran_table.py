"""
Generate Table 2 for the Saturn He VMR manuscript: HITRAN line parameters
for selected H2 2-0 electric-quadrupole transitions.

The script:
  1. Fetches H2 (molecule 45, isotopologue 1) lines from HITRAN in the
     4000-4800 cm^-1 region covering the 2-0 overtone band.
  2. Identifies the S(0), S(1), and Q(1) transitions by their rotational
     quantum-number assignments.
  3. Converts the HITRAN reference line strength S(296 K) to S(200 K) using
     the TIPS total internal partition function.
  4. Extracts the HITRAN uncertainty codes for line position and intensity.
  5. Reports self-broadening (H2-H2) coefficients.
  6. Emits the table in markdown, LaTeX (booktabs), and plain-text formats.

REQUIREMENTS
------------
This script requires HAPI (HITRAN Application Programming Interface).
Install one of these ways:

  Option A (recommended):
      pip install hitran-api

  Option B (manual):
      Download hapi.py from https://hitran.org/hapi/
      and place it in the same directory as this script.

The script must be able to reach hitran.org once to fetch the line list;
after that it caches locally in ./hitran_data and runs offline.

LIMITATIONS
-----------
HITRAN's H2 line file does not contain H2-He broadening parameters in the
standard 160-character .par record format. The comprehensive H2-He line-
shape dataset is published separately by Wcislo et al. (2021) as a set of
beyond-Voigt (Hartmann-Tran profile) parameters in supplementary tables:

    Wcislo P. et al. (2021). The first comprehensive dataset of
    beyond-Voigt line-shape parameters from ab initio quantum scattering
    calculations for the HITRAN database: He-perturbed H2 case study.
    JQSRT 260, 107477. doi:10.1016/j.jqsrt.2020.107477

Per HITRAN2020 (Section 2.45), the H2 self-broadening coefficients in the
.par file are from Wcislo et al. (2016) (iref code 2 for gamma_self) and
the line positions/intensities are from the HITRAN2012 compilation (iref
code 3). The air-broadening values are placeholders (H2 does not exist
in significant quantities in Earth's atmosphere).

This script reports gamma_self directly from the HITRAN file. It does
NOT attempt to assign gamma_{H2-He}, because converting the HTP parameters
of Wcislo et al. (2021) to a single Lorentzian-equivalent half-width
requires assumptions about the speed-dependent and Dicke-narrowing
contributions and is outside the scope of a simple parameter table.
Users who need a Lorentzian-equivalent gamma_{H2-He} should consult
Wcislo et al. (2021) directly.

USAGE
-----
    python generate_hitran_table.py

Outputs three files in the current directory:
    table2_hitran_parameters.md     (Markdown for the docx draft)
    table2_hitran_parameters.tex    (LaTeX booktabs for the journal)
    table2_hitran_parameters.txt    (Plain text for inspection)
"""

import os
import sys
import math
import re

# -----------------------------------------------------------------------------
# HAPI import with helpful error message
# -----------------------------------------------------------------------------
try:
    from hapi import (
        db_begin, fetch, getColumn, partitionSum, ISO,
        tableList,
    )
except ImportError:
    sys.exit(
        "ERROR: HAPI (HITRAN API) not found.\n\n"
        "Install via one of:\n"
        "   pip install hitran-api\n"
        "or download hapi.py from https://hitran.org/hapi/ and place it\n"
        "in the same directory as this script.\n"
    )


# -----------------------------------------------------------------------------
# Configuration
# -----------------------------------------------------------------------------
DB_FOLDER   = './hitran_data'
TABLE_NAME  = 'H2_2-0_band'
MOL_ID      = 45            # H2
ISO_ID      = 1             # main isotopologue (H2-16, i.e., 1H1H)
NU_MIN      = 4000.0        # cm^-1  (covers Q-, O-, S- branches of 2-0)
NU_MAX      = 4800.0
T_REF       = 296.0         # HITRAN reference temperature
T_TARGET    = 200.0         # Saturn TLS chamber temperature

# Physical constants
c2_cm_K = 1.4387768775039338    # h*c/k, units cm * K

# Saturn relevant composition
F_H2_SAT  = 0.85
F_HE_SAT  = 0.14

# Note: gamma_{H2-He} is NOT in the HITRAN .par file for H2 self-transitions.
# The comprehensive H2-He dataset is Wcislo et al. (2021), JQSRT 260, 107477,
# which reports beyond-Voigt (HTP) parameters rather than a single Lorentzian
# half-width. This script reports only gamma_self from HITRAN.


# -----------------------------------------------------------------------------
# Fetch HITRAN data (only if not already cached)
# -----------------------------------------------------------------------------
os.makedirs(DB_FOLDER, exist_ok=True)
db_begin(DB_FOLDER)

if TABLE_NAME not in tableList():
    print(f"Fetching H2 lines in {NU_MIN}-{NU_MAX} cm^-1 from HITRAN...")
    fetch(TABLE_NAME, MOL_ID, ISO_ID, NU_MIN, NU_MAX)
else:
    print(f"Using cached HITRAN data in {DB_FOLDER}/")


# -----------------------------------------------------------------------------
# Pull out the columns we need
# -----------------------------------------------------------------------------
nu          = getColumn(TABLE_NAME, 'nu')
sw_296      = getColumn(TABLE_NAME, 'sw')             # line strength at 296 K
elower      = getColumn(TABLE_NAME, 'elower')
gamma_self  = getColumn(TABLE_NAME, 'gamma_self')
gamma_air   = getColumn(TABLE_NAME, 'gamma_air')      # not physically relevant
n_air       = getColumn(TABLE_NAME, 'n_air')
ierr        = getColumn(TABLE_NAME, 'ierr')           # 6-char uncertainty
global_upper = getColumn(TABLE_NAME, 'global_upper_quanta')
global_lower = getColumn(TABLE_NAME, 'global_lower_quanta')
local_upper  = getColumn(TABLE_NAME, 'local_upper_quanta')
local_lower  = getColumn(TABLE_NAME, 'local_lower_quanta')


# -----------------------------------------------------------------------------
# Identify the S(0), S(1), Q(1) lines from quantum-number assignments
# -----------------------------------------------------------------------------
# For H2 in HITRAN, the local_lower quanta field contains the branch letter
# (S, Q, O), J", and a suffix ('q' = electric quadrupole, 'm' = magnetic
# dipole). The global quanta give v' and v"; the H2 2-0 overtone is v'=1,
# v"=0 in HITRAN's encoding.

def parse_local_lower(text):
    """Parse HITRAN H2 local_lower quanta: e.g. '     S  0q     ' -> ('S', 0, 'q')."""
    m = re.search(r'([SQOP])\s*(\d+)\s*([mqe]?)', str(text).strip())
    if m:
        return m.group(1), int(m.group(2)), m.group(3)
    return None, None, None


# Build a list of all parsed lines
all_lines = []
for i in range(len(nu)):
    v_upper_s = global_upper[i].strip()
    v_lower_s = global_lower[i].strip()
    v_upper = int(v_upper_s) if v_upper_s.isdigit() else None
    v_lower = int(v_lower_s) if v_lower_s.isdigit() else None

    # The H2 2-0 overtone band is v'=1, v"=0 in HITRAN global quanta encoding
    if v_upper != 1 or v_lower != 0:
        continue

    branch, J_lower, ttype = parse_local_lower(local_lower[i])
    if branch is None:
        continue

    # Keep only electric quadrupole transitions ('q')
    if ttype != 'q':
        continue

    label = f'{branch}({J_lower})'
    all_lines.append(dict(
        index=i, label=label, nu=nu[i], sw_296=sw_296[i],
        elower=elower[i], gamma_self=gamma_self[i], gamma_air=gamma_air[i],
        n_air=n_air[i], ierr=ierr[i],
        J_lower=J_lower,
    ))

print(f"\nFound {len(all_lines)} H2 2-0 lines in the search range.\n")
e_lbl = 'E"'
print(f"{'label':<8} {'nu (cm^-1)':>12} {'S(296K)':>12} {e_lbl:>10} "
      f"{'g_self':>10} {'ierr':>8}")
print('-' * 72)
for L in all_lines:
    print(f"{L['label']:<8} {L['nu']:12.4f} {L['sw_296']:12.3e} "
          f"{L['elower']:10.4f} {L['gamma_self']:10.5f} {str(L['ierr']):>8}")


# Select the three target lines
TARGET_LABELS = ['S(0)', 'S(1)', 'Q(1)']
selected = []
for tgt in TARGET_LABELS:
    matches = [L for L in all_lines if L['label'] == tgt]
    if not matches:
        print(f"WARNING: {tgt} not found in HITRAN output.")
        continue
    selected.append(matches[0])


# -----------------------------------------------------------------------------
# Temperature scaling: S(T_target) from S(T_ref) using TIPS partition function
# -----------------------------------------------------------------------------
# HITRAN-recommended formula:
#   S(T) = S(T_ref) * Q(T_ref)/Q(T) * exp(-c2*E"/T)/exp(-c2*E"/T_ref)
#                  * (1-exp(-c2*nu/T))/(1-exp(-c2*nu/T_ref))

Q_ref    = partitionSum(MOL_ID, ISO_ID, T_REF)
Q_target = partitionSum(MOL_ID, ISO_ID, T_TARGET)

def S_at_T(S_ref, nu0, E_lower, T, T_ref=T_REF):
    """HITRAN-style temperature scaling of integrated line strength."""
    boltz = math.exp(-c2_cm_K * E_lower / T) / math.exp(-c2_cm_K * E_lower / T_ref)
    stim  = ((1.0 - math.exp(-c2_cm_K * nu0 / T))
             / (1.0 - math.exp(-c2_cm_K * nu0 / T_ref)))
    return S_ref * (Q_ref / Q_target) * boltz * stim


for L in selected:
    L['sw_200'] = S_at_T(L['sw_296'], L['nu'], L['elower'], T_TARGET)
    L['wavelength_um'] = 1.0e4 / L['nu']
    # Uncertainty code for intensity is the 2nd character (index 1) of ierr
    ierr_str = str(L['ierr']).strip()
    if len(ierr_str) >= 2:
        L['intensity_unc_code'] = int(ierr_str[1])
    else:
        L['intensity_unc_code'] = None

    # HITRAN uncertainty code -> readable range mapping
    L['intensity_unc_text'] = {
        0: 'unreported', 1: 'default', 2: 'avg/est',
        3: '>= 20%', 4: '10-20%', 5: '5-10%',
        6: '2-5%', 7: '1-2%', 8: '< 1%', 9: 'very accurate',
    }.get(L['intensity_unc_code'], '?')


# -----------------------------------------------------------------------------
# Print summary and emit tables in three formats
# -----------------------------------------------------------------------------
print("\n" + "=" * 78)
print("Selected lines for Table 2 (T_target = {:.0f} K, T_ref = {:.0f} K):"
      .format(T_TARGET, T_REF))
print("=" * 78)
for L in selected:
    print(f"\n{L['label']}:")
    print(f"    nu_0           = {L['nu']:.4f} cm^-1  ({L['wavelength_um']:.4f} um)")
    print(f"    E\"             = {L['elower']:.3f} cm^-1")
    print(f"    S(296 K)       = {L['sw_296']:.3e} cm/molecule")
    print(f"    S(200 K)       = {L['sw_200']:.3e} cm/molecule")
    print(f"    gamma_self     = {L['gamma_self']:.5f} cm^-1/atm (HITRAN, Wcislo 2016)")
    print(f"    gamma_H2-He    = not in HITRAN .par; see Wcislo et al. 2021")
    print(f"    intensity unc. = code {L['intensity_unc_code']} "
          f"({L['intensity_unc_text']})")


# Markdown table
md_lines = []
md_lines.append('| Transition | $\\tilde\\nu_0$ (cm$^{-1}$) | $\\lambda$ ($\\mu$m) | '
                '$E\'\'$ (cm$^{-1}$) | $S(296\\,\\mathrm{K})$ | $S(200\\,\\mathrm{K})$ | '
                '$\\gamma_\\mathrm{self}$ | HITRAN code |')
md_lines.append('|---|---|---|---|---|---|---|---|')
for L in selected:
    md_lines.append(
        f"| {L['label']} "
        f"| {L['nu']:.4f} "
        f"| {L['wavelength_um']:.4f} "
        f"| {L['elower']:.3f} "
        f"| {L['sw_296']:.2e} "
        f"| {L['sw_200']:.2e} "
        f"| {L['gamma_self']:.4f} "
        f"| {L['intensity_unc_code']} ({L['intensity_unc_text']}) |"
    )
md_content = '\n'.join(md_lines) + '\n'
with open('table2_hitran_parameters.md', 'w') as f:
    f.write("**Table 2.** HITRAN parameters for the candidate H$_2$ 2-0 quadrupole\n")
    f.write("transitions. Line strengths in cm molecule$^{-1}$; self-broadening\n")
    f.write("coefficients in cm$^{-1}$/atm at 296 K (from Wcislo et al. 2016).\n")
    f.write("H$_2$-He broadening is not in the standard HITRAN .par file; see\n")
    f.write("Wcislo et al. (2021) for the beyond-Voigt parameter dataset.\n\n")
    f.write(md_content)


# LaTeX booktabs table
tex_lines = []
tex_lines.append(r"\begin{table}[h]")
tex_lines.append(r"\centering")
tex_lines.append(r"\caption{HITRAN parameters for the candidate H$_2$ 2--0 "
                 r"quadrupole transitions targeted in the present analysis. "
                 r"Line strengths in cm molecule$^{-1}$; self-broadening "
                 r"coefficients in cm$^{-1}$/atm at 296\,K (Wcis\l{}o et al.\ 2016). "
                 r"The HITRAN intensity uncertainty code follows the convention "
                 r"6 = 2--5\%, 7 = 1--2\%, 8 = 0.1--1\%. H$_2$--He broadening is "
                 r"not in the standard HITRAN .par file; the comprehensive "
                 r"beyond-Voigt dataset is given by Wcis\l{}o et al.\ (2021).}")
tex_lines.append(r"\label{tab:hitran_params}")
tex_lines.append(r"\begin{tabular}{lrrrrrrr}")
tex_lines.append(r"\toprule")
tex_lines.append(r"Transition & $\tilde\nu_0$ & $\lambda$ & $E''$ & "
                 r"$S$(296\,K) & $S$(200\,K) & "
                 r"$\gamma_\mathrm{self}$ & unc.\\")
tex_lines.append(r" & (cm$^{-1}$) & ($\mu$m) & (cm$^{-1}$) & "
                 r"(cm/mol.) & (cm/mol.) & "
                 r"(cm$^{-1}$/atm) & code\\")
tex_lines.append(r"\midrule")
for L in selected:
    tex_lines.append(
        f"{L['label']} & "
        f"{L['nu']:.4f} & "
        f"{L['wavelength_um']:.4f} & "
        f"{L['elower']:.3f} & "
        f"{L['sw_296']:.2e} & "
        f"{L['sw_200']:.2e} & "
        f"{L['gamma_self']:.4f} & "
        f"{L['intensity_unc_code']}"
        r" \\"
    )
tex_lines.append(r"\bottomrule")
tex_lines.append(r"\end{tabular}")
tex_lines.append(r"\end{table}")
with open('table2_hitran_parameters.tex', 'w') as f:
    f.write('\n'.join(tex_lines) + '\n')


# Plain text
with open('table2_hitran_parameters.txt', 'w') as f:
    f.write(f"Table 2. HITRAN parameters for H2 2-0 quadrupole transitions.\n")
    f.write(f"        T_ref = {T_REF} K, T_target = {T_TARGET} K, "
            f"isotopologue 1H1H.\n")
    f.write(f"        Line strengths in cm/molecule. "
            f"gamma_self in cm^-1/atm (Wcislo 2016).\n")
    f.write(f"        H2-He broadening: not in HITRAN .par; see Wcislo et al. 2021.\n\n")
    hdr_e = 'E" (cm^-1)'
    hdr = (f"{'Line':<6} {'nu (cm^-1)':>11} {'lam (um)':>9} {hdr_e:>11} "
           f"{'S(296K)':>11} {'S(200K)':>11} {'g_self':>9} "
           f"{'unc':>4}")
    f.write(hdr + '\n')
    f.write('-' * len(hdr) + '\n')
    for L in selected:
        f.write(
            f"{L['label']:<6} "
            f"{L['nu']:11.4f} "
            f"{L['wavelength_um']:9.4f} "
            f"{L['elower']:11.3f} "
            f"{L['sw_296']:11.3e} "
            f"{L['sw_200']:11.3e} "
            f"{L['gamma_self']:9.5f} "
            f"{L['intensity_unc_code']:>4}\n"
        )

print("\nWrote:")
print("    table2_hitran_parameters.md   (paste into docx)")
print("    table2_hitran_parameters.tex  (LaTeX/journal source)")
print("    table2_hitran_parameters.txt  (inspection)")
