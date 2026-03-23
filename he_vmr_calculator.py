"""
Saturn Helium Volume Mixing Ratio Calculator
============================================
Computes f_He = 1 - k_B*T*(n_H2 + n_CH4)/P - beta
with full propagated uncertainty.

Input modes:
  - Number density mode: user enters n_H2 and n_CH4 in m^-3
  - Fractional abundance mode: user enters f_H2 and f_CH4 (dimensionless)

TLS Noise Estimation panel computes the noise-limited and total fractional
uncertainty on n(H2) from first principles, correctly accounting for the
distinction between integrated absorbance A_int (cm^-1) and peak absorbance
A_peak (dimensionless), and for sqrt(N) improvement from scan averaging:

    A_int   = S(T) * n_H2 * L                      [cm^-1]
    phi(v0) = sqrt(ln2/pi) / delta_nu_D             [cm]   (Gaussian peak)
    A_peak  = A_int * phi(v0)                        [dimensionless]
    eps_noise = delta_min / (A_peak * sqrt(N))
    eps_total = sqrt(eps_noise^2 + (sigma_S/S)^2 + (sigma_L/L)^2)

The computed eps_total can be auto-filled into the sigma(H2) fractional
uncertainty field for use in the He VMR error propagation.

Key equations (paper Section 5, eqs 33-44):
    f_He = 1 - (k_B T / P)(n_H2 + n_CH4) - beta                   [eq 7]
    sigma_fHe = (k_B T / P) * sqrt( S^2*(sigP^2/P^2 + sigT^2/T^2)
                + eps_H2^2*n_H2^2 + eps_CH4^2*n_CH4^2 )            [eq 19]
"""

import tkinter as tk
from tkinter import ttk
import math

# ── Physical constants ────────────────────────────────────────────────────────
KB    = 1.380649e-23   # J K^-1 (Boltzmann)
R_GAS = 8.314          # J mol^-1 K^-1 (molar gas constant)
C_CGS = 2.998e10       # cm s^-1 (speed of light)


# ── Core physics: He VMR and uncertainty ─────────────────────────────────────

def compute(T, P, n_H2, n_CH4, beta,
            sig_T, sig_P, sig_nH2_frac, sig_nCH4_frac):
    """
    Compute f_He and propagated uncertainties.

    All inputs in SI (T [K], P [Pa], n [m^-3], beta [dimensionless]).
    sig_T is absolute (K); sig_P, sig_nH2_frac, sig_nCH4_frac are fractional.
    Returns dict of results.
    """
    n_tot = P / (KB * T)

    n_He  = n_tot - n_H2 - n_CH4 - beta * n_tot
    f_He  = n_He  / n_tot
    f_H2  = n_H2  / n_tot
    f_CH4 = n_CH4 / n_tot

    S         = n_H2 + n_CH4
    sig_nH2   = sig_nH2_frac  * n_H2
    sig_nCH4  = sig_nCH4_frac * n_CH4
    sig_P_abs = sig_P * P         # sig_P entered as fractional
    sig_T_abs = sig_T             # sig_T entered as absolute (K)

    # Propagated variance – eq (19) of paper
    kToverP = KB * T / P
    var = kToverP**2 * (
        S**2 * (sig_P_abs**2 / P**2 + sig_T_abs**2 / T**2) +
        sig_nH2**2 + sig_nCH4**2
    )
    sig_f_He = math.sqrt(var)

    # Individual variance contributions for budget display
    vP   = (kToverP * S * sig_P_abs / P)**2
    vT   = (kToverP * S * sig_T_abs / T)**2
    vH2  = (kToverP * sig_nH2)**2
    vCH4 = (kToverP * sig_nCH4)**2

    # n_He uncertainty
    var_nHe = (
        ((1 - beta) / (KB * T))**2       * sig_P_abs**2 +
        (P * (1 - beta) / (KB * T**2))**2 * sig_T_abs**2 +
        sig_nH2**2 + sig_nCH4**2
    )
    sig_n_He = math.sqrt(var_nHe)

    return {
        "f_He":     f_He,
        "n_He":     n_He,
        "n_tot":    n_tot,
        "f_H2":     f_H2,
        "f_CH4":    f_CH4,
        "sig_f_He": sig_f_He,
        "sig_n_He": sig_n_He,
        "beta":     beta,
        "vP":   vP,   "vT":   vT,
        "vH2":  vH2,  "vCH4": vCH4,
        "vTot": var,
    }


# ── TLS noise estimation ─────────────────────────────────────────────────────

def compute_tls_noise(delta_min, N, S_H2_cgs, n_H2_cgs, L_cm,
                      T, nu0_cgs, M_mol, sig_S_frac, sig_L_frac):
    """
    Compute the noise-limited and total fractional uncertainty on n(H2)
    from TLS/WMS instrument parameters.

    Parameters (all CGS unless noted):
        delta_min  : per-scan minimum detectable peak absorbance [dimensionless]
        N          : number of averaged scans
        S_H2_cgs   : HITRAN integrated line strength  [cm molecule^-1]
        n_H2_cgs   : H2 number density                [cm^-3]
        L_cm       : optical path length              [cm]
        T          : temperature                      [K]
        nu0_cgs    : line-centre wavenumber            [cm^-1]
        M_mol      : molar mass of H2                 [kg mol^-1]
        sig_S_frac : fractional uncertainty on line strength
        sig_L_frac : fractional uncertainty on path length

    Returns dict with intermediate and final quantities.
    """
    # Integrated absorbance  A_int = S * n * L   [cm^-1]
    A_int = S_H2_cgs * n_H2_cgs * L_cm

    # Doppler HWHM  delta_nu_D = (nu0/c) * sqrt(2 R T ln2 / M)  [cm^-1]
    v_th_cgs = math.sqrt(2 * R_GAS * T * math.log(2) / M_mol) * 100.0
    delta_nu_D = (nu0_cgs / C_CGS) * v_th_cgs

    # Peak of normalised Gaussian line shape  phi(nu0) = sqrt(ln2/pi) / delta_nu_D  [cm]
    phi_peak = math.sqrt(math.log(2) / math.pi) / delta_nu_D

    # Peak (dimensionless) absorbance  A_peak = A_int * phi(nu0)
    A_peak = A_int * phi_peak

    # Noise-limited fractional uncertainty (N averaged scans)
    # eps_noise = delta_min / (A_peak * sqrt(N))
    eps_noise = delta_min / (A_peak * math.sqrt(N))

    # Total fractional uncertainty (noise + line-strength + path-length)
    eps_total = math.sqrt(eps_noise**2 + sig_S_frac**2 + sig_L_frac**2)

    return {
        "A_int":      A_int,
        "delta_nu_D": delta_nu_D,
        "phi_peak":   phi_peak,
        "A_peak":     A_peak,
        "eps_noise":  eps_noise,
        "eps_total":  eps_total,
    }


# ── Formatting helpers ────────────────────────────────────────────────────────

def fmt_sci(val, sig=4):
    if val == 0:
        return "0"
    exp = int(math.floor(math.log10(abs(val))))
    mantissa = val / 10**exp
    return f"{mantissa:.{sig-1}f} × 10^{exp}"

def fmt_num(val, sig=5):
    if abs(val) < 1e-3 or abs(val) >= 1e5:
        return fmt_sci(val, sig)
    return f"{val:.{sig}g}"

def fmt_pct(val, decimals=3):
    return f"{val*100:.{decimals}f}%"


# ── GUI ───────────────────────────────────────────────────────────────────────

class App(tk.Tk):

    # Colour palette
    BG       = "#0d1117"
    PANEL    = "#161b22"
    BORDER   = "#30363d"
    ACCENT   = "#58a6ff"
    ACCENT2  = "#3fb950"
    WARN     = "#f0883e"
    ERROR    = "#f85149"
    TEXT     = "#e6edf3"
    SUBTEXT  = "#8b949e"
    ENTRY_BG = "#0d1117"
    RESULT   = "#1c2128"
    TLS_BG   = "#161d27"

    def __init__(self):
        super().__init__()
        self.title("Saturn He VMR Calculator")
        self.configure(bg=self.BG)
        self.resizable(True, True)
        self.minsize(760, 900)

        self._mode = tk.StringVar(value="density")
        self._build_ui()
        self._on_mode_change()

    # ── Layout ────────────────────────────────────────────────────────────────

    def _build_ui(self):
        outer = tk.Frame(self, bg=self.BG)
        outer.pack(fill="both", expand=True, padx=20, pady=16)

        # Title
        title_f = tk.Frame(outer, bg=self.BG)
        title_f.pack(fill="x", pady=(0, 14))
        tk.Label(title_f, text="He VMR", bg=self.BG, fg=self.ACCENT,
                 font=("Courier New", 26, "bold")).pack(side="left")
        tk.Label(title_f, text="  Saturn Helium Volume Mixing Ratio Calculator",
                 bg=self.BG, fg=self.SUBTEXT,
                 font=("Courier New", 11)).pack(side="left", pady=(8, 0))

        self._sep(outer)

        # Mode toggle
        mode_f = tk.Frame(outer, bg=self.BG)
        mode_f.pack(fill="x", pady=(8, 4))
        tk.Label(mode_f, text="INPUT MODE", bg=self.BG, fg=self.SUBTEXT,
                 font=("Courier New", 9, "bold")).pack(side="left", padx=(0, 12))
        for label, val in [("Number Density  (m⁻³)", "density"),
                            ("Fractional Abundance",  "fraction")]:
            tk.Radiobutton(
                mode_f, text=label, variable=self._mode, value=val,
                bg=self.BG, fg=self.TEXT, selectcolor=self.PANEL,
                activebackground=self.BG, activeforeground=self.ACCENT,
                font=("Courier New", 10),
                command=self._on_mode_change).pack(side="left", padx=8)

        self._sep(outer)

        # ── Two-column input ──────────────────────────────────────────────────
        cols = tk.Frame(outer, bg=self.BG)
        cols.pack(fill="x", pady=4)
        cols.columnconfigure(0, weight=1)
        cols.columnconfigure(1, weight=1)

        left  = self._panel(cols, "MEASURED QUANTITIES")
        left.grid(row=0, column=0, sticky="nsew", padx=(0, 8))
        right = self._panel(cols, "UNCERTAINTIES  (1σ)")
        right.grid(row=0, column=1, sticky="nsew", padx=(8, 0))

        # Left panel
        self._T_var    = self._row(left, "Temperature  T",   "200",    "K")
        self._P_var    = self._row(left, "Pressure  P",      "1e4",    "Pa")
        self._nH2_label_var  = tk.StringVar(value="n(H₂)")
        self._nCH4_label_var = tk.StringVar(value="n(CH₄)")
        self._nH2_var  = self._row_dynlabel(left, self._nH2_label_var,  "3.09e24", "m⁻³")
        self._nCH4_var = self._row_dynlabel(left, self._nCH4_label_var, "1.45e22", "m⁻³")
        self._beta_var = self._row(left, "Trace gas VMR  β", "0.001",  "")

        # Right panel
        self._sigT_var   = self._row(right, "σ(T)   absolute",    "0.1",   "K")
        self._sigP_var   = self._row(right, "σ(P)   fractional",  "0.001", "")
        self._sigH2_var  = self._row(right, "σ(H₂)  fractional", "0.023", "")
        self._sigCH4_var = self._row(right, "σ(CH₄) fractional", "0.02",  "")

        tk.Label(right, text="σ(H₂) can be auto-filled from TLS panel below",
                 bg=self.PANEL, fg=self.SUBTEXT,
                 font=("Courier New", 8), padx=8, anchor="w").pack(fill="x", pady=(2, 4))

        self._sep(outer)

        # ── TLS Noise Estimation panel ────────────────────────────────────────
        tls_outer = self._panel(outer, "TLS NOISE ESTIMATION  (optional – computes σ(H₂) from instrument parameters)")
        tls_outer.pack(fill="x", pady=4)

        tls_cols = tk.Frame(tls_outer, bg=self.PANEL)
        tls_cols.pack(fill="x", padx=8, pady=4)
        tls_cols.columnconfigure(0, weight=1)
        tls_cols.columnconfigure(1, weight=1)

        tls_left  = tk.Frame(tls_cols, bg=self.PANEL)
        tls_left.grid(row=0, column=0, sticky="nsew", padx=(0, 12))
        tls_right = tk.Frame(tls_cols, bg=self.PANEL)
        tls_right.grid(row=0, column=1, sticky="nsew")

        # TLS inputs – left column
        tk.Label(tls_left, text="INSTRUMENT PARAMETERS",
                 bg=self.PANEL, fg=self.ACCENT,
                 font=("Courier New", 8, "bold"), anchor="w").pack(fill="x", pady=(0, 4))
        self._dmin_var  = self._row(tls_left, "δ_min  per scan",        "1e-4",   "")
        self._N_var     = self._row(tls_left, "N  averaged scans",       "100",    "")
        self._L_var     = self._row(tls_left, "L  path length",          "1000",   "cm")
        self._S_var     = self._row(tls_left, "S(H₂)  line strength",    "1e-26",  "cm/mol")
        self._nu0_var   = self._row(tls_left, "ν₀  line centre",         "4712.9", "cm⁻¹")
        self._M_var     = self._row(tls_left, "M(H₂)  molar mass",       "0.002016","kg/mol")

        # TLS inputs – right column
        tk.Label(tls_right, text="CALIBRATION UNCERTAINTIES",
                 bg=self.PANEL, fg=self.ACCENT,
                 font=("Courier New", 8, "bold"), anchor="w").pack(fill="x", pady=(0, 4))
        self._sigS_var  = self._row(tls_right, "σ(S)/S  line strength",  "0.02",  "")
        self._sigL_var  = self._row(tls_right, "σ(L)/L  path length",    "0.001", "")

        # TLS computed outputs
        tls_res = tk.Frame(tls_outer, bg=self.PANEL)
        tls_res.pack(fill="x", padx=8, pady=(0, 6))

        self._tls_result_rows = {}
        tls_defs = [
            ("A_int",      "A_int  integrated absorbance",          "—",  "cm⁻¹"),
            ("delta_nu_D", "Δν_D   Doppler HWHM",                   "—",  "cm⁻¹"),
            ("phi_peak",   "φ(ν₀)  peak line shape",                "—",  "cm"),
            ("A_peak",     "A_peak  peak absorbance",                "—",  ""),
            ("eps_noise",  "ε_noise  (N scans)",                     "—",  ""),
            ("eps_total",  "ε_total  (noise ⊕ cal.)",                "—",  ""),
        ]
        self._sep(tls_outer, color=self.BORDER)
        for key, label, default, unit in tls_defs:
            row = tk.Frame(tls_outer, bg=self.RESULT)
            row.pack(fill="x", pady=1, padx=0)
            tk.Label(row, text=label, bg=self.RESULT, fg=self.SUBTEXT,
                     font=("Courier New", 9), width=36, anchor="w",
                     padx=10).pack(side="left")
            val_lbl = tk.Label(row, text=default, bg=self.RESULT, fg=self.ACCENT2,
                               font=("Courier New", 10, "bold"), anchor="e", padx=6)
            val_lbl.pack(side="left")
            tk.Label(row, text=unit, bg=self.RESULT, fg=self.SUBTEXT,
                     font=("Courier New", 9), padx=4, anchor="w").pack(side="left")
            self._tls_result_rows[key] = val_lbl

        # TLS buttons
        btn_f = tk.Frame(tls_outer, bg=self.PANEL)
        btn_f.pack(pady=6)
        tk.Button(btn_f, text="▶  Compute TLS Noise",
                  bg=self.ACCENT2, fg=self.BG,
                  activebackground="#52d668", activeforeground=self.BG,
                  font=("Courier New", 10, "bold"),
                  bd=0, padx=16, pady=6, cursor="hand2",
                  command=self._compute_tls).pack(side="left", padx=6)
        tk.Button(btn_f, text="↗  Apply ε_total → σ(H₂)",
                  bg=self.ACCENT, fg=self.BG,
                  activebackground="#79b8ff", activeforeground=self.BG,
                  font=("Courier New", 10, "bold"),
                  bd=0, padx=16, pady=6, cursor="hand2",
                  command=self._apply_eps_total).pack(side="left", padx=6)

        self._tls_eps_total = None   # stores last computed eps_total for apply button
        self._tls_status_var = tk.StringVar(value="")
        tk.Label(tls_outer, textvariable=self._tls_status_var,
                 bg=self.PANEL, fg=self.SUBTEXT,
                 font=("Courier New", 8)).pack(pady=(0, 4))

        self._sep(outer)

        # ── Calculate button ──────────────────────────────────────────────────
        btn = tk.Button(
            outer, text="▶  CALCULATE  He VMR",
            bg=self.ACCENT, fg=self.BG,
            activebackground="#79b8ff", activeforeground=self.BG,
            font=("Courier New", 12, "bold"),
            bd=0, padx=24, pady=8, cursor="hand2",
            command=self._calculate)
        btn.pack(pady=10)

        self._sep(outer)

        # ── Results panel ─────────────────────────────────────────────────────
        res_outer = self._panel(outer, "RESULTS")
        res_outer.pack(fill="x", pady=4)
        self._result_rows = {}
        result_defs = [
            ("f_He",     "He volume mixing ratio  f_He",   self.ACCENT),
            ("sig_f_He", "± 1σ random uncertainty",         self.WARN),
            ("beta_sys", "Systematic bias  −β",             self.WARN),
            ("n_He",     "He number density  n(He)",        self.ACCENT2),
            ("sig_n_He", "± 1σ  n(He) uncertainty",         self.WARN),
            ("n_tot",    "Total number density  n_tot",     self.SUBTEXT),
            ("f_H2_out",  "",                               self.SUBTEXT),
            ("f_CH4_out", "",                               self.SUBTEXT),
            ("budget",   "Variance budget  H₂/CH₄/P/T",    self.SUBTEXT),
        ]
        for key, label, color in result_defs:
            row = tk.Frame(res_outer, bg=self.RESULT)
            row.pack(fill="x", pady=1)
            lbl_var = tk.StringVar(value=label)
            tk.Label(row, textvariable=lbl_var,
                     bg=self.RESULT, fg=self.SUBTEXT,
                     font=("Courier New", 10), width=36, anchor="w",
                     padx=10).pack(side="left")
            val_lbl = tk.Label(row, text="—",
                               bg=self.RESULT, fg=color,
                               font=("Courier New", 12, "bold"),
                               anchor="e", padx=10)
            val_lbl.pack(side="right")
            self._result_rows[key] = (lbl_var, val_lbl)

        # Status
        self._status_var = tk.StringVar(value="Enter values and press CALCULATE")
        tk.Label(outer, textvariable=self._status_var,
                 bg=self.BG, fg=self.SUBTEXT,
                 font=("Courier New", 9)).pack(pady=(8, 0), anchor="w")

    # ── Widget helpers ────────────────────────────────────────────────────────

    def _panel(self, parent, title):
        frame = tk.Frame(parent, bg=self.PANEL, bd=0,
                         highlightbackground=self.BORDER, highlightthickness=1)
        tk.Label(frame, text=title, bg=self.PANEL, fg=self.ACCENT,
                 font=("Courier New", 9, "bold"), padx=10, pady=6,
                 anchor="w").pack(fill="x")
        self._sep(frame, color=self.BORDER)
        return frame

    def _sep(self, parent, color=None):
        tk.Frame(parent, bg=color or self.BORDER, height=1).pack(fill="x")

    def _row(self, parent, label, default, unit):
        f = tk.Frame(parent, bg=self.PANEL)
        f.pack(fill="x", pady=2, padx=8)
        tk.Label(f, text=label, bg=self.PANEL, fg=self.TEXT,
                 font=("Courier New", 10), width=24, anchor="w").pack(side="left")
        var = tk.StringVar(value=default)
        tk.Entry(f, textvariable=var, width=14,
                 bg=self.ENTRY_BG, fg=self.ACCENT2,
                 insertbackground=self.ACCENT2,
                 font=("Courier New", 11), bd=0,
                 highlightbackground=self.BORDER,
                 highlightthickness=1, relief="flat").pack(side="left", padx=4)
        tk.Label(f, text=unit, bg=self.PANEL, fg=self.SUBTEXT,
                 font=("Courier New", 9), width=7, anchor="w").pack(side="left")
        return var

    def _row_dynlabel(self, parent, label_var, default, unit_default):
        f = tk.Frame(parent, bg=self.PANEL)
        f.pack(fill="x", pady=2, padx=8)
        tk.Label(f, textvariable=label_var, bg=self.PANEL, fg=self.TEXT,
                 font=("Courier New", 10), width=24, anchor="w").pack(side="left")
        var = tk.StringVar(value=default)
        tk.Entry(f, textvariable=var, width=14,
                 bg=self.ENTRY_BG, fg=self.ACCENT2,
                 insertbackground=self.ACCENT2,
                 font=("Courier New", 11), bd=0,
                 highlightbackground=self.BORDER,
                 highlightthickness=1, relief="flat").pack(side="left", padx=4)
        unit_var = tk.StringVar(value=unit_default)
        tk.Label(f, textvariable=unit_var, bg=self.PANEL, fg=self.SUBTEXT,
                 font=("Courier New", 9), width=5, anchor="w").pack(side="left")
        return var, unit_var

    # ── Mode switching ────────────────────────────────────────────────────────

    def _on_mode_change(self):
        mode = self._mode.get()
        if mode == "density":
            self._nH2_label_var.set("n(H₂)")
            self._nCH4_label_var.set("n(CH₄)")
            self._nH2_var[1].set("m⁻³")
            self._nCH4_var[1].set("m⁻³")
            self._nH2_var[0].set("3.09e24")
            self._nCH4_var[0].set("1.45e22")
        else:
            self._nH2_label_var.set("f(H₂)")
            self._nCH4_label_var.set("f(CH₄)")
            self._nH2_var[1].set("")
            self._nCH4_var[1].set("")
            self._nH2_var[0].set("0.853")
            self._nCH4_var[0].set("0.004")

    # ── Parsing ───────────────────────────────────────────────────────────────

    def _get(self, var, name):
        try:
            return float(var.get().strip().replace("×","e").replace(" ","").replace("^","e"))
        except ValueError:
            raise ValueError(f"Invalid value for {name}: '{var.get()}'")

    # ── TLS noise computation ─────────────────────────────────────────────────

    def _compute_tls(self):
        try:
            T       = self._get(self._T_var,    "T")
            P       = self._get(self._P_var,    "P")
            delta_min = self._get(self._dmin_var, "δ_min")
            N       = self._get(self._N_var,    "N")
            L_cm    = self._get(self._L_var,    "L")
            S_cgs   = self._get(self._S_var,    "S(H₂)")
            nu0     = self._get(self._nu0_var,  "ν₀")
            M       = self._get(self._M_var,    "M(H₂)")
            sig_S   = self._get(self._sigS_var, "σ(S)/S")
            sig_L   = self._get(self._sigL_var, "σ(L)/L")

            if N < 1:   raise ValueError("N must be ≥ 1")
            if L_cm <= 0: raise ValueError("L must be positive")
            if T <= 0:  raise ValueError("T must be positive")
            if P <= 0:  raise ValueError("P must be positive")

            # Derive n_H2_cgs from current mode inputs
            mode = self._mode.get()
            if mode == "density":
                n_H2_SI = self._get(self._nH2_var[0], "n(H₂)")
            else:
                f_H2  = self._get(self._nH2_var[0], "f(H₂)")
                n_tot = P / (KB * T)
                n_H2_SI = f_H2 * n_tot

            n_H2_cgs = n_H2_SI * 1e-6   # m^-3 → cm^-3

            tls = compute_tls_noise(delta_min, int(N), S_cgs, n_H2_cgs,
                                    L_cm, T, nu0, M, sig_S, sig_L)

            # Display intermediate results
            self._tls_result_rows["A_int"].config(
                text=f"{tls['A_int']:.3e}")
            self._tls_result_rows["delta_nu_D"].config(
                text=f"{tls['delta_nu_D']:.5f}")
            self._tls_result_rows["phi_peak"].config(
                text=f"{tls['phi_peak']:.2f}")
            self._tls_result_rows["A_peak"].config(
                text=f"{tls['A_peak']:.4e}")
            self._tls_result_rows["eps_noise"].config(
                text=f"{tls['eps_noise']*100:.3f}%")
            self._tls_result_rows["eps_total"].config(
                text=f"{tls['eps_total']*100:.3f}%",
                fg=self.WARN if tls['eps_total'] > 0.024 else self.ACCENT2)

            self._tls_eps_total = tls["eps_total"]
            self._tls_status_var.set(
                f"✓  ε_noise = {tls['eps_noise']*100:.2f}%   "
                f"ε_total = {tls['eps_total']*100:.2f}%   "
                f"(req. ≤ 2.4%)   "
                f"{'⚠  EXCEEDS REQUIREMENT' if tls['eps_total'] > 0.024 else '✓ Within requirement'}")

        except ValueError as e:
            self._tls_status_var.set(f"✗   {e}")

    def _apply_eps_total(self):
        if self._tls_eps_total is None:
            self._tls_status_var.set("✗   Run 'Compute TLS Noise' first")
            return
        self._sigH2_var.set(f"{self._tls_eps_total:.5f}")
        self._tls_status_var.set(
            f"✓  Applied ε_total = {self._tls_eps_total*100:.3f}% → σ(H₂) fractional")

    # ── He VMR calculation ────────────────────────────────────────────────────

    def _calculate(self):
        try:
            T    = self._get(self._T_var,    "T")
            P    = self._get(self._P_var,    "P")
            beta = self._get(self._beta_var, "β")
            sig_T    = self._get(self._sigT_var,   "σ(T)")
            sig_P    = self._get(self._sigP_var,   "σ(P) fractional")
            sig_nH2  = self._get(self._sigH2_var,  "σ(H₂) fractional")
            sig_nCH4 = self._get(self._sigCH4_var, "σ(CH₄) fractional")

            mode = self._mode.get()
            if mode == "density":
                n_H2  = self._get(self._nH2_var[0],  "n(H₂)")
                n_CH4 = self._get(self._nCH4_var[0], "n(CH₄)")
            else:
                f_H2  = self._get(self._nH2_var[0],  "f(H₂)")
                f_CH4 = self._get(self._nCH4_var[0], "f(CH₄)")
                n_tot_approx = P / (KB * T)
                n_H2  = f_H2  * n_tot_approx
                n_CH4 = f_CH4 * n_tot_approx

            if T <= 0:              raise ValueError("Temperature must be positive")
            if P <= 0:              raise ValueError("Pressure must be positive")
            if n_H2  < 0:          raise ValueError("H₂ abundance must be non-negative")
            if n_CH4 < 0:          raise ValueError("CH₄ abundance must be non-negative")
            if not (0 <= beta < 1): raise ValueError("β must be in [0, 1)")

            res = compute(T, P, n_H2, n_CH4, beta,
                          sig_T, sig_P, sig_nH2, sig_nCH4)
            self._display(res, mode)
            self._status_var.set("✓  Calculation complete")
            self._result_rows["f_He"][1].config(fg=self.ACCENT)

        except ValueError as e:
            self._status_var.set(f"✗   {e}")
            self._result_rows["f_He"][1].config(fg=self.ERROR, text="ERROR")

    def _display(self, r, mode):
        def set_row(key, label, value_str):
            lv, vl = self._result_rows[key]
            lv.set(label)
            vl.config(text=value_str)

        set_row("f_He",     "He volume mixing ratio  f_He",
                fmt_num(r["f_He"]))
        set_row("sig_f_He", "± 1σ random uncertainty",
                fmt_num(r["sig_f_He"]))
        set_row("beta_sys", "Systematic bias  −β",
                f"−{fmt_num(r['beta'])}")
        set_row("n_He",     "He number density  n(He)  [m⁻³]",
                fmt_sci(r["n_He"], 4))
        set_row("sig_n_He", "± 1σ  n(He) uncertainty  [m⁻³]",
                f"± {fmt_sci(r['sig_n_He'], 3)}")
        set_row("n_tot",    "Total number density  n_tot  [m⁻³]",
                fmt_sci(r["n_tot"], 4))

        if mode == "density":
            set_row("f_H2_out",  "H₂ volume mixing ratio  f(H₂)",
                    fmt_num(r["f_H2"]))
            set_row("f_CH4_out", "CH₄ volume mixing ratio  f(CH₄)",
                    fmt_num(r["f_CH4"]))
        else:
            n_H2  = r["f_H2"]  * r["n_tot"]
            n_CH4 = r["f_CH4"] * r["n_tot"]
            set_row("f_H2_out",  "H₂ number density  n(H₂)  [m⁻³]",
                    fmt_sci(n_H2, 4))
            set_row("f_CH4_out", "CH₄ number density  n(CH₄)  [m⁻³]",
                    fmt_sci(n_CH4, 4))

        # Variance budget
        if r["vTot"] > 0:
            ph2  = 100 * r["vH2"]  / r["vTot"]
            pch4 = 100 * r["vCH4"] / r["vTot"]
            pp   = 100 * r["vP"]   / r["vTot"]
            pt   = 100 * r["vT"]   / r["vTot"]
            set_row("budget", "Variance budget  H₂ / CH₄ / P / T",
                    f"{ph2:.1f}% / {pch4:.1f}% / {pp:.1f}% / {pt:.1f}%")


# ── Entry point ───────────────────────────────────────────────────────────────

if __name__ == "__main__":
    app = App()
    app.mainloop()
