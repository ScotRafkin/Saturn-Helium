"""
Saturn Helium Volume Mixing Ratio Calculator
============================================
Computes f_He = 1 - k_B*T*(n_H2 + n_CH4)/P - beta
with full propagated uncertainty.

Input modes:
  - Number density mode: user enters n_H2 and n_CH4 in m^-3
  - Fractional abundance mode: user enters f_H2 and f_CH4 (dimensionless)

Outputs:
  f_He, n_He, sigma_f_He, and the complementary representation
  (if density was input -> also show fractions; if fractions -> also show densities)
"""

import tkinter as tk
from tkinter import ttk, font
import math

# ── Physical constant ──────────────────────────────────────────────────────
KB = 1.380649e-23  # J K^-1


# ── Core physics ──────────────────────────────────────────────────────────

def compute(T, P, n_H2, n_CH4, beta,
            sig_T, sig_P, sig_nH2_frac, sig_nCH4_frac):
    """
    All inputs in SI (T [K], P [Pa], n [m^-3], beta [dimensionless]).
    sig_nH2_frac, sig_nCH4_frac are fractional (e.g. 0.02 for 2%).
    Returns dict of results.
    """
    n_tot = P / (KB * T)

    # He number density (exact, ignoring n_trace beyond beta correction)
    n_He = n_tot - n_H2 - n_CH4 - beta * n_tot

    f_He  = n_He / n_tot
    f_H2  = n_H2 / n_tot
    f_CH4 = n_CH4 / n_tot

    S = n_H2 + n_CH4
    sig_nH2  = sig_nH2_frac  * n_H2
    sig_nCH4 = sig_nCH4_frac * n_CH4
    sig_P_abs = sig_P * P       # sig_P is fractional
    sig_T_abs = sig_T           # sig_T is absolute (K)

    # Propagated variance (exact, Eq. 19 of revised manuscript)
    var = (KB * T / P)**2 * (
        S**2 * (sig_P_abs**2 / P**2 + sig_T_abs**2 / T**2) +
        sig_nH2**2 + sig_nCH4**2
    )
    sig_f_He = math.sqrt(var)

    # n_He uncertainty via n_He = n_tot - n_H2 - n_CH4 - beta*n_tot
    # d(n_He)/d(P) = (1-beta)/kT,  d/dT = -P(1-beta)/(kT^2),
    # d/d(n_H2) = -1, d/d(n_CH4) = -1
    var_nHe = (
        ((1 - beta) / (KB * T))**2 * sig_P_abs**2 +
        (P * (1 - beta) / (KB * T**2))**2 * sig_T_abs**2 +
        sig_nH2**2 + sig_nCH4**2
    )
    sig_n_He = math.sqrt(var_nHe)

    return {
        "f_He":      f_He,
        "n_He":      n_He,
        "n_tot":     n_tot,
        "f_H2":      f_H2,
        "f_CH4":     f_CH4,
        "sig_f_He":  sig_f_He,
        "sig_n_He":  sig_n_He,
        "beta":      beta,
    }


# ── Formatting helpers ──────────────────────────────────────────────────────

def fmt_sci(val, sig=4):
    if val == 0:
        return "0"
    exp = int(math.floor(math.log10(abs(val))))
    mantissa = val / 10**exp
    return f"{mantissa:.{sig-1}f} \u00d7 10^{exp}"

def fmt_num(val, sig=5):
    if abs(val) < 1e-3 or abs(val) >= 1e5:
        return fmt_sci(val, sig)
    return f"{val:.{sig}g}"


# ── GUI ──────────────────────────────────────────────────────────────────────

class App(tk.Tk):

    # Colour palette — deep-space scientific instrument aesthetic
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

    def __init__(self):
        super().__init__()
        self.title("Saturn He VMR Calculator")
        self.configure(bg=self.BG)
        self.resizable(True, True)
        self.minsize(720, 820)

        self._mode = tk.StringVar(value="density")   # "density" or "fraction"
        self._build_ui()
        self._on_mode_change()

    # ── Layout ──────────────────────────────────────────────────────────────

    def _build_ui(self):
        # Outer padding frame
        outer = tk.Frame(self, bg=self.BG)
        outer.pack(fill="both", expand=True, padx=20, pady=16)

        # Title
        title_f = tk.Frame(outer, bg=self.BG)
        title_f.pack(fill="x", pady=(0, 16))
        tk.Label(title_f, text="He VMR", bg=self.BG, fg=self.ACCENT,
                 font=("Courier New", 26, "bold")).pack(side="left")
        tk.Label(title_f, text="  Saturn Helium Volume Mixing Ratio Calculator",
                 bg=self.BG, fg=self.SUBTEXT,
                 font=("Courier New", 11)).pack(side="left", pady=(8, 0))

        self._sep(outer)

        # Input mode toggle
        mode_f = tk.Frame(outer, bg=self.BG)
        mode_f.pack(fill="x", pady=(8, 4))
        tk.Label(mode_f, text="INPUT MODE", bg=self.BG, fg=self.SUBTEXT,
                 font=("Courier New", 9, "bold")).pack(side="left", padx=(0, 12))

        for label, val in [("Number Density  (m\u207b\u00b3)", "density"),
                            ("Fractional Abundance", "fraction")]:
            rb = tk.Radiobutton(
                mode_f, text=label, variable=self._mode, value=val,
                bg=self.BG, fg=self.TEXT, selectcolor=self.PANEL,
                activebackground=self.BG, activeforeground=self.ACCENT,
                font=("Courier New", 10),
                command=self._on_mode_change)
            rb.pack(side="left", padx=8)

        self._sep(outer)

        # Two-column input area
        cols = tk.Frame(outer, bg=self.BG)
        cols.pack(fill="x", pady=4)
        cols.columnconfigure(0, weight=1)
        cols.columnconfigure(1, weight=1)

        left  = self._panel(cols, "MEASURED QUANTITIES")
        left.grid(row=0, column=0, sticky="nsew", padx=(0, 8))
        right = self._panel(cols, "UNCERTAINTIES  (1\u03c3)")
        right.grid(row=0, column=1, sticky="nsew", padx=(8, 0))

        # ── Left panel ────────────────────────────────────────────────────
        self._T_var    = self._row(left, "Temperature  T",          "200",    "K")
        self._P_var    = self._row(left, "Pressure  P",             "1e4",    "Pa")

        # H2 row — label changes with mode
        self._nH2_label_var = tk.StringVar(value="n(H\u2082)")
        self._nH2_var  = self._row_dynlabel(left, self._nH2_label_var, "3.09e24", "m\u207b\u00b3")

        # CH4 row
        self._nCH4_label_var = tk.StringVar(value="n(CH\u2084)")
        self._nCH4_var = self._row_dynlabel(left, self._nCH4_label_var, "1.45e22", "m\u207b\u00b3")

        self._beta_var = self._row(left, "Trace gas VMR  \u03b2",        "0.001",  "")

        # ── Right panel ───────────────────────────────────────────────────
        self._sigT_var    = self._row(right, "\u03c3(T)   absolute",     "0.1",    "K")
        self._sigP_var    = self._row(right, "\u03c3(P)   fractional",   "0.001",  "")

        # \u03c3(H\u2082) sub-group: four components combined in quadrature per Eq. 49
        self._sub_header(right, "\u03c3(H\u2082) COMPONENTS  \u00b7  combined in quadrature")
        self._epsNoise_var = self._row(right, "  \u03b5_noise   (Eq. 43)",     "0.0033", "")
        self._epsS_var     = self._row(right, "  \u03b5_S       (HITRAN, c8)", "0.010", "")
        self._epsL_var     = self._row(right, "  \u03b5_L       (path)",       "0.001", "")
        self._epsLS_var    = self._row(right, "  \u03b5_lineshape (\u00a75.7)",     "0.005", "")
        self._sigH2_auto_var = tk.StringVar(value="0.01170")
        self._auto_row(right, "\u2192 \u03c3(H\u2082) total", self._sigH2_auto_var)

        # Live update: recompute total when any component changes
        for v in (self._epsNoise_var, self._epsS_var,
                  self._epsL_var, self._epsLS_var):
            v.trace_add("write", lambda *a: self._update_sigH2_auto())

        self._sigCH4_var  = self._row(right, "\u03c3(CH\u2084) fractional",  "0.02",   "")

        self._sep(outer)

        # Calculate button
        btn = tk.Button(
            outer, text="\u25b6  CALCULATE",
            bg=self.ACCENT, fg=self.BG,
            activebackground="#79b8ff", activeforeground=self.BG,
            font=("Courier New", 12, "bold"),
            bd=0, padx=24, pady=8, cursor="hand2",
            command=self._calculate)
        btn.pack(pady=10)

        self._sep(outer)

        # Results panel
        res_outer = self._panel(outer, "RESULTS")
        res_outer.pack(fill="x", pady=4)

        self._res_frame = res_outer
        self._result_rows = {}
        result_defs = [
            ("f_He",          "He volume mixing ratio",   self.ACCENT),
            ("sig_f_He",      "\u00b1 1\u03c3 random uncertainty",  self.WARN),
            ("beta_sys",      "Systematic bias  \u2212\u03b2",      self.WARN),
            ("n_He",          "He number density",        self.ACCENT2),
            ("sig_n_He",      "\u00b1 1\u03c3  n(He) uncertainty",  self.WARN),
            ("n_tot",         "Total number density",     self.SUBTEXT),
            ("f_H2_out",      "",                         self.SUBTEXT),  # dynamic label
            ("f_CH4_out",     "",                         self.SUBTEXT),
        ]
        for key, label, color in result_defs:
            row = tk.Frame(res_outer, bg=self.RESULT)
            row.pack(fill="x", pady=1)
            lbl_var = tk.StringVar(value=label)
            tk.Label(row, textvariable=lbl_var,
                     bg=self.RESULT, fg=self.SUBTEXT,
                     font=("Courier New", 10), width=34, anchor="w",
                     padx=10).pack(side="left")
            val_lbl = tk.Label(row, text="\u2014",
                               bg=self.RESULT, fg=color,
                               font=("Courier New", 11, "bold"),
                               anchor="e", padx=10)
            val_lbl.pack(side="right", fill="x", expand=True)
            self._result_rows[key] = (lbl_var, val_lbl)

        # Status bar
        self._status_var = tk.StringVar(value="Enter values and press CALCULATE")
        tk.Label(outer, textvariable=self._status_var,
                 bg=self.BG, fg=self.SUBTEXT,
                 font=("Courier New", 9)).pack(pady=(8, 0), anchor="w")

    # ── Widget helpers ─────────────────────────────────────────────────────

    def _panel(self, parent, title):
        frame = tk.Frame(parent, bg=self.PANEL, bd=0,
                         highlightbackground=self.BORDER,
                         highlightthickness=1)
        tk.Label(frame, text=title, bg=self.PANEL, fg=self.ACCENT,
                 font=("Courier New", 9, "bold"), padx=10, pady=6,
                 anchor="w").pack(fill="x")
        self._sep(frame, color=self.BORDER)
        return frame

    def _sep(self, parent, color=None):
        color = color or self.BORDER
        tk.Frame(parent, bg=color, height=1).pack(fill="x")

    def _row(self, parent, label, default, unit):
        """Standard label-entry-unit row. Returns StringVar."""
        f = tk.Frame(parent, bg=self.PANEL)
        f.pack(fill="x", pady=2, padx=8)
        tk.Label(f, text=label, bg=self.PANEL, fg=self.TEXT,
                 font=("Courier New", 10), width=24, anchor="w").pack(side="left")
        var = tk.StringVar(value=default)
        entry = tk.Entry(f, textvariable=var, width=14,
                         bg=self.ENTRY_BG, fg=self.ACCENT2,
                         insertbackground=self.ACCENT2,
                         font=("Courier New", 11), bd=0,
                         highlightbackground=self.BORDER,
                         highlightthickness=1, relief="flat")
        entry.pack(side="left", padx=4)
        tk.Label(f, text=unit, bg=self.PANEL, fg=self.SUBTEXT,
                 font=("Courier New", 9), width=5, anchor="w").pack(side="left")
        return var

    def _row_dynlabel(self, parent, label_var, default, unit_default):
        """Row with a dynamic label StringVar. Returns (entry_var, unit_var)."""
        f = tk.Frame(parent, bg=self.PANEL)
        f.pack(fill="x", pady=2, padx=8)
        tk.Label(f, textvariable=label_var, bg=self.PANEL, fg=self.TEXT,
                 font=("Courier New", 10), width=24, anchor="w").pack(side="left")
        var = tk.StringVar(value=default)
        entry = tk.Entry(f, textvariable=var, width=14,
                         bg=self.ENTRY_BG, fg=self.ACCENT2,
                         insertbackground=self.ACCENT2,
                         font=("Courier New", 11), bd=0,
                         highlightbackground=self.BORDER,
                         highlightthickness=1, relief="flat")
        entry.pack(side="left", padx=4)
        unit_var = tk.StringVar(value=unit_default)
        tk.Label(f, textvariable=unit_var, bg=self.PANEL, fg=self.SUBTEXT,
                 font=("Courier New", 9), width=5, anchor="w").pack(side="left")
        # store unit_var for mode switching
        if not hasattr(self, "_unit_vars"):
            self._unit_vars = {}
        return var, unit_var

    def _sub_header(self, parent, text):
        """Small section header inside a panel."""
        f = tk.Frame(parent, bg=self.PANEL)
        f.pack(fill="x", pady=(8, 2), padx=8)
        tk.Label(f, text=text, bg=self.PANEL, fg=self.SUBTEXT,
                 font=("Courier New", 8, "bold"), anchor="w").pack(fill="x")

    def _auto_row(self, parent, label, value_var):
        """Non-editable row that displays a computed value."""
        f = tk.Frame(parent, bg=self.PANEL)
        f.pack(fill="x", pady=(2, 6), padx=8)
        tk.Label(f, text=label, bg=self.PANEL, fg=self.ACCENT2,
                 font=("Courier New", 10, "bold"),
                 width=24, anchor="w").pack(side="left")
        tk.Label(f, textvariable=value_var, bg=self.RESULT, fg=self.ACCENT2,
                 font=("Courier New", 11, "bold"),
                 width=14, anchor="center",
                 padx=4, pady=2,
                 highlightbackground=self.BORDER,
                 highlightthickness=1, relief="flat").pack(side="left", padx=4)
        tk.Label(f, text="", bg=self.PANEL, width=5).pack(side="left")

    def _update_sigH2_auto(self):
        """Recompute and display \u03c3(H\u2082) total = RMS of components."""
        try:
            n = float(self._epsNoise_var.get())
            s = float(self._epsS_var.get())
            l = float(self._epsL_var.get())
            ls= float(self._epsLS_var.get())
            if min(n, s, l, ls) < 0:
                raise ValueError
            total = math.sqrt(n*n + s*s + l*l + ls*ls)
            self._sigH2_auto_var.set(f"{total:.5f}")
        except (ValueError, tk.TclError):
            self._sigH2_auto_var.set("\u2014")

    # ── Mode switching ─────────────────────────────────────────────────────

    def _on_mode_change(self):
        mode = self._mode.get()
        if mode == "density":
            self._nH2_label_var.set("n(H\u2082)")
            self._nCH4_label_var.set("n(CH\u2084)")
            self._nH2_var[1].set("m\u207b\u00b3")
            self._nCH4_var[1].set("m\u207b\u00b3")
            self._nH2_var[0].set("3.09e24")
            self._nCH4_var[0].set("1.45e22")
        else:
            self._nH2_label_var.set("f(H\u2082)")
            self._nCH4_label_var.set("f(CH\u2084)")
            self._nH2_var[1].set("")
            self._nCH4_var[1].set("")
            self._nH2_var[0].set("0.853")
            self._nCH4_var[0].set("0.004")

    # ── Calculation ────────────────────────────────────────────────────────

    def _get(self, var, name):
        try:
            return float(var.get().replace("\u00d7", "e").replace(" ", "").replace("^","e"))
        except ValueError:
            raise ValueError(f"Invalid value for {name}: '{var.get()}'")

    def _calculate(self):
        try:
            T    = self._get(self._T_var,   "T")
            P    = self._get(self._P_var,   "P")
            beta = self._get(self._beta_var,"\u03b2")

            sig_T   = self._get(self._sigT_var,   "\u03c3(T)")
            sig_P   = self._get(self._sigP_var,   "\u03c3(P) fractional")

            # \u03c3(H\u2082) components, combined in quadrature per Eq. 49
            eps_noise = self._get(self._epsNoise_var, "\u03b5_noise")
            eps_S     = self._get(self._epsS_var,     "\u03b5_S")
            eps_L     = self._get(self._epsL_var,     "\u03b5_L")
            eps_LS    = self._get(self._epsLS_var,    "\u03b5_lineshape")
            for name, v in [("\u03b5_noise", eps_noise), ("\u03b5_S", eps_S),
                            ("\u03b5_L", eps_L), ("\u03b5_lineshape", eps_LS)]:
                if v < 0:
                    raise ValueError(f"{name} must be non-negative")
            sig_nH2 = math.sqrt(eps_noise**2 + eps_S**2
                              + eps_L**2 + eps_LS**2)

            sig_nCH4= self._get(self._sigCH4_var, "\u03c3(CH\u2084) fractional")

            mode = self._mode.get()
            if mode == "density":
                n_H2  = self._get(self._nH2_var[0],  "n(H\u2082)")
                n_CH4 = self._get(self._nCH4_var[0], "n(CH\u2084)")
            else:
                f_H2  = self._get(self._nH2_var[0],  "f(H\u2082)")
                f_CH4 = self._get(self._nCH4_var[0], "f(CH\u2084)")
                n_tot_approx = P / (KB * T)
                n_H2  = f_H2  * n_tot_approx
                n_CH4 = f_CH4 * n_tot_approx

            # Validate
            if T <= 0:   raise ValueError("Temperature must be positive")
            if P <= 0:   raise ValueError("Pressure must be positive")
            if n_H2 < 0: raise ValueError("H\u2082 abundance must be non-negative")
            if n_CH4< 0: raise ValueError("CH\u2084 abundance must be non-negative")
            if not (0 <= beta < 1): raise ValueError("\u03b2 must be in [0, 1)")

            res = compute(T, P, n_H2, n_CH4, beta,
                          sig_T, sig_P, sig_nH2, sig_nCH4)

            self._display(res, mode)
            self._status_var.set("\u2713  Calculation complete")
            self._result_rows["f_He"][1].config(fg=self.ACCENT)

        except ValueError as e:
            self._status_var.set(f"\u2717   {e}")
            self._result_rows["f_He"][1].config(fg=self.ERROR, text="ERROR")

    def _display(self, r, mode):
        def pct(val, ref):
            """Return ' (X.XX%)' string if ref > 0, else ''."""
            if ref > 0:
                return f"  ({100 * abs(val) / abs(ref):.2f}%)"
            return ""

        def set_row(key, label, value, unit="", pct_str=""):
            lv, vl = self._result_rows[key]
            lv.set(label)
            display = fmt_num(value)
            if unit:
                display += f"  {unit}"
            if pct_str:
                display += pct_str
            vl.config(text=display)

        set_row("f_He",     "He volume mixing ratio  f_He",
                r["f_He"])
        set_row("sig_f_He", "\u00b1 1\u03c3 random uncertainty",
                r["sig_f_He"],
                pct_str=pct(r["sig_f_He"], r["f_He"]) + " of f_He")
        set_row("beta_sys", "Systematic bias  \u2212\u03b2",
                -r["beta"],
                pct_str=pct(r["beta"], r["f_He"]) + " of f_He")
        set_row("n_He",     "He number density  n(He)",
                r["n_He"],   "m\u207b\u00b3")
        set_row("sig_n_He", "\u00b1 1\u03c3  n(He) uncertainty",
                r["sig_n_He"], "m\u207b\u00b3",
                pct_str=pct(r["sig_n_He"], r["n_He"]) + " of n(He)")
        set_row("n_tot",    "Total number density  n_tot",
                r["n_tot"],  "m\u207b\u00b3")

        # Complementary outputs depending on input mode
        if mode == "density":
            # User gave densities → show fractions
            set_row("f_H2_out",  "H\u2082 volume mixing ratio  f_H2",  r["f_H2"])
            set_row("f_CH4_out", "CH\u2084 volume mixing ratio  f_CH4", r["f_CH4"])
        else:
            # User gave fractions → show densities
            n_H2  = r["f_H2"]  * r["n_tot"]
            n_CH4 = r["f_CH4"] * r["n_tot"]
            set_row("f_H2_out",  "H\u2082 number density  n(H\u2082)",  n_H2,  "m\u207b\u00b3")
            set_row("f_CH4_out", "CH\u2084 number density  n(CH\u2084)", n_CH4, "m\u207b\u00b3")


# ── Entry point ──────────────────────────────────────────────────────────────

if __name__ == "__main__":
    app = App()
    app.mainloop()
