"""
Determinate Beam Analysis
===============================
Output:
  * Loading diagram (loads + reactions + dimensions)
  * SFD, BMD, AFD
  * Zero shear force points  (V = 0  -> local max/min bending moment)
  * Zero bending moment points (M = 0 -> point of contraflexure)
  * Slope & deflection by DOUBLE INTEGRATION (Macaulay's method)
    -> equations of M(x), EI*theta(x), EI*y(x) with constants C1, C2
  * Elastic curve + Max/Min report with positions

Beams : 'simple' (pin at xa, roller at xb; overhang allowed),
        'cantilever_left', 'cantilever_right'
Loads : add_point(P,pos)   P>0 downward  [kN]
        add_udl(w,a,b)     w>0 downward  [kN/m]
        add_uvl(w1,w2,a,b) linearly varying load
        add_moment(C,pos)  C>0 clockwise [kN.m]
        add_axial(F,pos)   F>0 to the right [kN]
Units : kN, m, kN.m, EI in kN.m^2
Signs : V +ve = clockwise shear, M +ve = sagging, N +ve = tension,
        y +ve = upward (deflection downward is negative)
"""

import numpy as np
import matplotlib.pyplot as plt

EPS = 1e-9


def _pw(x, a, m):
    """Macaulay bracket <x-a>^m"""
    return np.where(x >= a, (x - a) ** m, 0.0)


class Beam:
    def __init__(self, L, support="simple", EI=1.0, xa=None, xb=None):
        self.L = float(L)
        self.support = support
        self.EI = float(EI)
        if support == "simple":
            self.xa = 0.0 if xa is None else float(xa)
            self.xb = self.L if xb is None else float(xb)
            if not (0 <= self.xa < self.xb <= self.L):
                raise ValueError("Need 0 <= xa < xb <= L")
        elif support not in ("cantilever_left", "cantilever_right"):
            raise ValueError("Unknown support type")
        self.point, self.dist, self.couples, self.axial = [], [], [], []

    # ------------------------------------------------------------ loads
    def add_point(self, P, pos):
        self.point.append((float(P), float(pos)))

    def add_udl(self, w, a, b):
        self.dist.append((float(w), float(w), float(a), float(b)))

    def add_uvl(self, w1, w2, a, b):
        self.dist.append((float(w1), float(w2), float(a), float(b)))

    def add_moment(self, C, pos):
        self.couples.append((float(C), float(pos)))

    def add_axial(self, F, pos):
        self.axial.append((float(F), float(pos)))

    # ---------------------------------------------------------- statics
    def _reactions(self):
        P_tot = sum(P for P, _ in self.point)
        M0 = sum(P * p for P, p in self.point)
        for w1, w2, a, b in self.dist:
            l = b - a
            k = (w2 - w1) / l
            F = w1 * l + k * l * l / 2
            M0 += a * F + w1 * l * l / 2 + k * l ** 3 / 3
            P_tot += F
        C_tot = sum(C for C, _ in self.couples)
        H = -sum(F for F, _ in self.axial)

        self.rf, self.rc, self.rh = [], [], []
        self.reactions = {}
        self.rea_draw = []  # (kind, value, pos)
        if self.support == "simple":
            Rb = (M0 + C_tot - P_tot * self.xa) / (self.xb - self.xa)
            Ra = P_tot - Rb
            self.rf = [(Ra, self.xa), (Rb, self.xb)]
            self.rh = [(H, self.xa)]
            self.reactions = {f"Ry @x={self.xa:g} (pin)": Ra,
                              f"Rx @x={self.xa:g} (pin)": H,
                              f"Ry @x={self.xb:g} (roller)": Rb}
            self.rea_draw = [("V", Ra, self.xa), ("V", Rb, self.xb),
                             ("H", H, self.xa)]
        else:
            pos = 0.0 if self.support == "cantilever_left" else self.L
            Mccw = M0 + C_tot - (P_tot * pos)
            self.rf = [(P_tot, pos)]
            self.rc = [(-Mccw, pos)]
            self.rh = [(H, pos)]
            self.reactions = {f"Ry @x={pos:g} (fixed)": P_tot,
                              f"Rx @x={pos:g} (fixed)": H,
                              f"M  @x={pos:g} (fixed, ccw+)": Mccw}
            self.rea_draw = [("V", P_tot, pos), ("H", H, pos), ("M", Mccw, pos)]

        # Macaulay terms of M(x) = sum coef*<x-a>^m
        T = {}

        def add(c, a, m):
            T[(a, m)] = T.get((a, m), 0.0) + c

        for P, p in self.point:
            add(-P, p, 1)
        for F, p in self.rf:
            add(F, p, 1)
        for C, p in self.couples + self.rc:
            add(C, p, 0)
        for w1, w2, a, b in self.dist:
            l = b - a
            k = (w2 - w1) / l
            for c, aa, n in [(w1, a, 0), (k, a, 1),
                             (-(w1 + k * l), b, 0), (-k, b, 1)]:
                add(-c / ((n + 1) * (n + 2)), aa, n + 2)
        self.terms = [(c, a, m) for (a, m), c in T.items()
                      if abs(c) > 1e-12 and a < self.L - 1e-12]
        self._constants()

    # ----------------------------------------- double integration (Macaulay)
    def _g(self, x):          # EI*y without constants
        return sum(c / ((m + 1) * (m + 2)) * _pw(x, a, m + 2)
                   for c, a, m in self.terms) if self.terms else 0 * np.asarray(x)

    def _gp(self, x):         # EI*theta without constant
        return sum(c / (m + 1) * _pw(x, a, m + 1)
                   for c, a, m in self.terms) if self.terms else 0 * np.asarray(x)

    def _constants(self):
        L = self.L
        if self.support == "cantilever_left":     # theta(0)=0, y(0)=0
            self.C1 = self.C2 = 0.0
        elif self.support == "cantilever_right":  # theta(L)=0, y(L)=0
            self.C1 = -float(self._gp(np.array(L)))
            self.C2 = -float(self._g(np.array(L))) - self.C1 * L
        else:                                     # y(xa)=0, y(xb)=0
            ga = float(self._g(np.array(self.xa)))
            gb = float(self._g(np.array(self.xb)))
            self.C1 = -(gb - ga) / (self.xb - self.xa)
            self.C2 = -ga - self.C1 * self.xa

    def theta_y(self, x):
        x = np.asarray(x, float)
        th = (self._gp(x) + self.C1) / self.EI
        y = (self._g(x) + self.C1 * x + self.C2) / self.EI
        return th, y

    # --------------------------------------------------- V, M, N analytic
    def _eval(self, x):
        x = np.asarray(x, float)
        V = np.zeros_like(x)
        M = np.zeros_like(x)
        N = np.zeros_like(x)
        for F, p in [(-P, p) for P, p in self.point] + self.rf:
            m = (x >= p).astype(float)
            V += F * m
            M += F * (x - p) * m
        for C, p in self.couples + self.rc:
            M += C * (x >= p)
        for w1, w2, a, b in self.dist:
            k = (w2 - w1) / (b - a)
            u = np.clip(x, a, b) - a
            F = w1 * u + k * u ** 2 / 2
            V -= F
            M -= (x - a) * F - (w1 * u ** 2 / 2 + k * u ** 3 / 3)
        for F, p in self.axial + self.rh:
            N -= F * (x >= p)
        return V, M, N

    # ---------------------------------------------------------- zero finder
    def _zeros(self, fun, x):
        f = fun(x)
        scale = max(np.abs(f).max(), 1e-12)
        tol = 1e-7 * scale
        zero = np.abs(f) <= tol
        res = []
        idx = np.where(zero)[0]
        if len(idx):
            for g in np.split(idx, np.where(np.diff(idx) > 1)[0] + 1):
                a, b = x[g[0]], x[g[-1]]
                if b - a < 1e-3 * self.L:
                    if g[0] == 0:
                        a = b = x[0]
                    elif g[-1] == len(x) - 1:
                        a = b = self.L
                    else:
                        a = b = (a + b) / 2
                res.append((a, b))
        for i in np.where((~zero[:-1]) & (~zero[1:]) & (f[:-1] * f[1:] < 0))[0]:
            x0, x1 = x[i], x[i + 1]
            if x1 - x0 < 1e-6:                        # jump (point load)
                r = (x0 + x1) / 2
            else:
                lo, hi, flo = x0, x1, f[i]
                for _ in range(80):
                    mid = (lo + hi) / 2
                    fm = float(fun(np.array(mid)))
                    if fm * flo > 0:
                        lo, flo = mid, fm
                    else:
                        hi = mid
                r = (lo + hi) / 2
            res.append((r, r))
        return sorted(res)

    def _coarse_grid(self, n):
        L = self.L
        feats = [0.0, L]
        feats += [p for _, p in self.point] + [p for _, p in self.couples]
        feats += [p for _, p in self.axial]
        for _, _, a, b in self.dist:
            feats += [a, b]
        if self.support == "simple":
            feats += [self.xa, self.xb]
        extra = []
        for p in feats:
            extra += [p - EPS, p, p + EPS]
        xs = np.concatenate([np.linspace(0, L, n), extra, [L - EPS]])
        xs = xs[(xs >= 0) & (xs <= L - EPS)]
        return np.unique(xs)

    # ------------------------------------------------------------- analyze
    def analyze(self, n=4001):
        self._reactions()
        xc = self._coarse_grid(n)
        fV = lambda t: self._eval(t)[0]
        fM = lambda t: self._eval(t)[1]
        fT = lambda t: self.theta_y(t)[0]
        zV = self._zeros(fV, xc)
        zM = self._zeros(fM, xc)
        zT = self._zeros(fT, xc)
        extra = [v for z in (zV, zM, zT) for r in z for v in r]
        x = np.unique(np.concatenate([xc, extra]))
        x = x[(x >= 0) & (x <= self.L - EPS)]
        self.x = x
        self.V, self.M, self.N = self._eval(x)
        self.theta, self.y = self.theta_y(x)

        d = 1e-6 * self.L
        self.zeroV, self.zeroM, self.zeroTheta = [], [], []
        for a, b in zV:
            xm = (a + b) / 2
            Mv = float(fM(np.array(xm)))
            if b - a > 0:
                tag = "V = 0 over a range -> M constant"
            elif xm < 2 * d or xm > self.L - 2 * d:
                tag = "end of beam"
            else:
                v1, v2 = fV(np.array([xm - d, xm + d]))
                tag = ("local MAX moment (sagging)" if v1 > 0 > v2 else
                       "local MIN moment (hogging)" if v1 < 0 < v2 else "V touches zero")
            self.zeroV.append((a, b, Mv, tag))
        for a, b in zM:
            xm = (a + b) / 2
            Vv = float(fV(np.array(min(xm, self.L - EPS))))
            if b - a > 0:
                tag = "M = 0 over a range"
            elif xm < 2 * d or xm > self.L - 2 * d:
                tag = "M = 0 at end / support"
            else:
                m1, m2 = fM(np.array([xm - d, xm + d]))
                tag = ("POINT OF CONTRAFLEXURE (sign change)" if m1 * m2 < 0
                       else "M = 0 (no sign change)")
            self.zeroM.append((a, b, Vv, tag))
        for a, b in zT:
            xm = (a + b) / 2
            self.zeroTheta.append((a, b, float(self.theta_y(np.array(xm))[1])))
        return self

    # --------------------------------------------------------------- report
    def _locs(self, arr, val):
        scale = max(np.abs(arr).max(), 1e-12)
        idx = np.where(np.abs(arr - val) <= 1e-6 * scale)[0]
        out = []
        for g in np.split(idx, np.where(np.diff(idx) > 1)[0] + 1):
            a, b = self.x[g[0]], self.x[g[-1]]
            if b - a < 1e-3 * self.L:
                k = g[int(np.argmin(np.abs(arr[g] - val)))]
                out.append(f"x = {round(self.x[k], 3):.3f} m")
            else:
                out.append(f"x = {a:.3f} to {b:.3f} m")
        return ", ".join(out)

    @staticmethod
    def _ts(c, a, p):
        base = "x" if a == 0 else f"<x-{a:g}>"
        if p == 0:
            return f"{c:+.4g}" if a == 0 else f"{c:+.4g}<x-{a:g}>^0"
        return f"{c:+.4g}{base}" + (f"^{p}" if p > 1 else "")

    def equation_data(self):
        s = lambda f: " ".join(f(c, a, m) for c, a, m in sorted(self.terms, key=lambda t: (t[1], t[2]))) or "0"
        conditions = {
            "cantilever_left": "theta(0)=0, y(0)=0",
            "cantilever_right": f"theta({self.L:g})=0, y({self.L:g})=0",
            "simple": f"y({getattr(self, 'xa', 0):g})=0, y({getattr(self, 'xb', 0):g})=0",
        }
        return {
            "M(x)": s(lambda c, a, m: self._ts(c, a, m)),
            "EI*theta(x)": (
                s(lambda c, a, m: self._ts(c / (m + 1), a, m + 1))
                + f" {self.C1:+.4f}   (C1 = {self.C1:.4f})"
            ),
            "EI*y(x)": (
                s(lambda c, a, m: self._ts(c / ((m + 1) * (m + 2)), a, m + 2))
                + f" {self.C1:+.4f}x {self.C2:+.4f}   (C2 = {self.C2:.4f})"
            ),
            "boundary_conditions": conditions[self.support],
        }

    def equations(self):
        equations = self.equation_data()
        print("DOUBLE INTEGRATION (Macaulay) - Equations")
        print("  M(x)        =", equations["M(x)"])
        print("  EI*theta(x) =", equations["EI*theta(x)"])
        print("  EI*y(x)     =", equations["EI*y(x)"])
        print("  Boundary conditions used:", equations["boundary_conditions"])

    def report(self):
        rows = []
        for name, arr, unit in [("Shear Force", self.V, "kN"),
                                ("Bending Moment", self.M, "kN.m"),
                                ("Axial Force", self.N, "kN")]:
            mx, mn = arr.max(), arr.min()
            rows.append((f"Maximum {name}", mx, unit, self._locs(arr, mx)))
            rows.append((f"Minimum {name}", mn, unit, self._locs(arr, mn)))
        i = np.argmax(np.abs(self.y))
        yv = self.y[i]
        rows.append((f"Max Deflection ({'downward' if yv < 0 else 'upward'})",
                     abs(yv) * 1000, "mm", self._locs(self.y, yv)))
        rows.append(("Max |Slope|", np.abs(self.theta).max(), "rad",
                     self._locs(np.abs(self.theta), np.abs(self.theta).max())))

        line = "=" * 80
        print(line)
        print(f"BEAM: {self.support}, L = {self.L:g} m, EI = {self.EI:g} kN.m2")
        print("-" * 80)
        print("REACTIONS")
        for k, v in self.reactions.items():
            print(f"  {k:<32s} = {v:12.4f}")
        print("-" * 80)
        self.equations()
        print("-" * 80)
        print("ZERO SHEAR FORCE POINTS (V = 0)")
        if not self.zeroV:
            print("  none")
        for a, b, Mv, tag in self.zeroV:
            pos = f"x = {a:.4f} m" if a == b else f"x = {a:.4f} to {b:.4f} m"
            print(f"  {pos:<28s} M = {Mv:10.4f} kN.m  [{tag}]")
        print("ZERO BENDING MOMENT POINTS (M = 0)")
        if not self.zeroM:
            print("  none")
        for a, b, Vv, tag in self.zeroM:
            pos = f"x = {a:.4f} m" if a == b else f"x = {a:.4f} to {b:.4f} m"
            print(f"  {pos:<28s} V = {Vv:10.4f} kN    [{tag}]")
        print("ZERO SLOPE POINTS (theta = 0, deflection extremum)")
        if not self.zeroTheta:
            print("  none (max deflection at free end)")
        for a, b, yv in self.zeroTheta:
            pos = f"x = {a:.4f} m" if a == b else f"x = {a:.4f} to {b:.4f} m"
            print(f"  {pos:<28s} y = {yv * 1000:10.4f} mm")
        print("-" * 80)
        print(f"{'Quantity':<34s}{'Value':>14s}  {'Unit':<6s} Position")
        for q, v, u, loc in rows:
            print(f"{q:<34s}{v:14.5f}  {u:<6s} {loc}")
        print(line)
        return rows

    # ------------------------------------------------------ loading diagram
    def plot_loading(self, filename="loading_diagram.png", show=True):
        L = self.L
        fig, ax = plt.subplots(figsize=(11, 5))
        Pm = max([abs(P) for P, _ in self.point] + [1e-9])
        Wm = max([max(abs(a), abs(b)) for a, b, _, _ in self.dist] + [1e-9])
        ax.plot([0, L], [0, 0], color="k", lw=7, solid_capstyle="butt", zorder=3)

        # supports
        def hatch(x0, x1, y):
            for xx in np.linspace(x0, x1, 9):
                ax.plot([xx, xx - 0.012 * L], [y, y - 0.12], "k", lw=1)
            ax.plot([x0 - 0.012 * L, x1], [y, y], "k", lw=2)

        if self.support == "simple":
            for xx, kind in [(self.xa, "pin"), (self.xb, "roller")]:
                ax.fill([xx, xx - 0.025 * L, xx + 0.025 * L], [-0.05, -0.38, -0.38],
                        color="lightgray", ec="k", zorder=2)
                if kind == "roller":
                    ax.plot(xx - 0.012 * L, -0.43, "o", ms=7, mfc="w", mec="k")
                    ax.plot(xx + 0.012 * L, -0.43, "o", ms=7, mfc="w", mec="k")
                    hatch(xx - 0.04 * L, xx + 0.04 * L, -0.5)
                else:
                    hatch(xx - 0.04 * L, xx + 0.04 * L, -0.38)
        else:
            xw = 0.0 if self.support == "cantilever_left" else L
            ax.plot([xw, xw], [-0.6, 0.6], "k", lw=4)
            for yy in np.linspace(-0.55, 0.6, 10):
                s = -1 if xw == 0 else 1
                ax.plot([xw, xw + s * 0.02 * L * -1], [yy, yy - 0.1], "k", lw=1)

        # loads
        for P, p in self.point:
            h = 0.6 + 0.6 * abs(P) / Pm + (0.6 if self.dist else 0.0)
            sgn = 1 if P > 0 else -1
            ax.annotate("", xy=(p, sgn * 0.07), xytext=(p, sgn * h),
                        arrowprops=dict(arrowstyle="-|>", color="crimson", lw=2.2))
            ax.text(p, sgn * (h + 0.1), f"{abs(P):g} kN", color="crimson",
                    ha="center", va="bottom" if sgn > 0 else "top", fontweight="bold")
        for w1, w2, a, b in self.dist:
            s1 = 1 if (w1 + w2) >= 0 else -1
            h1 = 0.5 + 0.5 * abs(w1) / Wm
            h2 = 0.5 + 0.5 * abs(w2) / Wm
            if abs(w1) < 1e-12:
                h1 = 0.0
            if abs(w2) < 1e-12:
                h2 = 0.0
            ax.plot([a, b], [s1 * h1, s1 * h2], color="royalblue", lw=2)
            ax.plot([a, a], [0.05 * s1, s1 * h1], color="royalblue", lw=1.5)
            ax.plot([b, b], [0.05 * s1, s1 * h2], color="royalblue", lw=1.5)
            for xx in np.linspace(a, b, max(int((b - a) / L * 20), 4) + 1):
                hh = np.interp(xx, [a, b], [h1, h2])
                if hh > 0.08:
                    ax.annotate("", xy=(xx, s1 * 0.07), xytext=(xx, s1 * hh),
                                arrowprops=dict(arrowstyle="-|>", color="royalblue", lw=1))
            if abs(w1 - w2) < 1e-12:
                ax.text((a + b) / 2, s1 * (h1 + 0.1), f"{abs(w1):g} kN/m",
                        ha="center", va="bottom" if s1 > 0 else "top",
                        color="royalblue", fontweight="bold")
            else:
                for xx, ww, hh in [(a, w1, h1), (b, w2, h2)]:
                    ax.text(xx, s1 * (hh + 0.1), f"{abs(ww):g} kN/m", ha="center",
                            va="bottom" if s1 > 0 else "top",
                            color="royalblue", fontweight="bold")

        def couple(p, C, color, label, r=0.38):
            t = np.radians(np.linspace(40, 320, 60))
            xs = p + 0.035 * L * np.cos(t)
            ys = r * np.sin(t)
            if C < 0:                       # ccw drawn clockwise reversed
                xs, ys = xs[::-1], ys[::-1]
            ax.plot(xs[:-1], ys[:-1], color=color, lw=2)
            ax.annotate("", xy=(xs[-1], ys[-1]), xytext=(xs[-4], ys[-4]),
                        arrowprops=dict(arrowstyle="-|>", color=color, lw=2))
            ax.text(p, r + 0.12, label, color=color, ha="center", fontweight="bold")

        # NOTE: arc is drawn in the (x,y) plane with y up. Clockwise = decreasing angle.
        for C, p in self.couples:
            couple(p, -C, "purple", f"{abs(C):g} kN.m")
        for F, p in self.axial:
            s = 1 if F > 0 else -1
            ax.annotate("", xy=(p + s * 0.12 * L, 0.2), xytext=(p, 0.2),
                        arrowprops=dict(arrowstyle="-|>", color="darkgreen", lw=2.2))
            ax.text(p + s * 0.06 * L, 0.28, f"{abs(F):g} kN", color="darkgreen",
                    ha="center", fontweight="bold")

        # reactions
        for kind, val, pos in self.rea_draw:
            if abs(val) < 1e-9:
                continue
            if kind == "V":
                s = 1 if val > 0 else -1
                y0 = -1.15
                ax.annotate("", xy=(pos, -0.55 if s > 0 else y0), xytext=(pos, y0 if s > 0 else -0.55),
                            arrowprops=dict(arrowstyle="-|>", color="darkorange", lw=2.4))
                ax.text(pos, -1.25, f"R = {val:.2f} kN", color="darkorange",
                        ha="center", va="top", fontweight="bold")
            elif kind == "H":
                s = 1 if val > 0 else -1
                ax.annotate("", xy=(pos + s * 0.1 * L, -0.22 if self.support != 'simple' else -0.2),
                            xytext=(pos, -0.22 if self.support != 'simple' else -0.2),
                            arrowprops=dict(arrowstyle="-|>", color="darkorange", lw=2.4))
                ax.text(pos + s * 0.05 * L, -0.12, f"H = {abs(val):.2f} kN",
                        color="darkorange", ha="center", va="bottom", fontsize=9,
                        fontweight="bold")
            else:
                couple(pos, val, "darkorange", f"M = {abs(val):.2f} kN.m", r=0.28)

        # dimension line
        pts = {0.0, L}
        pts |= {p for _, p in self.point} | {p for _, p in self.couples}
        pts |= {p for _, p in self.axial}
        for _, _, a, b in self.dist:
            pts |= {a, b}
        if self.support == "simple":
            pts |= {self.xa, self.xb}
        pts = sorted(pts)
        yd = -1.75
        ax.plot([pts[0], pts[-1]], [yd, yd], "k", lw=1)
        for p in pts:
            ax.plot([p, p], [yd - 0.07, yd + 0.07], "k", lw=1)
            ax.plot([p, p], [-1.55, yd], ":", color="gray", lw=0.8)
        for p0, p1 in zip(pts[:-1], pts[1:]):
            ax.text((p0 + p1) / 2, yd - 0.1, f"{p1 - p0:g} m", ha="center",
                    va="top", fontsize=9)

        ax.set_xlim(-0.12 * L, 1.12 * L)
        ax.set_ylim(-2.3, 1.9)
        ax.axis("off")
        ax.set_title("Loading diagram  (red/blue = loads, orange = reactions)")
        plt.tight_layout()
        plt.savefig(filename, dpi=300)
        if show:
            plt.show()
        plt.close(fig)

    # ---------------------------------------------------- result diagrams
    def plot_results(self, filename="beam_results.png", show=True):
        x, L = self.x, self.L
        fig, ax = plt.subplots(4, 1, figsize=(11, 14), sharex=True)

        def base(a, arr, title, unit, color, invert=False):
            a.fill_between(x, arr, 0, color=color, alpha=0.3)
            a.plot(x, arr, color=color, lw=1.8)
            a.axhline(0, color="k", lw=0.8)
            a.set_ylabel(unit)
            a.set_title(title)
            a.grid(alpha=0.3)
            for k in {int(np.argmax(arr)), int(np.argmin(arr))}:
                if abs(arr[k]) > 1e-9:
                    a.annotate(f"{arr[k]:.2f}", (x[k], arr[k]), fontsize=9,
                               xytext=(4, 6), textcoords="offset points")
            if invert:
                a.invert_yaxis()

        base(ax[0], self.V, "Shear Force Diagram (SFD)", "V (kN)", "tab:blue")
        base(ax[1], self.M, "Bending Moment Diagram (BMD) - plotted on tension side",
             "M (kN.m)", "tab:red", invert=True)
        base(ax[2], self.N, "Axial Force Diagram (AFD)  (+ve tension)", "N (kN)",
             "tab:green")

        # zero shear points
        for a, b, Mv, tag in self.zeroV:
            xm = (a + b) / 2
            ax[0].plot(xm, 0, "ko", ms=7)
            ax[0].annotate(f"V=0 @ x={xm:.3f}", (xm, 0), xytext=(5, 10),
                           textcoords="offset points", fontsize=9,
                           bbox=dict(boxstyle="round", fc="yellow", alpha=0.7))
            ax[1].axvline(xm, color="k", ls="--", lw=0.8)
            ax[1].plot(xm, Mv, "ko", ms=7)
            ax[1].annotate(f"M={Mv:.2f}", (xm, Mv), xytext=(5, -14 if Mv >= 0 else 12),
                           textcoords="offset points", fontsize=9,
                           bbox=dict(boxstyle="round", fc="yellow", alpha=0.7))
        # zero moment points
        for a, b, Vv, tag in self.zeroM:
            xm = (a + b) / 2
            col = "magenta" if "CONTRA" in tag else "gray"
            ax[1].plot(xm, 0, "o", ms=9, mfc="w", mec=col, mew=2)
            if "CONTRA" in tag:
                ax[1].annotate(f"M=0 (contraflexure)\nx={xm:.3f}", (xm, 0),
                               xytext=(6, 14), textcoords="offset points", fontsize=9,
                               color="magenta",
                               bbox=dict(boxstyle="round", fc="w", ec=col))
                ax[0].axvline(xm, color="magenta", ls=":", lw=0.8)

        # elastic curve
        ymm = self.y * 1000
        a = ax[3]
        a.axhline(0, color="k", ls="--", lw=1, label="undeformed beam")
        a.plot(x, ymm, color="tab:purple", lw=2.5, label="elastic curve")
        a.fill_between(x, ymm, 0, color="tab:purple", alpha=0.15)
        if self.support == "simple":
            a.plot([self.xa, self.xb], [0, 0], "^", ms=11, color="k")
        elif self.support == "cantilever_left":
            a.plot([0, 0], [ymm.min(), ymm.max()], "k", lw=5)
        else:
            a.plot([L, L], [ymm.min(), ymm.max()], "k", lw=5)
        k = int(np.argmax(np.abs(ymm)))
        a.plot(x[k], ymm[k], "o", color="red", ms=8)
        a.annotate(f"max |y| = {abs(ymm[k]):.3f} mm\n@ x = {x[k]:.3f} m",
                   (x[k], ymm[k]), xytext=(10, 15 if ymm[k] < 0 else -35),
                   textcoords="offset points",
                   arrowprops=dict(arrowstyle="->"), fontsize=10,
                   bbox=dict(boxstyle="round", fc="yellow", alpha=0.8))
        a.set_title("Elastic curve (double integration)  - y +ve upward")
        a.set_ylabel("y (mm)")
        a.set_xlabel("x (m)")
        a.grid(alpha=0.3)
        a.legend(loc="best")
        plt.tight_layout()
        plt.savefig(filename, dpi=150)
        if show:
            plt.show()
        plt.close(fig)

    def run(self, prefix="beam", show=True):
        self.analyze()
        summary_rows = self.report()
        from report_generator import generate_beam_report, print_success
        result = generate_beam_report(self, summary_rows, show=show)
        print_success(result)
        return self


def _f(msg, default=None):
    s = input(msg).strip()
    return default if (s == "" and default is not None) else float(s)


def interactive(support):
    L = _f("Length L (m): ")
    EI = _f("EI (kN.m2) [default 10000]: ", 1e4)
    if support == "simple":
        xa = _f("Pin position xa (m) [0]: ", 0)
        xb = _f(f"Roller position xb (m) [{L:g}]: ", L)
        beam = Beam(L, "simple", EI, xa, xb)
    else:
        side = int(_f("Fixed end: 1) Left  2) Right: "))
        support = "cantilever_left" if side == 1 else "cantilever_right"
        beam = Beam(L, support, EI)
    while True:
        print("\nAdd load: 1) Point  2) UDL  3) UVL  4) Moment  5) Axial  0) Done")
        c = int(_f("Choice: "))
        if c == 0:
            break
        if c == 1:
            beam.add_point(_f("P (kN, down +ve): "), _f("position (m): "))
        elif c == 2:
            beam.add_udl(_f("w (kN/m, down +ve): "), _f("from a (m): "), _f("to b (m): "))
        elif c == 3:
            beam.add_uvl(_f("w at start (kN/m): "), _f("w at end (kN/m): "),
                         _f("from a (m): "), _f("to b (m): "))
        elif c == 4:
            beam.add_moment(_f("C (kN.m, clockwise +ve): "), _f("position (m): "))
        elif c == 5:
            beam.add_axial(_f("F (kN, right +ve): "), _f("position (m): "))
    beam.run("beam")


if __name__ == "__main__":
    print("Select beam mode: 1) Simply supported beam  2) Cantilever beam")
    mode = input("Choose 1/2: ").strip()
    if mode == "1":
        interactive("simple")
    elif mode == "2":
        interactive("cantilever")
    else:
        raise ValueError("Choose 1 or 2.")