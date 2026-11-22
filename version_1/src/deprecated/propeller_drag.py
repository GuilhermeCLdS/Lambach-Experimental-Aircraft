"""Blade-element strip integration for a single propeller."""
from dataclasses import dataclass

import numpy as onp
import aerosandbox.numpy as np
import casadi as ca
from scipy.interpolate import make_interp_spline

INCH = 0.0254


@dataclass
class PropellerResult:
    D: float             # total drag force on one propeller [N]
    D_axial: float       # axial component  [N]
    Q: float             # torque [Nm]
    alphas: np.ndarray   # per-station AoA [deg]


class XFoilPolar:
    def __init__(self, filename, cd_max=1.2):
        self.cd_max = cd_max
        self.alphas, self.cds = self._parse(filename)
        self.a0, self.a1 = float(self.alphas[0]), float(self.alphas[-1])
        # grid must be strictly increasing (np.unique already guarantees this)
        self._interp = ca.interpolant("cd", "bspline", [self.alphas], self.cds)

    @staticmethod
    def _parse(filename: str) -> tuple[np.ndarray, np.ndarray]:
        alphas, cds = [], []
        with open(filename) as f:
            parsing = False
            for line in f:
                if "------" in line:
                    parsing = True
                    continue
                if not parsing:
                    continue
                parts = line.strip().split()
                if len(parts) >= 3:
                    try:
                        alphas.append(float(parts[0]))
                        cds.append(float(parts[2]))
                    except ValueError:
                        continue
        alphas = np.asarray(alphas)
        cds = np.asarray(cds)
        alphas, idx = np.unique(alphas, return_index=True)
        return alphas, cds[idx]

    def cd(self, alpha):
        a_c = np.clip(alpha, self.alphas[0], self.alphas[-1])
        cd_edge = np.interp(a_c, self.alphas, self.cds)   # drop the spline; see note
        s2_e = np.sin(np.radians(a_c)) ** 2
        s2 = np.sin(np.radians(alpha)) ** 2
        return cd_edge + (self.cd_max - cd_edge) * (s2 - s2_e) / (1 - s2_e)


class BladeGeometry:
    """Read the 14-column blade file and derive spanwise quantities (SI)."""

    def __init__(self, path: str):
        rows = []
        with open(path) as f:
            for line in f:
                p = line.split()
                if len(p) == 14:
                    try:
                        rows.append([float(x) for x in p])
                    except ValueError:
                        continue
        g = np.asarray(rows)

        self.station = g[:, 0]              # inches
        self.chord   = g[:, 1]              # inches
        self.twist   = g[:, 8]              # deg
        self.r       = self.station * INCH  # m
        self.c       = self.chord   * INCH  # m

        self.edges = np.concatenate(
            ([self.r[0]], 0.5 * (self.r[1:] + self.r[:-1]), [self.r[-1]])
        )
        self.dr   = np.diff(self.edges)
        self.span = self.r[-1]


class AirfoilSection:
    """Blend CD between two airfoils across a transition region."""

    def __init__(self, inner: XFoilPolar, outer: XFoilPolar,
                 transition_start: float, transition_end: float):
        self.inner, self.outer = inner, outer
        self.t0, self.t1 = transition_start, transition_end

    def cd(self, alpha: float, x: float) -> float:
        if x <= self.t0:
            return self.inner.cd(alpha)
        if x >= self.t1:
            return self.outer.cd(alpha)
        f = (x - self.t0) / (self.t1 - self.t0)
        return (1 - f) * self.inner.cd(alpha) + f * self.outer.cd(alpha)


class PropellerAnalysis:
    """Single-propeller blade-element integration."""

    def __init__(self, geometry: BladeGeometry, airfoil: AirfoilSection,
                 *, velocity: float, rpm: float, rho: float, mu: float,
                 n_blades: int, aoa_deg: float = 0.0):
        self.geom = geometry
        self.airfoil = airfoil
        self.velocity = velocity
        self.omega = rpm / 60.0 * 2.0 * np.pi
        self.rho = rho
        self.mu = mu
        self.n_blades = n_blades
        self.aoa = aoa_deg

    def run(self):
        g = self.geom
        D = D_ax = Q = 0.0
        alphas = []

        for i in range(len(g.r)):
            v_rel = np.sqrt(self.velocity**2 + (self.omega * g.r[i])**2)
            s = g.c[i] * g.dr[i]

            rel_alpha = np.arctan2(self.omega * g.r[i], self.velocity)   # numeric
            phi_deg = 90.0 - np.degrees(rel_alpha)
            alpha = g.twist[i] + self.aoa - phi_deg                  # symbolic
            alphas.append(alpha)

            cd = self.airfoil.cd(alpha, g.r[i] / g.span)

            dD = 0.5 * self.rho * v_rel**2 * s * cd
            D    += dD
            D_ax += dD * np.cos(rel_alpha)
            Q    += dD * g.r[i] * np.sin(rel_alpha)

        return PropellerResult(D=D, D_axial=D_ax, Q=Q, alphas=ca.vertcat(*alphas))