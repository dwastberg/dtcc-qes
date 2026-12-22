"""Inflow profiles: U, k, epsilon and omega as functions of height.

Two profiles are used:

- ``aij_a``: the measured AIJ Case A approach flow (data/aij_case_a_inflow.csv). U and k are interpolated
  linearly in ln z between the tabulated points (the dtcc-qes harness convention), held constant above the
  highest point, and follow a log law with the ground roughness z0 below the lowest point.
  epsilon follows the AIJ guideline formula (Tominaga et al. 2008), epsilon = Cmu^1/2 k dU/dz, with dU/dz
  from a smoothed slope dU/dln z, and a floor that caps the dissipation length at kappa * delta
  (delta = highest tabulated height). omega = epsilon / (Cmu k).
- ``log``: the Richards & Hoxey (1993) equilibrium log-law profile, the textbook case for testing whether a
  RANS setup keeps a horizontally homogeneous boundary layer.

Ground roughness z0 for the wall function: for ``aij_a`` it is chosen so that the k-based rough-wall law
(u* = Cmu^1/4 k^1/2) reproduces the lowest measured speed: z0 = z1 exp(-kappa U1 / u*). This is 0.034 m at full
scale, matching the 1.8e-4 m model-scale value (x 200 = 0.036 m) of the OpenCAE AIJ Case A setup.
All constants are fixed here, before any comparison.
"""

from __future__ import annotations

import csv
import math
import os

KAPPA = 0.41
CMU = 0.09
SLOPE_WINDOW = math.log(1.5)  # table points within a factor 1.5 in height enter each slope fit

HERE = os.path.dirname(os.path.abspath(__file__))


def read_table(path: str | None = None):
    path = path or os.path.join(HERE, "data", "aij_case_a_inflow.csv")
    z, u, k = [], [], []
    with open(path) as f:
        rows = [line for line in f if not line.startswith("#")]
    for row in csv.DictReader(rows):
        z.append(float(row["z_m"]))
        u.append(float(row["U_ms"]))
        k.append(float(row["k_m2s2"]))
    return z, u, k


def _interp_log(z, zs, vs):
    """Linear interpolation in ln z; constant outside the table."""
    if z <= zs[0]:
        return vs[0]
    if z >= zs[-1]:
        return vs[-1]
    for i in range(len(zs) - 1):
        if zs[i] <= z <= zs[i + 1]:
            w = math.log(z / zs[i]) / math.log(zs[i + 1] / zs[i])
            return vs[i] + w * (vs[i + 1] - vs[i])
    return vs[-1]


class AIJCaseAProfile:
    name = "aij_a"

    def __init__(self, table=None):
        self.zs, self.us, self.ks = table or read_table()
        z1, u1, k1 = self.zs[0], self.us[0], self.ks[0]
        ustar = CMU ** 0.25 * math.sqrt(k1)
        self.z0 = z1 * math.exp(-KAPPA * u1 / ustar)
        self.ustar_ground = ustar
        self.delta = self.zs[-1]
        self.reference_height = 32.0
        self.reference_speed = _interp_log(32.0, self.zs, self.us)
        # Below z1: U = a ln((z + z0)/z0), matched to U1 at z1.
        self.tail_amplitude = u1 / math.log((z1 + self.z0) / self.z0)
        # Smoothed slopes dU/dln z at the table points (windowed least squares in ln z).
        lz = [math.log(z) for z in self.zs]
        self.slopes = []
        for l in lz:
            idx = [j for j, m in enumerate(lz) if abs(m - l) <= SLOPE_WINDOW + 1e-12]
            if len(idx) < 2:
                idx = sorted(range(len(lz)), key=lambda j: abs(lz[j] - l))[:2]
            xs = [lz[j] for j in idx]
            ys = [self.us[j] for j in idx]
            mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
            sxx = sum((x - mx) ** 2 for x in xs)
            sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
            self.slopes.append(max(sxy / sxx, 0.0))

    def U(self, z):
        if z < self.zs[0]:
            return self.tail_amplitude * math.log((max(z, 0.0) + self.z0) / self.z0)
        return _interp_log(z, self.zs, self.us)

    def k(self, z):
        return _interp_log(z, self.zs, self.ks)

    def dUdz(self, z):
        if z < self.zs[0]:
            return self.tail_amplitude / (max(z, 0.0) + self.z0)
        if z >= self.zs[-1]:
            return 0.0
        return _interp_log(z, self.zs, self.slopes) / z

    def epsilon(self, z):
        k = self.k(z)
        production = math.sqrt(CMU) * k * self.dUdz(z)
        floor = CMU ** 0.75 * k ** 1.5 / (KAPPA * self.delta)
        return max(production, floor)

    def omega(self, z):
        return self.epsilon(z) / (CMU * self.k(z))

    def describe(self):
        return {"profile": self.name, "source": "AIJ Case A Inflow sheet (data/aij_case_a_inflow.csv)",
                "ground_z0_m": self.z0, "ground_ustar_from_k_ms": self.ustar_ground,
                "reference_height_m": self.reference_height, "reference_speed_ms": self.reference_speed,
                "epsilon": "Cmu^0.5 k dU/dz, floor Cmu^0.75 k^1.5/(kappa delta)", "delta_m": self.delta,
                "slope_window": "table points within a factor 1.5 in height", "kappa": KAPPA, "Cmu": CMU}


class LogProfile:
    """Richards & Hoxey (1993): U = u*/kappa ln((z+z0)/z0), k = u*^2/sqrt(Cmu), eps = u*^3/(kappa (z+z0))."""
    name = "log"

    def __init__(self, z0: float, reference_speed: float, reference_height: float):
        self.z0 = z0
        self.reference_speed = reference_speed
        self.reference_height = reference_height
        self.ustar = KAPPA * reference_speed / math.log((reference_height + z0) / z0)

    def U(self, z):
        return self.ustar / KAPPA * math.log((max(z, 0.0) + self.z0) / self.z0)

    def k(self, z):
        return self.ustar ** 2 / math.sqrt(CMU)

    def epsilon(self, z):
        return self.ustar ** 3 / (KAPPA * (max(z, 0.0) + self.z0))

    def omega(self, z):
        return self.epsilon(z) / (CMU * self.k(z))

    def describe(self):
        return {"profile": self.name, "source": "Richards & Hoxey (1993) equilibrium log law",
                "ground_z0_m": self.z0, "ustar_ms": self.ustar, "reference_height_m": self.reference_height,
                "reference_speed_ms": self.reference_speed, "kappa": KAPPA, "Cmu": CMU}


def make_profile(name):
    """A profile by name, or a log profile from a dict.

    ``{"profile": "log", "z0": ..., "reference_speed": ..., "reference_height": ...}`` gives a Richards &
    Hoxey profile with those constants (case 06 uses the dtcc-qes defaults: z0 0.1 m, 5 m/s at 10 m).
    """
    if isinstance(name, dict):
        if name.get("profile") != "log":
            raise ValueError(f"unknown inflow profile {name!r}")
        return LogProfile(float(name["z0"]), float(name["reference_speed"]), float(name["reference_height"]))
    aij = AIJCaseAProfile()
    if name == "aij_a":
        return aij
    if name == "log":
        # Same ground roughness and the same speed at H as the AIJ profile, so the two differ only in shape.
        return LogProfile(aij.z0, aij.reference_speed, aij.reference_height)
    raise ValueError(f"unknown inflow profile {name!r}")
