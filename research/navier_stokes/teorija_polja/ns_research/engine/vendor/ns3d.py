"""Periodic, unforced, incompressible Navier–Stokes on [0, 2π)^3."""

from dataclasses import dataclass
import math
import warnings

import numpy as np
from scipy.fft import irfftn, rfftn


AXES = (-3, -2, -1)


@dataclass(frozen=True)
class Case:
    n: int
    step: float
    nu: float = 1 / 400
    duration: float = 8.0
    initial: str = "taylor_green_3d"


class FourierFlow:
    def __init__(self, case):
        self.case = case
        n = case.n
        k = (np.fft.fftfreq(n) * n).round()
        kx, ky = k[:, None, None], k[None, :, None]
        kz = np.arange(n // 2 + 1, dtype=float)[None, None, :]
        self.k = kx, ky, kz
        self.k2 = kx ** 2 + ky ** 2 + kz ** 2
        self.inv_k2 = 1 / np.maximum(self.k2, 1)
        k_box = np.maximum(np.maximum(abs(kx), abs(ky)), kz)
        self.mask = 3 * k_box < n
        self.tail = (k_box >= 0.8 * ((n - 1) // 3)) & self.mask
        weights = np.full(n // 2 + 1, 2.0)
        weights[0] = weights[-1] = 1.0
        self.weights = weights

    def forward(self, u):
        return rfftn(u, axes=AXES, norm="forward", workers=1)

    def inverse(self, u):
        n = self.case.n
        return irfftn(u, s=(n, n, n), axes=AXES, norm="forward", workers=1)

    def project(self, u):
        kx, ky, kz = self.k
        longitudinal = (kx * u[0] + ky * u[1] + kz * u[2]) * self.inv_k2
        for part, wave in zip(u, self.k):
            part -= wave * longitudinal
        u *= self.mask
        return u

    def curl(self, u):
        kx, ky, kz = self.k
        return 1j * np.array([
            ky * u[2] - kz * u[1],
            kz * u[0] - kx * u[2],
            kx * u[1] - ky * u[0],
        ])

    def initial(self):
        grid = np.arange(self.case.n) * (2 * np.pi / self.case.n)
        x, y, z = np.meshgrid(grid, grid, grid, indexing="ij", sparse=True)
        z_factor = np.ones_like(z) if self.case.initial == "planar_control" else np.cos(z)
        ux = np.sin(x) * np.cos(y) * z_factor
        uy = -np.cos(x) * np.sin(y) * z_factor
        return self.project(self.forward(np.array([ux, uy, np.zeros_like(ux)])))

    def rhs(self, u, velocity=None, vorticity=None):
        velocity = self.inverse(u) if velocity is None else velocity
        vorticity = self.inverse(self.curl(u)) if vorticity is None else vorticity
        ux, uy, uz = velocity
        wx, wy, wz = vorticity
        cross = np.array([uy * wz - uz * wy, uz * wx - ux * wz, ux * wy - uy * wx])
        nonlinear = self.project(self.forward(cross))
        rhs = nonlinear - self.case.nu * self.k2 * u
        return rhs, self.case.nu * float(np.mean(np.sum(vorticity ** 2, axis=0)))

    def energy(self, u):
        return 0.5 * float(np.sum(abs(u) ** 2 * self.weights))

    def step(self, u, dt):
        k1, d1 = self.rhs(u)
        k2, d2 = self.rhs(u + (dt / 2) * k1)
        k3, d3 = self.rhs(u + (dt / 2) * k2)
        k4, d4 = self.rhs(u + dt * k3)
        return u + (dt / 6) * (k1 + 2 * k2 + 2 * k3 + k4), (dt / 6) * (d1 + 2 * d2 + 2 * d3 + d4)

    def sample(self, u, t, cumulative_loss, initial_energy):
        velocity = self.inverse(u)
        w_hat = self.curl(u)
        w = self.inverse(w_hat)
        w2 = np.sum(w ** 2, axis=0)
        strain_rate = np.zeros_like(w2)
        for i, wave in enumerate(self.k):
            velocity_derivative = self.inverse(1j * wave * u)
            strain_rate += w[i] * np.sum(w * velocity_derivative, axis=0)
        spectrum = np.sum(abs(w_hat) ** 2, axis=0) * self.weights
        viscous = self.case.nu * float(np.sum(self.k2 * spectrum))
        stretch = float(np.mean(strain_rate))
        rhs, _ = self.rhs(u, velocity, w)
        direct_dz = float(np.mean(np.sum(w * self.inverse(self.curl(rhs)), axis=0)))
        energy = self.energy(u)
        divergence = sum(wave * part for wave, part in zip(self.k, u))
        return {
            "t": t,
            "energy": energy,
            "enstrophy": 0.5 * float(np.mean(w2)),
            "omega_inf": float(np.sqrt(np.max(w2))),
            "stretch": stretch,
            "viscous_enstrophy_loss": viscous,
            "enstrophy_rate": stretch - viscous,
            "enstrophy_identity_abs_error": abs(direct_dz - (stretch - viscous)),
            "stretch_positive_fraction": float(np.mean(strain_rate > 1e-12)),
            "stretch_negative_fraction": float(np.mean(strain_rate < -1e-12)),
            "tail_enstrophy_fraction": float(spectrum[self.tail].sum() / spectrum.sum()),
            "divergence_linf": float(np.max(abs(self.inverse(1j * divergence)))),
            "energy_budget_rel_error": abs(energy + cumulative_loss - initial_energy) / initial_energy,
            "advective_grid_cfl": self.case.step * float(np.max(np.sum(abs(velocity), axis=0))) * self.case.n / (2 * np.pi),
        }


def simulate(case):
    flow = FourierFlow(case)
    u = flow.initial()
    u0 = u.copy() if case.initial == "planar_control" else None
    e0 = flow.energy(u)
    previous_e = e0
    loss = 0.0
    rows = [flow.sample(u, 0.0, loss, e0)]
    failed = None
    count = math.ceil(case.duration / case.step - 1e-12)
    report_every = max(1, round(0.5 / case.step))
    max_energy_increase = 0.0
    max_energy_error = 0.0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for i in range(1, count + 1):
            t = min(i * case.step, case.duration)
            dt = t - (i - 1) * case.step
            u, d = flow.step(u, dt)
            energy = flow.energy(u)
            if not math.isfinite(energy) or not math.isfinite(d):
                failed = {"time": t, "reason": "NONFINITE", "energy": None}
                break
            loss += d
            max_energy_increase = max(max_energy_increase, (energy - previous_e) / e0)
            max_energy_error = max(max_energy_error, abs(energy + loss - e0) / e0)
            if energy > 2 * e0:
                failed = {"time": t, "reason": "ENERGY_EXCEEDS_TWICE_INITIAL", "energy": energy}
                break
            previous_e = energy
            if i % report_every == 0 or i == count:
                rows.append(flow.sample(u, t, loss, e0))
    exact_error = None
    if u0 is not None and failed is None:
        exact = np.exp(-2 * case.nu * case.duration) * u0
        exact_error = math.sqrt(flow.energy(u - exact) / flow.energy(exact))
    return {
        "failure": failed,
        "samples": rows,
        "max_energy_increase_fraction_of_initial": max_energy_increase,
        "max_energy_budget_rel_error": max_energy_error,
        "exact_final_rel_l2_error": exact_error,
    }
