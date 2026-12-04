"""
GeoRTM 1D - Transport Module (v1.2)
===================================
One-dimensional finite-volume grid, porosity-permeability feedback and a
mass-conservative explicit advection-dispersion operator for the aqueous
component totals.

Changes relative to v1.0 (see CHANGELOG.md):
  * Water flux is spatially uniform, as continuity requires in 1D.  Porosity
    feedback enters through the harmonic-mean Kozeny-Carman permeability of
    the column under a fixed head drop (q = q0 * k_eff / k_eff,0), and the
    local pore-water velocity is v_i = q / phi_i.
  * The update is written for the conserved quantity phi*C (mol per m3 bulk),
    with an inflow-flux (Danckwerts-type) boundary at x = 0 and free outflow at
    x = L.  Inflow and outflow mass are returned so that solute budgets close.
  * Second-order TVD (van Leer-limited) advection replaces first-order upwind
    as the default.
v1.2: sub-stepping enforces the Harten condition Cr(2 - Cr) + 2 Dn <= 0.95;
    one limiter value per face shared by all components (default); a counter
    reports whether the positivity clip ever activates; analytical solution
    with first-order decay for the splitting-error test.
"""

from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple
import numpy as np


@dataclass
class Grid1D:
    """Uniform 1D finite-volume grid with constant cross-section."""
    n_cells: int = 50
    length_m: float = 100.0
    cross_section_m2: float = 1.0

    @property
    def dx(self) -> float:
        return self.length_m / max(1, self.n_cells)

    @property
    def x_centers(self) -> np.ndarray:
        return np.linspace(self.dx / 2.0, self.length_m - self.dx / 2.0, self.n_cells)

    @property
    def x_interfaces(self) -> np.ndarray:
        return np.linspace(0.0, self.length_m, self.n_cells + 1)

    @property
    def cell_volume_m3(self) -> float:
        return self.dx * self.cross_section_m2


def kozeny_carman_ratio(phi: np.ndarray, phi0: float,
                        min_ratio: float = 1e-4, max_ratio: float = 1e4) -> np.ndarray:
    """k/k0 = (phi/phi0)^3 * ((1-phi0)/(1-phi))^2  (Kozeny-Carman)."""
    phi = np.clip(np.asarray(phi, dtype=float), 1e-6, 0.999)
    r = (phi / phi0) ** 3 * ((1.0 - phi0) / (1.0 - phi)) ** 2
    return np.clip(r, min_ratio, max_ratio)


def darcy_flux_uniform(phi: np.ndarray, phi0: float, q0: float) -> Tuple[float, np.ndarray]:
    """Uniform Darcy flux under a fixed head drop.

    For cells in series the effective permeability is the harmonic mean of the
    cell permeabilities, so q = q0 * N / sum(k0/k_i).  Returns (q, k/k0 array).
    """
    kr = kozeny_carman_ratio(phi, phi0)
    k_eff_ratio = len(kr) / np.sum(1.0 / kr)
    return q0 * k_eff_ratio, kr


# Kept for backwards compatibility with the v1.0 GUI import.
def compute_kozeny_carman_velocity(porosity_arr, porosity_initial, v0, **_):
    q0 = v0 * porosity_initial
    q, _kr = darcy_flux_uniform(porosity_arr, porosity_initial, q0)
    return q / np.maximum(porosity_arr, 1e-6)


def compute_courant_number(v_max: float, dx: float, dt_s: float) -> float:
    """Courant number Cr = v dt / dx."""
    return 0.0 if dx <= 0 else v_max * dt_s / dx


def transport_substeps(q: float, phi: np.ndarray, D: np.ndarray, dx: float, dt_s: float,
                       safety: float = 0.95, scheme: str = "tvd") -> int:
    """Number of explicit sub-steps h = dt/n that satisfies, in every cell,

        Cr (2 - Cr) + 2 Dn <= safety     (scheme = "tvd")
        Cr + 2 Dn          <= safety     (scheme = "upwind")

    with Cr = q h / (phi_i dx) and Dn = max(phiD_face) h / (phi_i dx^2).
    The TVD condition is the sufficient condition of Harten's lemma for the
    van Leer-limited Lax-Wendroff flux with explicit central dispersion
    (Harten, 1983): writing the update as
        C_i^* = C_i - A_{i-1/2}(C_i - C_{i-1}) + B_{i+1/2}(C_{i+1} - C_i)
    gives A <= Cr[1 + (1 - Cr)] + Dn = Cr(2 - Cr) + Dn and B = Dn for any
    limiter with 0 <= psi(r) <= 2 and 0 <= psi(r)/r <= 2, so A + B <= 1 holds
    when Cr(2 - Cr) + 2 Dn <= 1."""
    phi = np.maximum(np.asarray(phi, dtype=float), 1e-6)
    D = np.asarray(D, dtype=float)
    phiD = phi * D
    phiD_face = np.concatenate(([phiD[0]], 0.5 * (phiD[1:] + phiD[:-1]), [0.0]))
    dmax = np.maximum(phiD_face[:-1], phiD_face[1:]) / phi          # per cell
    # Cr(2 - Cr) >= Cr, so the upwind-type count is a lower bound; increase until satisfied
    n = max(1, int(np.ceil(dt_s * float(np.max(q / (phi * dx) + 2.0 * dmax / (dx * dx))) / safety - 1e-12)))
    while True:
        h = dt_s / n
        cr = q * h / (phi * dx)
        dn = dmax * h / (dx * dx)
        lhs = (cr * (2.0 - cr) if scheme == "tvd" else cr) + 2.0 * dn
        if np.all(cr <= 1.0) and np.all(lhs <= safety):
            return n
        n += 1


def _van_leer(r: np.ndarray) -> np.ndarray:
    return (r + np.abs(r)) / (1.0 + np.abs(r))


def _limiter_ratio(c: np.ndarray, cin: float):
    """Upwind-gradient ratio r and downwind difference d1 at the N-1 interior
    faces; the inlet concentration is the ghost value upstream of cell 1."""
    up = c[:-1]
    dn = c[1:]
    upup = np.concatenate(([cin], c[:-2]))
    d1 = dn - up
    d0 = up - upup
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.where(np.abs(d1) > 0.0, d0 / d1, 0.0)
    return r, d1


def advect_disperse(conc: Dict[str, np.ndarray], phi: np.ndarray, q: float,
                    alpha_L: float, D_mol: float, dx: float, dt_s: float,
                    inlet_conc: Dict[str, float], scheme: str = "tvd",
                    limiter: str = "component", stats: Optional[dict] = None
                    ) -> Tuple[Dict[str, np.ndarray], Dict[str, float], Dict[str, float], int]:
    """Explicit, mass-conservative finite-volume advection-dispersion.

    Solves  d(phi C)/dt + d(q C)/dx - d/dx(phi D dC/dx) = 0,
    D = alpha_L * v + D_mol, v = q/phi (q uniform in space).

    scheme = "tvd"    : second-order flux-limited advection (Lax-Wendroff
                        flux with the van Leer limiter; van Leer, 1974; Sweby, 1984)
    scheme = "upwind" : first-order upwind advection
    limiter = "common": one limiter value per face, the minimum over all
                        components with a non-zero difference across that
                        face.  Every transported total then sees the same
                        face weights, so the update is a common mixture of
                        neighbouring cells and preserves charge balance of
                        fixed-charge ions.  The scheme stays TVD for every
                        component because psi_common <= psi_j(r_j).
    limiter = "component": an independent limiter value per component.

    Discretisation details: phi*D at a face is the arithmetic mean of the two
    cells; the Courant number in the limited flux uses the face porosity;
    the inlet concentration is the ghost value for the limiter at the first
    face.  Dispersion is central-difference.  Boundary conditions: total
    inflow flux q*C_in at x = 0 (third type); zero dispersive flux and
    advective outflow q*C_N at x = L.  Concentrations are mol per kg water;
    rho_w = 1000 kg m-3.

    `stats`, if given, accumulates the number of negative values produced by
    the update before the final clip (which a TVD/positivity-preserving
    update should never produce) and the largest such value.

    Returns (new_conc, inflow_mol_per_m2, outflow_mol_per_m2, n_substeps).
    """
    phi = np.asarray(phi, dtype=float)
    v = q / np.maximum(phi, 1e-6)
    D = alpha_L * v + D_mol
    phiD_face = 0.5 * (phi[1:] * D[1:] + phi[:-1] * D[:-1])
    n_sub = transport_substeps(q, phi, D, dx, dt_s, scheme=scheme)
    h = dt_s / n_sub
    v_face = q / (0.5 * (phi[1:] + phi[:-1]))
    cr_face = v_face * h / dx
    names = list(conc.keys())
    C = {s: np.array(conc[s], dtype=float) for s in names}
    cin = {s: float(inlet_conc.get(s, C[s][0])) for s in names}
    mass_in = {s: 0.0 for s in names}
    mass_out = {s: 0.0 for s in names}
    rho = 1000.0
    N = len(phi)
    for _ in range(n_sub):
        psi = {}
        if scheme == "tvd" and N > 1:
            rr = {s: _limiter_ratio(C[s], cin[s]) for s in names}
            if limiter == "common":
                pc = np.full(N - 1, 2.0)
                any_active = np.zeros(N - 1, dtype=bool)
                for s in names:
                    r, d1 = rr[s]
                    scale = max(float(np.max(np.abs(C[s]))), abs(cin[s]), 1e-300)
                    active = np.abs(d1) > 1e-12 * scale
                    any_active |= active
                    pc = np.where(active, np.minimum(pc, _van_leer(r)), pc)
                # a face where no component differs carries no flux correction
                pc = np.where(any_active, pc, 0.0)
                for s in names:
                    psi[s] = pc
            else:
                for s in names:
                    psi[s] = _van_leer(rr[s][0])
        for s in names:
            c = C[s]
            F = np.empty(N + 1)
            F[0] = q * cin[s]
            if scheme == "tvd" and N > 1:
                d1 = c[1:] - c[:-1]
                c_face = c[:-1] + 0.5 * psi[s] * (1.0 - cr_face) * d1
            else:
                c_face = c[:-1]
            F[1:-1] = q * c_face - phiD_face * (c[1:] - c[:-1]) / dx
            F[-1] = q * c[-1]
            c = c + (h / (phi * dx)) * (F[:-1] - F[1:])
            mass_in[s] += F[0] * h * rho
            mass_out[s] += F[-1] * h * rho
            C[s] = c
    new = {}
    for s in names:
        c = C[s]
        if stats is not None:
            neg = c < 0.0
            stats["n_negative"] = stats.get("n_negative", 0) + int(np.count_nonzero(neg))
            if np.any(neg):
                stats["min_negative"] = min(stats.get("min_negative", 0.0), float(c[neg].min()))
        new[s] = np.maximum(c, 0.0)
    return new, mass_in, mass_out, n_sub


def ogata_banks(x: np.ndarray, t: float, v: float, D: float, c0: float = 1.0) -> np.ndarray:
    """Analytical solution for a continuous step input (Ogata and Banks, 1961)."""
    from scipy.special import erfc
    x = np.asarray(x, dtype=float)
    a = (x - v * t) / (2.0 * np.sqrt(D * t))
    b = (x + v * t) / (2.0 * np.sqrt(D * t))
    with np.errstate(over="ignore", invalid="ignore"):
        term2 = np.exp(np.minimum(v * x / D, 700.0)) * erfc(b)
    return 0.5 * c0 * (erfc(a) + np.nan_to_num(term2))


def third_type_analytical(x: np.ndarray, t: float, v: float, D: float, c0: float = 1.0) -> np.ndarray:
    """Resident concentration for a flux-type (third-type) inlet on a
    semi-infinite column (van Genuchten and Alves, 1982).  Matches the inflow
    boundary used by advect_disperse."""
    from scipy.special import erfc, erfcx
    x = np.asarray(x, dtype=float)
    s = 2.0 * np.sqrt(D * t)
    a = (x - v * t) / s
    b = (x + v * t) / s
    # exp(vx/D)*erfc(b) = exp(vx/D - b^2) * erfcx(b) for stability
    e_b = np.exp(v * x / D - b * b) * erfcx(b)
    term1 = 0.5 * erfc(a)
    term2 = np.sqrt(v * v * t / (np.pi * D)) * np.exp(-a * a)
    term3 = 0.5 * (1.0 + v * x / D + v * v * t / D) * e_b
    return c0 * (term1 + term2 - term3)


def third_type_decay(x: np.ndarray, t: float, v: float, D: float, mu: float,
                     c0: float = 1.0) -> np.ndarray:
    """Resident concentration for a flux-type inlet on a semi-infinite column
    with first-order decay (rate constant mu), zero initial concentration
    (van Genuchten and Alves, 1982).  Reduces to third_type_analytical as
    mu -> 0."""
    from scipy.special import erfc, erfcx
    x = np.asarray(x, dtype=float)
    if mu <= 0:
        return third_type_analytical(x, t, v, D, c0)
    u = v * np.sqrt(1.0 + 4.0 * mu * D / (v * v))
    s = 2.0 * np.sqrt(D * t)

    def e_erfc(expo, z):
        # exp(expo) * erfc(z) evaluated stably
        z = np.asarray(z, dtype=float)
        out = np.where(z > 0, np.exp(expo - z * z) * erfcx(np.maximum(z, 0.0)),
                       np.exp(np.minimum(expo, 700.0)) * erfc(z))
        return out
    t1 = v / (v + u) * e_erfc((v - u) * x / (2 * D), (x - u * t) / s)
    t2 = v / (v - u) * e_erfc((v + u) * x / (2 * D), (x + u * t) / s)
    t3 = v * v / (2 * mu * D) * e_erfc(v * x / D - mu * t, (x + v * t) / s)
    return c0 * (t1 + t2 + t3)
