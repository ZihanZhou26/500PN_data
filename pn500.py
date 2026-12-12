"""Read the 500PN building blocks of arXiv:2612.17318 and assemble the waveform.

The data files hold exact rational coefficients of the series

    nu(epsilon), f(v), delta(v), f_tilde(v), delta_tilde(v), mst_ratio(epsilon)

for a test mass on a prograde circular equatorial orbit around a Kerr black
hole, for the modes ell = m = 2, 3, 4, 5 and the spins chi = 0, 0.1, ..., 0.9.
Here v = (M Omega)^(1/3) = sqrt(x) and epsilon = 2 M omega = 2 m v^3.

Example
-------
>>> import pn500
>>> mode = pn500.Mode(chi=0.9, ell=2)
>>> mode.hhat("0.2")            # Eq. (1) divided by the Newtonian mode and the energy
>>> mode.blocks("0.2")["nu"]

Only mpmath is required. gmpy2, if installed, makes loading much faster.
"""
from __future__ import annotations

import json
import sys
from fractions import Fraction
from pathlib import Path

import mpmath as mp
from mpmath.libmp import MPZ          # gmpy2.mpz when gmpy2 is installed, otherwise int

if MPZ is int and hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)     # the integers here have up to about 37,000 digits

ROOT = Path(__file__).resolve().parent
SPINS = tuple(f"{k / 10:.1f}" for k in range(10))
ELLS = (2, 3, 4, 5)
QUANTITIES = ("nu", "eigenvalue", "f", "delta", "f_tilde", "delta_tilde", "mst_ratio")


def mode_directory(chi, ell: int) -> Path:
    """Folder of one mode, e.g. ``chi_0.9/l2_m2``."""
    label = f"{float(chi):.1f}"
    if label not in SPINS or ell not in ELLS:
        raise ValueError("available: chi = 0, 0.1, ..., 0.9 and ell = m = 2, 3, 4, 5")
    return ROOT / f"chi_{label}" / f"l{ell}_m{ell}"


def load_series(chi, ell: int, quantity: str):
    """Return ``(header, rows)`` of one data file.

    ``rows`` is a list of ``(power, numerator, denominator)`` with exact
    integers. Powers that are not listed have a coefficient that is exactly
    zero, up to ``header["highest_power_computed"]``.
    """
    if quantity not in QUANTITIES:
        raise ValueError(f"quantity must be one of {QUANTITIES}")
    with open(mode_directory(chi, ell) / f"{quantity}.json") as stream:
        data = json.load(stream)
    rows = [(power, MPZ(num), MPZ(den)) for power, num, den in data.pop("coefficients")]
    return data, rows


def exact_coefficient(rows, power: int) -> Fraction:
    """One coefficient as a :class:`fractions.Fraction` (zero if not listed)."""
    for k, numerator, denominator in rows:
        if k == power:
            return Fraction(int(numerator), int(denominator))
    return Fraction(0)


def evaluate_series(rows, t, max_power: int | None = None):
    """Sum ``c_k t^k`` over the rows, optionally truncated at ``max_power``."""
    total = mp.mpf(0)
    for power, numerator, denominator in rows:
        if max_power is not None and power > max_power:
            break
        total += mp.mpf(numerator) / denominator * t ** power
    return total


class Mode:
    """The building blocks of one (chi, ell = m) mode and the waveform of Eq. (1)."""

    def __init__(self, chi, ell: int):
        self.ell = self.m = ell
        self.label = f"{float(chi):.1f}"
        self.rows = {}
        for name in ("nu", "f", "delta", "f_tilde", "delta_tilde", "mst_ratio"):
            header, self.rows[name] = load_series(chi, ell, name)
        self.chi = mp.mpf(Fraction(header["chi"]).numerator) / Fraction(header["chi"]).denominator

    def blocks(self, x, *, v_order: int = 1000, dps: int = 50):
        """Evaluate the building blocks and Lambda at ``x = (M Omega)^(2/3)``.

        ``v_order`` truncates the series in v; the series in epsilon are
        truncated at the corresponding order ``v_order // 3``.
        """
        with mp.workdps(dps + 30):
            x = mp.mpf(x)
            v = mp.sqrt(x)
            ell, m, chi = self.ell, self.m, self.chi
            epsilon = 2 * m * v ** 3                                   # 2 M omega
            kappa = mp.sqrt(1 - chi ** 2)
            tau = (epsilon - m * chi) / kappa
            nu = evaluate_series(self.rows["nu"], epsilon, v_order // 3)
            ratio = evaluate_series(self.rows["mst_ratio"], epsilon, v_order // 3)
            values = {name: evaluate_series(self.rows[name], v, v_order)
                      for name in ("f", "delta", "f_tilde", "delta_tilde")}
            gamma = mp.gamma
            # Eq. (S101)
            closed_form = ((2 * kappa * epsilon) ** (2 * nu + 1) * mp.exp(-1j * mp.pi * (nu + mp.mpf(1) / 2))
                           * gamma(-2 * nu) ** 2 * gamma(nu + 3 - 1j * epsilon) * gamma(nu + 1 - 1j * tau)
                           * gamma(nu - 1 - 1j * epsilon)
                           / (gamma(2 * nu + 2) ** 2 * gamma(2 - nu - 1j * epsilon) * gamma(-nu - 1j * tau)
                              * gamma(-2 - nu - 1j * epsilon)))
            values.update(x=x, v=v, epsilon=epsilon, kappa=kappa, tau=tau, nu=nu, mst_ratio=ratio,
                          Lambda=ratio * closed_form,
                          r0=(1 - chi * v ** 3) ** (mp.mpf(2) / 3) / x)          # Boyer-Lindquist radius / M
            return values

    def hhat(self, x, *, v_order: int = 1000, dps: int = 50):
        """Eq. (1) divided by the Newtonian multipole and the orbital energy.

        This is ``h_lm / (h_lm^(N) S^(0))`` for the modes ell = m, which have
        even ell + m (P = 0 in Eq. (2)).
        """
        with mp.workdps(dps + 30):
            b = self.blocks(x, v_order=v_order, dps=dps)
            ell, nu, epsilon = self.ell, b["nu"], b["epsilon"]
            gamma = mp.gamma
            base = epsilon * b["r0"]                                    # 2 omega r0

            def tail(q):                                                # Eq. (3)
                return (mp.exp(mp.pi * epsilon / 2 - 1j * mp.pi * (q - ell) / 2)
                        * gamma(q - 1 - 1j * epsilon) / gamma(2 * q + 2))

            first = (base ** (nu - ell) * tail(nu) * b["f"] * mp.exp(1j * b["delta"])
                     / (1 - b["Lambda"]))
            second = (base ** (-nu - 1 - ell) * tail(-nu - 1) * b["f_tilde"] * mp.exp(1j * b["delta_tilde"])
                      / (1 - 1 / b["Lambda"]))
            value = (gamma(2 * ell + 2) / gamma(ell - 1) * (2 * epsilon) ** (1j * epsilon)
                     * (first + second))
        with mp.workdps(dps):
            return +value


if __name__ == "__main__":
    for spin, radius in (("0.0", "0.1"), ("0.9", "0.2")):
        print(f"chi = {spin}, ell = m = 2, x = {radius}:  hhat =", mp.nstr(Mode(spin, 2).hhat(radius), 30))
