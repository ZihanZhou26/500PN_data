# 500PN data for black-hole perturbation theory

Exact post-Newtonian coefficients of the waveform building blocks computed in

> J. Parra-Martinez and Z. Zhou, *Priming black-hole perturbations for the strong field*,
> [arXiv:2612.17318](https://arxiv.org/abs/2612.17318).

The data describe a test mass on a prograde, circular, equatorial orbit around a
Kerr black hole. They cover the gravitational modes $\ell=m=2,3,4,5$ in the
spin-weighted spheroidal basis, at the ten spins $\chi=0,0.1,\dots,0.9$. Every
series is given through 500PN, that is through $x^{500}=v^{1000}$.

Equation numbers below refer to the paper; numbers starting with S are in its
Supplemental Material.

## Layout

```text
chi_0.0/ ... chi_0.9/          one folder per spin
  l2_m2/ ... l5_m5/            one folder per mode
    nu.json                    renormalized angular momentum
    f.json  delta.json         amplitude and phase of the first term of Eq. (2)
    f_tilde.json  delta_tilde.json   amplitude and phase of the second term
    mst_ratio.json             ratio of MST sums that enters Lambda
    eigenvalue.json            angular separation constant (spinning cases only)
    conversion_check.json      record of the consistency check described below
pn500.py                       loader, and the waveform of Eq. (1)
example.ipynb                  short walkthrough
SHA256SUMS                     checksums of all data files
```

## What each file contains

| File | Quantity | Defined in | Series in | Highest power |
|---|---|---|---|---|
| `nu.json` | $\nu$ | Eqs. (5), (S24) | $\epsilon$ | $\epsilon^{600}$ for $\chi=0$, $\epsilon^{560}$ otherwise |
| `f.json` | $f_{\ell m}$ | Eqs. (2), (S63) | $v$ | $v^{1000}$ |
| `delta.json` | $\delta_{\ell m}$ (radians) | Eqs. (2), (S63) | $v$ | $v^{1000}$ |
| `f_tilde.json` | $\tilde f_{\ell m}$ | Eqs. (2), (S63) | $v$ | $v^{1000}$ |
| `delta_tilde.json` | $\tilde\delta_{\ell m}$ (radians) | Eqs. (2), (S63) | $v$ | $v^{1000}$ |
| `mst_ratio.json` | $U_{-\nu-1}V_\nu/(V_{-\nu-1}U_\nu)$ | Eqs. (S100), (S101) | $\epsilon$ | $\epsilon^{333}$ for $\chi=0$, $\epsilon^{334}$ otherwise |
| `eigenvalue.json` | $\lambda=A_{s\ell m}+c^2-2mc$ | Eq. (S26) | $\epsilon$ | $\epsilon^{560}$ |

The variables are

$$x=(M\Omega)^{2/3},\qquad v=\sqrt{x},\qquad \epsilon=2M\omega=2m\,v^{3},$$

with $\Omega$ the orbital frequency and $\omega=m\Omega$. For $\chi=0$ the
separation constant is the number $(\ell-1)(\ell+2)$, so there is no
`eigenvalue.json`.

`mst_ratio.json` holds only the part of $\Lambda$ that has rational
coefficients. The full factor is this ratio times the powers and Gamma
functions written out in Eq. (S101):

$$\Lambda=\frac{U_{-\nu-1}V_\nu}{V_{-\nu-1}U_\nu}\,(2\kappa\epsilon)^{2\nu+1}e^{-i\pi(\nu+\frac12)}
\frac{\Gamma(-2\nu)^2\,\Gamma(\nu+3-i\epsilon)\,\Gamma(\nu+1-i\tau)\,\Gamma(\nu-1-i\epsilon)}
{\Gamma(2\nu+2)^2\,\Gamma(2-\nu-i\epsilon)\,\Gamma(-\nu-i\tau)\,\Gamma(-2-\nu-i\epsilon)},$$

with $\kappa=\sqrt{1-\chi^2}$ and $\tau=(\epsilon-m\chi)/\kappa$.

## File format

Each file is JSON. A header states the quantity, the spin as an exact fraction,
the mode, the expansion variable and the highest power computed. The
coefficients follow, one per line:

```json
"coefficients": [
[0,"1","1"],
[2,"-43","21"],
[3,"-6","5"],
```

A row is `[power, numerator, denominator]`, with the integers written as
strings. Powers that are not listed have a coefficient that is exactly zero, up
to `highest_power_computed`. Higher powers were not computed.

The integers are large: at $v^{1000}$ the numerators and denominators have
about 37,000 digits. In Python, `gmpy2.mpz` parses them much faster than `int`.
Recent Python versions refuse to convert strings this long with `int` unless
you first call `sys.set_int_max_str_digits(0)`; `pn500.py` does this for you.

## Reading and evaluating

`pn500.py` needs only `mpmath`; it uses `gmpy2` when available.

```python
import pn500

header, rows = pn500.load_series(chi=0.9, ell=2, quantity="f")
pn500.exact_coefficient(rows, 4)          # Fraction(-38291, 18900)

mode = pn500.Mode(chi=0.9, ell=2)
mode.blocks("0.2")                        # nu, f, delta, f_tilde, delta_tilde, Lambda at x = 0.2
mode.hhat("0.2")                          # Eq. (1) divided by the Newtonian mode and the energy
```

`Mode.hhat` sums the truncated series and inserts them in Eqs. (1) to (3). It
does not apply the resummation of Eqs. (15) to (17), so it converges only inside
the radius of convergence of the PN series given in Table I.

In Mathematica, `Import["chi_0.9/l2_m2/f.json", "RawJSON"]["coefficients"]`
returns the rows; apply `ToExpression` to the two strings of each row.

## Relation to the notation of Cipriani et al.

Ref. [16] of the paper (arXiv:2602.08833) writes the waveform in terms of
$\rho_{\ell m}$, $\delta_{\ell m}$, $\tilde f_{\ell m}$ and $\tilde\delta_{\ell m}$
with $z_{\ell m}=(\rho_{\ell m})^\ell e^{i\delta_{\ell m}}$. For the modes here
($\ell+m$ even), Eqs. (S2) and (S6) give, at $\chi=0$,

$$f_{\ell m}=(\rho_{\ell m})^{\ell},\qquad
\tilde f_{\ell m}e^{i\tilde\delta_{\ell m}}\Big|_{\rm here}
= z_{\ell m}\,\tilde z_{\ell m}\Big|_{\rm Ref.\,[16]} .$$

The phase $\delta_{\ell m}$ is the same in both notations.

## Checks

The coefficients were reconstructed from several thousand runs modulo
word-sized primes and compared with runs at eight primes that were not used in
the reconstruction, as described in Sec. IV G of the Supplemental Material.

The files here were then rewritten in the notation of the paper. After that
step, each mode was compared, modulo two 61-bit primes, with the separately
reconstructed complex series $f e^{i\delta}$ and
$\tilde f e^{i\tilde\delta}$: all coefficients through $v^{1000}$ agree.
`conversion_check.json` in each mode folder records this.

To verify a download:

```bash
sha256sum -c SHA256SUMS
```

## Citation

If you use these data, please cite arXiv:2612.17318.
