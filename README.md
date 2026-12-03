# Uniqueness of Connected Static Photon Surfaces Without an Equipotential Assumption

**Xiuzhi Yang · preprint · 3 December 2026**

The manuscript concerns a complete, one-ended, asymptotically flat static vacuum exterior in four spacetime dimensions with a single smooth compact connected static photon inner boundary. The boundary lapse is not assumed constant. The argument derives equipotentiality and recovers the Schwarzschild exterior beginning at areal radius (r=3m). It does not cover stationary rotating spacetimes, electrovacuum, or disconnected photon boundaries.

Section 7 uses Hirsch–Miao–Tam, Corollary 5.1, equation (5.6), at (p=2) and zero ADM mass, without an outer-minimizing hypothesis. [Published article](https://doi.org/10.4310/PAMQ.2024.v20.n2.a1) · [Open version](https://arxiv.org/abs/2211.06939)

ChatGPT assisted with the derivation. This preprint has not been peer reviewed.

## Files and reproduction

- `static_photon_surface_uniqueness.pdf`: preprint.
- `static_photon_surface_uniqueness.tex`: self-contained LaTeX source.
- `checks/verify_photon_identities.py`: symbolic checks for selected identities and constants. This is **not** formal verification of the geometric proof.
- `PREPRINT_METADATA.md`: suggested repository and deposit metadata.

Compile the manuscript with `latexmk -pdf static_photon_surface_uniqueness.tex` in a standard TeX Live distribution. Run the checks with Python 3 and SymPy (tested with SymPy 1.14.0):

```sh
python3 checks/verify_photon_identities.py
sha256sum -c SHA256SUMS.txt
```
