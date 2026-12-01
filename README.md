# Karlsson's Redshift Periodicity as an Efimov Spectrum

**A Zero-Parameter Prediction from Vacuum Mode Structure in Isothermal Halos**

**Author:** Keith Brodie (2026), with AI assistance (Claude/Anthropic, Grok/xAI, Gemini 4 Neon/Google)

[DOI: 10.5281/zenodo.18664930](https://doi.org/10.5281/zenodo.18664930)

> **Status Update (2026-12-01 — v4): RETIRED / WITHDRAWN. Preserved as historical record.**
>
> Subsequent auditing established that this paper's observational premise, boundary assumption, and statistical validation do not hold:
> - **No underlying observational periodicity (paper is moot):** Uniformly selected modern surveys—Tang & Zhang (2005, *ApJ* 633, 41; >46,000 SDSS/2dF quasars and QSO–galaxy pairs) and Hawkins, Maddox & Merrifield (2002, *MNRAS* 336, L13; 1,647 2dF QSO–galaxy pairs)—find **no evidence** for Karlsson's Δlog₁₀(1+z) = 0.089 periodicity once survey selection effects are accounted for. The paper's own raw Arp-pair test (Sec. 4.3) also returned null (p ≈ 0.37).
> - **No definitive spacetime boundary at a galaxy halo:** Weak lensing out to ~1 Mpc (Mistele et al. 2024), satellite kinematics, and background quasar sightlines show galaxy halos have smooth, weak potentials (2GM/rc² ~ 5 × 10⁻⁷), not sharp codimension-2 spacetime boundaries or horizons as required by Donnelly & Freidel (2016).
> - **Invalid (circular) Monte Carlo validation (`reproduce.py`):** The claimed p < 0.00002 tested g = 24π² against 8 "observed peak positions" that are themselves the rounded output of Karlsson's evenly spaced formula (10^(0.089n − 0.0632) − 1), rather than raw observational data.
>
> **[Read the v4 Retirement Notice & preserved v3 text](paper.md)**

## Historical Summary (v3, February 2026 — Retired)

Version 3 attempted to derive Karlsson's Δlog₁₀(1+z) = 0.089 spacing from an Efimov coupling g = 6 × (2π)² = 24π² in isothermal galaxy halos. As detailed in the Retirement Notice above, the paper is retired.

## Files

- [`paper.md`](paper.md) — Latest version (v4 Retirement Notice + preserved v3 text, GitHub-rendered)
- [`reproduce.py`](reproduce.py) — Historical v3 script (contains the circular Monte Carlo test documented above)
- `figures/` — Historical v3 figures
- `LICENSE` — CC BY 4.0

## Running the Code

```bash
pip install numpy scipy mpmath matplotlib
python reproduce.py
```

## Related Papers

1. **Paper 1:** K. Brodie, "Quantized Inertia as a Boundary Correction to Jacobson's Thermodynamic Spacetime" (2026). [DOI: 10.5281/zenodo.18664800](https://doi.org/10.5281/zenodo.18664800)

2. **Paper 3:** K. Brodie, "Accelerated Structure Formation from Horizon Thermodynamics" (2026). [DOI: 10.5281/zenodo.18665076](https://doi.org/10.5281/zenodo.18665076)

3. **Paper 4:** K. Brodie, "The Radial Acceleration Relation from Two-Horizon Entropy Sharing with Zero Free Parameters" (2026). [DOI: 10.5281/zenodo.18677307](https://doi.org/10.5281/zenodo.18677307)

## License

This work is licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
