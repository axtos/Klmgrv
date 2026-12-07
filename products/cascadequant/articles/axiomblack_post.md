# The Hidden Order in Market Chaos: How Turbulence Mathematics Predicts Volatility

*AxiomBlack Research · June 2026 · revised December 2026*

> **Revised December 2026.** An independent check (Lean 4 proofs plus high-precision numerics) found errors in the first version of this post, now corrected: the "experiment" table actually reproduced the SL formula; the K41 point on the spectrum is f ≈ 2.97, not 2.79; the "partition function" section had a sign error and overstated its link to turbulence; and the option model has inputs that the post called parameter-free.

---

Markets feel like weather: unpredictable, chaotic, occasionally violent. Yet the same mathematics that describes the energy cascade in a hurricane also describes the clustering of volatility spikes in equity returns. This post introduces the **log-Poisson cascade** — a model originally developed to explain turbulent fluid dynamics — and shows why it may be the most physically grounded model of market volatility available.

## The Problem with Normal Distributions

Standard quantitative finance starts from Black-Scholes: log-returns are normally distributed. Clean, tractable, and wrong in the tails. The 2008 crash, the 2020 COVID drop, the 2022 rate shock — these were all "impossible" 6-sigma events by normal-distribution standards. Yet they keep happening.

The fat-tail problem is well-known. What's less known is *why* markets have fat tails — and whether that reason gives us a predictive model.

The reason is **scale invariance**: the same processes that generate small daily fluctuations also generate crashes. This isn't a coincidence. It's structure.

## Turbulence as a Template

In 1994, physicists Zhen-Su She and Emmanuel Lévêque proposed an influential model for a decades-old problem in fluid turbulence: how the statistical moments of velocity fluctuations scale with measurement scale. The **She-Lévêque (SL) formula** gives the scaling exponents ζ_p as:

$$\zeta_p = \frac{p}{9} + 2\left(1 - \left(\frac{2}{3}\right)^{p/3}\right)$$

The formula is generally reported to agree well with measured exponents at low and moderate p, while measurements at very high Reynolds number show high-order exponents saturating below it (Iyer, Sreenivasan & Yeung 2020). Its predictions are:

| Moment order *p* | SL formula |
|:---:|:---:|
| 1 | 0.364 |
| 2 | 0.696 |
| 3 | **1.000** (exact) |
| 4 | 1.280 |
| 5 | 1.538 |
| 6 | 1.778 |

*(The first version of this post listed an "Experiment" column. Those values were the SL predictions rounded to three decimals, not measurements, so the column has been removed until real values are transcribed from the cited papers.)*

The ζ_3 = 1 entry is not a fit: it follows from an exact energy conservation law (Kolmogorov's 4/5 law). Everything else is a prediction from a single mathematical structure.

![Structure-function exponents: SL formula and K41](../figures/fig1_zeta.png)

*Figure 1: SL scaling exponents (blue line) and K41 linear prediction (red dashed). The green points are a placeholder table of SL values, not measured data; regenerate this figure with sourced measurements before publishing.*

## What Is a Log-Poisson Cascade?

The SL formula emerges from a **log-Poisson multiplicative cascade**: energy flows from large scales to small scales through a hierarchy of eddies. At each scale transition, a random number of "singular events" (intense vortex filaments) occur, each multiplying the local energy by a factor q < 1.

Formally, if you track the log of the velocity increment log|δu_r| as you vary the scale r, you get:

$$\log|\delta u_r| = -s \cdot \gamma_\infty - N(s) \cdot \mu$$

where:
- s = log(L/r) is the *cascade depth* (how many scale octaves below the outer scale)
- N(s) ~ Poisson(λs) is the number of singular events down to scale r
- γ_∞ = 1/9 is the Hölder exponent of the most singular structures (vortex filaments)  
- μ = (1/3)ln(3/2) ≈ 0.135 is the jump size per singular event
- λ = 2 is the mean rate of singular events per cascade step

This means log-velocity-increments follow a **compound Poisson distribution** — a discrete mixture of atom locations, each weighted by a Poisson probability.

### The Multifractal Spectrum

The cascade produces a multifractal: different spatial regions have different local Hölder exponents h (local smoothness). The *fractal dimension* f(h) of the set of points with exponent h is:

$$f(h) = 3 - \lambda + \lambda u(1 - \ln u), \quad u = \frac{h - \gamma_\infty}{\lambda \mu}$$

For She-Lévêque (λ = 2) this is 1 + 2u(1 − ln u).

![Multifractal spectrum f(h)](../figures/fig2_spectrum.png)

*Figure 2: Multifractal spectrum f(h) for the SL cascade. The minimum h=1/9 corresponds to vortex filaments (fractal dimension 1). K41 sits at h=1/3 with f≈2.97: close to, but below, the space-filling f=3 expected from purely self-similar flow.*

## The Hankel Identity: A Fingerprint for Cascade Statistics

Here is the key mathematical fact that separates log-Poisson cascades from the other standard scale-invariant models.

For a compound Poisson distribution, the log-cumulants satisfy:

$$\kappa_n = (-1)^n \lambda s \mu^n, \quad n \geq 2$$

This gives an exact constraint involving no free parameters:

$$\boxed{\kappa_3^2 = \kappa_2 \cdot \kappa_4}$$

This is the **Hankel identity**. No fitting. No free parameters. If your data is truly log-Poisson, the ratio κ₃²/(κ₂·κ₄) equals exactly 1.0, whatever the cascade's parameters. That makes it a test for the log-Poisson *family*: it can't tell you whether the parameters match She-Lévêque.

Compare this to other models:
- **Lognormal (K62)**: κ₃ = κ₄ = 0 → ratio is 0/0 = undefined (effectively 0)
- **Log-stable**: κ₃, κ₄ diverge → ratio diverges
- **Log-Poisson (SL)**: ratio = **exactly 1.0** at all scales

![Hankel test: log-Poisson vs lognormal](../figures/fig4_hankel.png)

*Figure 4: The Hankel ratio κ₃²/(κ₂·κ₄) across cascade depths for simulated log-Poisson data (blue circles, near 1.0) and lognormal data (orange squares, near 0). The parameter-free prediction ratio=1 cleanly separates the two models.*

You can test any empirical time series — turbulence data, equity returns, FX rates — with this identity. Code:

```python
from cascadequant import CascadeFingerprintTest

# log_increments = log|X_{t+1} - X_t| for your time series
result = CascadeFingerprintTest(log_increments).run()
print(result.summary())
# e.g. Hankel ratio κ₃²/(κ₂κ₄) = 0.97 ± 0.12  → consistent with log-Poisson (illustrative output)
```

## A Detour into Number Theory (and Its Limits)

Our code also studies the product

$$Z_{\rm dyn}(p) = \prod_{n \geq 1} \left(1 - q^{np}\right)$$

This is the **q-Pochhammer symbol** (q;q)_∞ evaluated at q^p — the same object that appears in the Dedekind eta function of modular forms, string theory partition functions, and the Rogers-Ramanujan identities.

An important caveat: this product is **not** the cascade's moment generating function, and we have no derivation connecting it to the turbulence statistics. (The cascade's moment generating function is e^{−sζ_p}, about 0.695 at s = p = 1; the product is about 0.0000355.) Everything in this section is a property of the product itself, and it holds for any q between 0 and 1, not just the She-Lévêque value.

Its log-derivative has a clean asymptotic form:

$$\frac{d}{dp} \log Z_{\rm dyn}(p) = \frac{\pi^2}{6\mu p^2} - \frac{1}{2p} + \frac{\mu}{24} + O\left(e^{-4\pi^2/(\mu p)}\right)$$

The leading term π²/(6μp²) dominates at small p. The three-term formula matches the exact value to precision limited only by double-precision floating point (~10⁻¹³).

The partition function obeys an **S-duality** (modular symmetry):

$$Z_{\rm dyn}\!\left(\frac{4\pi^2}{\mu^2 p}\right) = \exp\!\left(\frac{\pi^2}{6\mu p} - \frac{\mu p}{24}\right) \sqrt{\frac{\mu p}{2\pi}} \cdot Z_{\rm dyn}(p)$$

This is the classical transformation τ → −1/τ of the Dedekind eta function. The Mellin transform of the log-derivative is:

$$\mathcal{M}(s) = \int_0^\infty \left(\frac{d}{dp}\log Z_{\rm dyn}\right) p^{s-1}\, dp = \Gamma(s)\, \mu^{1-s}\, \zeta(s)\,\zeta(s-1)$$

where ζ(s) is the Riemann zeta function. Both facts are textbook number theory. They are elegant, but they don't show that turbulence "encodes" the Riemann zeta function: they hold for any q, so they carry no information about the She-Lévêque cascade itself.

![Partition function and S-duality formula](../figures/fig6_partition.png)

*Figure 6: Left — exact Z_dyn(p) (blue) vs the 3-term S-dual formula (red dashed). The curves overlap to 10⁻¹³. Right — absolute error: the formula is limited by double-precision float noise, not by approximation error.*

## Application: Cascade Volatility Pricing

Market log-returns show scale-invariant statistics similar to turbulence. If log-volatility follows a log-Poisson cascade, then:

1. **The Hankel fingerprint test will flag it** — κ₃²/(κ₂κ₄) ≈ 1 for real vol-of-vol data
2. **The compound Poisson PDF gives better tail estimates** than normal or t-distributions
3. **Option prices can be computed analytically** from the cascade PDF

The cascade option pricer computes prices as a discrete mixture of Black-Scholes atoms, risk-neutrally adjusted:

```python
from cascadequant import CascadeVolatility

cv = CascadeVolatility(s=0.25, sigma=0.10)  # s=cascade depth, sigma=total vol
iv = cv.implied_vol(100, 95, 0.25, 0.0, 'put', sigma_spread=0.10)
print(f"Cascade IV (OTM put): {iv*100:.1f}%")  # ~27.8%
```

The cascade model produces a **left-skew vol smile** — exactly what equity options markets show:

![Vol smile: cascade vs Black-Scholes](../figures/fig5_smile.png)

*Figure 5: Cascade model implied volatility (blue) vs flat Black-Scholes smile (red dashed). The cascade produces the characteristic left-skew (higher IV for OTM puts) without fitting the smile itself; it follows from the cascade statistics given the inputs s, λ and σ_spread.*

## Why This Matters

Standard stochastic vol models (Heston, SABR, rough vol) fit the observed smile empirically. The cascade model instead produces a skewed smile from a small set of structural inputs:

- The left-skew arises because singular events (market crashes) preferentially decrease the asset level — exactly analogous to vortex filaments preferentially dissipating energy
- In turbulence, μ ≈ 0.135 has a physical interpretation (KS entropy of the cascade). Whether μ estimated from market data comes out anywhere near that value is an open, testable question; we haven't shown it
- The Hankel test provides a falsifiable prediction: real market vol-of-vol data should satisfy κ₃²/(κ₂κ₄) ≈ 1

## Getting Started

The `cascadequant` package implements all of the above:

```bash
pip install cascadequant  # coming soon to PyPI
```

Or from source:

```bash
git clone https://github.com/axtos/klmgrv
cd klmgrv/products/cascadequant
pip install -e ".[dev]"
```

```python
from cascadequant import she_leveque, CascadeFingerprintTest, CascadeVolatility

# Turbulence exponents
mdl = she_leveque()
print(mdl.zeta([1,2,3,4,5,6]))  # [0.364, 0.696, 1.000, 1.280, 1.538, 1.778]

# Fingerprint test on your data
result = CascadeFingerprintTest(log_increments).run()
print(result.summary())

# Options pricing
cv = CascadeVolatility(s=0.25, sigma=0.10)
iv_surface = cv.vol_surface(100, [0.85, 0.90, 0.95, 1.00, 1.05, 1.10, 1.15],
                             [0.1, 0.25, 0.5, 1.0])
```

## References

- She & Lévêque (1994). *Universal scaling laws in fully developed turbulence.* Phys. Rev. Lett. 72(3):336. [doi:10.1103/PhysRevLett.72.336](https://doi.org/10.1103/PhysRevLett.72.336)
- Kolmogorov (1962). *A refinement of previous hypotheses concerning the local structure of turbulence.* J. Fluid Mech. 13:82–85.
- Anselmet, Gagne, Hopfinger & Antonia (1984). *High-order velocity structure functions in turbulent shear flows.* J. Fluid Mech. 140:63–89.
- Gotoh, Fukayama & Nakano (2002). *Velocity field statistics in homogeneous steady turbulence.* Phys. Fluids 14(3):1065–1081.
- Iyer, Sreenivasan & Yeung (2020). *Scaling exponents saturate in three-dimensional isotropic turbulence.* Phys. Rev. Fluids 5:054605.
- Muzy, Bacry & Arneodo (1993). *Multifractal formalism for fractal signals.* Phys. Rev. E 47(2):875.
- Mandelbrot (1997). *Fractals and Scaling in Finance.* Springer.
- Bacry, Muzy & Arneodo (2001). *Log-infinitely divisible multifractal processes.* Commun. Math. Phys. 236:449–475.

---

*Questions? Contact research@axiomblack.com. The cascadequant package and all figures are open source at [github.com/axtos/klmgrv](https://github.com/axtos/klmgrv).*
