# Log-Poisson Cascade Analytics: From Turbulence Partition Functions to Financial Volatility

> **Revision note (December 2026).** This draft was checked with Lean 4 + Mathlib and high-precision numerics (`lean-check/REPORT.md` in the Kolmogorov project). Corrections made in this revision:
> 1. §2 previously stated that Z_dyn(p) = ∏(1 − q^{np}) is the moment generating function E[e^{pY}] of the cascade. **That is false.** The MGF is E[e^{pY}] = e^{−sζ_p} (≈ 0.695 at s = p = 1), while ∏(1 − q^n) ≈ 3.55 × 10⁻⁵. No derivation of Z_dyn from the cascade is given in this draft, so §§3–4 are results about the q-Pochhammer product at the SL value of q, not about turbulence statistics.
> 2. R1/§4 had a sign error: d/dp log Z_dyn = +μΣσ_1(m)q^{mp}. The Mellin identity holds for f = +d/dp log Z_dyn.
> 3. §4's identity and §3's S-duality are classical (Dedekind eta transformation; Σσ_1(m)m^{−s} = ζ(s)ζ(s−1)) and hold for every q ∈ (0, 1). They are restated here, not new.
> 4. §8 previously claimed agreement with experiment on the basis of a table that reproduced SL values; that comparison is withdrawn until measured values are transcribed from [2–4].
> 5. "No free parameters" claims for the option model are corrected: σ_spread, s and λ are inputs.

**Abstract**

We collect the mathematics of the She-Lévêque (1994) log-Poisson energy cascade used by the `cascadequant` package, and apply the cascade to financial volatility modeling. Alongside the cascade we study the q-Pochhammer product Z_dyn(p) = ∏_{n≥1}(1 − q^{np}) at the SL cascade ratio q = (2/3)^{1/3}; this product is not the cascade's moment generating function (see the revision note). We record four results:

**(R1)** The Mellin transform of +d/dp log Z_dyn equals Γ(s)μ^{1−s}ζ(s)ζ(s−1). This is a classical identity, valid for every q ∈ (0, 1).

**(R2)** Z_dyn obeys the S-duality of the Dedekind eta function (τ → −1/τ), confirmed numerically to ~10^{−15}. The three-term asymptotic formula μp/24 + ½log(2π/μp) − π²/(6μp) matches log Z_dyn to ~10^{−13} for all p ≥ 0.5.

**(R3)** The Hankel identity κ_3² = κ_2·κ_4 holds exactly for every log-Poisson cascade (any λ, μ, s) and fails for lognormal (κ_3 = 0) and log-stable (κ_3, κ_4 diverge) models. It tests for the log-Poisson family; it cannot confirm the SL parameter values.

**(R4)** Risk-neutralized compound Poisson option pricing produces a left-skew implied volatility smile with no parameters fitted to the smile itself (σ_spread, s and λ are model inputs). Cascade parameters can be estimated from market data via log-cumulants; whether markets give μ near the turbulence value (1/3)ln(3/2) is untested.

We provide open-source Python implementations of all results in the `cascadequant` package.

---

## 1. Introduction

The She-Lévêque formula [1] for turbulent structure-function scaling exponents:

$$\zeta_p = \frac{p}{9} + 2\left(1 - q^p\right), \quad q = \left(\frac{2}{3}\right)^{1/3}$$

is among the most widely used models of intermittency in fluid turbulence and is generally reported to agree well with measured exponents at low and moderate p [2, 3]; at high p and high Reynolds number, measured exponents have been reported to saturate below it [4].

The formula arises from a **log-Poisson multiplicative cascade**: the log-velocity-increment at scale r relative to outer scale L is:

$$Y = \log\left|\frac{\delta u_r}{u_L}\right| = -s\gamma_\infty - N(s)\mu$$

where s = log(L/r), γ_∞ = 1/9, N(s) ~ Poisson(λs) with λ = 2, and μ = (1/3)log(3/2) ≈ 0.1352. The Poisson rate λ = 2 is the *codimension* of the most singular structures (vortex filaments: d = 3 − 2 = 1-dimensional).

**This note** (1) records the classical modular and Mellin properties of the q-Pochhammer product at the SL value of q, (2) derives the log-cumulant (Hankel) identity of the cascade and turns it into a statistical test, and (3) implements a cascade-based financial volatility model. Item (1) is background mathematics: it holds for any q ∈ (0, 1) and does not by itself connect turbulence to number theory.

---

## 2. The Dynamical Partition Function

**The cascade's moment generating function.** For Y = −sγ_∞ − N(s)μ with N(s) ~ Poisson(λs), the Poisson generating function gives

$$\mathbb{E}\left[e^{pY}\right] = \exp\!\big(-s\,[\gamma_\infty p + \lambda(1 - q^p)]\big) = e^{-s\zeta_p},$$

which is exactly how the SL exponents arise.

**Definition.** Separately, define the *dynamical partition function*

$$Z_{\rm dyn}(p) = \prod_{n \geq 1}\left(1 - q^{np}\right), \qquad \log Z_{\rm dyn}(p) = \sum_{n=1}^\infty \log\left(1 - q^{np}\right),$$

the q-Pochhammer (Euler) product evaluated at q^p. **It is not the MGF above** (an earlier draft said it was): at s = p = 1, E[e^{pY}] = e^{−ζ_1} ≈ 0.695, whereas Z_dyn(1) ≈ 3.55 × 10⁻⁵. Every factor of Z_dyn lies in (0, 1), so Z_dyn(1) ≤ 1 − q ≈ 0.126 already rules out equality. A physical derivation of Z_dyn from the cascade remains open.

**Connection to Dedekind eta.** Writing q = e^{-μ} and τ = iμp/(2π):

$$Z_{\rm dyn}(p) = e^{μp/24}\, \eta\!\left(\frac{iμp}{2\pi}\right)$$

where η(τ) = e^{πiτ/12}∏_{n≥1}(1 − e^{2πinτ}) is the Dedekind eta function.

---

## 3. S-Duality Functional Equation

**Theorem (R54).** For all p > 0:

$$Z_{\rm dyn}\!\left(\frac{4\pi^2}{\mu^2 p}\right) = \exp\!\left(\frac{\pi^2}{6\mu p} - \frac{\mu p}{24}\right)\!\sqrt{\frac{\mu p}{2\pi}}\; Z_{\rm dyn}(p) \tag{1}$$

**Proof.** This is a consequence of the modular transformation η(−1/τ) = √(−iτ) η(τ) applied with τ = iμp/(2π). Setting τ' = −1/τ = 2πi/(μp) gives τ' = iμp'/(2π) with p' = 4π²/(μ²p). Computing:

$$e^{-\mu p'/24}Z_{\rm dyn}(p') = \eta(\tau') = \sqrt{-i\tau}\;\eta(\tau) = \sqrt{\frac{\mu p}{2\pi}}\; e^{-\mu p/24}Z_{\rm dyn}(p)$$

Since μp'/24 = π²/(6μp), this is equation (1). ∎ (The same identity at p = 1 gives η(iμ/2π) = √(2π/μ) η(2πi/μ); the Lean development proves the inverted factor √(μ/2π), which appeared in an earlier analysis script, false.)

**Asymptotic formula.** Setting p_dual = 4π²/(μ²p) and applying the functional equation, f(p) = +d/dp log Z_dyn satisfies:

$$f(p) = \frac{\pi^2}{6\mu p^2} - \frac{1}{2p} + \frac{\mu}{24} + O\!\left(e^{-4\pi^2/(\mu p)}\right) \tag{2}$$

The error term is ~e^{−4π²/μ} ≈ 10^{−127} at p = 1, far below double precision (~10^{−13}).

**Numerical verification.** The functional equation (1) was checked for p = 0.5, 1, 2, 5, 10 with relative errors:

| p | |LHS − RHS| |
|---|---|
| 0.5 | 1.14 × 10^{−13} |
| 1.0 | 1.07 × 10^{−14} |
| 2.0 | 8.88 × 10^{−16} |
| 5.0 | 5.55 × 10^{−17} |
| 10.0 | 6.02 × 10^{−13} |

All errors are at the level of double-precision rounding.

---

## 4. Mellin Transform and Zeta Functions

**Theorem (R56; classical).** For Re(s) > 2:

$$\mathcal{M}(s) = \int_0^\infty f(p)\, p^{s-1}\, dp = \Gamma(s)\, \mu^{1-s}\, \zeta(s)\, \zeta(s-1) \tag{3}$$

where f(p) = +d/dp log Z_dyn(p) > 0. (An earlier draft used −d/dp, which makes the left side negative while the right side is positive for real s > 2.)

**Proof.** The Dirichlet series for f(p) is:

$$f(p) = \frac{d}{dp}\sum_{n \geq 1}\log(1 - q^{np}) = \sum_{n \geq 1}\frac{\mu n q^{np}}{1 - q^{np}} = \mu \sum_{m \geq 1}\sigma_1(m)q^{mp}$$

(using d/dp q^{np} = −nμ q^{np}). Checked at p = 1: both sides equal 11.6763512….

where σ_1(m) = Σ_{d|m} d is the sum-of-divisors function. Taking the Mellin transform:

$$\mathcal{M}(s) = \mu \sum_{m \geq 1}\sigma_1(m) \int_0^\infty e^{-m\mu p} p^{s-1} dp = \mu \cdot \Gamma(s)\mu^{-s}\sum_{m \geq 1}\frac{\sigma_1(m)}{m^s}$$

The Dirichlet series Σ σ_1(m)/m^s = ζ(s)ζ(s−1) by the multiplicativity of σ_1 and Euler products [9]. ∎ Nothing in the proof uses the SL value of q: the identity holds for every q = e^{−μ} ∈ (0, 1).

**Remark.** The L-function ζ(s)ζ(s−1) is the standard GL(2) Eisenstein series L-function. Its poles are at s = 1 (simple, residue 1) and s = 2 (simple, residue 1). The zeros of ζ(s) and ζ(s−1) appear as *zeros* (not poles) of M(s), so they do not contribute oscillatory terms to f(p) via an inverse Mellin residue expansion. In particular, this mechanism produces **no Riemann zero oscillations** (contrary to an earlier claim, R62, in our own analysis scripts).

---

## 5. The Hankel Identity

**Theorem.** For the compound Poisson distribution with Poisson rate λs and jump size μ:

$$\kappa_n = (-1)^n \lambda s \mu^n, \quad n \geq 2 \tag{4}$$

**Proof.** The cumulant generating function of Y = −N·μ where N ~ Poisson(λs) is:
log E[e^{tY}] = λs(e^{−μt} − 1). Taking the n-th derivative at t = 0 gives κ_n = λs(−μ)^n. ∎

**Corollary (Hankel identity):**

$$\kappa_3^2 = \kappa_2 \cdot \kappa_4 \tag{5}$$

*Proof.* From (4): κ_2 = λsμ², κ_3 = −λsμ³, κ_4 = λsμ⁴. Then κ_3² = (λs)²μ⁶ = (λsμ²)(λsμ⁴) = κ_2·κ_4. ∎

More generally: κ_n·κ_{n+2} = κ_{n+1}² for all n ≥ 2 — the log-cumulants form a geometric sequence with ratio −μ.

**Discriminating power.** The Hankel identity separates log-Poisson from the other standard models below. Because it holds for every (λ, μ, s), it identifies the family, not the SL parameter values:

| Model | κ_3 | κ_4 | Hankel ratio |
|---|---|---|---|
| Lognormal (K62) | 0 | 0 | undefined (0/0) |
| Log-Poisson (SL) | −λsμ³ | λsμ⁴ | **1.0 (exact)** |
| Log-stable (α < 2) | diverges | diverges | undefined (∞/∞) |
| Gaussian | 0 | 0 | undefined |

The test needs no fitted parameters, only log-cumulant estimates from data.

---

## 6. Statistical Test Implementation

The **Cascade Fingerprint Test** estimates κ_2, κ_3, κ_4 from the empirical log-increments and computes the Hankel ratio with bootstrap uncertainty. Let x = log|X_{t+lag} − X_t| for the time series {X_t}.

**Algorithm:**
1. Compute sample central moments μ̂_k = n^{−1}Σ(x_i − x̄)^k
2. Convert to cumulants: κ̂_2 = μ̂_2, κ̂_3 = μ̂_3, κ̂_4 = μ̂_4 − 3μ̂_2²
3. Compute Hankel ratio ĥ = κ̂_3²/(κ̂_2·κ̂_4)
4. Bootstrap B = 500 resamples to estimate uncertainty σ_h
5. Test: is |ĥ − 1| < 2σ_h?

If yes, the data is consistent with a log-Poisson cascade. This is a falsifiable prediction.

---

## 7. Financial Volatility Application

**Setup.** Suppose log-volatility log(σ_t) follows a log-Poisson cascade. Then the Hankel test applied to log|r_t| (where r_t are log-returns) should yield a ratio near 1.0, and the cascade parameters (μ, λs) are recoverable from:

$$\hat\mu = \left|\frac{\hat\kappa_3}{\hat\kappa_2}\right|, \quad \widehat{\lambda s} = \frac{\hat\kappa_2}{\hat\mu^2}$$

**Options pricing.** Given cascade parameters (q, λ, s) and a diffusive broadening σ_spread, the European option price is:

$$C(S, K, T, r) = e^{-rT}\sum_{n=0}^{N_{\max}} w_n \cdot \text{BS}(S_{\rm fwd}, K, \sigma_{\rm spread}) \tag{6}$$

where:
- w_n = e^{-λs}(λs)^n/n! are Poisson weights
- y_n = −s/9 − nμ + δ_{\rm RN} are risk-neutral atom locations (δ_RN ensures E[S_T] = S·e^{rT})
- S_fwd = S·exp(y_n + σ_spread²/2) is the atom-conditional forward

This produces a left-skew implied volatility smile with no parameters fitted to the smile itself; σ_spread, s and λ are model inputs.

**Key result.** Expanding to first order in cascade variance, the ATM skew is:

$$\frac{\partial \sigma_{IV}}{\partial k}\bigg|_{k=0} \approx -\frac{\lambda s \mu}{2\sigma_{\rm spread} T^{1/2}}$$

where k = log(K/S). The negative sign (left skew) arises from the negative skewness of the cascade distribution: rare large-N Poisson events push the distribution into the left tail, analogous to vortex filaments concentrating vorticity.

---

## 8. Experimental Comparison

**Turbulence.** *To do before submission.* An earlier draft claimed agreement with published data for p = 1,…,6 using a table whose "experimental" values were the SL predictions rounded to three decimals; that comparison was circular and is withdrawn. A real comparison needs exponents transcribed from [2–4], with the source of each value. The reported saturation of high-order exponents at high Re_λ [4] (an earlier draft quoted ζ_6 ≈ 1.77 at Re_λ = 650 and ≈ 1.72 at Re_λ = 1300; **verify these numbers against [4]**) would indicate corrections beyond the SL model.

**Finance.** We anticipate:
- The Hankel ratio ≈ 1 in vol-of-vol data (e.g., VIX time series)
- Implied μ ≈ 0.1–0.2 for equity, FX, and commodity markets
- Put skew slope ∝ λsμ (testable from option surfaces)

---

## 9. Caveats and Limitations

1. **High-order saturation.** At Re_λ > 1000, ζ_p saturates below SL predictions for p > 6. The model is most reliable for p ≤ 6.

2. **No Riemann zero oscillations.** M(s) = Γ(s)μ^{1-s}ζ(s)ζ(s−1) has ζ(s) in the *numerator*, so Riemann zeros are zeros of M, not poles. They contribute no oscillatory terms in the inverse Mellin. Any claim of "Riemann zero signatures in turbulence energy spectra" via this mechanism is incorrect.

3. **Financial interpretation.** The cascade model assumes log-volatility (not log-return) follows the cascade. Parameter calibration from option surfaces is required before trading use.

4. **Non-stationarity.** Real financial time series have regime changes. The Hankel test works best on stationary windows of ≥ 2,000 observations.

---

## 10. Conclusions

We have shown that:

1. The q-Pochhammer product Z_dyn(p) at the SL value of q inherits the classical S-duality of the Dedekind eta function (as does the product for any q ∈ (0, 1)); its relation to the cascade's statistics is not established
2. The Mellin transform of d/dp log Z_dyn equals Γ(s)μ^{1−s}ζ(s)ζ(s−1), a classical identity
3. Every log-Poisson cascade satisfies the parameter-free Hankel identity κ_3² = κ_2·κ_4
4. The compound Poisson option model generates a left-skew vol smile without fitting the smile itself

The `cascadequant` Python package implements all results. We invite the community to test the Hankel prediction against turbulence and financial datasets.

---

## References

[1] Z.-S. She & E. Lévêque (1994). Universal scaling laws in fully developed turbulence. *Phys. Rev. Lett.* **72**(3):336–339.

[2] F. Anselmet, Y. Gagne, E.J. Hopfinger & R.A. Antonia (1984). High-order velocity structure functions in turbulent shear flows. *J. Fluid Mech.* **140**:63–89.

[3] T. Gotoh, D. Fukayama & T. Nakano (2002). Velocity field statistics in homogeneous steady turbulence obtained using a high-resolution direct numerical simulation. *Phys. Fluids* **14**(3):1065–1081.

[4] K.P. Iyer, K.R. Sreenivasan & P.K. Yeung (2020). Scaling exponents saturate in three-dimensional isotropic turbulence. *Phys. Rev. Fluids* **5**:054605.

[5] A.N. Kolmogorov (1962). A refinement of previous hypotheses concerning the local structure of turbulence in a viscous incompressible fluid at high Reynolds number. *J. Fluid Mech.* **13**:82–85.

[6] E. Bacry, J.F. Muzy & A. Arneodo (2001). Log-infinitely divisible multifractal processes. *Commun. Math. Phys.* **236**:449–475.

[7] J. Delour, J.F. Muzy & A. Arneodo (2001). Intermittency of 1D velocity spatial profiles in turbulence: a magnitude cumulant analysis. *Eur. Phys. J. B* **23**:243–248.

[8] R. Cont (2001). Empirical properties of asset returns: stylized facts and statistical issues. *Quant. Finance* **1**:223–236.

[9] T.M. Apostol (1990). *Modular Functions and Dirichlet Series in Number Theory*. Springer.

[10] AxiomBlack Research (2026). cascadequant: Log-Poisson cascade analytics. [github.com/axtos/klmgrv](https://github.com/axtos/klmgrv)
