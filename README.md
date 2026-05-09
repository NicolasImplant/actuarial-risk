# actuarial-risk

Agricultural insurance actuarial risk model for Colombia.
Computes the **Tasa Pura de Riesgo (TPR)**, **Prima Pura de Riesgo (PPR)**, and
**Curva de Excedencia de Pérdidas (CEP)** at 10 km pixel resolution for rice and
maize productive systems in UPRA-prioritized municipalities.

Platform: **Databricks Runtime 14.x LTS (R)** · Architecture: **R6 object-oriented**,
modular, tested with `testthat`.

---

## Table of contents

1. [Mathematical foundations](#1-mathematical-foundations)
2. [Probabilistic model](#2-probabilistic-model)
3. [Loss Exceedance Curve](#3-loss-exceedance-curve-cep)
4. [Algorithm flow](#4-algorithm-flow)
5. [Architecture](#5-architecture)
6. [Inputs and outputs](#6-inputs-and-outputs)
7. [Environment and dependencies](#7-environment-and-dependencies)
8. [Tests](#8-tests)

---

## 1. Mathematical foundations

### 1.1 The risk identity

The model follows the classical decomposition from catastrophe risk theory:

$$\text{Risk} = \text{Threat} \times \text{Vulnerability} \times \text{Exposure}$$

At pixel $p$ (10 km resolution), expected loss is operationalized across four
ordered severity categories:

$$TPR(p) = \sum_{i=1}^{4} P(A_i \mid p) \cdot V(A_i \mid p)$$

The **Prima Pura de Riesgo** monetizes pixel-level risk against the insured value surface:

$$PPR(p) = TPR(p) \times E(p)$$

| Symbol | Domain | Description |
|--------|--------|-------------|
| $p$ | Spatial pixel | 10 km raster cell |
| $A_i$ | Event | Threat falls in severity category $i$ |
| $P(A_i \mid p)$ | $[0,1]$ | Probability of $A_i$ at pixel $p$ (§2) |
| $V(A_i \mid p)$ | $\mathbb{R}^+$ | Vulnerability in category $i$ at pixel $p$ (§1.3) |
| $E(p)$ | COP | Monetary insured exposure at pixel $p$ |

### 1.2 Severity categories

The probability space $[0,1]$ is partitioned into four categories using calibrated
thresholds $0 < \ell_1 < \ell_2 < \ell_3 \leq 1$:

| $i$ | Category | Probability range | Threshold | Intensity $\delta_i$ |
|-----|----------|-------------------|-----------|----------------------|
| 1 | Normal | $[0,\ \ell_1)$ | $\ell_1 = 0.25$ | $0.05$ |
| 2 | Moderate | $[\ell_1,\ \ell_2)$ | $\ell_2 = 0.75$ | $0.15$ |
| 3 | Strong | $[\ell_2,\ \ell_3)$ | $\ell_3 = 1.00$ | $0.31$ |
| 4 | Extreme | $[\ell_3,\ 1]$ | — | $0.42$ |

The **intensity multipliers** $\delta_i$ are agronomic loss coefficients calibrated
from historical crop damage records per productive system. Their non-linear
spacing encodes the convex relationship between threat magnitude and realized
agronomic loss: doubling threat severity does not double loss — it amplifies it
super-linearly.

### 1.3 Vulnerability reference estimator

For pixel $p$ with historical vulnerability series
$\mathbf{v}(p) = (v_1(p), \ldots, v_n(p))$, the reference vulnerability is:

$$V_{ref}(p) = \sigma_{\mathbf{v}(p)} + \max_{t \in 1..n}\, v_t(p)$$

This is a **conservative upper-bound estimator** combining two statistics:

- $\sigma_{\mathbf{v}(p)}$: inter-annual standard deviation — quantifies temporal
  instability in vulnerability.
- $\max_t v_t(p)$: historical worst case — anchors the estimator to the most
  adverse observed exposure.

Summing them avoids underestimating tail risk: a pixel with both high variability
*and* a high historical maximum is treated more conservatively than one with
only high variability. Category vulnerability is then:

$$V(A_i \mid p) = \delta_i \cdot V_{ref}(p)$$

---

## 2. Probabilistic model

### 2.1 Distribution fitting via MGE/KS

For each pixel $p$, the historical threat series $\mathbf{x}(p) = (x_1, \ldots, x_n)$
is modelled as i.i.d. realizations of an unknown CDF $F$. Nine parametric families
are fitted simultaneously using the **Maximum Goodness-of-Fit Estimator (MGE)**
with the Kolmogorov-Smirnov criterion:

$$\hat{\theta}_k = \arg\min_{\theta \in \Theta_k}\ D_{KS}\!\bigl(F_n,\, F_{\theta_k}\bigr), \quad k = 1,\ldots,9$$

where $F_n$ is the empirical CDF and the KS distance is:

$$D_{KS}(F_n, F_\theta) = \sup_{x \in \mathbb{R}} \left| F_n(x) - F_\theta(x) \right|$$

The optimal family is selected by:

$$k^* = \arg\min_{k}\ D_{KS}\!\bigl(F_n,\, F_{\hat{\theta}_k}\bigr)$$

**Why MGE/KS over MLE?**

The KS distance penalizes **maximum CDF deviation** rather than mean log-likelihood.
In an actuarial setting this is preferable for three reasons:

1. **Tail conservatism.** Underestimating tail probability is the riskiest error
   in insurance pricing; the KS objective penalizes tail misfit directly.
2. **Boundary robustness.** Threat and vulnerability indices live in $[0,1]$.
   MLE can fail to converge for bounded distributions (e.g., Beta, Uniform)
   when data concentrate near the boundaries; MGE is numerically more stable.
3. **Distribution-free fitness.** KS does not assume a particular loss structure,
   making model selection objective across families with very different support
   and tail behavior.

### 2.2 Candidate distribution families

| Family | Parameters | Actuarial rationale |
|--------|-----------|---------------------|
| Exponential | $\lambda$ | Memoryless baseline; models events with constant hazard rate |
| Weibull | $k,\ \lambda$ | Standard for reliability and extreme-event modelling; sub- and super-exponential tails |
| Log-Normal | $\mu,\ \sigma$ | Multiplicative climate processes (precipitation); right-skewed positive data |
| Normal | $\mu,\ \sigma$ | Symmetric null hypothesis; included for completeness |
| Gamma | $\alpha,\ \beta$ | Non-negative, right-skewed; conjugate to Poisson arrivals; natural for cumulative indices |
| Beta | $\alpha,\ \beta$ | Support bounded to $(0,1)$; the most natural family for probability-valued indices |
| Uniform | min, max | No-information baseline; wins only when data are structurally flat |
| Logistic | $\mu,\ s$ | Heavier tails than Normal; appropriate when anomaly data concentrate symmetrically |
| Log-Logistic | shape, scale | Heavy right tail; robust when extreme events dominate the empirical CDF |

### 2.3 Category probabilities

Given the selected CDF $F^* \equiv F_{\hat{\theta}_{k^*}}$, the four category
probabilities are computed by the CDF difference method:

$$P(A_1) = F^*(\ell_1)$$

$$P(A_2) = F^*(\ell_2) - F^*(\ell_1)$$

$$P(A_3) = F^*(\ell_3) - F^*(\ell_2)$$

$$P(A_4) = 1 - F^*(\ell_3)$$

By construction $\sum_{i=1}^{4} P(A_i) = 1$, guaranteed for any valid CDF.

### 2.4 Wind threat — Student-t model

Wind threat (`Vie`) does not undergo KS selection. Instead, the pixel series is
modelled directly as a **non-central Student-t distribution**:

$$X \sim t\!\left(\nu = n - 1,\ \text{ncp} = \bar{x}\right)$$

The empirical mean $\bar{x}$ serves as the non-centrality parameter and $n-1$
degrees of freedom corrects for mean estimation. This choice is justified by:

- Wind speed anomalies around a seasonal mean are approximately t-distributed,
  especially with the sample sizes typical of raster time series ($n \approx 30$–$40$ years).
- The t-distribution places heavier probability mass in the tails than the Normal,
  producing **more conservative exceedance estimates** for extreme wind events —
  the appropriate direction of error for insurance pricing.
- Unlike parametric families requiring positive support, the t-distribution
  naturally handles signed wind anomalies.

---

## 3. Loss Exceedance Curve (CEP)

The CEP characterizes the distribution of aggregate municipal losses as a function
of exceedance probability, and is the primary product for reinsurance pricing
and capital allocation.

### 3.1 Construction

**Step 1 — Spatial maxima per layer.**
For each historical layer (year) $t$ in the threat stack, extract the spatial maximum:

$$A_{max} = \bigl(M_1, \ldots, M_n\bigr), \quad M_t = \max_{p}\, x_t(p)$$

**Step 2 — Fit $\hat{F}$ to $A_{max}$.**
Apply the KS-based selection (§2.1) to the vector $A_{max}$. Let $\hat{F}$ denote
the selected and fitted CDF.

**Step 3 — Evaluation grid.**
Generate 7 evaluation points spanning $[\mu,\ \mu + 3\sigma]$ at increments of $0.5\sigma$:

$$A_e^k = \mu_{A_{max}} + k \cdot \sigma_{A_{max}}, \quad k \in \{0,\ 0.5,\ 1,\ 1.5,\ 2,\ 2.5,\ 3\}$$

The grid covers the range from the expected maximum ($k=0$) to an event three
standard deviations above the mean ($k=6$), a region corresponding to very
low-frequency, high-severity losses.

**Step 4 — Exceedance probability and return period.**

$$PE(A_e^k) = P(A_{max} > A_e^k) = 1 - \hat{F}(A_e^k)$$

$$T_k = \frac{1}{PE(A_e^k)}$$

**Step 5 — Probable Maximum Loss (PML).**

$$PML_{\$}(A_e^k) = \hat{F}(A_e^k) \cdot V_{max} \cdot E_{max}$$

$$PML_{\%}(A_e^k) = \hat{F}(A_e^k) \cdot V_{max} \cdot 100$$

where $V_{max} = \max_p V_{ref}(p)$ and $E_{max} = \max_p E(p)$ are the
municipal-level maxima of vulnerability and exposure respectively.

### 3.2 Interpretation

The CEP curve relates each evaluation point $A_e^k$ to the probability of
aggregate loss exceeding it, enabling:

| Output | Use |
|--------|-----|
| $(PE,\ PML_\$)$ pairs | Premium loading and reinsurance layer pricing |
| Return period $T_k$ | Communication of risk to agronomists and policymakers |
| $PML_\%$ | Portfolio concentration analysis |

---

## 4. Algorithm flow

```mermaid
flowchart TD
    A[Job Parameters\nthreat_type · system_id] --> B[ActuarialConfig\nvalidation · path registry]
    B --> C[StorageConnector\nSecrets · DBFS · PostgreSQL]
    C --> D[RasterProcessor\nalign to 10 km reference grid]
    D --> E1[Threat stack\nhistorical layers]
    D --> E2[Vulnerability stack\nhistorical layers]
    D --> E3[Exposure raster\ninsured value]
    E1 --> F[RiskCalculator]
    E2 --> F
    F --> G[threat_matrices\nP₁ P₂ P₃ P₄ per pixel]
    F --> H[vuln_matrices\nV₁ V₂ V₃ V₄ per pixel]
    G --> I["TPR(p) = Σ Pᵢ(p)·Vᵢ(p)"]
    H --> I
    I --> J["PPR(p) = TPR(p) × E(p)"]
    I --> K[DistributionSelector\nbest fit by KS over A_max]
    K --> L["CEP: PE, PML$, T per municipality"]
    J --> M[(DBFS\nTPR GeoTIFF\nPPR Shapefile)]
    L --> N[(DBFS\nCEP JSON per municipality)]
```

---

## 5. Architecture

The codebase follows a hexagonal-inspired design: all Databricks-specific I/O
is isolated in `StorageConnector`, keeping the mathematical core (`RiskCalculator`,
`DistributionFitter` hierarchy) portable and independently testable.

### 5.1 Class hierarchy

```
ActuarialConfig
  Validates job parameters. Owns all path keys, actuarial constants (ℓ₁ ℓ₂ ℓ₃, δᵢ),
  and the municipal DANE code registry. Read-only active bindings enforce immutability.

StorageConnector
  Abstracts every Databricks dependency: dbutils.secrets, dbutils.fs, dbutils.widgets,
  and PostgreSQL via DBI/RPostgres with parameterised queries.

RasterProcessor
  Raster I/O via terra (replaces archived raster) and sf (replaces archived rgdal/rgeos).
  Lazily caches the 10 km reference raster. Delegates shapefile cropping to Python
  rioxarray via reticulate.

DistributionFitter  ← abstract base
  Defines fit(), cdf(), and derives category_probabilities(), exceedance_probability(),
  cumulative_probability(). Subclasses implement only fit() and cdf().
  ├── ExponentialDist
  ├── WeibullDist
  ├── LogNormalDist
  ├── NormalDist
  ├── GammaDist
  ├── BetaDist
  ├── UniformDist
  ├── LogisticDist
  ├── LogLogisticDist
  └── StudentDist        Non-central t; empirical parameter estimation; no KS available.

DistributionSelector
  Fits all 9 parametric candidates in parallel (failures suppressed per candidate),
  evaluates gofstat KS statistics, and returns the winning DistributionFitter instance.

RiskCalculator
  Orchestrates the full computation: threat_matrices → vuln_matrices →
  pure_risk_rate → pure_risk_premium → loss_exceedance_curve → save_curve_json.
  Injects ActuarialConfig and RasterProcessor; creates its own DistributionSelector.
```

### 5.2 Design decisions

| Decision | Rationale |
|----------|-----------|
| R6 over S3/S4 | Mutable reference semantics allow lazy loading (reference raster cached once); cleaner inheritance for the distribution hierarchy |
| Abstract `DistributionFitter` | All actuarial probability methods live in the base; subclasses stay minimal — adding a new distribution requires only `fit()` and `cdf()` |
| MGE/KS in `DistributionSelector`, not `RiskCalculator` | Single-responsibility: the selector knows *how* to choose; the calculator knows *when* to use it |
| `on.exit(DBI::dbDisconnect())` in `StorageConnector` | Guaranteed connection release even on query error |
| Parameterised SQL (`$1`, `$2`) | Eliminates SQL injection risk in path resolution |
| `terra` + `sf` | `raster`, `rgdal`, and `rgeos` were archived from CRAN in 2023; `terra` is the maintained successor with identical functionality and a cleaner API |

---

## 6. Inputs and outputs

### Job parameters

| Parameter | Values | Description |
|-----------|--------|-------------|
| `threat_type` | `Def`, `Exc`, `Vie` | Water deficit, water excess, strong winds |
| `system_id` | `02`, `03` | Rice (02) · Maize (03) |

### Geographic scope

| System | Department | Municipalities (DANE codes) |
|--------|------------|-----------------------------|
| Rice (02) | Meta | 50001 · 50124 · 50287 · 50573 |
| Maize (03) | Tolima | 73001 · 73055 · 73268 · 73319 · 73504 · 73854 |

### Outputs

| Artifact | Format | Granularity | Description |
|----------|--------|-------------|-------------|
| TPR surface | GeoTIFF | Pixel (10 km) | $TPR(p)$ — pure risk rate |
| PPR shapefile | ESRI Shapefile | Pixel polygon | $PPR(p)$ and $TPR(p)$ joined |
| CEP | JSON | Municipality | $\{PE_k, PML_k^\$, PML_k^\%, T_k\}$ for $k=0,\ldots,6$ |

---

## 7. Environment and dependencies

Platform: **Databricks Runtime 14.x LTS** with R.

Install once at the cluster level (**not** at notebook runtime):

| Package | Version | Role |
|---------|---------|------|
| `R6` | ≥ 2.5 | Object-oriented class system |
| `terra` | ≥ 1.7 | Raster operations (replaces `raster`) |
| `sf` | ≥ 1.0 | Vector operations (replaces `rgdal`, `rgeos`) |
| `fitdistrplus` | ≥ 1.1 | MGE/KS distribution fitting |
| `actuar` | ≥ 3.3 | Log-logistic CDF (`pllogis`) |
| `lubridate` | ≥ 1.9 | Date arithmetic for output filenames |
| `RPostgres` | ≥ 1.4 | PostgreSQL driver |
| `DBI` | ≥ 1.1 | Database interface abstraction |
| `reticulate` | ≥ 1.28 | R-Python interop for rioxarray clipping |
| `rjson` | ≥ 0.2 | CEP JSON serialization |

Python packages (installed via `%pip` in notebook):
`rasterio`, `rioxarray`, `geopandas`, `xarray`

---

## 8. Tests

```r
testthat::test_dir("tests/testthat")
```

### Coverage by module

**`test_distribution.R` (22 tests)**

| Test group | What is verified |
|------------|-----------------|
| Abstract base | `fit()` and `cdf()` raise informative errors before implementation |
| All 9 concrete distributions | Fit convergence · CDF in $[0,1]$ · CDF monotonicity · $\sum P(A_i) = 1$ · exceedance + cumulative = 1 |
| Method chaining | `$fit()` returns `self`; chained calls execute correctly |
| `StudentDist` | Empirical moment estimation · category probs sum · informative error on `ks_statistic` |
| `DistributionSelector` | Returns a fitted instance · KS preference for Beta data · error on empty input |

**`test_risk_calculator.R` (14 tests)**

| Test group | What is verified |
|------------|-----------------|
| `pure_risk_rate` | Single-layer output · identity $\sum_i P_i \cdot V_i$ |
| `pure_risk_premium` | Layer count · names · 3 d.p. rounding |
| `layer_maxima` | Correct count · zero and NA exclusion |
| `exceedance_points` | Length 7 · strictly increasing · first point equals $\mu$ |
| `probable_maximum_loss` | Output keys · monetary and percentage formulas |
| `vuln_matrices` | 4 data.frames when `pml=FALSE` · scalar when `pml=TRUE` |
| `matrices_to_raster` | 4-layer output · error on wrong list length |
