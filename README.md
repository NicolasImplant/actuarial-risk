# actuarial-risk

Actuarial risk model for agricultural insurance in Colombia.
Computes the **Tasa Pura de Riesgo (TPR)** and **Prima Pura de Riesgo (PPR)**
for rice and maize productive systems, and a **Curva de Excedencia de Pérdidas (CEP)**
per municipality.

Runs on Databricks with R. Designed for the Meta and Tolima departments,
covering UPRA-prioritized municipalities.

---

## Algorithm

```
TPR = Σᵢ₌₁⁴  P(Aᵢ) · V(Aᵢ)
PPR = TPR × Exposición
```

| Symbol | Description |
|--------|-------------|
| `P(Aᵢ)` | Probability of threat in severity category *i*, estimated by the best-fitting parametric distribution selected via KS test |
| `V(Aᵢ)` | Vulnerability weighted by intensity multiplier for category *i* |
| `Exposición` | Insured value surface (monetary exposure per pixel) |

---

## Job Parameters

| Parameter | Values | Description |
|-----------|--------|-------------|
| `threat_type` | `Def`, `Exc`, `Vie` | Water deficit, water excess, or strong winds |
| `system_id` | `02`, `03` | Rice (02) or Maize (03) |

---

## Outputs

| Output | Format | Description |
|--------|--------|-------------|
| TPR surface | GeoTIFF | Pure risk rate per pixel |
| PPR shapefile | ESRI Shapefile | Pure risk premium per polygon |
| CEP | JSON | Loss exceedance curve per municipality |

---

## Architecture

R6 object-oriented design with four primary classes:

```
ActuarialConfig      — parameters, path registry, actuarial constants
StorageConnector     — Databricks secrets, DBFS operations, PostgreSQL
RasterProcessor      — raster I/O via terra + sf, resolution alignment, cropping
RiskCalculator       — TPR/PPR/PML/CEP computation, delegates to DistributionSelector

DistributionFitter   — abstract base for parametric distributions
  ├── ExponentialDist
  ├── WeibullDist
  ├── LogNormalDist
  ├── NormalDist
  ├── GammaDist
  ├── BetaDist
  ├── UniformDist
  ├── LogisticDist
  ├── LogLogisticDist
  └── StudentDist      — special case for wind threat (non-parametric fit)
DistributionSelector — fits all candidates, picks best by KS statistic
```

---

## Environment

- Platform: Databricks Runtime with R (14.x LTS or later)
- Cluster libraries: declared in the notebook setup cell (not installed at runtime)
- R packages: `R6`, `terra`, `sf`, `fitdistrplus`, `actuar`, `lubridate`,
  `RPostgres`, `DBI`, `reticulate`, `rjson`

---

## Tests

```r
testthat::test_dir("tests/testthat")
```
