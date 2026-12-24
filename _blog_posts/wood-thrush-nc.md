---
layout: post
title: "Modeling Reported Wood Thrush Intensity with a PyTorch IPPP"
permalink: /blog_posts/wood-thrush-nc
last_modified_at: 2026-12-24
---

## Data and Sampling

In the Longleaf study, I tested a PyTorch implementation of an inhomogeneous Poisson point process (IPPP) on mapped trees. Here I use the same framework to compare linear and neural models of 825 Wood Thrush records from North Carolina.

I queried [eBird’s historical observations](https://documenter.getpostman.com/view/664302/S1ENwy59?version=latest) for each day from 2020 through 2023. For each species, the statewide query selects the latest observation on that date. The 825 records span 825 distinct dates. Every observation date matches its query date.

The maps show where and when those records occur. Observer activity, detection and the daily selection rule all affect that pattern. The data alone cannot establish how many birds were present. I denote the intensity of the selected records by

$$
\lambda_{\text{reported}}(s,t,z),
$$

where $s$ is location, $t$ is time, and $z$ represents optional environmental covariates.

## Model Specification

For a spatial observation window $W$, the IPPP log-likelihood is

$$
\log L(\lambda)
=
\sum_i \log \lambda(s_i)
-
\int_W \lambda(u)\,du.
$$

For the temporal models, I integrated intensity over both space and time. I fit the models in `EPSG:5070`, an equal-area coordinate reference system, because the integral depends on the area of each cell. I plotted the results in longitude and latitude.

I used the same Berman-Turner quadrature method as in the Longleaf study. I extended the feature matrix to include optional raster covariates and cyclic day-of-year terms alongside the coordinates.

```python
def make_features(
    spatial_raw,
    temporal_phase=None,
    covariates_raw=None,
):
    parts = [(spatial_raw - mean) / std]

    if use_covariates:
        covariates = (covariates_raw - covariate_mean) / covariate_std
        parts.append(covariates)

    if not use_temporal:
        return np.column_stack(parts)

    angle = 2.0 * np.pi * temporal_phase
    temporal = np.column_stack([np.sin(angle), np.cos(angle)])
    parts.append(temporal)
    return np.column_stack(parts)
```

I standardized the coordinates and raster values. Sine and cosine keep December 31 and January 1 adjacent in the annual cycle.

```python
dates = pd.to_datetime(points[date_column], errors="coerce")
year_lengths = np.where(dates.dt.is_leap_year, 366.0, 365.0)
phase = ((dates.dt.dayofyear.to_numpy(dtype=np.float64) - 1.0) / year_lengths) % 1.0
```

The temporal phase is the fraction of the year that has elapsed since January 1. The calculation uses 366 days for leap years and 365 for other years.

The number of inputs to the log-linear model depends on which features I included in each run.

```python
class LinearIPPP(nn.Module):
    def __init__(self, input_dim: int, lambda_init: float):
        super().__init__()
        self.linear = nn.Linear(input_dim, 1)
        with torch.no_grad():
            self.linear.weight.zero_()
            self.linear.bias.fill_(np.log(lambda_init))

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        eta = self.linear(x)
        eta = torch.clamp(eta, min=-50, max=20)
        return torch.exp(eta)
```

The linear model estimates intensity as

$$
\lambda_{\text{reported}}(s,t,z)
=
\exp(\beta_0 + \beta^\top x),
$$

where $x$ is the feature vector. I initialized the weights at zero and the bias at the log of the homogeneous intensity, so the initial intensity is constant across the study area.

The code shown here limits log-intensity to the range −50 to 20 before exponentiation. The earlier implementation used −20 as its lower bound. An active bound can affect the fitted total.

The nonlinear IPPP uses the same likelihood and replaces the linear predictor with a small neural network.

```python
class NonlinearIPPP(nn.Module):
    def __init__(
        self,
        input_dim: int,
        hidden_dim: int,
        hidden_layers: int,
        lambda_init: float,
        dropout: float = 0.0,
    ):
        super().__init__()
        layers = []
        current_dim = input_dim
        for _ in range(hidden_layers):
            layers.append(nn.Linear(current_dim, hidden_dim))
            layers.append(nn.Tanh())
            if dropout > 0:
                layers.append(nn.Dropout(dropout))
            current_dim = hidden_dim

        output = nn.Linear(current_dim, 1)
        layers.append(output)
        self.network = nn.Sequential(*layers)

        with torch.no_grad():
            output.weight.zero_()
            output.bias.fill_(np.log(lambda_init))

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        eta = self.network(x)
        eta = torch.clamp(eta, min=-50, max=20)
        return torch.exp(eta)
```

The network estimates log-intensity from the same inputs as the linear model. Each hidden layer applies a linear transformation followed by `Tanh`. During training, dropout randomly sets some hidden activations to zero. The final layer produces a single log-intensity value.

I initialized the output weights at zero and the bias at `log(lambda_init)`. At initialization, the hidden layers therefore have no effect on the output, and both models start at the same homogeneous intensity.

The neural model estimates intensity as

$$
\lambda_{\text{reported}}(s,t,z)=\exp(f_\theta(x)),
$$

where $f_\theta$ is the neural network and $x$ is the feature vector. As in the linear model, `forward` limits log-intensity before exponentiating it. Dropout and weight decay can reduce overfitting, but neither can distinguish patterns in reporting from patterns in the birds’ distribution.

In the spatial models, each quadrature row represents a cell and its weight equals the area inside the study boundary. For the temporal models, I repeated each cell across 12 equal bins of the annual cycle.

```python
t_edges = np.linspace(0.0, 1.0, temporal_bins + 1)
t_centers = 0.5 * (t_edges[:-1] + t_edges[1:])

feature_spatial = np.repeat(spatial_raw, temporal_bins, axis=0)
temporal_phase = np.tile(t_centers, len(spatial_raw))
feature_matrix = make_features(feature_spatial, temporal_phase=temporal_phase)

temporal_width = temporal_duration / temporal_bins
weights = np.repeat(spatial_weights, temporal_bins) * temporal_width
```

For temporal models, I multiplied each cell’s area inside North Carolina by the duration of the time bin across all four years.

## Spatial Cross-Validation

I numbered five horizontal bands from 0 to 4, south to north, and held out one at a time. I used the means and standard deviations of the training observations to standardize coordinates and raster values at all observations and grid cells. I summed each model’s five held-out log-likelihoods. Higher scores indicate better predictions. I used the same five bands and random seed for all four comparisons.

All models in the tables include coordinates. Compare scores within each table because the spatial models use area as exposure and the temporal models use area multiplied by time.

### Spatial Models

<table class="model-results" aria-label="Spatial log-likelihoods">
  <thead>
    <tr><th scope="col">Raster covariates</th><th scope="col">Model</th><th scope="col">Full data</th><th scope="col">Held out</th></tr>
  </thead>
  <tbody>
    <tr><td>Without</td><td>Linear</td><td>−16,152.54</td><td>−16,225.14</td></tr>
    <tr><td>Without</td><td>Neural</td><td>−15,782.45</td><td>−16,493.71</td></tr>
    <tr><td>With</td><td>Linear</td><td>−16,145.50</td><td>−16,308.84</td></tr>
    <tr><td>With</td><td>Neural</td><td>−15,516.62</td><td>−16,455.64</td></tr>
  </tbody>
</table>

The homogeneous Poisson baseline scored −16,454.75 on the full data and −16,484.26 on held-out bands. The constant PyTorch model matched both within 0.01.

### Temporal Models

<table class="model-results" aria-label="Temporal log-likelihoods">
  <thead>
    <tr><th scope="col">Raster covariates</th><th scope="col">Model</th><th scope="col">Full data</th><th scope="col">Held out</th></tr>
  </thead>
  <tbody>
    <tr><td>Without</td><td>Linear</td><td>−21,897.10</td><td>−21,968.93</td></tr>
    <tr><td>Without</td><td>Neural</td><td>−21,638.21</td><td>−22,204.55</td></tr>
    <tr><td>With</td><td>Linear</td><td>−21,890.07</td><td>−22,052.61</td></tr>
    <tr><td>With</td><td>Neural</td><td>−21,102.60</td><td>−22,146.77</td></tr>
  </tbody>
</table>

These models add cyclic day-of-year terms. The homogeneous baseline scored −22,466.43 on the full data and −22,495.93 on held-out bands.

In all four comparisons, the neural model fit the full data better, but the linear model had a higher total held-out log-likelihood.

<img class="sdm-eda-img" src="{{ site.baseurl }}/assets/images/wood_thrush_nippp/wood_thrush_point_pattern.png" alt="Wood Thrush observations in North Carolina">

<img class="sdm-eda-img" src="{{ site.baseurl }}/assets/images/wood_thrush_nippp/wood_thrush_intensity_comparison.png" alt="Coordinate-only intensity comparison">

## Seasonal Variation

With coordinates and day of year, the neural model had a higher full-data likelihood and a lower AIC. The fitted linear model is

<div class="wrapping-equation">
  \(\lambda_{\text{reported}}(s,t) = \exp(-26.2553\)
  \(-\:0.8310x + 0.2783y\)
  \(-\:0.2509\sin_{\text{doy}} - 1.2839\cos_{\text{doy}}).\)
</div>

The linear model predicted about 172 records in the peak seasonal bin. The query returned one record on each of the 121 dates in that bin. The Poisson model allows more than one record per day.

I simulated 500 datasets from each linear and neural model. The sample contained 825 records.

```python
with torch.no_grad():
    lambda_vals = model(experiment.quad_coords).numpy().ravel()

expected = experiment.quad_weights_np * lambda_vals
simulated_counts = np.random.poisson(
    expected[None, :],
    size=(n_simulations, len(expected)),
)
simulated_totals = simulated_counts.sum(axis=1)
```

### Mean Simulated Count

<table class="model-results" aria-label="Mean simulated record counts">
  <thead>
    <tr><th scope="col">Predictors</th><th scope="col">Linear</th><th scope="col">Neural</th></tr>
  </thead>
  <tbody>
    <tr><td>Coordinates</td><td>824.16</td><td>730.43</td></tr>
    <tr><td>Coordinates + rasters</td><td>825.48</td><td>712.81</td></tr>
    <tr><td>Coordinates + season</td><td>824.33</td><td>770.50</td></tr>
    <tr><td>Coordinates + season + rasters</td><td>824.84</td><td>666.47</td></tr>
  </tbody>
</table>

For the temporal model without rasters, the middle 95% of simulated counts ranged from about 767 to 885 for the linear fit and from 716 to 827 for the neural fit. Both ranges include 825, although the observed count falls near the upper end of the neural model’s range.

In an unconstrained log-linear Poisson fit, maximizing the likelihood with a free intercept makes the fitted total match the observed count. That agreement says little about the spatial pattern.

I reran the coordinate-only linear model with both lower bounds. At −20, it predicted 866.31 records. The 1,196 cells at the bound accounted for 63.31 expected records but only 22 observed records. At −50, no cells reached the bound and the fitted total fell to 825.01. All four neural models underestimated the total.

<img class="sdm-eda-img" src="{{ site.baseurl }}/assets/images/wood_thrush_nippp_temporal/wood_thrush_temporal_intensity_curve.png" alt="Temporal seasonal intensity curve">

In the linear model, season changes the overall intensity by the same proportion at every location. The neural model allows the seasonal pattern to vary by location.

<img class="sdm-eda-img" src="{{ site.baseurl }}/assets/images/wood_thrush_nippp_temporal/gifs/wood_thrush_linear_temporal_intensity.gif" alt="Linear temporal Wood Thrush intensity animation">

<img class="sdm-eda-img" src="{{ site.baseurl }}/assets/images/wood_thrush_nippp_temporal/gifs/wood_thrush_nonlinear_temporal_intensity.gif" alt="Nonlinear temporal Wood Thrush intensity animation">

## Environmental Covariates

I added median canopy cover, elevation, distance to the nearest waterbody and distance to the coast. For the spatial models, adding these variables lowered the held-out log-likelihood by 83.71 for the linear fit and raised it by 38.07 for the neural fit.

<img class="sdm-eda-img" src="{{ site.baseurl }}/assets/images/raster_previews/canopy_preview.png" alt="Canopy raster preview">

<img class="sdm-eda-img" src="{{ site.baseurl }}/assets/images/raster_previews/elevation_preview.png" alt="Elevation raster preview">

<img class="sdm-eda-img" src="{{ site.baseurl }}/assets/images/raster_previews/waterbody_distance_preview.png" alt="Distance to nearest waterbody raster preview">

<img class="sdm-eda-img" src="{{ site.baseurl }}/assets/images/wood_thrush_nippp_covariates/wood_thrush_intensity_comparison.png" alt="Spatial intensity estimates for the homogeneous, linear and neural models with raster covariates.">

<img class="sdm-eda-img" src="{{ site.baseurl }}/assets/images/wood_thrush_nippp_covariates/wood_thrush_nonlinear_simulated_total_count.png" alt="Simulated counts for the neural model with raster covariates. Its expected count of 715 is below the 825 observed records.">

## Season and Environmental Covariates

Adding the same four variables to the temporal models lowered the held-out log-likelihood by 83.68 for the linear fit and raised it by 57.78 for the neural fit. In the band with 304 records, however, the neural score fell by 160.98.

<img class="sdm-eda-img" src="{{ site.baseurl }}/assets/images/wood_thrush_nippp_temporal_covariates/wood_thrush_intensity_comparison.png" alt="Fitted intensity on day 150 for the homogeneous, linear and neural models with seasonal terms and raster covariates.">

<img class="sdm-eda-img" src="{{ site.baseurl }}/assets/images/wood_thrush_nippp_temporal_covariates/wood_thrush_spatial_block_cv.png" alt="Linear minus neural held-out log-likelihood by band. The linear model leads in bands 2 and 3, and the neural model leads in bands 0, 1 and 4.">

With season and raster covariates, the neural model scored higher in three of the five bands. The linear model led by 207.46 in band 3, which contained 304 records. Across all five bands, its lead was 94.17.

## Spatial Clustering

At a distance of 1.74 km, the estimated [inhomogeneous K-function](https://search.r-project.org/CRAN/refmans/spatstat.explore/html/Kinhom.html) exceeded the Poisson reference in all eight fits. The records were more clustered at short distances than the fitted intensities would suggest. The calculation used no edge correction or simulation envelopes, so I treat this comparison as exploratory.

## Interpretation

Each model type scored higher in 10 of the 20 comparisons by band. The linear models led in all four comparisons in bands 2 and 3, which contained 515 records. The neural models led in every comparison in the two outer bands, which contained 38 records.

Adding raster covariates raised the total held-out scores for both neural models and lowered them for both linear models. In each table, the linear model without rasters scored highest. The maps describe the records selected by the daily query. To estimate reporting rates across North Carolina, I would use complete checklists and account for observer effort.

## References

Berman and Turner (1992). [Approximating Point Process Likelihoods with GLIM](https://academic.oup.com/jrsssc/article/41/1/31/6990343). *Applied Statistics*, 41(1), 31–38.

Fithian and Hastie (2013). [Finite-Sample Equivalence in Statistical Models for Presence-Only Data](https://pubmed.ncbi.nlm.nih.gov/25493106/). *The Annals of Applied Statistics*, 7(4), 1917–1939.

Renner et al. (2015). [Point Process Models for Presence-Only Analysis](https://doi.org/10.1111/2041-210X.12352). *Methods in Ecology and Evolution*, 6(4), 366–379.
