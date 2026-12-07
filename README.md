# Magnetic Fluctuation Modification Across Interplanetary Shocks

### A Wind Spacecraft Case Study of Shock Geometry, Compression, and Spectral Robustness

**Author:** Khaleda Habib

**Project type:** Independent computational research in space plasma physics

## Research Overview

This project investigates how shock magnetic obliquity and
density compression relate to magnetic fluctuation modification
across interplanetary shocks using in situ measurements from
NASA's Wind spacecraft.

The analysis examines upstream and downstream magnetic power
spectral densities, magnetic fluctuation amplification,
normalized band power, and spectral slope modification.

## Research Objectives

- Investigate magnetic fluctuation enhancement across
  interplanetary shocks.
- Compare quasi-parallel and quasi-perpendicular shock geometries.
- Examine shocks with nearly identical density compression.
- Evaluate the robustness of scientific conclusions against
  frequency range, averaging duration, and shock-buffer selection.
- Develop a reproducible, gap-aware spectral analysis workflow.

## Data Sources

- NASA Wind Magnetic Field Investigation (MFI)
- NASA Wind Solar Wind Experiment (SWE)
- NASA Coordinated Data Analysis Web (CDAWeb)
- Harvard-Smithsonian CfA Interplanetary Shock Database

Data archives:

- https://cdaweb.gsfc.nasa.gov/
- https://wind.nasa.gov/
- https://lweb.cfa.harvard.edu/shocks/

## Methodology

The computational workflow includes:

1. Collection of a 120-event interplanetary shock catalog.
2. Measurement-quality screening of 91 candidate events.
3. Comparison of nonlinear-fit and moment-based plasma measurements.
4. Magnetic, velocity, and mixed-mode coplanarity calculations.
5. Development of a gap-aware Welch spectral estimator.
6. Evaluation through 1,000 synthetic-signal gap simulations.
7. Selection of six scientifically suitable shock events.
8. Frequency and time-domain sensitivity analysis.
9. Standalone numerical reproduction tests.

The baseline spectral analysis uses:

- 10-minute upstream and downstream intervals.
- One-minute shock-crossing buffer.
- Hann window.
- 2,048 samples per Welch segment.
- 50% segment overlap.
- Linear detrending.
- Spacecraft-frame frequency range of 0.02-0.20 Hz.

Missing magnetic measurements are not interpolated across gaps.

## Selected Shock Events

| Event | Date | Geometry | Catalog angle | Density compression |
|---|---|---|---:|---:|
| QP1 | 2016-10-12 | Quasi-parallel | 20.5 | 2.765 |
| QP2 | 2012-06-16 | Quasi-parallel | 21.3 | 2.898 |
| IM1 | 2012-09-03 | Intermediate | 40.3 | 2.770 |
| QT1 | 2012-05-21 | Quasi-perpendicular | 66.7 | 2.902 |
| QT2 | 2015-06-21 | Quasi-perpendicular | 88.1 | 2.674 |
| QT3 | 2015-05-06 | Quasi-perpendicular | 87.5 | 2.313 |

Catalog angles are given in degrees.

## Main Scientific Results

All six selected shocks exhibit downstream magnetic fluctuation
power enhancement across all 35 successful primary-quality
analysis configurations.

Quasi-perpendicular shocks exhibit greater absolute power
enhancement than both quasi-parallel shocks in four of five
directly comparable configurations.

However, the geometry-dependent separation is sensitive
to measurement interval selection.

Normalized magnetic power and spectral slope modifications
exhibit event-dependent behavior.

These findings highlight the importance of sensitivity analysis
when investigating magnetic fluctuations across interplanetary
shocks.

## Scientific Figures

### Comparative Magnetic Power Spectra

![Comparative PSD](figures/Figure_1_comparative_PSD.png)

### Magnetic Obliquity and Power Enhancement

![Geometry](figures/Figure_2_geometry_power.png)

### Density Compression and Power Enhancement

![Compression](figures/Figure_3_compression_power.png)

### Compression-Matched Shock Comparison

![Matched comparison](figures/Figure_4_matched_compression.png)

### Robustness of Magnetic Fluctuation Modification

![Robustness](figures/Figure_5_robustness_summary.png)

## Reproducibility

The standalone workflow has been tested independently of
the Jupyter notebook execution state on the original
development computer.

Validation results:

| Validation | Result |
|---|---:|
| Spacecraft data checksum verification | 12/12 |
| Baseline numerical reproduction checks | 78/78 |
| Sensitivity reproduction checks | 338/338 |
| Total numerical and rejection reproduction checks | 416/416 |
| Sensitivity configurations attempted | 42 |
| Successful configurations | 37 |
| Expected quality-control rejections | 5 |

The reproduction checks are computational validation checks,
not independent scientific observations.

## Installation

Python 3.11 was used for this research.

Create a virtual environment:

```bash
python3.11 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

The exact Python version is recorded in python_version.txt.

## Reproduce the Scientific Analysis

Run the following commands from the repository root:

```bash
python scripts/download_data.py
python scripts/reproduce_baseline.py
python scripts/reproduce_sensitivity.py
python scripts/generate_figures.py
```

The data acquisition script retrieves the specified spacecraft
data versions and verifies their SHA-256 checksums.

Reproduced numerical results are stored in results/reproduction/.

The figure-generation script uses the archived reference
results and processed spectra to regenerate the main figures.

Reproduced figures are stored in figures/reproduced/.

Fresh downloads and reproduction on a separate computer
have not yet been independently verified.

## Repository Structure

```text
wind_shock_project/
    scripts/
        shock_analysis.py
        download_data.py
        reproduce_baseline.py
        reproduce_sensitivity.py
        generate_figures.py
    data/
        processed/
    results/
    figures/
    manuscript/
    requirements.txt
    python_version.txt
    README.md
    .gitignore
```

Raw spacecraft measurements are excluded from the repository
and can be retrieved using the data acquisition script.

## Research Report

The research manuscript, including methodology, equations,
scientific figures, discussion, limitations, and references,
is provided in the manuscript directory.

## Scientific Limitations

- The study contains six selected shock events.
- The sample is not statistically representative of the entire
  interplanetary shock population.
- Spectral slopes depend on frequency range and fitting quality.
- Spacecraft-frame frequencies do not necessarily correspond
  to identical spatial scales across different events.
- Sensitivity ranges are not statistical confidence intervals.
- Particle acceleration and specific wave modes were not
  directly investigated.

## Research Status

Completed independent computational case study.

This project is not a peer-reviewed publication.

## Research Interests

Space plasma physics, collisionless shocks, plasma turbulence,
computational astrophysics, and energetic astrophysical phenomena.
