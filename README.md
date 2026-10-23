# README

## Article Information

This repository provides data and source code for the manuscript:

**Adaptive temporal matching of mate search effort to reproductive pulses in termites**  
Nobuaki Mizumoto, Taro Fuchikawa, Kenji Matsuura  
**DOI:** [TBA](XXX)

This study investigate the temporal patterns of mate search activity in a termite, _Reticulitermes amamianus_. The study observed temporal organization and diel rhythmicity of mate search, using manual every 4 hour observations, as well as video recordings. The observed patterns were compared with the swarming timing, also qunatified in the controlled laboratory condition. The mathematical model was developed to investigate the adaptive value and evoluionary dynamics of mate search rhythmiciy.  

## Repository Structure

- `README.md`: project overview and documentation.
- `data_raw/`: Raw datasets used in analyses and simulations.
  - [`sex_ratio.csv`](./data_raw/sex_ratio.csv): sex ratio for each colony used in 2017
  - [`shift_search.csv`](./data_raw/shift_search.csv): time shift experiment data (observe searching state every 4 hours)
  - [`swarming.csv`](./data_raw/swarming.csv): swarming experiment data (observed dispersed alates every hour)
  - [`video_search.csv`](./data_raw/video_search.csv): video analysis data (manually observed for 4-5 day, record searching seconds every hour)
- `codes/`: Scripts for analyses, modeling, and visualization.
  - [`analysis.R`](./codes/analysis.R): emprical data analysis
  - [`model.R`](./codes/model.R): mathematical modeling
  - [`source.R`](./codes/source.R): shared PDF and SVG figure export helper

## Setup & Dependencies

Scripts are written in R, tested on Windows 11 (64-bit).

## R Environment

Analyses were conducted using R 4.5.2.
Package dependencies are managed with `renv`. To reproduce the computational environment:

```r
install.packages("renv")
renv::restore()
```

Run the scripts from the repository root, with the restored project environment
active and without loading a saved workspace:

```r
source("codes/analysis.R")
source("codes/swarming_sensitivity.R")
source("codes/model.R")
```

The model script recomputes the full optimization and invasion grids and may
take substantially longer than the empirical analyses. Scripts write to
`output/` and `data_fmt/`.
Figure exports use `ggsave_pdf_svg()` to write matching PDF and SVG files with
the same dimensions, using Arial for PDFs and transparent backgrounds for SVGs.

### Data preparation and source copies

The repository inputs include preparation applied to the original records:

- In `shift_search.csv`, `search` corresponds to the original file's
  mortality-adjusted `netsearch` column. The original `search` column differs
  at 130 observations; these columns must not be interchanged.
- In `video_search.csv`, 24 light/dark labels were corrected against the original
  records. The repository file is comma-delimited; an older source copy with a
  `.csv` extension is tab-delimited.
- Missing swarming-hour rows represent no dispersal and are filled with zero
  for plotting and analysis.

The repository `data_raw/` files are the authoritative inputs for this analysis.
Use these files rather than alternate copies in the OneDrive analysis folder.
They include swarming subgroup `13_1` and the value of 2,463 searching seconds
for colony XII F1 under LD on day 2 at 09:00.

## Citation

TBA

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

## Contact

Nobuaki Mizumoto: nzm0095@auburn.edu
