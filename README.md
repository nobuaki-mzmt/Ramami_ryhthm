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

## Setup & Dependencies

Scripts are written in R, tested on Windows 11 (64-bit).

## R Environment

Analyses were conducted using R 4.5.2.
Package dependencies are managed with `renv`. To reproduce the computational environment:

```r
install.packages("renv")
renv::restore()

## Citation

TBA

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

## Contact

Nobuaki Mizumoto: nzm0095@auburn.edu
