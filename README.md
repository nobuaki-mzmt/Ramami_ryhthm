# Timing of mate search in termites

## Article Information

This repository provides data and source code for the manuscript:

**Adaptive temporal matching of mate search effort to reproductive pulses in termites**  
Nobuaki Mizumoto, Taro Fuchikawa, Kenji Matsuura


This study investigates the timing and diel rhythmicity of mate searching in the termite _Reticulitermes amamianus_, by comparing searching activity with swarming timing measured under controlled laboratory conditions. A mathematical model examines the adaptive value of rhythmic mate searching.

## Repository Structure

- `README.md`: This file
- `data_raw/`: Empirical datasets used as analysis inputs.
  - [`sex_ratio.csv`](./data_raw/sex_ratio.csv): sex counts from nine colonies collected in 2017
  - [`shift_search.csv`](./data_raw/shift_search.csv): time shift experiment data (observe searching state every 4 hours)
  - [`swarming.csv`](./data_raw/swarming.csv): swarming experiment data (observed dispersed alates every hour)
  - [`video_search.csv`](./data_raw/video_search.csv): video analysis data (search time recorded in seconds per hourly bin)
- `codes/`: Scripts for analyses, modeling, and visualization.
  - [`analysis.R`](./codes/analysis.R): empirical data analysis
  - [`swarming_sensitivity.R`](./codes/swarming_sensitivity.R): swarming analyses at alternative event thresholds
  - [`model.R`](./codes/model.R): mathematical modeling
  - [`figure_panels.R`](./codes/figure_panels.R): additional data panels for Figures 1B, 3 and S2-S4
  - [`source.R`](./codes/source.R): package imports and helper functions
- `data_fmt/`: Generated model results, created by `codes/model.R` and excluded from Git.
- `output/`: Generated analysis results and plots, excluded from Git.

## Data files and column definitions

Files in `data_raw/` are CSV files with a header row. `NA` indicates a missing
value; zero indicates an observed zero. Colony codes I–XV refer to the 2017
collections, and A–C to the 2016 collections.

### `sex_ratio.csv`

Sex counts from nine collected colonies, not restricted to the behavioral experiments.

- `colony`: colony ID in lowercase Roman numerals
- `male`: number of male alates (individuals)
- `female`: number of female alates (individuals)
- `maleratio`: male proportion, `male / (male + female)` (unitless)

### `shift_search.csv`

Searching states recorded every four hours during the light-shift experiment.

- `colony`: colony ID (`A`, `B`, or `C`)
- `sex`: sex (`F`: female; `M`: male)
- `rep`: individual number within each colony and sex (1–16)
- `ind`: individual ID combining colony, sex, and replicate (e.g., `AF1`)
- `period`: experimental period (`prep`: preparation; `LD`: original 12L:12D cycle; `shift`: cycle delayed by 4 h; `DD`: constant darkness)
- `time`: clock time (hours; `0` indicates midnight)
- `hours`: elapsed time since the experiment began at 16:00 (hours; starts at 0)
- `search`: searching state (`1`: searching; `0`: not searching; `NA`: censored after the last search for individuals subsequently found dead)
- `LD`: lighting condition (`L`: light; `D`: dark)

Lights were on from 06:00 to 18:00 under LD and from 10:00 to 22:00 after the shift.

### `swarming.csv`

Hourly dispersal counts from 25 subgroups of 11 colonies.

- `colony`: colony ID in Arabic numerals
- `rep`: subgroup number within each colony
- `case`: subgroup ID combining colony and replicate (e.g., `1_1`)
- `date`: observation date in 2017 (day-month, e.g., `15-Apr`)
- `day`: observation-day index within each subgroup experiment (2–7)
- `time`: clock time of the observation (hours)
- `Ldtime`: time after light-on at 07:00, `time - 7` (hours)
- `male`: number of male alates dispersing during the hourly observation (individuals)
- `female`: number of female alates dispersing during the hourly observation (individuals)
- `total`: total dispersing alates, `male + female` (individuals)

Absent subgroup-day-hour rows indicate no dispersal and are filled with zero in the analysis.

### `video_search.csv`

Hourly searching durations from video recordings under LD and DD.

- `set`: recording-set ID (`1`, `2`, `4`, `5`, `6`, `7` correspond to colonies `1`, `4`, `9`, `11`, `12`, `14`)
- `colony`: colony ID in Arabic numerals
- `sex`: sex (`F`: female; `M`: male)
- `rep`: individual number within each colony and sex (`1` or `2`)
- `id`: individual ID combining set, colony, sex, and replicate (e.g., `2_4_M_1`); combine with `treatment` to identify a recording
- `day`: recording-day index (1–7); the midnight bin (`time = 24`) belongs to the ending day
- `time`: clock time of the hourly bin (hours; `24` indicates midnight)
- `LD`: lighting condition (`L`: light; `D`: dark)
- `hour`: sequential hourly-bin number from recording start (starts at 1)
- `search`: searching duration during the hourly bin (seconds; capped at 3,600 s in the analysis)
- `treatment`: lighting treatment (`LD`: 12L:12D, lights on 07:00–19:00; `DD`: constant darkness)

The analysis start is the bin labeled 07:00 on day 2; peak and rhythmicity
models use subsequent bins.


## Reproduce the analyses

Start R 4.5.2 in the directory containing this README. Keep startup profiles enabled so that .Rprofile activates renv 1.1.7. Allow installation of renv if prompted. With internet access, run:

```r
renv::restore()
```

Restart R in the same directory and run the following commands in order. The plotting functions use Arial and Cairo on Windows. No saved workspace or existing model output is needed.

```r
source("codes/analysis.R")
source("codes/figure_panels.R")
source("codes/swarming_sensitivity.R")
source("codes/model.R")
```

## Outputs and checks

Plots are saved in PDF and SVG format in `output/`. The scripts generate the data panels. Illustrations and final page layouts were assembled separately. Some statistics are visible only when the expressions are run interactively.

- `analysis.R` produces the swarming histogram (Fig. 1B), Fig. 2, the proportions in Fig. 3, Fig. 4 and Fig. S1. The preliminary model of search peak timing can give a singular fit because estimated colony variance is zero. The individual fits in `rhythmicity.csv` correspond to Table S1.
- `figure_panels.R` uses `rhythmicity.csv` to select the 14 LD and 9 DD traces in Figs. S2 and S3. The red lines mark 07:00 on day 2. Fig. 3 shows LD IX M1 and DD XI F1. Fig. S4 shows all 96 individuals, with slashes marking censored bins.
- For Fig. 1B, `Fig1B_search_time.csv` gives the mean and standard error across 20 LD individuals after averaging each individual's search duration at each clock hour over days. `Fig1B_individual_peaks.csv` gives the peak hour for each individual based on the largest sum across days. Both summaries use bins strictly after 07:00 on day 2. The modal peak is 5 h after lights-on and 17 individuals peak between 4 and 8 h inclusive.
- `swarming_sensitivity.R` prints results for thresholds above 30%, 40% and 50% (31, 29 and 22 events, respectively). The modal peak is 4 h after lights-on at all three thresholds.
- `model.R` produces Fig. 5 and Fig. S5 and saves `data_fmt/model_res.rda`.

## Licenses

- Original R scripts in `codes/` are licensed under the MIT License (see [LICENSE](LICENSE)).
- Data in `data_raw/` and this README are licensed under [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/) (CC BY 4.0).
- Third-party software and its components retain their respective licenses.

Please cite the archived dataset and the associated article when reusing these materials.

## Contact

Nobuaki Mizumoto: nzm0095@auburn.edu
