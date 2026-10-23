# Submission working list

Updated 23 October 2026. Based on the repository, working manuscript `draft_RamamiRhythm_work.docx`, working supplement `supplementary_material_work.docx`, and their coauthor comments.

**Keep only unfinished work here. Remove each item after completing it, checking the result, and updating any affected manuscript text or figure.** Code locations refer to the audited version (`1fdbe08`) and may move.

## 1. Fix analysis inconsistencies first

- [ ] **Final numerical check: run all code in order.** After code revisions are complete, run `codes/analysis.R` and `codes/model.R` section by section. Update red values.  Run `codes/swarming_sensitivity.R` as well; its function and for loop now remove colony from singular fits and all three final fits are nonsingular.

- [ ] **Clarify video descriptive versus inferential samples/windows.** The video activity average uses all available individuals (20 LD/12 DD) and real_hour >= 0. Peak/activity comparisons use real_hour > 0; rhythmicity fitting further retains 14 LD/9 DD. These answer different questions, so do not apply the rhythm exclusion to every plot automatically. Confirm whether the time-zero bin should be included in the descriptive plot and make figure sample/window descriptions explicit.

## 2. Address coauthor comments and manuscript reporting

These comments do require follow-up, although they do not request a new substantive experiment or model.

- [ ] **Fix Table S1 bolding — supplement comments 0–2.** Bold 0.034 (colony 11 F1 LD, trend) and 0.011 (colony 11 M1 LD, rhythm); unbold 0.060 (colony 14 F2 DD, rhythm). The values themselves match the CSV. Prefer generating significance formatting from unrounded p-values.

- [ ] **Clarify model labels and time units in captions.** Fig. 3 individual classifications use LMs; population tests use LMMs. Specify clock time versus hours after light-on. Verify numerical test labels during the final numerical check above.

- [ ] **Review remaining wording suggestions.** Comments 1, 23, 24, and 28 concern Introduction wording, “daily rhythmic,” search duration versus periodicity, and citing Fig. 2B. These are text/reference edits, not new analyses.

**Already settled in the comment threads:** no search-timing versus source-group-size analysis is required because individual-to-subgroup linkage is lost (18–20). The discussion treatment of timing variability was accepted (25–27); no variable-onset simulation was requested. The cue-driven framing and weak-DD-rhythm wording do not require additional calculations (2–5, 21).

## 3. Remove unnecessary code or move it out of the main script

Most substantive analyses are used in the manuscript. Keep the sex-ratio analysis, both Fig. 2 models, rhythm/trend models, shift analyses, optimization, and PIP grid; S5 uses the latter.

- [ ] **Move validation code into a separate script/report.** Preserve first-day versus across-day peak comparisons, Q-Q plots, model checks, and sample checks: Methods relies on them. They are not unnecessary analyses.

## 4. Finish figure reproduction and submission packaging

- [ ] **Correct output provenance.** `search_pattern_video_all.pdf` is currently written by the swarming block (`analysis.R:262`); rename it and give S1/S2/S3 separate outputs. Document `PIP_mechanistic.pdf` as the standalone Fig. 5C invasion panel; its identity and agreement with the center S5 panel are verified.
- [ ] **Export final results.** Save named statistical tests, sample/exclusion counts, diagnostics, sensitivity results, and Table S1. Map each manuscript figure/table to its generating code.
- [ ] **Finish README and deposit information.** The R code fence and root-directory run commands are fixed. Complete the data dictionary, time origins, missing-value definitions, output map, citation/version, and archive information. Explicitly cover both data and code availability, then check the selected journal's requirements.

## 5. Figure checklist and where to fix

Fig. 2 stays unchanged and is intentionally omitted. Code locations below refer to the current scripts; remove each task after the figure is verified.

- [ ] **Fig. 1B — update the swarming histogram to 29 events.** The embedded histogram still shows 26 events (counts at 4/5/6/7/8 h = 10/7/5/2/2), consistent with excluding 7_1 and 13_1. Current all-subgroup counts at 4/5/6/7/8/10/11 h = 10/7/6/2/2/1/1 (29 events). Keep the artwork; update the histogram and verify the video-activity overlay separately, which has no standalone combined output.
- [ ] **Fig. 3 — retain the verified proportions; document manual trace assembly.** Rerun rhythmic_prop.pdf agrees with the embedded bars: LD 12 rhythmic + 2 arrhythmic, DD 3 + 6. The caption now correctly identifies individual LMs. Representative traces are manually assembled; document their source.
- [ ] **Fig. 4A — activity through the light shift.** `codes/analysis.R:29–94` (overview), `208–214` (rapid-shift test). Save the overview and check the significance annotation against the final test.
- [ ] **Fig. 4B — replace the manuscript panel with the verified output.** Code now shares *_stat selections with the GLMMs (72 LD, 54 shifted, 33 DD individuals), plots individual mean searching rates +/- SE, and obtains letters from the actual Tukey objects. DD uses clock time in order 12/16/20/0/4/8; only LD/shifted use hours after light-on. Updated output/phase_comparison.pdf and .svg are generated and verified. Insert/update the manual manuscript figure; the shifted 2-vs-22-h comparison is nonsignificant.
- [ ] **Fig. 5A — mechanistic curves.** `codes/model.R:21–83` defines the functions and records A0 = 0.5, P = 0.25, Q = 1, illustrative T = 3 h, but the panel generator is missing. Recover/add its source without changing the existing figure.
- [ ] **Fig. 5C — single invasion panel.** `codes/model.R` evolutionary functions and grid/export; `output/PIP_mechanistic.pdf` is the standalone PIP, not the mechanistic curves for panel A. Its 48-by-48 raster exactly matches the center P = Q = 0.5 panel in S5. Add the standalone export to the code using A0 = 0.5, k1 = k2 = 1, n = 6; keep the existing figure. The manuscript optimum wording is corrected.
- [ ] **Fig. S1 — add colony XIII and correct the threshold label.** Embedded S1 has 24 subgroup traces and no colony XIII; the rerun all-subgroup output has 25, including 13_1. The red-arrow legend says >30%, while the main analysis uses >40%; update the arrows/legend or explicitly identify a different display threshold. Rename search_pattern_video_all.pdf to identify swarming.
- [ ] **Remove low-activity panels manually from S2/S3.** In `draft/Figure/Fig_LD_video.png` / its editable source, remove colony XI M2 and XIV F2 (16 -> 14 panels). In `Fig_DD_video.png` / its editable source, remove colony XI M1 (10 -> 9 panels). Replace the embedded figures in the supplement. Do not regenerate in R. Simplified orange legends already state analysis sample sizes and name all low-activity exclusions; verify after panel removal.
- [ ] **Table S1 — rhythm results.** `codes/analysis.R:581–625`; `output/rhythmicity.csv`. Generate the table, label peak-time units, and fix the three significance-bolding issues listed above.

Checks already passed and therefore not listed as tasks: both scripts parse; Table S1's 115 numeric entries match the saved CSV; major rhythm results reproduce; all 10,201 cached optimization results match A0 = 0.5; all nine S5 invasion rasters match the calculation. The Fig. 5 caption now gives A0 = 0.5, its optimum example now says 2.5 hours, and the working supplement now includes the S5 caption. Both full scripts completed in fresh R sessions in the verification folder. The latest output/rhythmicity.csv matches all 115 numeric Table S1 entries; Fig. 3 bar counts agree. The rerun Fig. 5B raster is unchanged, and all nine full-run S5 rasters match the previously verified figure data pixel-for-pixel. Remaining issues are listed above; final manuscript numerical edits and manual figure revisions are not complete.
