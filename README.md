# *C. elegans* volume and locomotion analysis

This repository compiles WormLab tracking exports and analyzes body volume, locomotor speed, and response timing during hyperosmotic stress. It preserves experimental metadata, per-animal measurements, quality-control records, and the data used for manuscript figures.

## Contents

- [Repository layout and workflow](#repository-layout-and-workflow)
- [Getting started](#getting-started)
- [Measurement and quality control](#measurement-and-quality-control)
- [Response kinetics and paired analysis](#response-kinetics-and-paired-analysis)
- [Initial morphometrics](#initial-morphometrics)
- [Statistical analysis](#statistical-analysis)
- [Manuscript figures and publication export](#manuscript-figures-and-publication-export)
- [Results and reproducibility](#results-and-reproducibility)

## Repository layout and workflow

| Location | Purpose |
|---|---|
| [Notebooks/01_compile_genotype_data.ipynb](Notebooks/01_compile_genotype_data.ipynb) | Discover WormLab recordings, validate condition metadata, and compile measurements by group. |
| [Notebooks/02_celegans_volume_analysis_cleaned.ipynb](Notebooks/02_celegans_volume_analysis_cleaned.ipynb) | Run animal-level QC, calculate measurements and statistics, and generate analysis outputs and the active publication composite. |
| [Notebooks/03_archiving.ipynb](Notebooks/03_archiving.ipynb) | Preserve experiment-specific data, notebooks, and analysis outputs. |
| `data/raw/` | Original WormLab exports in numbered recording folders under each condition. Experiment, strain, or `wormlab_exports/` folders may sit above the condition folders. |
| `data/metadata/` | Condition YAML files. Start from [sample.yaml](sample.yaml). Notebook 01 also supports legacy YAML inside a condition folder. |
| `data/processed/` | Compiled measurement CSVs, `genotype_metadata.csv`, and `compilation_summary.csv`. |
| `data/results/` | Analysis outputs for the active experiment. |
| `data/archive/` | Archived experiments. |

Open the repository root in VS Code. The notebooks resolve paths with `pathlib` relative to the project root. Their working-directory logic supports launch from the repository root or its `Notebooks/` directory on Windows and macOS.

For a new experiment, place the WormLab exports and condition YAML in the layout above, run Notebook 01, then run the applicable Notebook 02 analysis cells in order. Preview the active publication composite and export when ready.

Use one unique, nonnegative integer `condition_order` per condition. Exactly one condition has `condition_order: 0` and is the control. Positive values determine the order of the other conditions. Notebook 01 validates the order and writes it to `genotype_metadata.csv`, which Notebook 02 uses for downstream group keys, ordering, control identity, and concentration labels. Figure-specific concentration selections and reference families are defined separately in the analysis code.

## Getting started

Create a local Python environment from the repository root.

```bash
python -m venv .venv
```

Activate it with `source .venv/bin/activate` in a macOS shell or `.venv\Scripts\Activate.ps1` in Windows PowerShell. Then install the dependencies.

```bash
python -m pip install -r requirements.txt
```

[requirements.txt](requirements.txt) lists pandas and NumPy for data handling, SciPy for statistics, Matplotlib and seaborn for plotting, PyYAML for metadata, and Jupyter and ipykernel for notebook execution. Package versions are unpinned. Record the environment used for an analysis if exact version-level reproduction is needed.

In VS Code, open the notebook and use **Select Kernel** to choose the Python environment you just created. Check that all three notebooks resolve the intended project root.

## Measurement and quality control

### Body volume

Projected body area $A$ and body length $L$ give the estimated volume

$$
V = \frac{\pi A^2}{4L}.
$$

With area in $\mu\mathrm{m}^2$ and length in $\mu\mathrm{m}$, the compiled volume series is in $\mu\mathrm{m}^3$. Divide by $10^6$ to convert to nL. Valid measurements require finite positive area, length, and estimated volume and a finite WormLab fit score of at least **0.90**. Area, length, and fit data must match the track and recording clock. The baseline requires a verified recording start.

Each animal's baseline $\bar V_0$ is the arithmetic mean of valid measurements in recording-relative **$0 \le t < 10$ s**, with at least **five** valid measurements. A retained track must span at least **400 s** from its first to its last valid volume frame. This is an elapsed-span criterion. Invalid frames remain missing. Normalized volume is $100V(t)/\bar V_0$.

The displayed time course uses a **trailing 56-frame** mean, nominally **4 s at 14 Hz**. The window requires at least five valid observations and the current frame must be valid. The group curve and SEM are calculated across the available smoothed animal values at each time point, so the contributing count can vary.

The endpoint uses **unsmoothed normalized volume**. For each worm, average valid frames in the inclusive interval $[t_{\mathrm{last}}-20\ \mathrm{s},\,t_{\mathrm{last}}]$, where $t_{\mathrm{last}}$ is that worm's last valid volume timestamp. Percent volume loss is $100$ minus this endpoint expressed as a percentage of baseline. Production volume T50 also uses the unsmoothed series, with its own references described below.

### Locomotor speed

The notebook uses a **14 Hz** recording rate and a **56-frame lookback** (nominally **4 s**). For each animal retained by volume QC, it reindexes the compiled centroid coordinates to the original integer frame grid and calculates speed in $\mu\mathrm{m}/\mathrm{s}$.

$$
\mathrm{speed}(t) =
\frac{\sqrt{(X_t-X_{t-56})^2+(Y_t-Y_{t-56})^2}}{t_{\mathrm{current}}-t_{\mathrm{previous}}}.
$$

The denominator is the actual positive elapsed time between endpoint timestamps. This is net centroid displacement divided by elapsed time, distinct from the cumulative path length traveled between endpoints. Both timestamps and both X/Y endpoint positions must be finite. The production `SPEED_QC_MODE = "position_gap2"` permits at most **two consecutive missing intermediate centroid frames** within the displacement window. Production speed validity uses centroid positions. The legacy `"fit_filtered"` sensitivity mode instead applies endpoint fit checks, and the helper also supports an unrestricted `"position_only"` diagnostic mode.

The production speed series is a trailing **56-frame** arithmetic mean of valid displacement-speed values, with at least one value in the window and a valid current speed. Raw and smoothed speed are retained separately. No gap is interpolated or filled with zero. Group mean, SEM, and contributing count are calculated at each timestamp across available animal values, with no 5 s binning.

The absolute speed endpoint averages valid **smoothed speed** in the inclusive 20 s window ending at each animal's **last valid speed measurement**. The production speed T50 final reference instead uses the recording clock's end.

## Response kinetics and paired analysis

### Production T50

$T_{50}$ is the start of a sustained run at or below the midpoint of an animal's measured decrease. It measures progression to half of the response. The secondary onset analysis uses a separate threshold.

| Definition | Volume T50 | Speed T50 |
|---|---|---|
| Input | Unsmoothed percent-of-baseline volume | Existing smoothed absolute displacement speed |
| Initial reference | Mean of the first 28 valid volume samples | Mean valid speed from the first valid speed timestamp through 5 s later, inclusive |
| Final reference | Mean of the last 28 valid volume samples | Mean valid speed in the inclusive final 20 s of the recording clock |
| Half-response threshold | Arithmetic midpoint of the two references | Arithmetic midpoint of the two references |
| Eligibility | At least 56 valid samples, an initial-to-final decrease of at least 2.5 percentage points, and a condition other than 21 mM | Finite initial speed above 25 $\mu\mathrm{m}/\mathrm{s}$, a valid final reference, and a positive decrease |
| Time and crossing | First sampled timestamp of a run at or below halfway lasting at least 1 s. The original volume clock is used before conversion to recording-relative time for pairing. | First sampled timestamp of a run at or below halfway lasting at least 1 s, strictly after the baseline window. Reported relative to the start of the speed recording clock. |
| Gaps | Search valid samples and restart a run when the gap exceeds 1.5 times the median positive interval between valid samples. | Search the original frame grid. Missing or ineligible values interrupt the run. |

Neither production crossing interpolates between frames. Failed crossings and ineligible or nonresponding tracks have missing T50 values. The QC tables record inclusion and exclusion status. The volume **10 s normalization baseline**, the **final-valid-20 s volume endpoint**, and the **first and last 28 valid T50 samples** are separate quantities.

### Response progress and paired timing

For each animal and measurement, response progress is calculated before population aggregation.

$$
\mathrm{Progress}(t) = 100\frac{X_{\mathrm{initial}}-X(t)}{X_{\mathrm{initial}}-X_{\mathrm{final}}}.
$$

The initial reference maps to 0%, the halfway threshold to 50%, and the final reference to 100%. Values outside 0–100% are retained. This scale expresses the fraction of the measured decrease, distinct from volume as a percentage of the baseline or absolute speed in $\mu\mathrm{m}/\mathrm{s}$.

Figure 3 response-progress panels use the individual production T50 references. They apply the 56-frame volume mean to the displayed progress trace only and reuse the existing smoothed speed. Means and SEMs use available animals for each modality at each time point. The representative animal is selected from paired animals with at least 90% valid frame coverage in each modality, by proximity to the full paired cohort's median difference. The population panel uses all valid pairs at its selected concentration.

Production pairs are matched by condition, recording identity, and worm/track identity. Original shared frames establish any constant clock offset before both times are put on the same recording-relative clock. A valid pair requires both T50 values. The signed difference is

$$
\Delta T_{50} = T_{50,\mathrm{volume}} - T_{50,\mathrm{speed}}.
$$

A positive value means speed reached halfway first, zero means both reached halfway at the same recorded time, and a negative value means volume reached halfway first. All signs are retained. Figure 3 uses the identical paired population for both modality means and for the difference distribution at each of the nine concentrations from **250 to 1050 mM**.

### Secondary and sensitivity analyses

- **First sustained change and response progress** cover 350–1050 mM in the wild-type series. Onset is a decrease below the baseline mean minus two sample SDs sustained for at least 1 s, with eligible baseline variability and a threshold at or above physical zero. Secondary progress uses smoothed volume with the recording-start 10 s baseline and a final-valid-20 s reference. Speed reuses the production speed reference windows and initial-speed eligibility threshold. Progress requires finite references and a positive decrease, and is summarized by median, interquartile range, and contributing count. Its eligibility and concentration range differ from production paired T50.
- **Timing sensitivity outputs** retain volume T50 with the initial reference fixed at normalized volume 100 and speed T50 from the original first downward crossing after baseline. The original speed method interpolates only between adjacent valid original frames and is compared with the production sustained-crossing method.
- **Population-average timing** is an optional diagnostic controlled by `RUN_POPULATION_T50_ANALYSIS`. It applies the respective timing rules to the displayed group mean traces and compares the result with summaries of individual-animal T50 values.

## Initial morphometrics

Notebook 02 uses matched compiled area, length, and fit files with matching tracks and an aligned, verified recording-start clock. For each animal, it averages valid frame-level body length ($\mu\mathrm{m}$), estimated volume (nL), and derived width ($A/L$, $\mu\mathrm{m}$) over **$0 \le t < 10$ s**. The width is a projected-area-per-length proxy for body width.

Valid frames require fit at least 0.90, finite positive area and length, and finite derived values. At least one valid frame is required. The notebook records frame counts, within-animal SD when estimable, and exclusions. This early morphology cohort has its own QC and can include animals that fail whole-track volume QC. Figure 2 compares each mutant with wild type independently for each morphometric.

## Statistical analysis

Individual animals supply the endpoint, morphometric, and T50 observations. Group displays use arithmetic means and SEM, computed as the sample SD divided by $\sqrt{n}$ when at least two observations are available. Violin plots overlay jittered animal values and black mean markers with capped SEM bars. Time-course SEM uses the contributing animals at the corresponding time point.

| Analysis | Test and correction family |
|---|---|
| General final volume endpoint and Figure 2 volume loss | Two-sided Welch's t-tests against the metadata-defined control. Holm–Bonferroni across the estimable control comparisons for that endpoint. Figure 2 uses the two mutant-versus-N2 comparisons. The tests use normalized endpoint volume on the same animals shown as percent loss. |
| Figure 2 initial length, volume, and width proxy | Two-sided asymptotic Mann–Whitney U tests with default continuity correction. Each measurement has its own Holm family of two mutant-versus-N2 comparisons. The optional initial-morphometrics diagnostic controlled by `MORPH_REFERENCE_GROUP` instead uses Welch comparisons with Holm adjustment within each metric. |
| General individual volume and speed T50 tables | Two-sided Welch's t-tests against the highest selected T50 concentration. Holm adjustment is separate by modality and reference family. |
| Figure 1 concentration comparisons | Two-sided asymptotic Mann–Whitney U tests per measurement. Final volume loss and final absolute speed each have a family against 21 mM; those endpoints and volume and speed T50 each have a separate family against 1050 mM. Holm adjustment applies independently within each panel and reference family. The tables also report medians, interquartile ranges, and rank-biserial effects. |
| Figure 3 paired T50 differences | Two-sided one-sample t-tests of individual $\Delta T_{50}$ values against zero using the Student t distribution. The nine concentration-specific tests form one Holm family. |
| Within-condition volume and secondary onset diagnostics | The first-versus-last 10 s volume diagnostic uses a paired t-test on per-worm means. The secondary paired onset differences use two-sided one-sample t-tests against zero with Holm adjustment across estimable concentration tests. |

A nonsignificant comparison indicates insufficient evidence to reject the tested null hypothesis. Formal equivalence would require a separate analysis. Recording and track identifiers are retained so potential within-recording clustering can be evaluated. The current animal-level tests do not establish independence among animals from the same recording.

## Manuscript figures and publication export

| Figure | Analysis | Dataset |
|---|---|---|
| Figure 1 | Concentration-dependent volume and locomotor responses to hyperosmotic stress | Wild-type NaCl concentration series |
| Figure 2 | Fractional volume loss across animals with different body geometries | Body-geometry mutant experiment with wild-type reference |
| Figure 3 | Paired volume and locomotor response kinetics | Wild-type NaCl concentration series |

The final publication generator is experiment-specific. The active notebook contains the Figure 3 generator. Previous experiment-specific publication generators, including Figures 1 and 2, are preserved in archived notebooks.

`PUBLICATION_FIGURE_MODE` accepts `"disabled"` to skip the composite, `"preview"` to display it inline, and `"publication"` to display and export it. The active default is `"preview"`. `PUBLICATION_FIGURE` configures figure dimensions, GridSpec row heights, margins and spacing, axes and ticks, typography, line widths, and violin styling. The current composite is 7 × 7 inches, with Arial, 10 pt axis labels, 8 pt ticks and legends, and 12 pt bold panel letters. Mean traces, reference lines, and distributions use consistent styles across panels.

Publication mode writes PDF, SVG, and PNG to `data/results/publication_figures/` using the 600 dpi export setting and the full figure bounds. PDF uses TrueType fonts and defaults to `pdf_sem_mode = "selective"`, rasterizing only the translucent panel B SEM bands at 600 dpi for the CorelDRAW-compatible workflow. Figure 3's `"hybrid"` option also targets those fills, and `"vector"` keeps them vector. The SVG keeps vector artists and text, and the PNG is raster.

The standalone Figure 3 panels and individual-animal montage are optional inline diagnostics. `RUN_FIGURE3_PANEL_PREVIEWS` enables the standalone plots, `FIGURE3_TRACE_CONCENTRATION_MM` selects their trace concentration, and `RUN_FIGURE3_INDIVIDUAL_MONTAGE` adds the montage when the standalone cell is enabled. Both run toggles default to `False`.

## Results and reproducibility

Notebook 02 organizes outputs under `data/results/` by measurement or analysis.

| Subdirectory | Contents |
|---|---|
| `volume_time_courses/` | Compiled and normalized volume tracks, baseline frames, group summaries, curves, and QC tables |
| `volume_endpoints/` | Per-worm final volume and percent loss, summary and comparison tables, and distributions |
| `speed_time_courses/` | Per-worm raw and smoothed speeds, group summaries, and time courses |
| `speed_endpoints/` | Final absolute speed per worm and endpoint distributions |
| `response_t50/` | Per-animal T50, paired differences, exclusions, sensitivity tables, and statistical results |
| `initial_morphometrics/` | Per-animal morphology, summaries, QC, distributions, and optional body-size diagnostics |
| `onset_and_response_progress/` | Secondary per-worm onsets and progress, summary statistics, QC, and plots |
| `figure1_control/`, `figure1_statistics/`, `population_t50/` | Figure 1 control outputs, optional concentration statistics, and optional population-average timing comparisons |
| `publication_figures/` | Experiment-specific publication composites |

Prism-ready CSVs are written for supported plots from the analysis tables. Preserve the per-animal tables, test outputs, condition metadata, and QC records together. They provide the evidence for sample sizes, exclusions, analysis settings, and figure annotations. Notebook 02 rejects legacy flat CSV and figure outputs directly under `data/results/`. Use the current directory structure when rerunning the analysis.
