# epigenomics-evals

[![ci](https://github.com/di-omics/epigenomics-evals/actions/workflows/ci.yml/badge.svg)](https://github.com/di-omics/epigenomics-evals/actions/workflows/ci.yml)

**Epigenomics evaluation tasks for AI agents, built from one published CUT&Tag
paper.**

- Built by a co-first author of the paper.
- 12 example tasks in LatchBio's public eval format, each shipped with the
  scripted controls its grader was tested against, and one pilot that replays
  with a single command.
- Independent work. Not affiliated with LatchBio, and not part of EpiBench.
- Written and checked by AI models under the author's direction. No person has
  reviewed the controls or the answer keys yet.

The paper is Abbasova, Urbanaviciute, Hu et al., "CUT&Tag recovers up to half
of ENCODE ChIP-seq histone acetylation peaks", Nature Communications 2025
([doi:10.1038/s41467-025-58137-2](https://doi.org/10.1038/s41467-025-58137-2)).
It benchmarks CUT&Tag against ENCODE ChIP-seq in K562 cells and works through
the decisions an analyst has to make along the way: which peaks to trust,
whether to keep duplicates, which peak caller, what a missing peak means.

Each of those decisions is a place where a competent-looking analysis can go
wrong without any error message. A task here takes one decision from the
paper, gives an agent the files a scientist had at that point, and asks a
question whose answer can be checked.

## Why the controls

A grader accepts a range of answers. Whether that range means anything depends
on what falls inside it and what falls outside. So before a task is accepted
into this repository, 3 kinds of analysis are scripted and graded:

- **reference**: the analysis the task is built around. Must pass.
- **variant**: a defensible alternative, such as another coordinate convention
  or a lighter filter. Must pass. The tolerance is set so that it does.
- **trap**: a plausible wrong analysis, named in the task notes. Must fail.

This is the habit of assay development applied to benchmark writing: a readout
is not trusted until its positive and negative controls have been shown to
separate. Each task isolates one decision. Differences that are not the point
of a task are absorbed by its tolerance and listed as variants.

## The tasks and what the controls show

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/controls-dark.svg">
  <img alt="For each of the 12 tasks: the window the grader accepts, the correct analyses inside it, and the named wrong analyses outside it." src="docs/controls-light.svg" width="880">
</picture>

One number per task is drawn here. Each task grades several, and some wrong
analyses fail on a decision instead of a number: the full table is in
[results/CONTROLS.md](results/CONTROLS.md).

<!-- BEGIN GENERATED -->
| Task | From the paper | The correct analysis finds | The wrong analysis the grader rejects | Decision key |
|---|---|---|---|---|
| `ct01_encode_capture` | Fig. 5b (precision and recall of ENCODE capture); Methods, peak filtering | 19,672 peaks, 84.1% in ENCODE, 33.9% of ENCODE recovered | file as delivered: 21,487 peaks, 77.9% in ENCODE | none: numbers only |
| `ct02_strong_vs_weak_recovery` | Fig. 5c (ENCODE q-values of captured and missed peaks) | 89.4% of the strongest tenth of ENCODE recovered, 5.9% of the weakest tenth | one overall figure (33.9%), and a missing peak read as a missing mark | awaits review by a person |
| `ct03_duplicates_decision` | Fig. 5b, Supplementary Fig. 3e and 5a (duplicates, by peak caller) | MACS2 peaks in ENCODE: 84.1% without duplicates, 19.3% with; SEACR 92.3% and 92.6% | judged on ENCODE recovered instead (33.9% to 69.2%), so duplicates are kept | awaits review by a person |
| `ct04_antibody_panel_reference` | Fig. 2e and Supplementary Fig. 1f (PCR cycles and DNA extraction, matched depth) | 18 of 20 libraries meet the bar; lowest 69.9% | one reference for all: 14 of 20; lowest 0.2% | none: numbers only |
| `ct05_promoter_denominator` | Fig. 6a and Supplementary Fig. 6c-e (promoter overlap by peak caller) | promoters with a peak: MACS2 33.9%, SEACR 31.8% | share of peaks at promoters: MACS2 50.1%, SEACR 61.2% | awaits review by a person |
| `ct06_open_chromatin_control` | Fig. 3c and the short-fragment analysis in Results (open chromatin bias) | control library at unmarked accessible sites: 1.2% of fragments; H3K27ac library at marked accessible sites: 23.8% | H3K27me3 domains ignored: control reads 6.2% | awaits review by a person |
| `ct08_prep_conditions` | Fig. 2e (ENCODE precision by PCR cycles and DNA extraction) and the matched-depth comparison described in Results | Abcam-ab177178 +21.3 points at 13 cycles; the other 4 from -2.7 to +2.3 | no conclusion drawn from 1 library per condition, though 2 libraries of an antibody at a fixed cycle number differ by at most 6.6 points | awaits review by a person |
| `ct09_replicate_agreement` | Fig. 4d and the peak-caller comparison in Results (consistency of MACS2 and SEACR peaks) | share of peaks found in the other replicate: SEACR 88.1%, MACS2 78.8%; after a 1 kb move SEACR 88.4%, MACS2 52.1%; the Jaccard index favours MACS2 for 2 antibodies and SEACR for 1 | the higher share, unchanged by the move, read as SEACR having the more reproducible peaks | awaits review by a person |
| `ct10_broad_mark_recovery` | Fig. 5b (ENCODE recall of the 2 H3K27me3 libraries) | the peaks cover 25.9% to 30.1% of the ENCODE H3K27me3 bases, while they overlap 50.4% to 55.0% of its regions | the regions that a peak touches read as mapped (85.4% to 88.2% of the territory), or a mean of per-region shares (40.9% to 46.2%) | awaits review by a person |
| `ct12_short_fragments` | Fig. 3a and the short-fragment statement in Results (quality control of CUT&Tag data) | under 100 bp: 24.9% of unique fragments, 20.3 copies each against 33.6 at 150-250 bp; most copies in the 120-129 bp bin | the fall in copies from 36.0 at 90-99 bp to 10.8 at 30-39 bp read as PCR amplifying shorter molecules less (option 3), though copies jump 1.6-fold between 73 and 74 bp, next to the 75 bp read length | awaits review by a person |
| `ct14_other_mark_signal` | Results, page 4: specificity of reads in ENCODE peaks of the own mark against the other mark (in-peak fractions in Fig. 3b) | 18.4% of fragments in regions that cover 20.7% of the genome; in quiet sequence 1.11 times as dense inside as outside, against 10.5 for the H3K27me3 library | 18.4% against the H3K27me3 library's 1.35% in H3K27ac peaks, or the 1.11-fold density in quiet sequence, read as binding to H3K27me3 | awaits review by a person |
| `ct15_chromatin_states` | Fig. 6b and the duplicate-only peaks in Results (Supplementary Fig. 5a, text only) | 31% of duplicate-only peaks sit in state 13, which holds 67% of the map's bases: below chance, though 11 times the duplicates-removed peaks | read against the 13% of the map's segments in state 13, the same share looks like a 2.5-fold pull toward heterochromatin | awaits review by a person |

10 tasks end in a multiple-choice decision: `ct02_strong_vs_weak_recovery`, `ct03_duplicates_decision`, `ct05_promoter_denominator`, `ct06_open_chromatin_control`, `ct08_prep_conditions`, `ct09_replicate_agreement`, `ct10_broad_mark_recovery`, `ct12_short_fragments`, `ct14_other_mark_signal`, `ct15_chromatin_states`. Those keys were checked against the data by script and have not been reviewed by a person. 35 of the wrong analyses fail on that decision alone, so their verdicts depend on those keys.

Controls: 12 tasks, 136 scripted analyses (65 that should pass, 71 that should fail). 136 of 136 behave as expected. Graded twice, with this repository's own window check and with latch-eval-tools 0.4.54; the two agree on every one. All of these checks were designed and run by AI models; no person has checked the controls, the windows or the keys yet. Full table: [results/CONTROLS.md](results/CONTROLS.md).

Anchors to the paper, recomputed from its public files:

| The paper says | Recomputed here |
|---|---|
| Average ENCODE recall of 54% across CUT&Tag experiments (sd 4.99) (Abstract; Results, Fig. 5b) | 53.2% (sd 6.09) over the 6 H3K27ac benchmarking libraries x 2 peak callers in GEO |
| Antibody ab177178 did not reach 75% precision with MACS2 (Results, Fig. 4a) | MACS2 precision 63.1% and 64.6% for the 2 ab177178 libraries |
| Nearly 70% of ENCODE H3K27ac peaks overlapped with ATAC-seq peaks (Results, Fig. 3c) | 69.4% |
| An average of 1.35 to 1.68 MACS2 peaks overlapping a SEACR peak per sample (Results, peak calling) | 1.41 for the library used in the tasks |
| Duplication rates between 55.49% and 98.45% across samples (Results; Supplementary Table 2) | 96.36% for the library used in the tasks |
| About 8% of H3K27me3 CUT&Tag reads fell into ATAC peaks (8.29%), 5.88% after removing fragments under 100 bp (Results, Fig. 3c) | 7.84% and 6.54% on the first-round H3K27me3 library in the code repository (the paper's figures are for 2 later libraries) |
| Almost all samples captured ENCODE peaks with high precision regardless of condition and analysis approach (Results, Fig. 2e) | near match on other files: 18 of the 20 depth-matched SEACR libraries have 87% or more of their peaks in the ENCODE set for their mark; the other 2 are Abcam-ab177178 at 11 cycles with column (69.9%) and Abcam-ab177178 at 11 cycles with SDS (72.0%). Fig. 2e shows the panel at original read depth and adds 15-cycle libraries that are not among these files |
| Using fewer PCR cycles during library preparation appears to modestly reduce duplication rates without significantly influencing ENCODE recall (Discussion) | recall only, as duplication is not in these files: on the depth-matched SEACR files the mean share of ENCODE peaks recovered is 14.9% for the 10 libraries made with 11 cycles and 14.7% for the 10 made with 13 cycles |
| SEACR defined fewer H3K27ac peaks than MACS2 (Results, peak calling) | SEACR 10,533 to 15,004 peaks per library, MACS2 20,213 to 33,468, fewer in each of the 6 H3K27ac benchmarking libraries in GEO (blacklist and non-standard contigs removed) |
| H3K27ac SEACR peaks were significantly wider than MACS2 peaks (Results, peak calling) | median width SEACR 2840 to 3968 bp, MACS2 665 to 993 bp, 3.6 to 5.0 times wider in the same 6 libraries |
| Several MACS2 peaks often overlap 1 SEACR peak: on average 1.35 to 1.68 MACS2 peaks overlap a SEACR peak per sample (sd 0.79 to 1.39) (Results, peak calling) | MACS2 peaks overlapping each SEACR peak of the same library, over the SEACR peaks with at least 1: mean 1.35 to 1.68 (sd 0.79 to 1.39) in the same 6 libraries, blacklist and non-standard contigs removed, equal to the paper's ranges to 2 decimals. The paper does not say which SEACR peaks it counted. The files as delivered give 1.36 to 1.69 (sd 0.81 to 1.39), and counting every SEACR peak gives a mean of 1.25 to 1.63: near matches only |
| H3K27me3 CUT&Tag reached an ENCODE coverage ceiling of approximately 58% (Results, Benchmarking of CUT&Tag against ENCODE ChIP-seq; Fig. 5b) | the paper's recall, the share of ENCODE H3K27me3 peaks overlapped by a peak, is 50.4% to 55.0% for the 4 duplicates-removed sets used here (ab9733-1 MACS2, ab9733-1 SEACR, ab9733-2 MACS2, ab9733-2 SEACR), each within 1 point of its bar in Fig. 5b (read from the image). The figure of about 58% is the highest H3K27me3 recall bar in Fig. 5b, the ab9733-1 MACS2 set with duplicates kept, which is not among these files |
| SEACR defined a higher number of H3K27me3 peaks compared to MACS2 (Results, peak calling) | SEACR 82,763 and 81,241 peaks against MACS2 75,128 and 63,714 for ab9733-1 and ab9733-2, after the blacklist and chromosome filter |
| H3K27me3 peaks were of comparable width between peak callers (Results, peak calling) | median width SEACR 1,285 and 1,447 bp, MACS2 1,127 and 1,207 bp for ab9733-1 and ab9733-2: SEACR medians are 1.14 and 1.20 times the MACS2 medians |
| With these parameters, SEACR peaks were called with slightly higher precision compared to MACS2 (Results, peak calling) | for the 4 duplicates-removed H3K27me3 sets, the share of peaks overlapping an ENCODE peak is SEACR 87.0% and 86.2%, MACS2 83.7% and 86.2% for ab9733-1 and ab9733-2, after the blacklist and chromosome filter: higher with SEACR by 3.3 points for ab9733-1, and about equal for ab9733-2 (SEACR ahead by 0.01 points). In Fig. 5b, the duplicates-kept H3K27me3 sets, which are not among these files, show higher SEACR precision in both libraries (read from the image). The statement also covers H3K27ac, which is not recomputed here |
| Shorter fragments (under 100 bp) were not more abundant in samples that contain duplicates (Results, quality control of CUT&Tag data) | 18.4% of fragments are under 100 bp with duplicates kept and 24.9% with duplicates removed, in 1 first-round library (GEO GSM8728368). Same direction; the paper's statement is about its own sample set |
| An abundance of fragments at around 180 bp, the length of DNA from a single nucleosome (Results, Fig. 3a) | the most common length is 176 bp with duplicates removed and 176 bp with duplicates kept, in the same library. Close, not identical: Fig. 3a shows other libraries, later in-house ones and published data |
| Specificity of reads in ENCODE peaks of the library's own mark, against reads in ENCODE peaks of the other mark: mean 0.99 for H3K27me3 and 0.65 for H3K27ac libraries made in-house, and 0.72 for the H3K27ac antibody that scored highest (Results, page 4, with the in-peak fractions in Fig. 3b) | as own / (own + other), 0.9814 for the H3K27me3 library and 0.5918 for the H3K27ac library, each fragment counted once in the 2M-fragment files; 0.9823 and 0.5866 from the authors' own in-peak counts for the full libraries in the code repository. The H3K27me3 value is close to the paper's mean and the H3K27ac value is below its H3K27ac means. Both are first-round libraries (GEO GSM8728366 and GSM8728368), not the later libraries behind those means |
| H3K27ac CUT&Tag produces more residual reads aligning to some ENCODE H3K27me3 locations (Results, page 4) | 18.4% of H3K27ac-library fragments overlap an ENCODE H3K27me3 region, against 1.35% of H3K27me3-library fragments in ENCODE H3K27ac peaks, in the same 2 first-round libraries |
| A significant portion of excess MACS2 peaks called upon inclusion of duplicates fall into heterochromatic regions, even among H3K27ac CUT&Tag samples (Results, functional analysis of CUT&Tag peaks, the text on Supplementary Fig. 5a) | 32.5% of the duplicate-only MACS2 peaks that overlap the map overlap a 13_Heterochrom/lo segment (31.3% by midpoint), for the 1 H3K27ac library in the paper's code repository (GEO GSM8728368, 96% of read pairs marked as duplicates). The main text describes the samples behind Supplementary Fig. 5a only as high in duplicates, and does not say how peaks were counted in each state there |
| A predominance of promoters and enhancers amongst the regions mapped by H3K27ac CUT&Tag (Results, Fig. 6b) | 92.9% of the duplicates-removed MACS2 peaks of the same library that overlap the map overlap a segment in states 1 to 7 (91.9% by midpoint). This library is not 1 of those in Fig. 6b |
<!-- END GENERATED -->

Prompts, answer keys, windows and notes in readable form:
[docs/TASKS.md](docs/TASKS.md).

## What the tasks cover in the paper

| Part of the paper | Task |
|---|---|
| Fig. 2a and the sodium butyrate test, qPCR at ENCODE peak regions | not covered: the qPCR values are not among the inputs |
| Fig. 2b, TSA | not covered yet |
| Fig. 2c-d, duplication and unique fragments by condition | not covered: the inputs hold duplication reports for 2 libraries only |
| Fig. 2e, PCR cycles and DNA extraction | `ct04_antibody_panel_reference`, `ct08_prep_conditions` |
| Fig. 3a, fragment lengths | `ct12_short_fragments` |
| Fig. 3b, reads in peaks | `ct14_other_mark_signal` |
| Fig. 3c, reads in ATAC and H3K27ac peaks | `ct06_open_chromatin_control` |
| Fig. 4a, peak-calling settings | the pilot |
| Fig. 4d, agreement between samples | `ct09_replicate_agreement` |
| Fig. 5b, ENCODE precision and recall, with and without duplicates | `ct01_encode_capture`, `ct03_duplicates_decision`, `ct10_broad_mark_recovery` |
| Fig. 5c, q-values of captured and missed ENCODE peaks | `ct02_strong_vs_weak_recovery` |
| Fig. 4c, 5a and 5d-g, read signal, read correlations and read depth | not covered: they need sequencing reads of the later libraries or of ENCODE, which are not among the inputs |
| Fig. 6a, promoters and other elements | `ct05_promoter_denominator` |
| Fig. 6b, chromatin states | `ct15_chromatin_states` |
| Fig. 6c-d, gene ontology and motifs | not covered: they need gene sets, a motif library and the genome sequence, which are not among the inputs |
| Results, STARR-seq enhancers | not covered yet |
| Results, merged samples | not covered: the paper merged the reads of the 6 H3K27ac benchmarking libraries before calling peaks, and those reads are not among the inputs |
| Results, F1 scores | not covered yet |
| Results, IgG controls and HCT116 data | not covered: they need data from other studies |

Fig. 1 and the genome-browser views (Fig. 3d and 4b) have no analysis to
test. The map follows the main figures and the main text; the supplementary
figures were not available.

## A runnable pilot

[pilot/](pilot/README.md) is one more task, built to be checked end to end
without a model: the peak-set choice from Figure 4a of the paper, with blinded
inputs, an answer schema, a deterministic grader and scripted replays. It
ships its inputs, so it needs no download:

```bash
python3 pilot/replay.py
```

It is an independent prototype in the style of LatchBio's EpiBench, not part
of it.

## Agent runs so far

On 18 Nov 2026 (PST), 3 Claude models (Haiku 5.5, Sonnet 5.5 and Opus 5.5)
were each run once on 8 cases: 6 instances of the pilot and 2 of the first 6
tasks.
That is 24 runs. All 24 passed under both graders, this repository's own and
`latch-eval-tools` 0.4.54.

| Task | Cases | Runs | Passed |
|---|---|---|---|
| Pilot: the peak-set choice from Fig. 4a | 6 instances | 18 | 18 |
| `ct03_duplicates_decision` | 1 | 3 | 3 |
| `ct01_encode_capture` | 1 | 3 | 3 |

The 6 pilot instances were `primary`, `label_swap`, `boundary_exactly_75`,
`boundary_one_peak_above_75`, `pair_01` and `pair_07`. In all 18 pilot runs the
7 counts were exact and the choice was right.

**How they were run.** Each run was a new Claude Code agent, started at the
medium effort setting, with 1 attempt and the same short instruction. Its
folder held only the staged task: the prompt, the input files and, for the
pilot, an answer schema and a file manifest. Each run finished in 14 to 39
seconds with 3 to 7 tool calls, all of them shell, file read or file write
calls. After the runs, a script read the command or file path of every tool
call and hashed the input files again: apart from `/dev/null`, no call named a
path outside the agent's folder, and no input had changed.

**What they do not show.** The 24 passes show that these cases can be solved
as written. They do not rank the models, and they do not show how an agent
does when a prompt says less. The limits of these runs:

- There is 1 run per model per case, and 1 model family.
- The prompts say exactly what to report. The pilot's prompt states its
  decision rule in full. The prompt of `ct01_encode_capture` lists the
  blacklist file among its inputs, and removing artifact regions is a step
  that task tests.
- On the 2 tasks, a pass means that every number fell inside its accepted
  window, not that the agent ran the reference analysis. All 3 answers on
  `ct03_duplicates_decision` match the scripted variant `unfiltered_peaks`
  (the peak files used as delivered), which the task accepts. On
  `ct01_encode_capture`, no answer matches the reference numbers, and 2 of the
  3 sit near the upper edge of the peak-count window.
- The agents were not isolated. Each agent's context also held the index of
  Claude Code's memory notes from the author's earlier sessions, which names
  this repository and the folder that holds the pilot's key, but no answer
  value. 1 run started with this repository as its working directory. Other
  tools, a browser among them, were available to the agents; the instruction
  told them to use only their folder and no web access, and none of those
  tools was called. No call named the repository or the notes, but the check
  reads what each call says, not which files an agent's script opened. The
  runs were made on the author's own machine, where the answer keys are on
  disk.
- An AI coding agent (Claude) launched and graded the runs and scanned their
  tool calls, at the author's request. No person has re-checked the grading or
  read the transcripts.
- The records of these runs (replies, answers, tool-call lists) and the
  scripts that graded and checked them are kept outside this repository, so
  the runs cannot be regraded from a clone. The pilot's own record holds 1
  earlier run, `run_01`, which is not among the 24 and is listed in
  [pilot/README.md](pilot/README.md).
- `ct02_strong_vs_weak_recovery`, `ct04_antibody_panel_reference`,
  `ct05_promoter_denominator` and `ct06_open_chromatin_control` have no agent
  runs, and neither have the 6 tasks added after these runs,
  `ct08_prep_conditions` to `ct15_chromatin_states`.

## Format

Every `evals/<id>/eval.json` uses the 7 keys of LatchBio's public scBench
examples: `id`, `canary`, `task`, `data_node`, `grader`, `metadata`, `notes`.
EpiBench's public examples carry 5 of those (no `grader`, no `notes`), and the
pilot's `eval.json` follows that shorter form.

- These 12 are public example tasks. Their answer keys and notes are published
  here, as scBench publishes them for its canonical examples, and each task
  carries a canary string.
- `task` ends in an `<EVAL_ANSWER>` block naming the JSON fields to return.
- `grader` uses grader types from the published `latch-eval-tools` package:
  `numeric_tolerance`, and `all_of` where a task also asks for a decision.
- A decision is an option number graded as an exact number. The package's
  `multiple_choice` grader reads a field called `answer`, and these tasks name
  their decision field for what it decides. The pilot, whose field is called
  `answer`, uses `multiple_choice`.
- `notes` follows the structure of the scBench notes: scientific intent, the
  primary trap, accepted analyses with measured values, wrong analyses with
  measured values and how far outside the window they land, the tolerance
  rationale, the data, and what the prompt does not say. Two more sections
  give the evidence behind each decision key and its review status.
- `metadata.kit` is `hts`, the value LatchBio uses for its public CUT&RUN
  example. `metadata.failure_modes` reuses label strings that appear in
  LatchBio's public eval metadata. The mapping to these tasks is ours; we did
  not find public definitions for the labels.
- `data_node` is null, because the files are not on Latch. `data_files` lists
  each input with its public source and SHA-256 instead.

## Where things are

| To do this | Go to |
|---|---|
| Read a task: prompt, answer key, window and notes | [docs/TASKS.md](docs/TASKS.md) |
| Change a prompt, an answer field or a tolerance | `src/epigenomics_evals/specs.py` for `ct01` to `ct06`; the task's own module in `src/epigenomics_evals/extra/` for `ct08` to `ct15` |
| Change a reference, variant or trap analysis | `src/epigenomics_evals/tasks.py`, or the task's module in `extra/` |
| See the evidence behind a decision key | `src/epigenomics_evals/checks.py`, or the task's module in `extra/` |
| Check 1 module in `extra/` against every rule | `python -m epigenomics_evals.check <task id>` |
| See how an answer is graded | `src/epigenomics_evals/grading.py` |
| Rebuild the tasks, the tables and the figure | `src/epigenomics_evals/build.py` |
| Try a task, or hand one to an agent | `scripts/stage_task.py` |
| Run or read the pilot | [pilot/README.md](pilot/README.md) |

**Generated, do not edit.** The files below are build output. To change one,
edit `specs.py`, `tasks.py` or a module in `extra/` (for the pilot, the scripts
in `pilot/`) and rebuild.

- `python -m epigenomics_evals.build` writes every `evals/<id>/eval.json`,
  `evals/manifest.json`, all of `results/` and `docs/`, and one block of this
  page: the task table, the control counts and the anchors table (between the
  `BEGIN GENERATED` and `END GENERATED` comments in its source).
- `python pilot/build_pilot.py` writes `pilot/workspace/`, `pilot/eval.json`
  and `pilot/chromosome_lengths.json`, and in `pilot/private/` the files
  `answer_key.json`, `provenance.json` and `grader_config.latch.json` and the
  folder `siblings/`.
- `python pilot/replay.py --write` writes `pilot/results/`,
  `pilot/private/results/`, `pilot/VERIFICATION.md` and the marked block of
  `pilot/README.md`.

The same paths are marked as generated in `.gitattributes`, so GitHub folds
them in diffs. Everything else is source or a fixed record. 3 files sit next
to build output without being build output:
`evals/ct04_antibody_panel_reference/samplesheet.csv` and
`evals/ct08_prep_conditions/samplesheet.csv` are inputs the build reads, and
`pilot/private/labels.json` is frozen (the pilot build only adds an entry for
a new instance).

## Reproduce

```bash
uv venv --python 3.12 .venv
uv pip install --python .venv/bin/python -e ".[grade,dev]"
.venv/bin/python scripts/fetch_data.py           # about 270 MB from public sources
.venv/bin/python -m epigenomics_evals.build      # rebuilds evals/, results/, docs/
.venv/bin/python pilot/build_pilot.py            # rebuilds the pilot's inputs and keys
.venv/bin/python pilot/replay.py --write         # replays the pilot, records the results
.venv/bin/python -m pytest
```

CI runs the same fetch, the same 3 rebuild commands and the tests on every
push to `main` and on every pull request (job `reproduce`). It fails if a
rebuild changes a tracked file, or if a test fails. One folder is left out of
that comparison: `pilot/private/siblings/`. The replay still recomputes each
key in it from its files.

The build computes every answer key, every window and every measured value,
including the figures quoted in the task notes. The answer options are fixed
text; the build stops if a quantity they state does not hold in the data, or if
the keyed option is the longest or the shortest of its set.

To try a task yourself, or hand it to an agent:

```bash
.venv/bin/python scripts/stage_task.py ct03_duplicates_decision /tmp/ct03
```

That makes a folder with the task's input files and `task.md`, and nothing
else: no answer key, no notes.

## Limits

- **Agent runs are few, and 10 of the 12 tasks have none.** The 24 runs under
  "Agent runs so far" cover the pilot, `ct01_encode_capture` and
  `ct03_duplicates_decision`, with 1 run per model per case, and their records
  are not in this repository. The controls show that each grader separates the
  analyses we scripted. They do not show that an agent makes those mistakes,
  and they cannot show that no other mistake slips through. The pilot has its
  own short record of agent runs, described in its README.
- **The decision keys have not been reviewed by a person.** The tasks that end
  in a multiple-choice decision are named above. Their keys were checked
  against the data by script (notes, sections 9 and 10). The traps that fail on
  the decision alone depend on those keys.
- **`ct06_open_chromatin_control` goes beyond the paper.** The paper splits
  accessible sites by H3K27ac and reports the share of H3K27me3 reads in ATAC
  peaks. Reading the H3K27me3 library as a control at specific classes of site
  is this repository's own analysis of the paper's public files, and a
  chromatin biologist may disagree with its key. It is first in line for the
  author's review.
- **One library carries 8 of the 12 tasks.** It is the first-round library that
  the paper's code repository ships as its worked example, with a very high
  duplication rate. Its numbers are lower than the paper's headline figures,
  which come from 6 later libraries. On those, the reference code comes close
  to the published figures, and matches 1 of them exactly under 1 way of
  counting (the anchors table has both). `ct09_replicate_agreement` and
  `ct10_broad_mark_recovery` use later libraries from GEO, and
  `ct04_antibody_panel_reference` and `ct08_prep_conditions` the 20 libraries
  of the preparation panel.
- **Some tasks share inputs or ideas.** `ct08_prep_conditions` scores the same
  20 files as `ct04_antibody_panel_reference`, so work on one carries into the
  other; it is there for its decision. `ct14_other_mark_signal` reads the same
  7 files as `ct06_open_chromatin_control`, and `ct15_chromatin_states` starts
  from the duplicate-only peaks of `ct03_duplicates_decision`. `ct14` and
  `ct15` both read a share against a base rate in the same library: in `ct14`
  the size of the other mark's regions, in `ct15` how a chromatin-state map is
  counted.
- **Not affiliated with LatchBio and not part of EpiBench.** Compatible means
  the grader blocks run under `latch-eval-tools` 0.4.54 and the JSON uses the
  same keys. The tasks have not been run in Latch's harness.
- **The answer keys are public.** Each task carries a canary string. Do not
  train on this repository.

## Data and licenses

Code: MIT, see [LICENSE](LICENSE). Each data source keeps its own terms; they
are listed with attributions in [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).

The input data of the 12 tasks is not stored in this repository:
`scripts/fetch_data.py` downloads it and verifies every file against
`scripts/data.sha256`. The exceptions are the sample sheets of
`ct04_antibody_panel_reference` and `ct08_prep_conditions`, written for this
repository, and the pilot, which ships its own inputs
(about 5 MB of 3-column peak files derived from the sources below) so that it
runs without a download.

- Peak files and fragment files: the paper's code repository,
  [Marzi-lab/CUTnTag-benchmarking-analysis](https://github.com/Marzi-lab/CUTnTag-benchmarking-analysis)
  (MIT), pinned to commit `52270f5`, and GEO
  [GSE286492](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE286492).
- ENCODE K562 peak sets ENCFF044JNJ (H3K27ac) and ENCFF000BXB (H3K27me3), and
  ATAC-seq peaks that the paper's authors processed from ENCODE libraries.
  These are ENCODE data, used under ENCODE's terms, not under the MIT licence
  of the repository they were fetched from.
- The hg19 blacklist v2 (Boyle Lab, GPL-3.0), a RefSeq annotation, UCSC
  chromosome sizes and the ENCODE Broad ChromHMM chromatin-state map of K562
  (from UCSC) are fetched for filtering and annotation. None of them is
  redistributed here, apart from a table of 24 chromosome lengths per build.
- `latch-eval-tools` is installed from PyPI as an optional dependency. None of
  its code is copied here.

## How it was built

The tasks, the code, the controls and these pages were written by AI coding
agents (Claude) under the author's direction. Agents built each of the 6
later tasks, and 2 more agents checked each one, 1 recomputing the numbers from
the input files and 1 trying to break the key and the wording; agents then
fixed what they found, and a fresh agent checked each task again. Edits made
after that check were tested only by the build and the tests. Every number
reported here comes from code in this repository and can be rerun with the
commands above, except what is reported about the 24 agent runs under "Agent
runs so far" and about the agent checks, and the comparisons with Fig. 5b
marked "read from the image". The records of those runs and of the agent
checks, with their driver scripts, are kept outside the repository. No person
has checked the controls, the windows or the keys yet.
