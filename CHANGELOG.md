# Changelog — Deimos

All notable changes to the Deimos proteomics pipeline.
Repository: https://github.com/BenoitBe/deimos-proteomics-pipeline

---

### Added

- **A numeric box beside each volcano slider**, so a threshold can be typed exactly instead
  of dragged. This is not a convenience: the sliders *could not reach* the values people
  actually use. `|LFC|` is capped at 2 and steps by 0.05, so 0.585 — the log2 of the
  pipeline's own default ratio of 1.5 — was unreachable; the p threshold stops at 0.001, so
  no stricter FDR could be set at all.
  - `|LFC|` and **ratio** are two boxes for one threshold, bound through `ratio = 2^LFC`.
    Configurations are written in ratio (`volcano_ratio_min: 1.5`) and the axis is in log2;
    both are now typeable and stay in step.
  - The **boxes are the source of truth**, not the sliders. When a typed value leaves the
    slider's range the slider rests at its end and the box turns amber, so its position
    never lies about the filter in force.
  - Guards: a p threshold of 0 would exclude everything, so it falls back to 1e-300; the
    robustness cap is read from the element, because robustness is a **count out of
    `n_iter_robustness`**, not a percentage — a hard-coded 100 let one type an unreachable
    threshold that emptied the volcano with no explanation.

### Fixed

- **The render-time overrides in `build_dashboardv7.py` fought the template.** `setRange`
  wrote `textContent` to what are now `<input>` elements, where it has no visible effect and
  the field silently kept its old value; and the block reattached its own `fcSlider.oninput`,
  which cancelled the template's handler, so moving the slider no longer updated the box.
  `setRange` now writes `.value` on an input, and the handler is no longer replaced. Same
  family as the caption override fixed on 25/11; tests pin both.
- **`initParamsFromAbout` looked up `pVal`, an id that does not exist** (the element is
  `pThreshVal`), so the displayed p threshold stayed at 0.05 whatever the run had used.

## [Unreleased] — Major update

This release bundles new statistical capabilities, several correctness fixes,
and dashboard improvements accumulated since the previous public version.

### Added

- **`volcano_label`: gene symbols on the volcanos.** `name` (default, unchanged) labels the
  significant proteins with their identifier; `gene` with the first symbol of `Genes`
  (identifier when empty). The key was already written in project configurations but read
  nowhere, so the volcanos always showed accessions.
- **Unknown configuration keys are reported.** `load_config` merged the file over the
  defaults and ignored any other key without a word, so a typo (`anova_pthresh`) silently
  fell back to the default. Keys Deimos does not read are now listed at load time, with the
  closest known key (`-> vouliez-vous dire 'anova_p_thresh' ?`). The known keys are derived
  from the code (`_DEFAULTS` plus every `params.get("…")` of the modules), so a key added to
  the pipeline needs no list update. Warning only: the run goes on.

- **Plasma / serum sample quality** (new module `plasma_qc.py`; `plasma_qc: true` or
  `--plasma-qc`; default `__auto__`: after loading, if the samples look like plasma or serum —
  albumin first, ≥ 8 classic plasma proteins in the top 20 — the question is asked in an
  interactive run, a one-line hint is printed otherwise, so a run on anything else is
  unchanged). Gene symbols are matched case-insensitively, with the hemoglobin symbols of mouse,
  rat and dog; a warning is printed when few panel proteins match (FASTA without gene names).
  On simulated clean plasma, the rule of the article flags 5 % of samples on at least one index
  (mean + 2 SD is one-sided 2.3 % per index), the median/MAD rule 1.9 %: a flag asks for a look,
  not for an exclusion. The three marker panels of Geyer et al. 2019 (EMBO Mol Med 11:e10427, Table EV2):
  erythrocyte lysis, platelet contamination, coagulation. Per sample, one index per panel as
  in the article (panel / all quantified proteins; all proteins / fibrinogen chains for
  coagulation), computed on the unfiltered matrix before any statistics. Samples are flagged,
  never removed: mean + 2 SD on the log2 index (rule of the article; it cannot flag anything
  with 5 samples or fewer, a limit now stated in the console) or modified z > 3.5 (median/MAD).
  Each index is tested against the condition (Kruskal-Wallis, ε²; Welch per contrast). Every
  DEP is checked for panel membership and for its within-condition correlation with each index
  (condition means removed from both sides, BH over all proteins; for a panel member the index
  is recomputed without it). Two deliberate deviations from the article: ACTB and GAPDH, shared
  by the erythrocyte and platelet panels, are left out of both index sums (hemolysis otherwise
  raises the platelet index), and the coagulation index uses the three fibrinogen chains only.
  Sheets Plasma_QC and Plasma_QC_DEP, a Methods section, `plasma_qc` rows in `_manifest`; the
  sample part also runs in QC-only mode. Standalone on a finished run:
  `python plasma_qc.py proteomics_output`. Custom panels: `plasma_qc_panels` (TSV gene, panel).
  The panel lists were transcribed from a public copy of Table EV2 (the supplement cannot be
  downloaded automatically): check them against the original before publication.
- **`LIRE_LES_RESULTATS.md`**: a reading guide for the three outputs of a run — the
  workbook, the Deimos dashboard and the Pathfinder report. Sheet by sheet, page by
  page, what each number means, what to check before interpreting anything, the five
  most common misreadings, and why a section may be missing. Written from the actual
  output of a real run, not from memory.
- **Day theme by default** in both HTML outputs. The viewer's own choice still wins:
  it is read from `localStorage` before the default applies. The Deimos dashboard no
  longer follows the operating system's `prefers-color-scheme` — say so if you want
  that back.
- **`volcano_subdir`: the volcano plots go to their own folder.** Individual volcanos
  (`volc_<contrast>.png`) and the facet grid are written to `out_dir/Volcanos/` instead
  of being mixed in with everything else. Same guard as `dashboard_filename`: only a
  folder NAME is kept, so a config value cannot write outside `out_dir`. Set the key to
  `""` or `false` for the previous behaviour, at the root of `out_dir`. The end-of-run
  cleanup now also sweeps that subfolder, where `_resize_png` drops the resized copies
  it makes for the workbook — without this, `Volcanos/` would silently fill up with
  `*_xl560x440.png` files that nothing deletes.
- **The facet volcano is kept.** `all_volcano_plots_grid.png` used to be deleted by the
  end-of-run cleanup, because it lives at the root and does not start with `volc_`.
  Inside `Volcanos/` it survives, alongside the individual plots.
- **KEGG in the local ORA (`perseverance_annotation_path`).** The `KEGG` column of the
  annotation table was carried but never tested: `run_local_ora` read `GO` only. It is now a
  second family, with its own universe (background proteins annotated in KEGG) and its own
  Benjamini-Hochberg correction — g:Profiler corrects source by source, and ~130 pathways
  should not pay for thousands of GO terms. Consequence: the GO rows are byte-identical with or
  without a KEGG column (checked on 40 queries of a real annotation, order of ties included).
  Pathways are named through `perseverance_go_terms_path` (namespace `KEGG`) and come out as
  source `KEGG` in the sheets, dotplots/lollipops and dashboard. Group leaders without KEGG
  take the pathways of another member of their group, as for GO. Only pathway IDs are
  tested (`map00900`, `ko00900`, `ath00900`): KO numbers (`K00001`), which
  `annotation_import.py` keeps in the same column, are gene families, not pathways, and are
  ignored — an annotation carrying KO numbers only gets no KEGG family at all.

### Fixed

- **ANOVA heatmap: rows did not match their protein names (all previous runs).**
  `run_anova_heatmaps` picked the significant rows with `meta["name"].isin(sig_names)`.
  The rows came back in file order while `sig_names` is sorted by p-value, so every label
  pointed to another protein: heatmap row names (shown up to 80 proteins), `Cluster_ID`
  in ANOVA_Results / ANOVA_Clusters, the Zscore_Heatmap sheet, the cluster GO
  (Cluster_Enrich_*) and `ANOVA_cluster` in PCA_Loadings. On a real run (MPK3 FAPS,
  7 585 significant proteins) 2/7 585 Zscore_Heatmap rows carried the z-score of the
  protein they named, and cluster membership was at chance level (38 % overlap, 39 %
  expected); the cluster GO found nothing. Not affected: ANOVA p-values, the
  `significant` column, the heatmap image itself (values, dendrograms), cluster profiles,
  volcanos, contrasts, GO per contrast, GSEA. Rows are now selected by position and
  `Cluster_ID` is assigned by position. Re-run any project whose clusters were used.
- **ANOVA heatmap crash with nested DIA-NN protein groups.** `name` is the first accession
  of `Protein.Group`; when DIA-NN reports nested groups with the same leading accession
  (`P35579;P35580` and `P35579;P35580;P35749`), `isin` returned every group of a significant
  name: `ValueError: Shape of passed values is (265, 12), indices imply (241, 12)` in
  `_draw_heatmap_pch` (human UniProt proteome with TrEMBL, 469 shared accessions).
  Duplicated row labels are suffixed for PyComplexHeatmap, which requires a unique index.
- **Dashboard: differential table inflated with nested protein groups.**
  `dashboard_integration.py` joined the per-sample intensities of raw_data to
  Differential_Expression on `name` (head accession): an n x n join for a shared head. On a
  real run (Tolc, human UniProt with TrEMBL) the dashboard showed 9 301 proteins instead of
  7 439 and 495 DEP instead of 422, and siblings exchanged intensities (PCA, scatter, violin,
  CV). Joined on Protein.Group now (`validate="many_to_one"`).
- **Dashboard heatmap dropped every multi-accession protein group.** The Zscore_Heatmap
  sheet wrote `name` under its `Protein.Group` header; the dashboard joins it to the
  Protein.Group of the ANOVA, so any group with more than one accession vanished from the
  heatmap tab (MPK3 FAPS: 6 599 rows for 7 585 significant proteins). The sheet now carries
  the real Protein.Group (`zscore_row_ids`) and the heatmap rows are labelled with Genes.
- **UpSet: same column mix-up.** `plot_upset` built its sets on `name` and wrote it as
  `Protein.Group`: nested groups were merged (Tolc: 409 rows for 422 DEP) and the dashboard
  found no gene / description for multi-accession groups (MPK3: 769 of 6 030 rows). Sets are
  built on Protein.Group.
- **DEqMS peptide count of nested groups.** `build_peptide_count_table` grouped the
  pr_matrix by head accession, so `P1` and `P1;P9` both received the count of the union of
  their precursors (over-estimated, prior variance too low). Counted per Protein.Group
  (`protein_groups=`) and aligned on Protein.Group in the model; the old call is unchanged.
- **PCA_Loadings: cluster and colour copied onto a nested sibling.** `ANOVA_cluster` and the
  "significant" colour were looked up by `name`; they now come from the ANOVA row of each
  protein (`cluster_ids`, by Protein.Group).
- **WGCNA with nested protein groups.** `datExpr` was indexed by `name`; with a duplicated
  name `datExpr[p]` returned two columns and the hub scores failed (`pearsonr`: "x and y
  must be broadcastable"). Proteins are now keyed by `unique_protein_ids` (first accession
  when unique, the full `Protein.Group` otherwise), also used to join Genes/description to
  the hub scores; the dashboard module-trait view joins on the same key.

- **STRING backend with a UniParc (or any gene-name-free) FASTA**: an empty `Genes` column was
  read as the text `nan`, which looks like a bacterial gene symbol; the STRING organism probe
  then found 0/1 gene and switched the GO off instead of using the orthology mode towards
  `go_species_taxid` / `string_reference_taxid`. Missing-value tokens are no longer probed.

- **Methods described the local ORA as g:Profiler.** With `perseverance_annotation_path`, the
  enrichment section said "g:Profiler (gost)" and its background/correction rows. It now
  describes the local test: annotation file and counts, sources, per-family background and
  BH, and — when Perseverance runs — that the ANOVA clusters and the GSEA use the reference
  species through orthologues, not the local annotation.

### Changed

- **The dashboard is now named `Proteomic_dashboard.html`.** `dashboard_filename` made
  the name configurable; the default itself stayed `proteogen_dashboard.html`, so a run
  that did not set the key still produced the old name — which is exactly what happened.
  The default is now the new name. Put `dashboard_filename: "proteogen_dashboard.html"`
  back in the config to keep the old one. The end-of-run cleanup spares both names, so a
  dashboard written by an earlier run is not removed, and `rebuild_dashboard.py` follows
  the same key through `last_config.yaml`.
  A test now asserts that `config.py` and `deimos.py` agree on the default: the gap
  between the two is what let the wrong name through.
- **`annotation_import.py`: identifiers matched across annotation levels.** A
  collaborator's annotation is often keyed on the **gene** (`scaffold1.g1`) while the
  reference FASTA is keyed on the **transcript** (`g1.t1`, `g1.t2`), sometimes with a
  prefix only one of the two carries — the exact match then returned nothing at all.
  `match_to_fasta()` now tries three routes: exact (unchanged), gene-level (the
  annotation of a gene reaches **every isoform**), then suffix (`scaffold1_g1` → `g1`),
  the last one kept **only when it is one-to-one** over the whole file: if two scaffolds
  both carry a `g1`, that gene is dropped rather than wrongly annotated. One line per
  route in the report.
- **`annotation_import.py`: the e-value column is recognised by its shape.** Trinotate
  names it `p-value`, which the guard refused, so the table went through **unfiltered**
  — on a real *Ostrea* annotation that meant transferring 13 288 of 35 963 rows (37 %)
  built on weak hits. A column capped at 10, reaching 1e-125, with more than 20 % of its
  values below 1e-3, can be neither a percent identity (0–100) nor a bitscore, so it is
  now used automatically. A genuine p-value or an identity column is still reported
  without being guessed.
- **Gene names read from the search FASTA when DIA-NN leaves them empty**
  (`annotation_fasta: "__auto__"`). DIA-NN fills `Genes` and
  `First.Protein.Description` only when the FASTA headers follow the UniProt
  convention; with an Araport/TAIR proteome or an in-house FASTA the columns come
  back empty and every figure, the GSEA ranking and the GO query then carry bare
  identifiers (`AT1G01050.1`) instead of gene names. Deimos now reads the headers
  of the search FASTA itself and fills **only the empty cells** — what DIA-NN
  found is never overwritten, and no file is ever written back.
  - Headers understood: Araport/TAIR (`>AT1G01010.1 | Symbols: NAC001, ... | NAC
    domain containing protein 1 | ...`), UniProt (`>sp|P12345|NAME GN=XXX`) and
    plain `>ID description`. Identifiers are indexed with and without their
    isoform suffix, because DIA-NN may report either.
  - `"__auto__"` (default) only acts when more than half of the proteins have no
    gene name, and picks the largest real FASTA sitting next to the pg_matrix
    (a file whose first line is not `>` is ignored). A path forces one FASTA;
    `false` disables the step.
  - Reported in one line: how many gene names and descriptions were added, and
    how many DIA-NN had already named. When no identifier of the FASTA matches
    the pg_matrix (a FASTA of another species left in the folder), nothing is
    touched and a warning says so.
  - Validated on a real Arabidopsis run (Araport11, 9798 protein groups):
    9753 gene names and 9594 descriptions recovered, 0 previously named.
  - `tests/test_annotation_fasta.py` (6 tests).

- **Stratified ANOVA: one ANOVA + heatmaps per subgroup** (`anova_strata`), in addition
  to the global one, which is unchanged. The global ANOVA compares every condition at
  once and pools the residual variance over all samples; when the question is local
  ("do the genotypes differ AT EACH TIME POINT?"), that is the wrong test.
  - Asked at launch (question `[2b/2]`): Deimos reads the design file before the run
    and proposes the splits it finds in the condition names — no project-specific
    code. Each separator-delimited position (from the left, then from the right)
    becomes a candidate when it has 2 to 12 values, each seen at least twice, covering
    every condition; unbalanced candidates are dropped as soon as a balanced one
    exists, since they almost always come from a name cut in the wrong place
    (`OMP-like-Col6D` → `OMP` / `Col`). A free regex is always offered, and checked
    against the real condition names before being accepted.
  - In a config file: `anova_strata: "^(T\\d+)[-_]"` (first capture group names the
    stratum) or `anova_strata: {T0: [cond, cond], T3: [...]}`, or `false` (default).
    Both the raw CSV spelling (`T0-Dark-Col-0`) and the normalised one
    (`T0_Dark_Col_0`) are accepted, and a regex matching nothing says so instead of
    doing nothing.
  - Outputs: one `ANOVA_<stratum>` sheet with its three figures, and the PNGs under
    `out_dir/anova_strata/<stratum>/`. BH is per stratum — each ANOVA is its own
    family of tests. A stratum with fewer than 2 residual degrees of freedom, or one
    that fails, is skipped with a warning instead of stopping the run.
  - The cost is power: on a 3 genotypes x 4 times x 4 replicates design, 35 residual
    degrees of freedom globally against 9 per time point.
  - `tests/test_anova_strata.py` (11 tests).

### Changed

- **The volcano search now finds every protein, and selections accumulate.** Two
  separate limits, both reported from a real run:
  - *Non-significant proteins were unsearchable.* `build_proteome_data` subsamples the
    non-significant points to `NS_VOLCANO_MAX` (1200) per contrast, without which the
    cloud freezes the browser. A non-significant protein outside that draw was not in the
    file at all, so typing its gene name found nothing — on a 6000-protein test set that
    was **68 % of the proteome**. `build_volcano_index` now ships name, gene and
    coordinates for *every* protein, per contrast, used only by the search. The structure
    is normalised — one shared protein table, one flat coordinate array per contrast —
    because name and gene do not depend on the contrast: about 11 % added to the page,
    against the ~5× it would have cost to stop subsampling, each point otherwise carrying
    its description and nine other fields.
  - *Each search erased the previous one.* Typing previews matches in yellow as before;
    **Enter pins them** and clears the box for the next search, and pinned proteins stay
    highlighted until the new **Reset** button. Pinned proteins are labelled with their
    gene name (up to 25, beyond which the plot would be unreadable). A term matching
    nothing flashes the box red instead of silently clearing the selection.
  - Points recovered from the index carry no p.adj, Pi or robustness — the index holds
    only what is needed to place them — so the tooltip shows "—" for those rather than
    `NaN`, and says where the point came from.
  - The caption under the plot was rewritten at render time by a JavaScript override that
    matched on its old wording, so the template's own text was dead. Both now carry the
    same sentence, and a test fails if they drift.

### Fixed

- **Three keys the code read were declared nowhere, and `last_config.yaml` dropped them.**
  `_save_last_config` keeps only `k in _DEFAULTS`, so `species_split`,
  `perseverance_fasta_dir` and `go_string_mode` were erased from the run record even when
  the user had set them explicitly. Two consequences, both silent: the file meant to be
  *the* record of what ran lied by omission, and re-running from it asked again the very
  question the key existed to suppress — `EOFError` under `--config`, with the run dying
  after the workbook and before the sweep. All three are now declared, and
  `test_les_reglages_utilisateur_survivent_au_last_config` pins their round trip.
  - The thirteen keys the code computes during a run and stashes in `params` moved into
    `_COMPUTED`, which previously held one. They stay out of `last_config.yaml` on
    purpose, and a test checks `_COMPUTED` and `_DEFAULTS` remain disjoint so the set
    cannot become a dumping ground.
  - `ask_go_params()` built a local dict also named `params`, whose `backend` key made it
    indistinguishable from the configuration. Renamed to `go_params`: the audit now reads
    the code without guessing, rather than carrying an exception list.

- **The key audit only looked one way.** It caught a key declared and never used
  (`batch_column`) but not a key used and never declared, which is how `species_split`
  survived. `test_toute_cle_lue_est_declaree` closes the other direction: every key read
  from `params` must be in `_DEFAULTS` or `_COMPUTED`. Checked by removing `species_split`
  from `_DEFAULTS` again — the test fails, naming `deimos.py:5824`.

### Added

- **`project_dir`: one folder per project** (also `--project-dir`). It is the root for
  every relative input and output path — matrices, design, project FASTA, `out_dir` —
  so a project's files stay with the project instead of piling up next to `deimos.py`,
  and `proteomics_output/` stops being overwritten from one project to the next.
  - An **absolute** path is never touched: a reference shared between projects, a
    proteome FASTA or a `go.obo`, stays outside the project folder. `~` and environment
    variables are expanded.
  - Automatic FASTA and pr_matrix detection follows along with no change, since it scans
    the folder of `tsv_path`, which is now the project's.
  - Tool clones (`pathfinder_path`, `insight_path`) and the shared `gsea_cache_dir` are
    deliberately out of scope: binding them would mean one Pathfinder clone per project.
  - A `project_dir` that does not exist **stops the run** with a clear message rather
    than letting every input fail one by one as "file not found".
  - `last_config.yaml` records the *resolved*, absolute paths: it is the record of what
    ran. The YAML you author stays relative and travels with the folder.
  - Resolved on all three configuration paths (`--config`, `last_config` reload,
    interactive questions); a test pins that, since one missed path would make the key
    work in some modes and silently not in others.

### Fixed

- **The inert-key audit cleared a key it should have flagged, and flagged one it should
  have cleared.** It skipped `config.py` entirely, on the grounds that a key appearing
  there is merely being parsed — but a key can genuinely do its work in that module, as
  `project_dir` does by rewriting the other paths, and the audit called it inert. The
  module is now scanned like any other, and `params["k"] = args.k` no longer counts as
  a use: only `ast.Load` subscripts do, so a key wired solely to the command line — which
  is exactly what `batch_column` was — still reads as dead. Re-checked against `af6c92b`:
  the corrected audit still catches `batch_column` there.

### Changed

- **`pathfinder_report.html` now sits at the root of `out_dir`.** It is the only Pathfinder
  output a reader opens; the synthesis workbook, the summary, the log and the design stay
  working material and stay in `pathfinder/`. One folder less for the one file people
  actually read. Moved, not copied: the report embeds its figures in base64 and references
  no sibling file, verified on a real report. `pathfinder_report_at_root: false` restores
  the previous layout, and a failed move leaves the report where Pathfinder wrote it with
  a warning — this step must never fail a run that produced its report.
  The end-of-run sweep only looks at `.png`/`.tiff`, so the report at the root is safe
  there; a test pins that, because a sweep extended to HTML would lose it exactly as it
  lost `diagnostic_batch.png`.

### Added

- **An audit that fails the build on an inert configuration key**
  (`tests/test_config_keys_are_live.py`). `batch_column` was parsed, exposed as a flag and
  documented, and entered no model; counting occurrences would not have found it, because
  the key did appear in the code — in the command-line plumbing. The audit follows the
  value one step from where it is read: assigned to a variable, that variable must be read
  again; passed as a keyword argument, the callee must read that parameter; used in an
  expression, a test or a return, it counts as consumed. One step is enough for this
  defect, because what is dead is dead at the point of reading; a value that travels
  further before dying needs a full run, which is what the `smoke` job is for.
  - The same audit covers the command-line options: a flag announced in `--help` and never
    read again is the same defect. It must know both reading forms — Deimos reads most of
    its flags through `getattr(args, "qc_only", False)` rather than `args.qc_only`, and an
    attribute-only version declared three live flags dead.
  - **The detector validates itself.** Five tests feed it known-inert and known-live
    samples, including the exact shape `batch_column` had. A detector that quietly stops
    working is worse than none, since it issues a clean bill of health.
  - Result on this repo: 72 config keys and 44 command-line options, none inert. The same
    audit run against the commit before the fix reports `batch_column`, which is how the
    detector was shown to work on the real case rather than only on samples.

- **Continuous integration** (`.github/workflows/tests.yml`), modelled on Pathfinder's.
  Three jobs:
  - `test` — the suite on Python 3.11, 3.12 and 3.13. 3.11 is the platform's version and
    the project's floor; since 3.12 (PEP 701) an f-string may hold a newline inside its
    expression, so a file written on a recent machine stops compiling on 3.11 and the
    error only shows at run time. Testing 3.11 outright beats the cross-compilation test,
    which merely skips when no older interpreter is on PATH.
  - `test-optional` — the same suite with gseapy, inmoose and DIAMOND installed. Those are
    not in `requirements.txt`, so 8 tests skip locally and had never run anywhere; they
    now do, and all 21 of them pass.
  - `smoke` — a full offline run on `example_data/`, asserting the output files: the
    workbook, `Proteomic_dashboard.html` (not the old name), `last_config.yaml`, the
    `Volcanos/` folder with no leftover `_xl` copies, the batch covariate being absorbed
    on a crossed design with its diagnostic figure left behind, and the run being
    **refused** on a confounded design. `go_organism: null` turns gProfiler off, so a red
    CI always points at the code and never at a third-party API.

### Fixed

- **`diagnostic_batch.png` was written and then deleted.** Step 16 sweeps the loose PNGs
  because every figure is embedded in the workbook — but the batch diagnostic never was,
  so the sweep lost it outright, and the README and the delivery note both promised a file
  that no run left behind. Found by the first end-to-end run of the feature, one day after
  shipping it; no unit test could have caught it, which is the same lesson `batch_column`
  taught. The name now lives in a single constant, `BATCH_DIAGNOSTIC_NAME`, shared by the
  figure's writer and the sweep's keep-list — two separate literals is exactly the drift
  that let `proteogen_dashboard.html` through. The keep-rule itself moved into
  `figures_to_keep()` so it can be tested at all, and `keep_prefixes`, declared but never
  read, is now actually used.
  (`diagnostic_missingness.png` and `diagnostic_deqms.png` are a different case: their
  `_xl` resized copies prove they do reach the workbook, so sweeping them is intended.)

- **`batch_column` was read but never modelled.** The key was parsed by `config.py`,
  exposed as `--batch-column` and documented in the README, yet no code path ever used
  it: a run declaring a batch produced exactly the same model as a run without one, and
  nothing said so. The batch is now a real nuisance term in the design (`~0 + condition
  + batch`, one-hot with the first level as reference), composed with the standard design
  and with the paired design alike; contrasts are padded to zero on the nuisance columns,
  so they still bear on conditions only. This is a *model* term, not a matrix correction:
  no expression value is rewritten, so PCA, UMAP and correlation keep showing the data as
  acquired — unlike ComBat/`removeBatchEffect`, whose output is then reused for testing
  and inflates significance.
  - **A confounded batch is now refused, not absorbed.** When the batch is nested in the
    condition the extended design loses full rank: the batch effect and the biological
    effect are inseparable, and modelling them together erases the one you are looking
    for. The run stops with the condition × batch crosstab and the conditions that sit in
    a single batch. Partial confounding (one condition alone in its batch) is caught by
    the same rank test.
  - Degenerate cases warn and continue with the batch ignored rather than failing:
    column absent from the design (with the available columns listed), a single level,
    one level per sample, or missing values. The column name is matched case-insensitively.
  - `tests/test_batch_covariate.py` (24 tests), including the three refusals.
- **`diagnostic_batch_correction.png` did not exist either.** Both the README and
  `config_example.yaml` promised a batch diagnostic figure that no code produced, and
  described it as a "before/after" check — which cannot exist, since nothing is corrected.
  `diagnostic_batch.png` now ships: the same PCA as `plot_pca`, samples coloured by batch
  and shaped by condition, plus ε² (Kruskal-Wallis) per component for batch *and* for
  condition. It answers the question that decides whether the covariate is worth its
  degrees of freedom — and flags the case where batch outranks condition on a leading
  component. The figures are written; the numbers also go to the console, where a run log
  will actually keep them.
- **Python version floor is now tested.** Every module is compiled with the oldest
  interpreter available on the machine (`tests/test_python_version_floor.py`). Since
  3.12 (PEP 701) an f-string may contain a line break inside its expression and reuse
  the same quotes; code written on a recent machine then fails to even parse on 3.11,
  and the error only shows at run time. A sandbox running 3.13 cannot see it.
- **Dashboard QC: "Proteins with imputation" always read 0 %** with recent pandas. The
  `imputed` column holds `VRAI`/`FAUX`, and the card tested `dtype == object` to pick
  the text branch; since pandas 2.1 (`infer_string`) and by default in pandas 3.0 a text
  column has dtype `str`, so the numeric branch ran, turned `VRAI` into `NaN` then `0`,
  and the dashboard reported 0 % imputation while `num_NAs` said otherwise (24 % on a
  real run). The test now goes through `is_bool_dtype` / `is_numeric_dtype`, text being
  the default case.
- **Dashboard QC: "Mean NA per protein" used an absolute threshold** (`< 2` = OK)
  regardless of the number of samples. 2.83 NA/protein is 6 % of the values on 47
  samples (good) but 47 % on 6 (bad). The status now follows the share of missing
  values (OK < 10 %, WARN < 25 %, FAIL above); the absolute number is still displayed
  and the detail line gives the percentage and the sample count.
- **A Pathfinder step skipped in silence.** Pathfinder writes its warnings to its own
  log and carries on, so a whole tab could vanish from the report with nothing said in
  Deimos' output. Deimos now relays those lines (`[WARN] Pathfinder: ...`) after a
  successful run, and Pathfinder's own message names the missing `reading/` folder when
  the biological reading cannot be imported.

### Changed

- **Primary statistic: imputation-free DPC analysis by default** (`primary_statistic: dpc`).
  The limpa-method chain of `dpc_sensitivity.py` (precursor-level detection probability
  curve, protein quantification with standard errors, weighted limma) now feeds the main
  columns `<C>_diff`, `<C>_p.val`, `<C>_p.adj`, `Pi_Score_<C>` and `Robustness_Score_<C>`,
  so volcanos, scatter plots, UpSet, GO, GSEA, dashboard and Pathfinder follow it. Nothing
  is removed: the imputed analysis (limma or DEqMS) is kept in `<C>_diff_imputed`,
  `<C>_p.val_imputed`, `<C>_p.adj_imputed` (`_p.*_imputed_limma` with DEqMS),
  `Pi_Score_imputed_<C>`, `Robustness_Score_imputed_<C>`, and still feeds PCA, UMAP,
  correlation, ANOVA heatmaps and WGCNA. `primary_statistic: imputation` restores the
  previous behaviour exactly. Without a usable `pr_matrix` the run falls back to the imputed
  analysis (console warning + Methods line): the protein-level DPC was not calibrated on
  data with many missing values. Benchmark on real data: README, section *Validation*.
  - Proteins absent from the pr_matrix are analysed at protein level (same model, common
    BH correction) instead of being dropped.
  - Robustness score of the DPC statistic: percentage of leave-one-sample-out refits
    (samples of the two compared conditions) where the protein still passes the volcano
    thresholds (0-100). The statistic involves no random draw, so the re-imputation score
    has no direct equivalent.
  - Methods sheet, Sensitivity_Summary, console and `_manifest` (`primary_statistic`)
    state which statistic is primary; interactive mode asks for it.
- **MIXED imputation rule corrected**: a protein absent from all replicates of at least one
  condition now has *all* its missing values imputed by QRILC; kNN is used only for proteins
  with partial missingness. The former rule imputed the absent condition low (QRILC) and the
  partial missingness of the other condition near its observed values (kNN), which created
  clean, low-variance differences out of nothing: 50-120 false positives per null
  comparison on real data. Kept as `impute_method: mixed_legacy` to reproduce earlier
  analyses.
- pr_matrix runs are matched to the samples through the pg_matrix of the same search
  (identical run name, else same injection when a label was corrected in the pg_matrix
  only). A label carried by two runs of the pr_matrix is never picked at random: the
  sample stays unmatched and the run falls back, with a warning. cRAP precursors are
  removed as in the pg_matrix.

- **Differential detection calibrated on real data**: probability of non-detection
  = pi + (1 - pi) x (1 - DPC), with pi a protein-specific sporadic dropout rate
  (identification failures, proteins present in some individuals only). Its prior is
  estimated on each dataset from abundant protein x condition cells (nonparametric
  maximum likelihood on a grid, truncated binomial), then updated by the non-detections
  of the condition where the protein is present. Without this term, abundant proteins
  missing in a few runs of one group were judged impossible under the DPC: 11-37 false
  calls per null comparison on three real datasets (none in simulation, where the model
  was true). Now 0-0.06 per comparison at 3 vs 3 and 0.3 at 8 vs 8, with 84-97 % of the
  power kept on simulated "off" proteins. The prior is reported in Methods.

- **Enrichment universe = quantified proteins by default** (`enrichment_background:
  quantified`; `genome` restores the previous behaviour). In proteomics only detectable,
  mostly abundant, proteins can be called: against the whole genome, the categories of
  abundant proteins (ribosome, translation, glycolysis...) come out enriched for that
  reason alone.
  - gProfiler: custom background = all proteins tested in the differential analysis (or
    their orthologues in Perseverance mode), with `domain_scope='custom_annotated'`
    (background restricted to annotated genes). The `gprofiler-official` client forces
    `'custom'` (background genes without annotation counted in the domain, which makes
    the test optimistic); Deimos rewrites it for the duration of the call.
  - STRING follows the same key; `string_background` (now `null` by default) still forces
    the STRING universe when set, with a console note when it differs.
  - ANOVA-cluster enrichment: the universe is all tested proteins. Previously, with
    `string_background: quantified`, the STRING background was reduced to the proteins of
    the clusters themselves (ANOVA-significant only), which biased the test.
  - Methods: background row for gProfiler; interactive mode asks the universe for both
    backends (default quantified).

- **limma engine checked against R and corrected where it differed** (`limma_ebayes.py`).
  Against R limma 3.58.1 and InMoose 0.9.1 on 7 simulated designs and 4 real datasets:
  identical to 1e-12 (coefficients, moderated t, p, BH) once two edge cases were fixed:
  - exactly zero variances are offset to 1e-5 x median as in limma's `fitFDist`, instead
    of being excluded from the prior estimate (prior df 3.4 -> 1.25 on the test case, as R);
  - infinite prior df (homogeneous variances): prior variance = mean(s²) and total df =
    pooled df, as limma, instead of exp(mean log) and df + 1e6;
  - total df capped at the pooled df; residual df = n - rank(design); BH ignores NaN
    p-values as `p.adjust` does.
- **DEqMS reproduced exactly** (`spectraCounteBayes`, DEqMS 1.31.0): R's loess (via
  `scikit-misc`, same Fortran code; direct loess fallback), DEqMS's grid search for the prior
  df, prior variance with its digamma correction. The previous port used a smoothing spline,
  a different prior-df formula capped at 4 x residual df and no correction: on P1, 275 of
  19,900 calls differed from R. Now identical to R to 1e-12 on all datasets where R DEqMS runs.
- DEqMS peptide count: minimum across the **analysed** samples (runs matched through the
  pg_matrix) + 1 for every protein, as in the DEqMS LFQ vignette. Previously the minimum was
  taken over every run of the pr_matrix, including samples excluded from the design, and
  only zero counts were raised to 1. `Peptide_Count_min` keeps the raw minimum.
- Methods: "DEqMS settings" (count definition, prior df, loess engine) and "Implementation"
  rows.

- Pathfinder launch: stdin is now an empty, closed pipe instead of `DEVNULL`. On Windows
  `NUL` is a character device and `isatty()` returns True there, so Pathfinder believed it
  had a terminal (no hang: the read hits end of file at once, but a question could be
  printed). Found by the test suite on Windows.

### Added

- **Dashboard: six exploratory figures** (2026-11-09, from the audit of exploratory figures;
  nothing removed, `rebuild_dashboard.py` adds them to a finished run):
  - *QC / PCA* — **raincloud** of the tests matrix (`Log2_Impute`) per sample or per condition:
    density of observed values, shape of the imputed ones (values missing in `raw_data`),
    5–95 % box, rain of points drawn jointly (the imputed share among points is the real one),
    imputed % per row. Shows where the imputation placed the values (left-censored or not).
  - *QC / PCA* — **missing-value patterns (UpSet)** on `raw_data` before filtering: which
    samples are missing together, top 24 patterns, missing values per sample, class of each
    pattern (whole condition(s) absent = candidates for biological absence, one sample,
    several samples of one condition, spread across conditions); click a bar to list its
    proteins, xlsx export. Above 30 samples, patterns are drawn per condition (a condition is
    missing when all its samples are), classes still counted per sample.
  - *QC / PCA* — **biplot arrows** (checkbox) on the Deimos score plot: driving proteins,
    loadings rescaled to the scores.
  - *GSEA* — **ridge plot of the leading edges**: density of the log2FC of each pathway's
    leading-edge proteins, ticks = proteins (dark = DEP), reference ridge of all proteins;
    same pathways and filters as the NES chart, follows `⇄ Inverser`, click = leading edge.
  - New **FC vs FC** page: log2FC of one contrast against another (each axis invertible), status
    under the run rule in each contrast, quadrant counts, sign concordance (share of the DEP of
    one contrast moving the same way in the other), Pearson r, major-axis slope on the shared
    DEP (from 5), xlsx export.
  - *Volcano* — **iPath3 export** of the DEP of the contrast shown (`ID #colour W width`, red =
    up, blue = down, darker and wider = larger |log2FC|), identifier = reference ortholog
    (`Orthologues_Perseverance`) when mapped, else the first accession; follows `⇄ Inverser`.
- **One HTML report: make_insight absorbed by Pathfinder >= 1.3.0** (2026-11-09). When the
  Pathfinder found carries the biological reading, `make_insight` (YAML, `--insight` or the
  interactive answer) runs Pathfinder instead of InSight: no second `insight_report.html`,
  the reading is the *Biological reading* tab of `pathfinder_report.html`, `insight_options`
  are passed to it, the interactive InSight question is no longer asked once Pathfinder is
  chosen, and the Methods sheet describes the reading under Pathfinder. Without such a
  Pathfinder, InSight runs separately as before.
- **Pathfinder >= 1.3.0 options** (2026-11-07): the biological reading merged into Pathfinder
  takes `pathfinder_options` keys `k`, `volcanos`, `max_volcanos`, `categorical`, `order_regex`,
  `reference_fasta`, `groups_from` (auto / ora / gsea), `prog_boot`, `no_reading` and
  `factor_regex` (named groups reading the factors of a factorial design, checked at start); unset keys
  fall back to `insight_options`. They are passed only to a Pathfinder that knows them
  (`--no-reading` present), so an older clone keeps running. `make_insight` is unchanged; when
  Pathfinder already carries the reading, the log says so.
- **GSEA page in the dashboard** (2026-11-07). New `GSEA` tab after `GO`, fed by the `GSEA_*`
  sheets of the workbook: per-contrast NES bar chart (top pathways up and down), filterable
  table (source, FDR, direction, text/gene search), leading edge of a clicked pathway listed
  as **proteins** with their log2FC, p.adj and DEP status under the run's rule, and a
  cross-contrast NES matrix of the most significant pathways. The `⇄ Inverser` button flips
  the NES sign everywhere, exports included; xlsx exports of the shown pathways, of all
  contrasts and of a leading edge. A contrast without pathway shows only a message; a run
  without GSEA shows how to enable it. FDR / p of 0 (no more extreme permutation) read
  `< 1/n permutations`. `rebuild_dashboard.py` adds the page to finished runs.
  - `GSEA_*` sheets gain a `Lead_proteins` column (leading-edge genes mapped back to the
    accessions that carry them, through the same key as the ranking: g:Convert / orthologues
    or the Genes column). Sheet names are unique after the 31-character truncation (`~2`).
  - `_manifest` schema 1.3: section `gsea_sheet` (sheet → contrast), read by the dashboard
    first; workbooks without it are matched by the sheet name.

- **GSEA on *A. thaliana* and any g:Profiler species** (`gsea_organism: athaliana`, or
  `gprofiler:<code>` such as `gprofiler:hvulgare`): gene sets from the species' g:Profiler GMT
  (same source as the ORA), downloaded once and cached 30 days (`~/.deimos_cache/gsea`,
  `gsea_cache_dir`), GO split into BP / MF / CC with `gsea_go_obo`. Proteins are linked to genes
  by g:Convert (UniProt → AGI), or through the Perseverance orthologues when Perseverance targets
  the same species (*B. napus* → *A. thaliana*); local `.gmt` files keyed by AGI, gene name or
  UniProt accession are translated the same way. Without network or recognised IDs, falls back
  on the Genes column with a warning. Interactive mode offers it as choice 3 (4 = another
  g:Profiler species). Every `GSEA_*` sheet now states the gene-set source and date, the
  ranking metric and the ID mapping in cell A1. Human / mouse runs are unchanged. Tests:
  `tests/test_gsea_athaliana.py` (incl. a real `gseapy.prerank` on translated sets).

- **`rebuild_dashboard.py`**: regenerates `proteogen_dashboard.html` from a finished run
  (workbook + `last_config.yaml`, samples from `PCA_Scores`) without re-running the pipeline —
  e.g. after a dashboard update. `--config` for runs whose `last_config.yaml` is missing.

- **RBH progress** (Perseverance and STRING orthology): DIAMOND runs quietly, so Deimos now prints
  each of the four steps (two databases, two blastp searches) with sequence counts, threads and
  duration — a long reverse search no longer looks like a freeze. DIAMOND uses all cores minus one
  by default (was 4); `perseverance_threads` sets it.

- **Collaborator annotations** (`annotation_import.py`): converts an annotation delivered as a
  table (Excel Trinotate / Blast2GO, CSV, TSV, topGO background `ID <tab> GO,GO`) into the
  Perseverance / Deimos format (`protein_id, GO, KEGG, Pfam`) and a term table
  (`GO, name, namespace`). GO found in any cell format, hits filtered on e-value (default
  1e-5), species KEGG pathways mapped to generic maps, IDs normalised (Trinity / AUGUSTUS forms,
  typos) and rewritten as in a reference FASTA; optional OBO: obsolete terms removed, alt_id
  replaced, propagation (is_a + same-namespace part_of + logical definitions), names. Warns when
  propagated and direct annotations are mixed without an OBO.
- **Named local GO** (`perseverance_go_terms_path`): the local ORA (`perseverance_annotation_path`)
  names the terms and splits them into GO:BP / GO:CC / GO:MF instead of GO IDs under a single
  `GO:PERSEVERANCE` source. Unchanged without the key.
- Local ORA: a protein group whose leader has no annotation takes the GO of its other annotated
  members (RefSeq isoforms, raw Perseverance output); nothing is removed.

- **Same proteins downstream** (manifest schema 1.2): the volcano rule is also written as
  structured keys (`volcano_p_column`, `volcano_p_thresh`, `volcano_ratio_min`) next to the
  `volcano_rule` text, so Pathfinder ≥ 1.2 and InSight select exactly the Deimos proteins
  (`p < thr & |log2FC| >= log2(ratio)`, as in `volcano_status`). New
  `pathfinder_options.min_ratio` (with `pthr`, an explicit override). The Methods row of the
  Pathfinder step now states the rule the installed Pathfinder applies (volcano rule for ≥ 1.2,
  `p.adj < pthr` without fold-change criterion for older versions).

- **InSight step** (optional, very last, after Pathfinder): `make_insight: true` / `--insight`
  runs the separate InSight module on the saved workbook and `matrices/` — response programmes,
  functional themes, condition map, themed volcanos, spotlight proteins (PNG + SVG) and a
  self-contained narrative report in `<out_dir>/insight/`. New `insight_bridge.py` (standard
  library only, same contract as `pathfinder_bridge.py`: separate process, empty stdin, timeout
  `insight_timeout`, full log, a failure never stops Deimos). Keys `make_insight`,
  `insight_path` (then `$INSIGHT_HOME`, then `../InSight`), `insight_options`
  (`k`, `max_volcanos`, `volcanos`, `categorical`, `order_regex`, `reference_fasta`, `title`,
  validated), `insight_timeout`; interactive question only when a clone is found (default no);
  Methods row "Biological reading"; skipped in QC-only mode. Nothing existing is changed.

- **Identifier mapping** (`id_mapping`, module `id_remap.py`): converts the
  Protein.Group identifiers of the pg and pr matrices (e.g. UniParc UPI -> UniProt
  accession or locus tag) from the search FASTA (`AC=`, `GN=` fields) or a table, without
  re-running DIA-NN; same mapping for both files, intensities unchanged, collisions keep
  their original ID, idempotent; converted matrices in `<out_dir>/id_mapping/`, Methods
  row. The call in `deimos.py`, lost once when the file was replaced, is now covered by a
  test.

- **Protein x sample matrices for other analyses** (`export_matrices: true`, default):
  folder `<out_dir>/matrices/` with TSV files sharing the same rows (unique `protein`
  ID, Protein.Group, Genes, Description) and the sample order of `samples.tsv`:
  `log2_filtered_NA.tsv` (log2, NA kept, `num_NA`; for MOFA+/MEFISTO, which model
  missing values), `log2_imputed.tsv` (as the Log2_Impute sheet; Mfuzz, WGCNA),
  `dpc_abundance.tsv` / `dpc_standard_error.tsv` / `dpc_observed.tsv` (precursor-level
  DPC quantification of the primary statistic: complete matrix with uncertainties) and
  `condition_means_dpc.tsv` (Mfuzz on condition means), plus `samples.tsv` and a README
  on normalisation (DIA-NN only), file choice and multi-omics integration. Methods row.

- **GSEA gene sets by organism, local GMT files.** New keys (the previous behaviour
  stays the default):
  - `gsea_organism: human | mouse`. `human` = Enrichr GO 2021 + KEGG_2021_Human +
    Reactome_2022 (unchanged); `mouse` = MSigDB mouse collections MH, M2
    CP:REACTOME, CP:WIKIPATHWAYS, M5 GO:BP/MF/CC (`gsea_msigdb_version`, default
    2025.1.Mm; MSigDB has no mouse KEGG).
  - `gsea_gene_sets`: list of local `.gmt` files (pinned version, no network),
    `msigdb:<collection>` or Enrichr library names. Gene sets are loaded once for all
    contrasts, symbols upper-cased like the ranking (mouse `Actb` = human `ACTB`); an
    unavailable source is reported and skipped.
  - `gsea_fdr`, `gsea_permutations` exposed in the configuration.
  - Log line: share of the ranked genes present in the gene sets.
  - Interactive mode: after "Also run GSEA?", question "Gene sets [1/2]" (human /
    mouse), saved in last_config.yaml as `gsea_organism`.
- **GSEA ranking on the raw p-value** (`gsea_rank_p: pvalue`, default). The ranking used
  the volcano p, i.e. the BH-adjusted p with `volcano_use_padj: true`, whose plateaus
  (many proteins with the same value) flatten the middle of the ranking, where GSEA
  picks up coordinated small shifts. `gsea_rank_p: volcano` restores the previous rule.
- `check_gsea.py`: no longer reports a missing GSEA call for the current deimos.py
  (`(go_params or {}).get("run_gsea")`).

- **PCA loading plot.** Score plot (samples) and loading plot (proteins) side by side, from
  the same PCA as `plot_pca` (same axes, same signs): a protein on the right of B is more
  abundant in the samples on the right of A. ANOVA-significant proteins are coloured by
  the condition where they are most abundant, with the score-plot colours (a single
  contrast: volcano rule, higher in A / higher in B); the coloured proteins farthest
  from the origin are labelled. Figure `plot_pca_loadings.png` (sheet PCA_UMAP) and
  sheet `PCA_Loadings` (PC1-PC3 loadings, group, ANOVA cluster, sorted by distance to
  the origin). Methods row added.
  - **Driving proteins**: the `pca_n_drivers` (default 20) most extreme loadings, split
    between PC1+, PC1-, PC2+ and PC2-, are circled and labelled, and listed under the
    figure with their description and the conditions lying on that side of the score
    plot (column `driver` in PCA_Loadings). Sample scores in sheet `PCA_Scores`.
  - **Driver labels placed outside the cloud** (no overlap): PC1+ / PC1- in a column
    right / left, PC2+ / PC2- in a row above / below (two staggered rows when space is
    short), each linked to its point, in the order of the points so leader lines do not
    cross; axis limits widened to fit. Replaces adjustText for these labels, which left
    them stacked when the extreme proteins sit against the edge of the axes (8-condition
    run: 4 PC1- labels on top of each other). Sample labels of the score plot are spread
    with adjustText (replicates often overlap), with a fixed offset as fallback.
  - **Empty gene names / descriptions** no longer crash the loading plot
    (`TypeError: object of type 'float' has no len()`): with pandas >= 3, `astype(str)`
    keeps missing values as NaN instead of writing "nan". Empty cells are now read as
    empty strings; a protein without gene name is labelled with its accession.
  - **Dashboard** (QC / PCA tab): the same score plot + loading plot, read from
    PCA_Scores / PCA_Loadings (same PCA, axes and signs as the Excel figure), with the
    driver table; hover for gene, description, group and loadings, click a protein (in
    the plot or the table) to find it in the volcano. Non-significant proteins are
    subsampled to 3,000 points (drivers always kept). Hidden for older workbooks.
- **Dashboard condition palette** had 6 colours and cycled: beyond 6 conditions two
  conditions shared a colour (8-condition run: embAviso0 = embMajor24). 12 colours now,
  the first 6 unchanged.

- `tests/test_limma_reference.py` and `tests/fixtures/limma_r/` (R reference outputs on
  simulated data, with the scripts that made them): limma and DEqMS against R, InMoose
  when installed, BH with missing values, DEqMS grid, rank-deficient design.
- `tests/test_enrichment_background.py` (8 tests, API simulated): `custom_annotated` and
  background sent to g:GOSt, universe for contrasts, orthologues and clusters, STRING
  override, config.
- **Validation section** in the README: null comparisons and in-silico spike-ins on three
  real datasets for MIXED (both rules), QRILC and the DPC statistic.
- `tests/test_primary_statistic.py` (14 tests): primary analysis with protein-level
  fallback, common BH, identity with `dpc_de`, leave-one-out score, column switch with
  nothing lost, corrected MIXED rule, run matching, fallback without pr_matrix, config;
  plus a sporadic-dropout test for the differential detection.

- **Sensitivity to missing values** (`dpc_sensitivity.py`), two analyses *added* to the
  main one — imputation + limma/DEqMS stays the reference for volcanos, robustness, GO,
  dashboard and Pathfinder; no existing sheet or column changes (checked: the 28 existing
  sheets are identical with the option on or off).
  - Detection probability curve (DPC), maximum likelihood under the complete-normal model
    (Li & Smyth 2023), fitted on the matrix *before* filtering (filtering on detection
    counts would bias it). Identical to limpa's `dpcCN` on test data.
  - Imputation-free differential analysis: maximum-posterior completion with standard
    errors, vooma weights predicted by intensity and standard error, residual-df
    correction for wholly unobserved groups, eBayes with per-protein df (method of
    limpa `dpcQuantByRow` + `dpcDE`; same calls as R limma on test data, max
    |Δlog10 p| = 0.002). Same design and contrasts as the main model.
  - Differential detection for on/off proteins: probability of the non-detections in one
    condition at the other's abundance (DPC, binomial, integrated over the uncertainty
    of that abundance), two-sided, BH over all proteins. Verdict per pair: confirmed /
    detection only / imputation only (absence compatible with the detection limit).
  - Precursor level (`dpc_level: auto`, default when `report.pr_matrix.tsv` is present):
    proteins quantified from their precursors by maximum posterior (additive precursor +
    sample model, method of limpa `dpcQuant`), with standard errors that reflect how many
    precursors were seen. Checked against limpa 1.5.2 on two real datasets: same DPC,
    abundances within 1e-2 (median 3e-5), identical standard errors, and the same 1,778
    significant protein × contrast pairs; 25x faster than limpa in R.
  - The variance trend uses exact Python ports of R `lowess` and limma `weightedLowess`
    (identical to R to 1e-14).
  - Sheets `Sensitivity_Summary` (DPC, plot, counts per contrast, robustness of
    concordant vs imputation-only calls), `Sensitivity_DPC`, `Differential_Detection`;
    Methods section; `_manifest` schema 1.1 (`sensitivity` rows); YAML keys
    `dpc_sensitivity` and `differential_detection` (default true). Non-blocking.
  - Simulation with known truth (logistic MNAR, 4 replicates): the imputation-free
    analysis recovered 73–80 % of true changes vs 52–60 % for QRILC + limma at 3–6 %
    false discoveries; differential detection made no false call on on/off proteins.

- **Pathfinder as an optional last step** (`make_pathfinder: true`, `--pathfinder`,
  or a `(y/N)` question in interactive mode when a clone is found). Pathfinder runs
  in a separate process on the workbook just saved (`pathfinder_bridge.py`): no
  question (`stdin` closed), no recomputation, UTF-8 output forced (Windows), a
  timeout (`pathfinder_timeout`), and any failure is reported as `[WARN]` with the
  log path — Deimos always completes. The GO workbook is always passed explicitly
  (`--go <workbook>` or `--go none`), so Pathfinder never picks up the GO results of
  another project lying around. The design is passed without the `replicate` index.
  Skipped in QC-only mode. One `pathfinder/` folder per organism in multi-organism
  runs. Publications axis off by default (`pathfinder_publications`); in Perseverance
  mode no species is passed (the GO is on the reference species). Methods records
  the Pathfinder version (`Downstream synthesis`).
- **`_manifest` sheet** (hidden, last): one fact per row (`section | key | value`),
  schema `deimos-results` 1.0 — Deimos commit, statistics sheet, primary statistic,
  p-value adjustment, volcano rule, sample matrix and imputation, contrasts, GO
  sheet → contrast mapping, GO backend, organism (STRING taxid or g:Profiler code),
  design factors. The shortened GO sheet names cannot be parsed back reliably
  (Pathfinder recognised 1/6 to 0/12 of them); the manifest is now the source of
  truth. `export_go_sheets()` returns the `{contrast: sheet}` mapping it wrote.
- **First tests in the repository** (`tests/`, pytest): manifest contract on five
  sheet-naming situations, round trip through Pathfinder's reader when a clone is
  present, launch step (success, failure, timeout, missing clone, arguments).

- **Paired design support (repeated measures).** When the experimental design
  contains a `subject` column (aliases: `pair`, `patient`, `individual`), Deimos
  automatically switches to a paired model `~0 + condition + subject`. Each
  subject gets its own fixed-effect intercept, absorbing inter-individual
  baseline variability (generalized paired t-test). Triggered only when a subject
  spans ≥2 conditions; otherwise the standard `~0 + condition` model is used.
  Subject IDs are normalized (trailing spaces and `.0` float suffixes removed),
  and a warning is emitted for empty `subject` values (e.g. CSV separator typos).
  `check_paired.py` lets you verify the design *before* running.

- **Rank-based GSEA (`gsea_enrichment.py`).** Complements the existing ORA. Ranks
  ALL proteins by `-log10(p) × sign(LFC)` and detects coordinated pathway shifts
  even below the DEP threshold, using `gseapy.prerank` (Broad algorithm). Gene
  sets from Enrichr (GO / KEGG / Reactome). Optional (asked at launch), fully
  non-blocking: the pipeline runs normally if `gseapy` is absent or offline.
  Output: `GSEA_<contrast>` sheets + NES bar plots.

- **GO enrichment per ANOVA heatmap cluster.** Each co-expression cluster from
  the ANOVA heatmap is functionally annotated (ORA), exported as
  `Cluster_Enrich_N` sheets (named to avoid the dashboard's GO filters).

- **RLE plot in QC.** Relative Log Expression plot added to the QC sheet, to
  document residual normalization quality after DIA-NN (diagnostic only, no
  re-normalization). Title reports the worst per-sample median deviation.

- **Utility scripts:** `check_paired.py` (pre-flight paired-design check),
  `check_gsea.py` (GSEA integration diagnostic), `regen_dashboard.py` (rebuild
  the HTML dashboard from an existing Excel workbook without rerunning analysis).

### Fixed

- **Dashboard, GO page: a contrast without significant term now shows nothing.** The source
  panels, z-score chart, bubble plot, GO network, figures and term table kept the previous
  contrast's view (the code returned early on empty data); they now state "No significant GO /
  pathway term for <contrast> (q < 0.05)" and empty the table counter. GO p-values in the
  dashboard keep 4 significant digits (very small ones were shown as 0).

- **Dashboard, volcano "Invert" button: the exports now follow the display.** "Significant DEP"
  and "All proteins" exported the Deimos orientation even when the volcano was inverted; they now
  carry the opposite log2FC, swapped Up/Down, the inverted contrast in the file name and a
  `Contrast` sheet stating the orientation (checked in Chromium: 19/19 and 3,200/3,200 rows,
  every LFC of opposite sign).

- **Dashboard audit (06/11/2026): the dashboard now shows and exports what the workbook holds.**
  Checked in Chromium on two full runs (400 and 3,200 proteins; raw p < 0.05 & ratio 1.5, and
  p.adj < 0.05 & ratio 2), every export downloaded and compared with the Excel
  (`claude/audit_dashboard_deimos_2026-11-06.md` in the project).
  - GO sheets matched to contrasts by the `_manifest` (`go_sheet`), the name only as a fallback:
    `GO_KOvWT` was shown and exported under `KO_vs_WT_stress` instead of `KO_vs_WT`.
  - One selection rule everywhere, the run's (`p.adj`/`p.value` < threshold & |log2FC| ≥
    log2(ratio), same bounds as `volcano_status`): DEP table, its export, "Export all DEP"
    (Summary and per-contrast sheets now agree: 19 proteins instead of 448), volcano counts.
    Sliders start on the exact rule (no 0.05 / 0.1 steps that turned 0.585 into 0.60 / 0.3);
    p.adj selected when the run uses it; the export always equals what the table shows.
  - Every protein is embedded once in a compact table (`FULL_DE`): "All proteins" exports all of
    them (3,200 / 3,200 instead of 1,648), counts, DEP table, relaxed filters and the global
    search cover all proteins; only the volcano cloud stays subsampled.
  - Scatter / MA plots: condition means from the analysis matrix (`Log2_Impute`, like the Excel
    scatter plots) instead of raw LFQ with missing values counted as 0 (bands at 3/4, 1/2, 1/4
    of the intensity); Pearson r on all proteins.
  - QC page PCA = the Deimos PCA (`PCA_Scores`), titled accordingly (was a raw-LFQ PCA with
    NaN → 0 under a hard-coded "ANOVA significant proteins (n=847)" title); axis ticks follow
    the range.
  - Gene column filled and gene search working (table, volcano, global search): the JS read
    `p.Genes`, the data carry `p.g`.
  - Heatmap exports: "ANOVA p.adj" (was a `q-value` column at 1.0 for every protein, so the
    filtered top N was not sorted by significance); original sample labels as headers.
  - Intersection exports: one column per contrast with its name (were legacy "M/P1…P2/P3"
    headers, 4th contrast missing, nothing beyond 6 contrasts).
  - p-values kept to 4 significant digits (p < 5e-7 was exported and shown as 0).
  - Robustness sliders and colours on 0…`n_iter_robustness` (the score is a count, not a %).
  - Unique, valid sheet names in every export (two contrasts with the same first 31 characters
    made the whole export fail).
  - CV plot on linear intensities; ranked abundance without missing values counted as 0;
    duplicated contrast tiles and dropdown entries removed; GO CSV export works before the GO
    page is opened; WGCNA export says the grey module is excluded.
  Tests: `tests/test_dashboard_audit.py`.
- **`last_config.yaml` is also written when Deimos runs with `--config`** (the header of
  `config.py` promised it; InSight and `rebuild_dashboard.py` read it).

- **Perseverance: DIAMOND no longer hangs silently.** DIAMOND 2.2.8 (the version shipped)
  never exits when the first 10 sequences of a FASTA are nucleotide (CDS, transcripts):
  it reports "only contain DNA letters", keeps the message in its buffer when its output is
  captured, and waits forever at 0 % CPU — the run stopped at "Construction de la base
  DIAMOND (reference.fasta)..." with no message. Now (`rbh.py`):
  - both FASTA are checked before DIAMOND (`check_protein_fasta`): nucleotide content,
    UTF-16 or UTF-8 BOM encoding, CR-only line endings, empty sequences, not a FASTA,
    characters other than letters, `*` and `-` in a sequence line (DIAMOND 2.2.8 also hangs
    on a space or a `.`), and an interrupted UniProt download — the stream ends with
    "Error encountered when streaming data. Please try again later." (real case: mouse
    reference cut at 40,000 sequences) — clear message, Deimos continues without orthologues;
  - each DIAMOND call is watched: killed after 3 min without CPU time (`IDLE_KILL_S`) or
    5 s after an `Error:` line, with the last DIAMOND step and a hint in the message;
  - DIAMOND output goes to one log per step (`perseverance/diamond_<step>.log`, with the
    command line) instead of being discarded; blastp progress feeds a heartbeat line every
    30 s; Ctrl+C also stops DIAMOND (no orphan `diamond.exe`).
  Measured with DIAMOND 2.2.8: 6,703 vs 40,000 proteins, makedb < 1 s each, blastp ~5 s
  each (2 threads). Tests: `tests/test_rbh_watchdog.py`.
- **`tests/test_pca_loadings.py` restored**: the 06/11 push replaced it with an older copy,
  dropping `test_driver_labels_do_not_overlap` and `test_missing_gene_and_description_do_not_crash`.

- **GO lollipop / dotplot layout**: with a single source the general title overlapped the
  facet title (top margin as a fraction of a 2.4-inch figure); fixed 0.8-inch header now.
  Dotplot: the colour bar and the Count legend have their own columns (the legend sat on
  the colour bar), point areas scaled between the smallest and largest term (a 27-protein
  term made a 750 pt² disc), legend with 2-3 values spread from min to max.
- **STRING backend: Perseverance no longer proposed.** With `go_backend: string`
  (direct mode), the Perseverance question was asked after the statistics; its
  orthologues (UniProt accessions of another species) would then have been read as
  STRING identifiers. Perseverance belongs to the gProfiler route and is now skipped
  (`run_perseverance: true` reported as ignored).
- **STRING backend: low direct coverage -> orthology to the same species.** The direct
  mode was kept as soon as 30 % of the accessions were indexed in STRING (naked
  mole-rat, UniProt UP000694906: 16/50), so most proteins never reached the
  enrichment. Below 60 % (`STRING_DIRECT_MIN_COVERAGE`), when DIAMOND is available,
  Deimos now maps the proteins by RBH to the STRING proteome of the same species
  (identities ~100 %); without DIAMOND the direct mode is kept with a warning.

- **Methods sheet.** The GO section reported the measured species (`bnapus`) when the
  enrichment ran on the reference species through Perseverance orthologues; the row now
  names the reference organism and the translation (RBH, number of orthologues). Selected
  contrasts are no longer described as "all condition pairs"; the ANOVA correction is
  described as across proteins; the WGCNA network is described as unsigned
  (|cor|^beta, as computed).
- **ANOVA p-values** computed with the survival function (`1 - cdf` underflowed to 0 for
  very strong effects).
- **Volcanos.** Legend placed automatically again (it hid labels in the upper right
  corner); dashboard volcanos no longer floor p at 1e-10 (points piled up at
  -log10 p = 10) and their Y-axis ticks follow the range.
- **Orthologue coverage** capped at 100 % (alignment length with gaps could exceed the
  shorter sequence).

- **Perseverance with a UniProt reference FASTA.** DIAMOND reports the first word of the
  FASTA header, i.e. `sp|Q9C5R8|NAME_ARATH`, and these strings were sent as such to
  gProfiler, which does not recognise them (no enrichment). Ortholog identifiers are now
  reduced to the accession (`rbh.clean_seqid`), in the GO queries and in the
  `Orthologues_Perseverance` sheet; other header formats are unchanged.

- **Volcano Y axis back to the raw p-value.** With `volcano_use_padj: true` the individual
  volcanos plotted -log10(p.adj): without any differential protein, BH pushes every p.adj
  to ~1 and the whole cloud collapsed on the x axis (looked like a bug at early time
  points). The Y axis is now -log10(p.value), as limma's `volcanoplot()`; colours still
  follow the p.adj threshold and the dashed line sits at the raw p-value equivalent to it
  in each contrast (BH is monotone in p; no line when no protein passes). New key
  `volcano_y_axis: pvalue` (default) | `padj` (previous behaviour). The 1e-10 display floor
  is gone (p underflowing to 0 shown as triangles).
  - Facet volcano: the dotted line was drawn at p = threshold on the raw-p axis while
    colours used p.adj; now at the same equivalent raw p-value.
  - Scatter plots (Excel): status used a hard-coded raw p < 0.05; now the volcano rule
    (chosen statistic, threshold and ratio), as the UpSet and the robustness score.
  - Dashboard: the DEP status of the embedded points and the per-contrast up/down
    summaries follow the pipeline thresholds (they used raw p < 0.05 and |log2FC| > 0.26
    whatever the settings); the volcano line in p.adj mode and the comparative volcano
    lines sit at the raw p-value equivalent of each contrast; WGCNA hub rings use the
    scales of the drawn volcano (they were offset, and ignored the robustness filter and
    the LFC inversion). The interactive p.value exploration keeps all candidate points.

- **Sample-to-column matching (critical).** Replaced substring matching with
  exact matching. Previously, numeric-prefix labels collided (`Sple-2` matched
  `Sple-28`/`Sple-29`), which could silently assign a sample to the wrong run.
  **Users should re-check past analyses that had prefix-related sample labels.**

- **Robustness score under DEqMS.** The robustness loop now recomputes DEqMS
  (not limma) when DEqMS is the primary statistic, so the score reflects the same
  statistic shown in the `_p.val` / `_p.adj` columns.

- **Faster imputation robustness with the mixed imputation.** The kNN part of the
  mixed imputation does not depend on the random draw: it is now computed once and
  reused by the 100 re-imputations, only the QRILC part being redrawn. Results are
  identical (test `tests/test_knn_cache.py`); on 9,300 proteins × 180 samples a kNN
  call takes about 70 s against 0.6 s for the rest of an iteration, so the step goes
  from 100 kNN calls to one.

- **Scatter plots (dashboard).** Empty/deformed scatter fixed: intensity columns
  were not matched to contrasts for digit-prefixed conditions (missing `X`
  prefix). Axes are now square/symmetric, colors match the Excel scatter
  (Up=orange, Down=cyan), non-significant points drawn underneath, ±ratio lines
  added.

- **GO cross-contrast heatmap & network (dashboard).** (1) Empty rendering fixed:
  the term canvas exceeded the browser height limit (~32767 px) with thousands of
  terms — now capped at 150 terms (variance-ranked, per-source quota) and 150
  network nodes. (2) `REAC` (Reactome) and `KEGG` added to the source selectors
  and to the per-source panels. (3) Contrast→sheet mapping made deterministic
  (was confusing contrasts sharing a long common prefix).

- **Excel workbook corruption.** GO sheet names sharing a long common prefix
  truncated to identical 31-char names, corrupting `/xl/workbook.xml`. Names are
  now shortened (common affix stripped) and guaranteed unique.

- **UpSet plot labels.** Hard-coded `X180/X180` labels replaced by a generic
  common-prefix stripper (e.g. `Ctrl/di6h`).

- **GSEA parameter not applied.** The `run_gsea` flag chosen at launch was
  dropped in config resolution and never reached the pipeline; now transmitted
  end-to-end and persisted in `last_config.yaml`.

- **Duplicate prompt at launch.** The p-value question could appear twice due to
  a residual empty line in the input buffer (common on PowerShell). Empty inputs
  are now absorbed silently.

- **WGCNA `grey` module.** The unassigned-protein `grey` module is now shown in
  the module-size plot (hatched, labeled "unassigned", placed last) instead of
  being silently dropped — its size is a clustering-quality indicator.

### Changed

- **Full FR → EN translation** of the user-facing pipeline (prompts, progress
  messages, figure titles, Excel sheet names and headers, dashboard UI).
- **Dashboard header** homogenized with the sister suite (Phobos): icon +
  "Deimos" + expanded acronym + "Proteogen · Université de Caen".

### Dependencies

- **New:** `gseapy` (rank-based GSEA). See `requirements.txt`.
