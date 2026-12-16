# Changelog

## Unreleased

- Fix the post-publish PyPI verifier: smoke-test the console scripts that the
  installed distribution declares (requiring `pyar`) instead of the removed
  `pyar-cli` command, and retry the clean `pip install` while PyPI's index
  catches up with a fresh upload.

## 1.6.0 - 2026-12-16

- Rewrite the README opening for new users: a plain description of what PyAR
  does, a note that PyPI still serves 1.5.x until 1.6 is published, a numbered
  quick start that installs xTB from conda-forge and downloads the water
  example, and a link to CONTRIBUTING.md.

- Mark tests that call the OpenBabel `obabel` executable with a registered
  `requires_obabel` marker and skip them, with a stated reason, when `obabel`
  is not on PATH. CI still installs OpenBabel and runs them.

- Update the author contact email in package metadata.

- Document MLatom/AIQM1, Gaussian and Turbomole as optional, user-configured
  integrations with native scientific calculations NOT_TESTED for this
  development milestone. Retain their adapters and software-contract tests;
  clarify that the current AIQM1 optimization driver also requires Gaussian.

- Separate saved CLI option encoding into Boolean, repeated-option and ordinary
  value responsibilities. Preserve replay tokens, parser order, validation
  errors and exclusion of saved execution permissions.

- Separate ORCA native-result acceptance from process execution and result
  publication. Preserve completion/convergence gates, atom order, finite-value
  checks, retained diagnostics and rejection without overwriting accepted data.

- Reject Gaussian optimization logs with nonfinite energies, nonfinite
  coordinates, or missing/incorrectly shaped geometries before assigning a
  result or writing XYZ. Invalid native output raises a typed backend error
  without overwriting an existing result; valid values and units are unchanged.

- Preserve atom-label mapping in the legacy graph-to-MOL2 helper when edges
  arrive in a different insertion order, and reject labels outside the requested
  atom count before writing. Fix valence JSON loading, close its
  input/output streams, and propagate unexpected graph errors. Graph helpers
  no longer import the unavailable historical SA scorer; property scoring
  still requires that original provider and no substitute algorithm is selected.

- Geometry analysis raises `ValueError` for a zero-length bond-angle ray,
  zero-length central torsion bond, or collinear torsion plane. Defined
  0°/180° bond angles and signed torsions are preserved; no near-degeneracy
  tolerance is introduced. Internal-coordinate and hydrogen-bond analysis
  propagate these errors instead of reporting undefined values as valid data.

- Turbomole optimization requires a status marker created or updated by the
  current `jobex` invocation. Unchanged old success or cycle-limit markers
  cannot authorize publication or an incomplete result. Retain the original
  markers and raw output; process failures use the shared typed error boundary.
  Status markers must retain the native regular-file contract; directories
  cannot establish a current optimization result.

### Breaking interface and format cleanup

- Require Python 3.11 or newer. Remove Python 3.10 support, its CI jobs and
  the `tomli` backport; TOML parsing now uses the standard library.

- Remove the bundled AIMNet2 `.jpt` model from the source checkout, matching
  wheel/sdist installations. Set `PYAR_AIMNET2_MODEL` to an externally supplied
  compatible TorchScript model before using the AIMNet2 backends. Source runs
  no longer discover a packaged model automatically. Move the calculator and
  optimizer adapters to `pyar.backends` and remove the unused `afir_aimnet.py`.
  The old import path `pyar.AIMNet2.calculators.aimnet2ase` is now
  `pyar.backends.aimnet2ase`; no compatibility shim is provided.
- Remove the unused `pyar.mlatom` re-export module (import `mlatom` directly)
  and the unimportable `pyar/backends/orca-afir.py`.
- Remove the `solvate` install extra; use `pyar-chem[microsolvate]`.
- Remove the `engra` alias; use `pyar engrad` (or `pyar gradient`).
- Conformer search stops when the input leaves any stereocentre or stereogenic
  double bond unspecified, naming the elements; give the configuration in the
  SMILES and search each stereoisomer separately. Each structure records its
  perceived stereochemistry; generated structures that contradict the input
  are discarded and refinements that change the configuration are excluded.
- The `orca-aiqm1` backend no longer points at a hard-coded wrapper path. Set
  `PYAR_ORCA_AIQM1_PROGEXT` (or the `orca_aiqm1_progext` backend setting) to
  the ORCA external-program wrapper.
- Install one executable, `pyar`, with canonical task modules and specialist
  tools under subcommands. Remove standalone launchers and parser/import shims.
- Reject older run/config generations; reproduce older work with its original
  PyAR environment. Retain current integrity, provenance and scientific gates.
- Replace public planning/audit pages with student tutorials, analysis and
  interpretation guides, canonical reference and separate developer procedures.
  Archive operational material outside the public source/manual.

### Added

- Add ``run_reaction(request, directory=..., recover_stale=False)`` for already
  resolved reaction requests; retain the existing ``react(...)`` API.

- Add `run_scan_bond_request(settings)` for existing scan invocation mappings;
  preserve `run_scan_bond` and its signed request, artifact and restart contracts.

- Add `run_aggregate(request)` and `run_grow(request, output=...)` for resolved
  aggregation and growth requests; retain the existing supported entry points.

- Add `run_conformer_search(request, root_directory=...)` for executing an
  existing `ConformerRequest` without converting options again.

### Internal

- Separate validation, evidence interpretation, reporting and execution ownership
  across remaining complexity hotspots. Preserve scientific formulas, decision
  precedence, immutable restart/cache evidence and command/output contracts.
  Check every first-party production function against the requested Radon CC <30
  limit using an independently counted AST inventory.

- Separate microsolvation request validation into molecule, sampling/surface,
  objective/wall, resampling, site and cumulative electronic-state checks. Keep
  normalization order, backend-copy ownership and restart serialization intact.

- Separate reaction-request control resolution, fragment/combined electronic
  state assignment, backend validation and restart-payload construction. Preserve
  defaults, error ordering and the existing scientific request schema.

- Separate scan-bond CLI mode/default resolution, backend options, continuation
  validation, read-only preflight, execution and result publication. Preserve
  validation order, request mapping, restart checks and exit/reporting behavior.

- Separate CLI invocation controls, profile/configuration resolution, observed
  execution and response publication. Give prepared-request updates and
  one-time config saving a per-invocation owner while preserving error ordering,
  output routing and provenance semantics.

- Separate scan-product grouping and path-setting plans from immutable registry
  publication and gated path execution. Keep existing stage order, membership
  revisions, representative selection and artifact verification.

- Give reaction orientations explicit outcomes and separate release, product
  publication, association-reference checks and route-report stages. Report
  assembly consumes named evidence without changing scientific acceptance gates.

- Separate microsolvation step execution, candidate outcomes and durable MS4
  proposal/evaluation/commit stages. Preserve checkpoint order, RNG state,
  objective selection and physical-evaluation budget ownership.

- Carry resolved scan and orientation contexts through native execution, evidence
  commitment, continuation and publication, retaining `ScanLayout` ownership.

- Separate aggregate/grow run opening, pathway/step execution and publication;
  reuse resolved CLI requests and preserve immutable checkpoint ownership.

- Separate growth seed preparation, bounded retries, restart pickup, selection
  and refinement using owned growth/selection policies and explicit directories.

- Separate conformer run setup, seeded generation, stereochemistry, selection,
  refinement and publication around an explicit run context. Retain the existing
  keyword API, scientific settings, output formats and fresh-run guards.

### Fixed

- Correct `property.calculate_angle(A, B, C)` to measure the angle at B, not
  at C, and clamp floating-point cosine roundoff before `arccos`. This changes
  incorrect internal-coordinate bond angles and donor-H-acceptor angles in the
  existing hydrogen-bond analysis; distance and angle cutoffs are unchanged.
  Extract the single bonded-neighbor index explicitly for current NumPy, and
  retain fractional contact distances in a floating-point result matrix.

- Fix internal-coordinate torsion generation passing atom indices to the
  Cartesian dihedral calculator. Bonded four-atom paths now return signed
  dihedrals in degrees instead of failing in NumPy; preserve atom-index order,
  reversed-path deduplication and input coordinates.

- Stop interrupted growth with `GrowthStopped`, handled by the owning workflow,
  instead of passing the `StopIteration` class to aggregation selection. Retain
  pending checkpoints for resume without committing partial additions.

- Keep reaction OpenBabel identity diagnostics in the owning reaction/orientation
  workspace when executing without process-wide directory changes.

- Remove process-wide working-directory changes. Workflow/optimization calls
  accept explicit run directories; native commands use subprocess `cwd`, and
  relative-file Python calculators execute in isolated child processes. Preserve
  artifact names, scientific fingerprints, native-process evidence and
  sequential random-number progression.
- Centralize scientific radius tables, bond factors and conversion profiles in
  `pyar.constants`, retaining each original value and historical precision.
- Backend optimization and energy/gradient failures now raise typed
  `BackendExecutionError` subclasses instead of returning failure strings or
  booleans. Direct adapter callers must catch these errors. Incomplete usable
  frames and release candidates remain provisional workflow observations;
  convergence and chemistry acceptance rules are unchanged.

- Prefer explicitly labeled XYZ energies over trailing gradient norms or other
  metadata when parsing structures and building energy tables.
- Stop conformer searches (including `--check`) when input stereochemistry
  cannot be verified; exclude generated/refined structures with unknown
  configuration instead of treating perception failure as agreement.
- Use an unrestricted Psi4 reference compatible with both DFT and correlated
  open-shell methods, instead of classifying every non-HF method as DFT.
- Validate the external MLatom installation directly after removal of the
  `pyar.mlatom` re-export.

- Pass each molecule's charge, multiplicity and SCF state centrally to every
  optimization backend without mutating caller settings. Exercise a charged
  sodium–water aggregate through native GFN2-xTB.
- Rewrite trial XYZ input on every backend attempt so a repeated job name
  cannot reuse coordinates from an earlier request.
- Log a warning when backend settings name a charge or multiplicity that
  differs from the molecule's; the molecule's state is used. `Molecule` now
  derives its default SCF type from the multiplicity (`uhf` above singlet)
  unless one is set explicitly.
- Choose aggregation addition orders with a seeded generator, in a stable
  order, retrying duplicate draws, so fresh runs are reproducible.
- Gaussian: the geomeTRIC gradient provider now feeds input on stdin, parses
  the log from stdout, requests `NoSymm` and requires normal termination. The
  native adapter now requests `Opt` and reads its own log; it remains disabled
  in workflows until qualified against real Gaussian output.
- Turbomole: refuse unsupported methods instead of silently using BP86, keep
  the basis and functional on the Cartesian define retry, request the correct
  number of unpaired electrons, detect abnormal define/ridft/rdgrad endings,
  write a consistent AFIR gradient norm and report the unbiased SCF energy.
  `xtb_turbo` also reports the unbiased energy.
- Psi4 honours `--method`/`--basis` and writes a valid open-shell reference.
  MOPAC requests the molecule's multiplicity with `UHF`.
- Remove a fixed 90 s sleep from the MLatom AIQM1 adapter.
- `Molecule.align` uses a proper rotation onto ascending principal moments, so
  it can no longer mirror chiral structures.
- XYZ titles yield an energy only for recognised labels (a bare number, a
  `name: energy` suffix, a trailing real number or an `energy`/`E` label); a
  title such as `water 3` no longer reads as an energy. Rewritten titles no
  longer accumulate energy suffixes.


### Added

- Add source-bound Radon complexity reporting and a changed-code decision-budget
  check to quality CI. Complexity growth requires an explicit reason and owner
  in pull-request descriptions; function-level coverage and CRAP remain
  unavailable from this gate.

- Check production modules with Ruff's fatal syntax and undefined-name rules.
- Add batch `pyar energy`, `pyar engrad` (`gradient` alias), and
  `pyar frequency` for unchanged XYZ geometries, with xTB defaults, explicit
  theory/solvent controls, isolated `job_<name>` folders, raw backend evidence,
  per-input results and failure continuation. Support xTB, ORCA, Gaussian
  SCF HF/DFT, ASE Turbomole, AIMNet2 and ANI routes independently of optimizers.
- Qualify minima using gradients and projected numerical Hessians, retain
  all imaginary modes, and return warnings/nonzero status for unconfirmed
  minima. Integrate read-only preflight, JSON, saved configs and run records.
  Existing optimization and reaction defaults remain unchanged.

### Changed

- Separate NEB request validation, backend settings, cache adoption, stage
  execution, failure receipts and evidence publication into private owners.
  Retain stage schemas, scientific gates, execution order and restart contracts.

- Separate bond-scan route validation, input preparation, signed request and
  restart recovery, orientation execution, and run finalization into private
  responsibility boundaries. Preserve existing scientific settings, public
  signatures, v1/v2 artifacts, and continuation behavior.
- Stream bond-scan completed-artifact hashes in fixed-size blocks to bound
  memory use during result publication and restart verification.
- Publish mutable bond-scan orientation reports and JSON/CSV summaries through
  atomic same-directory replacement, retaining their existing successful bytes
  and the immutable v2 records as restart authority.


## 1.5.2 - 2026-10-19

### Fixed

- Validate optimizer convergence evidence and finite energy/geometry before
  accepting ORCA, xTB, or geomeTRIC results; isolate stale backend markers,
  verify optimization-cache provenance, and preserve molecule state on backend
  failures. See the R3 safety remediation record for regression coverage and
  compatibility behavior.
- Continue independent reaction orientations, growth candidates, and standalone
  optimizer inputs after a per-job backend failure while retaining failure
  records and nonzero failure reporting where applicable.
- Use ORCA's RIJONX treatment for Hartree-Fock Coulomb fitting so HF inputs
  also specify how exchange integrals are handled.

- Report per-input optimization outcomes and preserve scientific status when
  invocation provenance cannot be written; keep stale-lock recovery permission
  out of reusable configurations and profiles.
- Publish configs and profiles atomically without clobbering an existing file
  unless the caller explicitly requests ``--force``.
- Show the validated cumulative stages for reaction and bond-scan dry runs,
  including the requested ``--through`` limit.

### Changed

- Synchronize current installation, Python support, command-line and version
  guidance with package metadata, and validate documented CLI examples in CI.
- Present ``pyar`` as the modern task interface while documenting legacy
  command behavior, v1/v2 continuation and release-note guidance.

## 1.5.1 - 2026-10-11

### Fixed

- Write fixed-point XYZ coordinates for chemical identity perception, avoiding
  exponent-notation parse failures with newer RDKit versions.
- Use the TOML compatibility fallback and restore mocked package attributes
  correctly in tests on Python 3.10.
- Remove the local MLatom placeholder that shadowed the external dependency
  and silently returned empty calculation results. Missing MLatom now reports
  installation guidance.
- Remove the obsolete vendored MLatom implementation, binaries, and model
  assets while retaining the package-level compatibility adapter.
- Remove nine unused AIMNet2 models, retain the active default model and
  calculators, and correct the stale machine-specific model default and CLI help.
- Update packaging and documentation to reflect the external MLatom dependency
  and retained AIMNet2 assets.

## 1.5.0 - 2026-10-06

### Added

- Extend ``pyar`` with modern NEB/TS/IRC entry points, installation and backend
  diagnostics, run inspection, versioned task configs, reusable profiles, and
  shared read-only dry-run controls.

- Add the solute-centred `pyar microsolvate` workflow with deterministic
  Fibonacci surface targets, shell coverage tracking, bounded survivor
  selection, and a separate versioned restart state. Legacy `solvate` remains
  available with a deprecation warning and its existing restart semantics.

- Added `pyar-cli grow` for fixed-seed repeated-addend growth, bounded survivor
  pools, retained intermediate stages, typed requests/results and atomic,
  request-validated restart state.

### Fixed

- Exclude formulas and artifact paths from reusable methodology profiles, and
  freeze resolved optimizer, model, and reaction-controller defaults in configs.
- Validate scan-bond output/restart requests before reporting preflight success
  or writing a configuration, without generating orientations during checks.

- Keep modern NEB execution within endpoint relaxation and NEB; validate path
  controls, input/output aliasing, and IRC artifact provenance before execution.
- Replay editable run configurations with resolved settings, preserve explicit
  CLI overrides and negative profile flags, and never persist validation-only
  execution mode. Record actual workflow results and failures after start.
- Keep JSON stdout machine-readable, scope verbosity to each invocation, and
  refuse accidental configuration/profile replacement.

### Changed

- Extracted the shared single-addition engine to `pyar.growth.service`, retaining
  the `_growth` compatibility alias and existing aggregate/solvation orchestration.
- Geometry-only additions now use graph-first pruning and max-min diversity
  instead of propagating all orientations; no artificial energies are assigned.
  Geometry-only aggregate pathways now retain bounded selected snapshots.

## 1.4.1 - 2026-10-03

### Fixed

- Exposed ``--xtb-model gfn2`` for reaction searches so installations without
  ``--gxtb`` can use GFN2-xTB for both biased optimization and native product
  relaxation. The g-xTB default remains explicit in reaction state.

## 1.4.0 - 2026-10-03

### Added

- Added energy/gradient backend support to relaxed bond scans and cumulative
  `--through` modes for NEB, TS, frequency, IRC and endpoint validation, with
  validated stage reuse and separate endpoint optimization/frequency stages.

- Added a deterministic, atom-count-stratified adapter for preparing local
  RGD1-TSopt-GFN2 pilot manifests without bundling its copyrighted dataset.
- Added a reaction-cluster-aware analysis script and saved report for the paired
  15-reaction RGD1 pilot.
- Added an ORCA OptTS reference runner using the same external GFN2-xTB
  executable, plus paired outcome analysis against geomeTRIC and Sella.
- Added a manifest-driven ``pyar-benchmark-ts`` runner and collector for paired
  geomeTRIC/Sella jobs, preserving per-run artifacts and separating TS costs
  from frequency/IRC/endpoint validation costs.
- Added optional shared ``--ts-fmax`` convergence control for geomeTRIC and
  Sella TS optimization, with stage-local backend evaluation, optimizer-step,
  elapsed-time, and finite-difference Hessian cost metrics recorded in stage
  provenance.
- Added explicit g-xTB/GFN2-xTB model selection to the xTB energy-gradient
  provider and reaction-path CLI, with model-aware provenance and restart
  validation. g-xTB requests now fail clearly when the executable does not
  advertise ``--gxtb`` support.
- Prefer the final geomeTRIC climbing image as the NEB-to-TS starting geometry,
  with the highest-energy interior image retained as a documented fallback.
  NEB summaries now record climbing state and the selected handoff candidate.

### Fixed

- Isolate generic scan calculator state and verify completed scan artifacts
  before reuse. Keep custom validation settings across benchmark stages and
  reject ORCA/xTB executable mismatches before running a comparison.
- Prevent stale xTB optimization output from satisfying an invalidated cache;
  verify conformer source hashes before pairing reference labels. Comparison
  reports now check recorded physical provenance and mark missing evidence.

- Prevented feature standardization from amplifying roundoff in nearly constant
  large descriptor columns into artificial structural diversity. Explicit
  molecular-aggregate hints now retain constituent-topology partitions.
- Enforced connectivity policies and validated seed budgets and clustering
  options for small candidate pools as well as larger ones.
- Made cosine distance work with HDBSCAN through a precomputed distance
  matrix, shared zero-vector handling with DBSCAN/OPTICS, and removed the
  large atomistic-feature broadcast allocation from pairwise distances.
- Preserved separate candidates when a descriptor collapses to a constant
  vector, and retained candidates when structural comparison raises an error.
- Verified that iRMSD's returned correspondence preserves element labels and
  coordinate adjacency, and independently checked its RMSD before permitting
  deduplication. Known charge or multiplicity differences prevent deletion.
- Made clustering benchmarks report the actual selection run and added JSON
  selection reports to standalone cluster mode. Automatic system inference now
  recognizes mixed-metal clusters, separates differing aggregate constituent
  graphs, and honors the selected analysis graph model.
- Preserved the positional growth-workflow distance argument and versioned the
  selection policy in aggregation restart requests. Older unversioned requests
  require the PyAR version that created them or a fresh calculation directory.

### Changed

- Added a reproducible, licensed scientific clustering benchmark pilot using
  three MPCONF196GEN macrocycle ensembles. It records independent GFN2-xTB
  basin labels, label-threshold sensitivity, algorithm/feature comparisons,
  energy-window basin recall, structural coverage, and perturbed downstream
  optimization outcomes. Scripts, source data, full run artifacts, and the
  bounded-scope analysis are saved under `benchmarks/clustering_scientific/`.
- Replaced Coulomb-only basin memory with schema-2 geometry-backed records and
  versioned element-pair distance descriptors. Basin novelty now uses the
  active selection feature/distance policy and keeps all candidates if a
  complete comparison cannot be made. Added an explicit atomic migration
  command; old fingerprints are retained as opaque legacy descriptors because
  their historical producer could fall back to a different quantity.
- Added explicit `graph-rmsd`, `fragment-rmsd`, and `soap-rematch` clustering
  distances to the standalone CLI and aggregation workflow. Structural
  distances use one complete precomputed matrix for clustering and max-min
  trimming; whole-pool fallbacks record their units and parameters, and
  re-estimate DBSCAN epsilon after a scale change. Fragment matching preserves
  placement and orientation under one global fit; SOAP/REMatch uses bounded
  log-domain transport on normalized local environments. Added an independently
  audited 84-geometry, seven-pool validation corpus and distance benchmark
  runner. Descriptor/algorithm defaults remain unchanged. Selection policy
  version 2 covers scaling/partitioning changes; version 3 covers geometry-backed
  basin memory so in-progress runs cannot silently mix selection behavior.
- Routed conformer generation collapse, diversity scoring, and final
  deduplication through the shared graph RMSD policy with verified
  bidirectional iRMSD on incomplete mapping. Added `--dedup-atom-mode heavy|all`
  to conformer search and its benchmark command, retained full hydrogen
  connectivity checks in heavy-atom mode, and recorded comparison outcomes
  and effective thresholds in conformer state schema 3. Uncertain comparisons
  keep candidates; RDKit embedding pruning remains a generation efficiency
  setting.
- Added system-aware automatic feature selection for aggregation and the
  standalone `pyar-clustering` command. Molecular and isomer pools use MBTR;
  atomic clusters and molecular aggregates use SOAP, with recorded descriptor
  fallbacks. XYZ-only classification is cautious and can be overridden with
  `--selection-system-type` or `pyar-clustering --system-type`.
- Made `auto` the default cluster-label policy: HDBSCAN is tried first, then
  average-linkage agglomerative clustering if it is unavailable, fails, or
  labels every geometry as noise. DBSCAN and OPTICS remain explicit choices.
  Isomer pools are partitioned by inferred element-labelled topology before
  clustering. All noise geometries remain eligible candidates.
- Kept seed selection cluster-first: choose the lowest-energy geometry from
  each cluster, then use max-min only to trim an overfull set of cluster
  minima. If there are fewer minima than requested, the workflow returns fewer
  seeds. The feature recommendations are provisional pending a basin-labelled
  benchmark across molecular, isomer, aggregate, and atomic-cluster systems.
- Split structural feature construction from cluster-label assignment and
  seed selection. Aggregate workflows and ``pyar-clustering`` now expose MBTR,
  SOAP, and distance-histogram features, plus Euclidean, Manhattan, and cosine
  distance metrics with feature/algorithm fallback provenance. The default
  cluster-label policy is HDBSCAN-first ``auto`` with agglomerative fallback.
- Replaced the order-dependent RBF grouping with threshold-graph connected
  components, corrected DBSCAN epsilon estimation to use Euclidean distances,
  and made average-linkage agglomerative clustering the deterministic fallback.
- Cluster-first seed selection keeps only the lowest-energy representative from
  each cluster when there are fewer cluster minima than the requested limit.
  Max-min diversity trims the cluster minima only when there are too many; it
  no longer fills unused seed slots with additional geometries.

## 1.3.0 - 2026-09-26

### Added

- Structured request models for aggregation, conformer search, and solvation.
- gXTB energy-and-gradient provider support.
- A conformer benchmark and failure-diagnosis workflow that separates
  generation, selection, backend-refinement, ranking, and input-chemistry
  failures.
- A soft-minimum interfragment reaction bias, selectable through
  `--bias-potential softmin`.
- Fixed, scheduled, and adaptive reaction-bias controllers in `pyar-cli react`
  and `pyar-react`. Adaptive runs use the accepted-step geomeTRIC driver and
  expose alpha bounds, safety margin, and smoothing; fixed bias remains the
  default.
- A staged reaction-path workflow with the `pyar-neb` command for endpoint
  relaxation, NEB, transition-state optimization, frequency analysis, IRC, and
  endpoint validation.
- Adaptive reaction-release tracking based on persistent interfragment
  contacts, optional xTB/ORCA bond-order evidence, native free-relaxation
  probes, and bounded retries when a forming connection does not survive.
- Reaction-trace candidate filters for physical force and robust energy
  outliers, with explicit eligibility and exclusion reasons in path summaries.

### Changed

- The default `scan-bond` endpoint is now 0.8 times the selected atoms'
  covalent-radius sum.
- Conformer generation now uses a broader candidate pool and removes duplicate
  structures more aggressively before backend refinement. Basin selection
  preserves low-energy, geometrically diverse folded, open, and outlier
  candidates.
- Aggregation, conformer, and solvation workflows now use dedicated request
  models to validate and preserve workflow inputs.
- Reaction searches now use the generic `--bias-min` and `--bias-max` strength
  options. The historical `-gmin`/`--gmin` and `-gmax`/`--gmax` options remain
  accepted as compatibility aliases.
- geomeTRIC reaction optimization now selects either the AFIR or soft-min bias
  through `--bias-potential`; AFIR remains the default.
- Adaptive loading advances the bias after optimized segments and evaluates
  release candidates only at accepted geometries. The bias ceiling limits the
  applied load, and adaptive mode uses `--bias-max` without requiring
  `--bias-min`.

### Fixed

- Legacy NEB stage summaries can be safely reused with explicit opt-in after
  validating their recorded artifacts, dependencies, backend settings, and
  scientific gates; migrated records retain an explicit unverified marker for
  stage parameters that older summaries did not capture.
- ORCA bond scans now parse `scan.allxyz` frame separators, reject incomplete
  trajectories, and retain unrestricted DFT settings after fragment merging.
- ORCA scan success now requires a finite, complete energy/geometry profile on
  the requested distance grid. Completed work is reusable only for an identical
  request, and scan summaries distinguish canonical product identity from
  target-contact survival. Actual-energy profiles and explicitly provisional
  scan-maximum geometries are written for downstream inspection.
- CLI geomeTRIC runs preserve `--opt-cycles` and `--opt-threshold` even when
  the energy-gradient backend does not support those native optimizer options.
- Adaptive geomeTRIC retains iteration-limit endpoints for unbiased reaction
  relaxation instead of discarding potentially bonded candidates.
- Adaptive bias defaults to a positive load increment and applies resistance
  increases at optimized segment boundaries.
- Reaction product detection uses consistent InChI identity, preventing SMILES
  serialization changes from being counted as new products.
- xTB energy-gradient inputs preserve coordinate precision for small optimizer
  steps and consistent numerical derivatives.
- geomeTRIC candidate ranking uses physical energies rather than biased
  objectives with trajectory-dependent offsets. Incompatible older reaction
  states are rejected on restart.

## 1.2.0 - 2026-06-12

This release adds a new RDKit-based conformer workflow and tightens release compatibility across supported Python versions.

### Added

- A new conformer workflow that builds, ranks, and optionally refines conformers from SMILES, SDF, or MOL input.
- A dedicated `pyar-conformer` console script for the new workflow.
- A `conformer` optional dependency group for RDKit-based conformer generation.
- A conformer benchmark and failure-diagnosis framework to classify whether missed minima are due to generation, selection, backend refinement, ranking, or input chemistry.

### Changed

- The package version was bumped to `1.2.0`.
- Release publishing now follows the tagged `v1.2.0` workflow path.
- Conformer backend-pool selection now protects low-energy, RMSD-diverse,
  contact-rich folded, open, and outlier basins instead of applying a global
  compactness bias.
- Conformer torsion search now uses a single stratified random torsion-kick
  implementation by default; experimental Bonobo, adaptive, basin-hopping,
  grid, Monte Carlo, and evolution probes were removed from the public workflow.
- Conformer generation defaults were widened to use more RDKit conformers and
  seeds, and the post-generation pool is now collapsed more aggressively before
  backend refinement so similarity duplicates do not crowd out distinct basins.

### Fixed

- Python 3.10 now has a TOML fallback for runtime version detection.
- Reaction workflow summaries now prefer coordinate paths that actually exist.
- Conformer benchmark diagnosis now reports RDKit and backend energy fields with
  explicit units and keeps RDKit energy-window classification in native
  force-field units.
- CI test isolation was improved so OpenBabel and AIMNet2-dependent tests do not rely on local machine state.

## 1.1.1 - 2026-05-31

This release focuses on cleanup, documentation, and workflow stabilization.

### Added

- A documented module layout with canonical imports and compatibility shims.
- Dedicated documentation pages for aggregate, react, solvate, backends, external programs, migration, installation, quickstart, and API reference material.
- A more explicit GitHub Actions CI workflow with test, docs, and build jobs.
- A project changelog for release tracking.

### Changed

- Canonical implementations now live in the planned modules under `pyar.core`, `pyar.io`, `pyar.sampling`, `pyar.selection`, `pyar.workflows`, `pyar.backends`, and `pyar.biases`.
- Legacy import paths remain as thin compatibility shims where needed.
- Workflow state objects now record structured metadata for restart and provenance.
- Sampling, selection, backend capability, and workflow logic were reorganized without changing the intended scientific behavior.
- Public docs were shortened and reorganized around user tasks and installation guidance.

### Fixed

- Version metadata is now consistent across packaging and runtime checks.
- CI now exercises the package across multiple Python versions and validates docs and source distributions.
- Test isolation issues that could create stray files in the repository root were removed.
- Connectivity filtering is now policy-controlled. It is off by default for molecular aggregates and solvation, preferred for atomic/formula growth, and user-overridable through `--connectivity-policy`.

## 1.1.0 - 2026-05-30

The 1.1.0 release concentrated on packaging modernization and dependency cleanup.

### Changed

- Packaging moved to `pyproject.toml` with setuptools as the build backend.
- Optional dependency groups were split out for test, docs, selection, ML, xTB, AIMNet2, and OpenBabel-related features.
- Heavy backend dependencies were externalized where possible.
- The package kept the `pyar` import namespace while distributing as `pyar-chem`.

## Historical development - 2017-12-01 to 2024-10-06

The repository predates its consistently versioned releases. The summaries
below group the major, dated changes from the Git history without assigning
retrospective version numbers.

### 2024 - 2024-06-11 to 2024-10-06

#### Added

- AIMNet2, AIQM1, xTB-AIMNet2, and xTB-AIQM1 integration and associated model
  packaging support.
- New clustering descriptors and an AFIR test path.
- NetworkX-based tabu functionality and a wall-potential update.

#### Changed

- Updated command-line scripts, clustering, exploration, reaction, and
  optimization workflows.
- Reworked OpenBabel and MOPAC integration, runtime requirements, and model
  executable paths.

### 2022-2023 - 2022-02-28 to 2023-11-10

#### Changed

- Corrected scan and tabu atom-index handling, distance scaling, and xTB
  optimization controls.
- Replaced the slow `mendeleev` dependency with local atomic data and updated
  molecular representations.

#### Fixed

- Resolved aggregation traversal and representation-import errors, and restored
  compatibility with Python versions later than 3.10.

### 2020-2021 - 2020-04-02 to 2021-09-24

#### Added

- The `pyar-cli`, `pyar-tabu`, `pyar-optimiser`, and `pyar-clustering` command
  entry points.
- Generalized aggregation for arbitrary numbers and types of components,
  together with per-molecule charge, multiplicity, and SCF-type settings.
- Bond-scan support, molecular representations, XYZ crawling, clustering
  descriptors, and reaction restart/checkpoint support.

#### Changed

- Consolidated binary and ternary aggregation into a common aggregation
  workflow and moved the package into the `pyar/` source directory.
- Reworked AFIR restraint gradients with Autograd and improved tabu placement,
  random-pathway selection, and aggregation permutation performance.

#### Fixed

- Improved handling of failed tight optimizations, SCF-convergence retries,
  single-geometry clustering, and user-name lookup on shared systems.

### 2017-2019 - 2017-12-01 to 2019-10-03

#### Added

- The initial PyAR aggregation and reaction codebase, XYZ I/O, molecule model,
  and package installation support.
- Interfaces for ORCA, Turbomole, xTB, Psi4, and Gaussian.
- AFIR restraints with covalent-radius data, site-specific orientation support,
  bond restraints, and optimization convergence controls.
- K-means/MeanShift clustering, binary and ternary aggregation, configurable
  maximum seed counts, and hydrogen-bond analysis.

#### Changed

- Improved proximity checking, Turbomole and xTB optimization behavior,
  reaction/aggregation command-line handling, and backend restart controls.
