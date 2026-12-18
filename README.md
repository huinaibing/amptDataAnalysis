# AMPT Data Analysis

ROOT macros for producing O2-compatible flow and mean-pT outputs from AMPT
particle trees. Run the macros from `script/` with ROOT 6 and C++17 support.
The required O2Physics sources are included in `external/o2physics/`; an
O2Physics installation is no longer required. ROOT interprets these sources
directly, so run macros without the ACLiC `+` suffix.

The JSON parser in `dataFrame/json.hpp` is the unmodified nlohmann/json
v3.12.0 `single_include/nlohmann/json.hpp` from the upstream release tag.
It includes all JSON implementation headers, so no system nlohmann/json
installation is required. Its MIT license is in `dataFrame/JSON_LICENSE.MIT`.

## Entry points

From `script/`, the macros and `run_parallel.sh` default to the local AMPT
input list and write local outputs to `../results/`. You can still pass an
explicit input or output path.

- `script/calculate_v2ptrho.cpp` produces the `processData`-style v2-pT-rho
  FlowContainer and `meanptCentNbs` output.
- `script/calculate_c22deltapt.cpp` produces the
  `processDataC22DeltaPt`-style profiles under `c22DeltaPt/`.
- `script/calculate_pidptcorrelations.cpp` produces the
  `processPidPtCorrelations`-style PID mean-pT `FlowContainer`.
- `script/calculate_pid_charged_sc.cpp` produces the pure PID and charged
  two-track moments and the mixed two-PID/two-charged four-track moment for
  SC(v2,PID squared, v2,charged squared), under `pid-charged-sc/`.

These functions accept:

1. input-file JSON path;
2. output ROOT path;
3. maximum files per JSON entry (`-1` means all);
4. maximum JSON entries (`-1` means all);
5. analysis JSON path.

The c22-delta-pT macro has a `usePure` argument before the analysis JSON path.
Its default `-1` reads `use_pure` from JSON; `0` selects PID POI-ref and `1`
selects PID POI-POI.

Quick one-file examples:

```bash
root -l -b -q 'calculate_v2ptrho.cpp("../config/cent_cfg_ampt.json", "/tmp/v2ptrho.root", 1, 1, "../config/calculate_v2ptrho.json")'
root -l -b -q 'calculate_c22deltapt.cpp("../config/cent_cfg_ampt.json", "/tmp/c22.root", 1, 1, -1, "../config/calculate_c22deltapt.json")'
root -l -b -q 'calculate_pidptcorrelations.cpp("../config/cent_cfg_ampt.json", "/tmp/pidpt.root", 1, 1, "../config/calculate_pidptcorrelations.json")'
```

To run the analysis across independent ROOT processes, load ROOT and run
from `script/`:

```bash
./run_parallel.sh calculate_v2ptrho 4 ../config/cent_cfg_ampt.json /tmp/v2ptrho.root -1 -1 ../config/calculate_v2ptrho.json
```

The second argument is the number of processes. The same command accepts
`calculate_c22deltapt`, `calculate_pidptcorrelations`, or
`calculate_flowGfwOmegaXi`, `calculate_flowPbpbPikp`, or
`calculate_ptspectra`, `calculate_pid_v2_rp_gap_variance`, or
`calculate_pid_charged_sc`. For `calculate_c22deltapt`, the mode is read from
`c22_delta_pt_output.use_pure` in the analysis JSON: `false` selects PID
POI-ref and `true` selects PID POI-POI Pure. The shell does not accept a
separate mode argument. Each process reads a disjoint
set of input file numbers; `merge_results.cpp` loads the bundled
`FlowContainer` and merges their output after all succeed. The
script prints the location of per-process ROOT files and logs. Direct macro
calls still work; their optional final arguments are `shardIndex` and
`shardCount`.

`calculate_rho2_pid` fills sparse moments in which almost every event adds new
bins, so one merged file grows with the number of events and cannot be held in
memory for the full sample. Its default `run_parallel.sh` output is therefore a
shard list:

```bash
./run_parallel.sh calculate_rho2_pid 14 ../config/cent_cfg_ampt.json
```

Each process writes a complete `rho2-pid` file whenever
`rho2_pid_output.max_buffered_bins` is reached, into
`results/rho2_pid_moments_shards/` by default, and the `.txt` file lists them. No merge is done;
pass the `.txt` file directly to `draw_rho2_pid.cpp`, which reduces each listed
file separately. Per-process memory is about 1 GB with the default
`max_buffered_bins` of 4000000; the shards take roughly 6 KB per event on disk.
The script refuses a non-empty shard directory. A `.root` output still runs the
old single-file merge and is suitable only for small inputs.

Condor follows the same scheme (`config/condor/submit_rho2_pid_ampt.conf`,
`submit_rho2_pid_hydro.conf`; `OUTPUT_NAME` must end in `.txt`). Each analysis
node uploads its `part_<k>_NNNNN.root` shards and then `part_<k>.txt`; the final
node does not run ROOT, but checks that every listed shard exists on EOS and
uploads the combined list. The list holds `/eos/...` paths, which `TFile` opens
directly on lxplus. After copying the shards elsewhere, regenerate the list,
for example `ls "$PWD"/part_*_*.root > rho2_list.txt`.

Memory per process measured with ROOT 6.36: `calculate_v2ptrho` about 0.7 GB
with the Nch threshold classes and about 1.4 GB with 90 one-percent centrality
bins; it does not grow with the number of events. Keep the total below the
available memory minus a few GB.

On the CERN server, generate the input JSON with
`./script/input/update_ampt_json_eos.sh` from the repository root, after
setting its path variables. Then run, for
example:

```bash
cd script
root -l -b -q 'calculate_v2ptrho.cpp("../config/cent_cfg_ampt_eos.json", "/tmp/v2ptrho.root", 1, 1, "../config/calculate_v2ptrho.json")'
./run_parallel.sh calculate_v2ptrho 4 ../config/cent_cfg_ampt_eos.json /tmp/v2ptrho_all.root -1 -1 ../config/calculate_v2ptrho.json
```

The JSON `path` may be an EOS mount path or an XRootD prefix such as
`root://eosuser.cern.ch//eos/user/q/qiuyu/ampt/AMPT_NEW/Result/ampt_<id>_`.
The latter requires ROOT's XRootD support and EOS authentication. JSON
configuration files and output paths in these examples remain local.

For hydro files named `hydro_<id>_<number>.root`, run
`./script/input/update_hydro_json_eos.sh` from the repository root on lxplus. Its path
variables default to `/eos/user/q/qiuyu/hydro/result/PbPb5360/particles/`,
and it writes `config/cent_cfg_hydro_eos.json` without changing the local
hydro input list. Like the AMPT version, it uses `eos ls -F` instead of
scanning the EOS mount with `find`.

## CERN HTCondor

For large server runs, use HTCondor so the ROOT processes run on batch
workers. Edit the settings for your task and dataset in `config/condor/`,
then pass that configuration explicitly:

```bash
cd script
./submit_condor.sh ../config/condor/submit_v2ptrho_ampt.conf
```

From the repository root, run
`./script/submit_condor.sh config/condor/submit_v2ptrho_ampt.conf`.
There is no default `submit.conf`; a configuration path is required.
The configuration uses Bash variable syntax;
`REPO_DIR` and `SCRIPT_DIR` are supplied by the script. Use these variables
or absolute paths for file and directory settings.

Each supported task has an AMPT and a hydro submission configuration:

| Task (`calculate_` prefix omitted) | AMPT configuration | Hydro configuration |
| --- | --- | --- |
| `v2ptrho` | `submit_v2ptrho_ampt.conf` | `submit_v2ptrho_hydro.conf` |
| `c22deltapt` | `submit_c22deltapt_ampt.conf` | `submit_c22deltapt_hydro.conf` |
| `pidptcorrelations` | `submit_pidptcorrelations_ampt.conf` | `submit_pidptcorrelations_hydro.conf` |
| `flowGfwOmegaXi` | `submit_flowGfwOmegaXi_ampt.conf` | `submit_flowGfwOmegaXi_hydro.conf` |
| `flowPbpbPikp` | `submit_flowPbpbPikp_ampt.conf` | `submit_flowPbpbPikp_hydro.conf` |
| `ptspectra` | `submit_ptspectra_ampt.conf` | `submit_ptspectra_hydro.conf` |
| `pid_v2_rp_gap_variance` | `submit_pid_v2_rp_gap_variance_ampt.conf` | `submit_pid_v2_rp_gap_variance_hydro.conf` |
| `pid_charged_sc` | `submit_pid_charged_sc_ampt.conf` | `submit_pid_charged_sc_hydro.conf` |

All files are in `config/condor/`. The existing `submit_ampt.conf` and
`submit_hydro.conf` remain independent v2-pT-rho configurations with their
original settings. Edit the exact file passed to the submit script;
changes are not synchronized between the short and task-specific names.
For example, to submit hydro c22-delta-pT from `script/`:

```bash
./submit_condor.sh ../config/condor/submit_c22deltapt_hydro.conf
```

The AMPT configurations use `config/cent_cfg_ampt_eos.json`, generated by
`script/input/update_ampt_json_eos.sh`; the hydro configurations use
`config/cent_cfg_hydro_eos.json`, generated by `script/input/update_hydro_json_eos.sh`.
Generate the required list on lxplus before submission. Each configuration
sets `ANALYSIS_JSON` to `config/$MACRO.json`, gives `OUTPUT_NAME` an
`_ampt.root` or `_hydro.root` suffix, and uses the matching dataset's
EOS output directory. Set `EOS_OUTPUT_DIR` to your own writable EOS XRootD
directory. The script
converts `/eos/` input prefixes to `root://eosuser.cern.ch//eos/...` in the
packaged copy. It preserves every JSON entry and its original order, so
file sharding and deterministic bootstrap identities match `run_parallel.sh`.
The repository's original JSON and analysis macros are unchanged.
For `calculate_c22deltapt`, set `c22_delta_pt_output.use_pure` in
`ANALYSIS_JSON`; the Condor shells do not define or override this mode.

To submit hydro data with the same analysis, set these variables:

```bash
INPUT_JSON="$REPO_DIR/config/cent_cfg_hydro_eos.json"
OUTPUT_NAME="myAnalysisResultV2PtRho_hydro.root"
EOS_OUTPUT_DIR="root://eosuser.cern.ch//eos/user/q/qiuyu/hydro/condor"
```

`MACRO` still selects the calculation (for example `calculate_v2ptrho`),
and `ANALYSIS_JSON` still selects the physics settings. Use a separate
analysis JSON if hydro needs different selections, centrality settings,
or output axes. ROOT setup and the EOS endpoint use the same defaults;
choose shard and job limits for the dataset size. The hydro ROOT files
must expose the same `particles` tree and branches expected by `include/dataLoader.h`.

`ROOT_SETUP` selects a fixed ordinary ROOT environment available to the
workers; the default is the CERN CVMFS LCG_108 EL9/gcc13 view (ROOT 6.36.02).
`run.sub` sets `priority = 100`, selects EL9/x86_64 workers and uses `JobFlavour = "longlunch"`
(2 hours), with no explicit CPU or memory request. Both analysis and
merge use this submit description. Increase `SHARD_COUNT` if an analysis
shard exceeds the queue's time limit. The merge must also finish
within that limit; otherwise change the flavour before resubmitting.

The submit script packages code, bundled dependencies, and both JSONs.
Each `condor_worker.sh` job unpacks this snapshot into worker scratch and
runs one ROOT process with an explicit shard index. All shards must
succeed, including successful EOS output upload, before DAGMan starts
the separate `merge_results.cpp` job. Each run has its own EOS directory
containing `part_0.root`, ..., and `OUTPUT_NAME`. Failed jobs do not upload
partial analysis results. Nonexistent raw input files are skipped; the
input-count check includes both loaded and skipped files. Other ROOT
errors, input-count mismatches, invalid output files, and EOS upload
failures cause a nonzero exit. DAGMan retries failed nodes up to `RETRIES`
times. After validation, the worker creates the EOS run directory with
`xrdfs mkdir -p` and uploads the ROOT file with `xrdcp --force`, so DAGMan
only considers the node successful after the upload completes.

Keep `SUBMIT_DIR` on AFS (the default is `script/condor_runs/` when the
repository is in AFS), and have a valid Kerberos ticket before submission.
The CERN batch service supplies worker credentials; the submit file does
not inherit the login shell environment. Submit files, DAG state, stdout,
stderr, and scheduling logs remain under `SUBMIT_DIR`. `ON_EXIT` returns
stdout/stderr even when the worker fails, while `transfer_output_files =
""` prevents Condor from requiring a ROOT file for a failed job. CERN does
not permit `stream_output` or `stream_error`. Original data and ROOT results
reside on EOS. `MAX_JOBS` limits queued/running DAG nodes,
independently of the total `SHARD_COUNT`.

Existing run directories contain their own copied submit file, worker,
and code archive; repository changes do not update them. To recover a
failed DAG, copy the updated `run.sub` and `condor_worker.sh` from
`script/condor/` into that run directory, then run `condor_submit_dag -dorescuefrom 1 analysis.dag` for
`analysis.dag.rescue001`. This keeps completed nodes, reruns failed shards,
then submits `MERGE`. Do not use `-force` or rerun `submit_condor.sh` for
this recovery, as that would start the completed shards again.

For a remote pilot, first set `SHARD_COUNT=1`, `MAX_FILES=1`, and
`MAX_CONFIGS=1`. Verify EOS reads, output transfer, and the automatic merge
in that run before restoring the full input limits. To inspect the
generated archive, submit file and DAG before submission, set
`SUBMIT=false`; the script prints the manual submission command. Monitor
with `condor_q`, inspect the run's `logs/`, and remove the entire DAG with
`condor_rm <DAGMan-job-id>` if needed.

For postprocessing with plain ROOT, load
`external/o2physics/FlowContainerRoot.h` before reading `FlowContainer`
objects. The persisted class names, versions, and output paths match O2.
See `external/o2physics/README.md` for upstream revisions and local changes.

## Nch centrality and covariance binning for v2-pT-rho

`config/calculate_v2ptrho.json` supports fitted and discrete-threshold Nch
centrality. `v2_pt_rho_output.nch_centrality.enabled=true` selects Nch instead
of impact parameter. Within that block, **`use_threshold_classes` is the switch
between the two Nch methods**:

| Settings | Centrality assignment | Analysis bins | QA centrality bins |
| --- | --- | --- | --- |
| `enabled=true`, `use_threshold_classes=true` (supplied default) | Descending Nch thresholds, class midpoint | `axes.nch_threshold_centrality` | `qa_axes.nch_threshold_centrality` |
| `enabled=true`, `use_threshold_classes=false` | Continuous fitted `Cent(Nch)` | `axes.centrality` | `qa_axes.centrality` |
| `enabled=false`, `use_threshold_classes=false`, `use_impact_parameter_centrality=true` | Original impact-parameter formula | `axes.centrality` | `qa_axes.centrality` |
| All three switches false | Raw selected charged multiplicity | `axes.n_charged` | `qa_axes.n_charged` |

The supplied JSON enables the threshold method and sets
`use_impact_parameter_centrality=false`. To return to the fitted method, change
only `nch_centrality.use_threshold_classes` to `false`; the coefficients and
original 1% axes remain in the file. Older configurations without the new
switch retain their previous behavior. The threshold switch requires Nch mode
to be enabled.

The estimator keeps Xinli's charge table and strict
`pt_range.min < pT < pt_range.max`, `|eta| < abs_eta_max` cuts
(defaults: 0.2--3.0 GeV/c and 0.8), independently of the flow/QA selection.
No lifetime veto is applied to the centrality estimator. The physical flow,
mean-pT and pT-variance samples retain their separately configured particle
selections, including the optional lifetime veto.

In fitted mode, the `curve` block stores the `log1p_cubic` model, four coefficients in ascending
power order and the fitted Nch range. The polynomial in `u = log1p(Nch)` is
evaluated continuously and clipped to [0,100]. Outside `fit_nch_range`, the
same polynomial is extrapolated. Threshold classes are not used in this mode.

The coefficients come from `footbook/fit_cent_nch.cpp` in the ROOT workdir
repository. That interpreted ROOT macro writes a curve JSON, a ROOT fit result,
a PNG and a PDF. Copy its JSON object into `nch_centrality.curve` after refitting;
the task has no runtime dependency on the separate fit output file, so parallel
and Condor jobs use the same embedded coefficients. The supplied fit uses
Xinli's ten fallback percentile boundary anchors (5--90%); it is a smooth
approximation, not a new calibration of the hydro sample. Its maximum anchor
residual is about 0.283 percentage points, and the tails are extrapolations.

In threshold mode, the configured defaults reproduce `CentClass` in
`2PCC_xinli.cxx`:

```json
"nch_centrality": {
    "enabled": true,
    "use_threshold_classes": true,
    "thresholds": [2321, 1884, 1250, 800, 482, 268, 134, 59, 23, 8]
}
```

This fragment illustrates the switches; retain the existing `pt_range`,
`abs_eta_max` and `curve` fields. `axes.nch_threshold_centrality` uses the
standard AxisConfig format:

```json
{"binning": "variable", "edges": [0, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100]}
```

The axis must have one more bin than the number of thresholds and cover
0--100%. Each event selects the first threshold satisfying `Nch >= threshold`
and receives that class's midpoint. Equality goes to the more central class:
`2321 -> 2.5%`, `2320 -> 7.5%`, `8 -> 85%`, `0..7 -> 95%`. Thresholds must
be finite, nonnegative and strictly decreasing. These are Xinli's supplied
fallback thresholds; their original calibration sample has not been supplied.
They are not recalibrated from the input events at runtime.

The default class edges give 11 bins: 0--5, 5--10, 10--20, ..., 90--100%.
All existing charged/PID FlowContainers, their subsamples, and the centrality
axis of `meanptCentNbs` use these bins. `hCent` uses the separately configured
`qa_axes.nch_threshold_centrality` (the same 11 bins by default). Changing a QA
axis does not change analysis bins or event classification. The original fine
axes remain intact for fitted/impact-parameter modes. Classification precedes
the existing multiplicity gates; no additional event cut is introduced.

### Accumulate moments before covariance subtraction

For the combination-weighted charged comparison, the upstream profiles store
`a = covV2Pt`, `b = hMeanPt`, and `c = c22TrackWeight` in each native bin.
Their weights remain `N_A*N_B*N_C`, `N_B`, and `N_A*N_B*N_C`, respectively.
With threshold mode enabled, these means are accumulated directly in the broad
class. The downstream calculation then forms `cov = a - b*c`, assembles the
full-eta pT and flow variances, and calculates rho in that same class. It does
not average covariances or rho values previously evaluated in 1% bins.
The upstream continues to write raw components; it does not add duplicate
histograms or a preassembled covariance/rho histogram.

The choice of binning changes the estimator because the subtraction and rho
normalization are nonlinear. Even with one common set of normalized bin
weights, the broad-bin covariance differs from the averaged fine-bin result:

$$
C_{\mathrm{broad}}-\sum_i w_i C_i
=\sum_i w_i b_i c_i-
 \left(\sum_i w_i b_i\right)\left(\sum_i w_i c_i\right).
$$

Here the weights sum to one. In this workflow a, b and c actually have their
own profile weights, so they must each be accumulated with their own entries.
The equation illustrates the noncommuting operations; it does not replace
those component-specific weights.

This mode is retained for comparison because the earlier broad-bin results
were closer to Run 2. Such agreement alone does not establish a correction:
broad-bin mixing can add a centrality-dependent contribution, which can have
either sign. A validated correction would require independent closure or
calibration evidence. Keep the fitted/fine-bin result as a separate comparison,
and do not tune thresholds against the measured Run 2 rho.

The active mapping is saved in
`pid-flow-pt-corr/nchCentralityCalibration`: `model=threshold_midpoint` includes
thresholds, actual analysis/QA edges, midpoints and covariance assembly order;
`model=log1p_cubic` includes coefficients and fit range. Particle selections,
fill weights, object names and bootstrap assignment are unchanged. Different
modes or centrality axes must be run and stored separately, not merged together.

### Running and downstream compatibility

From `script/`, with ROOT loaded:

```bash
./run_parallel.sh calculate_v2ptrho 20 ../config/cent_cfg_ampt.json myAnalysisResultV2PtRho_nch_threshold_classes.root 1000 -1 ../config/calculate_v2ptrho.json
```

This processes up to 1000 files **per input JSON entry**, using all entries;
it does not mean 1000 files in total. Changing the switch requires rerunning
the upstream task; it cannot change the centrality of an existing ROOT file.

The old `bootstrap_v2ptcorr/draw_v2pt_correlation_unit_event.cpp` requires every
5% boundary and cannot handle 10--20% and wider native bins. Use
`draw_v2pt_correlation_broad_cent.cpp` beside it in the ROOT workdir repository
for threshold-mode output. Run it interpreted in that repository's documented
ROOT environment, passing the new upstream input and a distinct output prefix:

```bash
root -l -b -q 'draw_v2pt_correlation_broad_cent.cpp("/path/to/myAnalysisResultV2PtRho_nch_threshold_classes.root", "rho_nch_threshold_classes")'
```

It computes rho from each original broad bin, with no artificial subdivision.
Run 2 has different (5%) bins; an overlay is a comparison with different bin
widths, not an exact matched-bin correction. For fitted/1% output, retain the
original downstream macro and its explicit merge-order alternatives.

Validation macros (run from `test/`, without ACLiC):

```bash
root -l -b -q test_v2ptrho_nch_centrality.cpp
root -l -b -q test_v2ptrho_threshold_classes.cpp
```

The first checks the curve, threshold equalities, tails and invalid configs.
The second constructs two events in one threshold class but separate fitted
bins, checks broad-bin a/b/c against independent Q-vector sums, and verifies
that broad covariance differs from fine-bin subtraction. Both modes must keep
the existing profile counts and report the correct mapping in ROOT metadata.

## Additional charged rho inputs with unit event weights

`calculate_v2ptrho.cpp` also writes
`pid-flow-pt-corr/FlowContainerChargedUnitEvent`. Each valid event contributes
weight `1` to its profiles, with the same centrality/Ncharged axis, bootstrap
partition. It retains its original per-correlator validity checks.
All FlowContainer names and profile indices are retained. The unit-event
container keeps its original filling; the combination-weighted comparison
inputs in `FlowContainerCharged` use the event conditions described below.

The new container has only these seven profiles:

| Label | Per-event value |
| --- | --- |
| `c22` | Existing gap two-particle correlator |
| `c24` | Existing full-flow-eta raw four-particle correlator |
| `c22Full` | Existing full-flow-eta two-particle correlator |
| `covV2Pt` | Gap correlator times the central event mean-pT |
| `hMeanPt` | Central event mean-pT, with the original mean-pT eta selection |
| `hMeanPtFull` | Event mean-pT in the independent pT-variance interval |
| `ptSquareAveFull` | Mean product of two distinct particles' pT in that interval |

The full-interval moments both require at least two selected charged tracks.
Their eta interval is open and controlled independently by
`v2_pt_rho_output.selection.pt_variance_abs_eta_max` (default JSON: `0.8`).
Older custom JSON files without this key use `selection.flow_subevents.eta_max`.
The charged pT window and pT boundary policy are shared with the original
calculation. The central covariance pT interval is unchanged.

No duplicate `c22TrackWeight` is stored: the new `c22` already supplies the
same unit-event-weight gap average for the covariance subtraction and the
flow variance. No duplicate `ptAveFull` is stored: on the common full-interval
pair sample it is identical to `hMeanPtFull`. A future downstream reader can
use `hMeanPt` for covariance centering and `hMeanPtFull` for pT-variance
centering, while retaining the existing rho assembly. The new container
stores inputs only; the current downstream macro is unchanged.

As in the original output, the central mean-pT sample requires at least one
track, and each flow correlator requires its own valid tuple count. The new
output does not impose a common four-track event cut on all profiles. This
retains the existing event selection; in sparse bins the effective event
samples can differ between components.

The nine weighted comparison inputs (`covV2Pt`, `c22TrackWeight`, `hMeanPt`,
`hMeanPtFull`, `ptAveFull`, `ptSquareAveFull`, `c22Full`, `c24`, `c22Gap0`)
require `N_F>=3`, `N_A>0`, `N_B>1`, `N_C>0`, excluding `N_A=N_C=1`.
Full two and gap0 additionally require nonempty negative/positive eta halves;
full four requires more than one track in each half. Counts follow the
existing GFW open eta regions; B keeps the existing central mean-pT selection.
The comparison correlators require a positive, finite combination denominator
and a finite ratio; all nine inputs require finite fill values and positive,
finite weights. No `abs(value)<1` cut is applied to these comparison inputs,
so finite values equal to +/-1 are retained. Eta boundaries, bootstrap grouping
and profile weights are unchanged. The unit-event container, other charged profiles, PID,
QA and `meanptCentNbs` keep their existing filling rules.
These comparison gates are enabled by
`v2_pt_rho_output.selection.charged_rho_multiplicity_selection=true` in the supplied JSON
(also the default if omitted). Setting it to false restores the previous
comparison-input event conditions; the comparison validity rule above remains
in effect. Shared `CorrelationResult::isPhysical()` is unchanged.

The independent truth-particle selection in
`v2_pt_rho_output.selection` defaults to:

```json
"exclude_short_lived": true,
"short_lived_ctau_max_cm": 1.0
```

When enabled, particles with a known proper decay length strictly below the
threshold are removed from the charged GFW references, central mean-pT,
full-eta pT moments, multiplicity cuts and track QA in `calculate_v2ptrho`.
Electrons and positrons are retained subject to the usual kinematic cuts.
The lifetime comes from ROOT `TDatabasePDG`, with width used when needed;
the ROOT `Stable()` flag is not used. Entries without either a positive,
finite lifetime or width are retained; unknown PDG codes still fail the
existing charged-particle definition. In particular, this is a lifetime
selection, not a heavy-flavor veto or a decay simulation.
The `shortLivedChargedSelection` metadata records this policy. No existing
profiles are removed or duplicated. The impact-parameter and independent
Nch centrality calibration definitions are unchanged. Other task configs
omit the switch and keep the existing particle selection; omitting it in an
older v2-pT-rho config also disables the lifetime cut.

## PID–charged SC inputs

Run from `script/` after loading ROOT (no ACLiC compilation):

```bash
root -n -l -b -q 'calculate_pid_charged_sc.cpp("../config/cent_cfg_ampt.json", "/tmp/pid_charged_sc_moments.root", 1, 1, "../config/calculate_pid_charged_sc.json")'
./run_parallel.sh calculate_pid_charged_sc 4 ../config/cent_cfg_ampt.json /tmp/pid_charged_sc_all.root -1 -1 ../config/calculate_pid_charged_sc.json
```

For Condor, use `config/condor/submit_pid_charged_sc_ampt.conf` or
`config/condor/submit_pid_charged_sc_hydro.conf`, and edit the submission
settings in that file. Its task directory mapping
is `pid-charged-sc`; the generic worker already supports this macro's argument
order and completion message.

The `pid_charged_sc_output` section in
`config/calculate_pid_charged_sc.json` controls eta
subevents, strict cut boundaries, centrality and subsample axes, and event
weights. The independent pT windows reuse `selection.pt_ranges` for charged,
pion, kaon and proton. Defaults select `-0.8 < eta < -0.4` (A) and
`0.4 < eta < 0.8` (B), 1% centrality bins and 30 disjoint subsamples.

Each `pid-charged-sc/{Pion,Kaon,Proton}/` directory contains:

- `pTwoPID`: PID A–B two-track moment;
- `pTwoCharged`: charged A–B moment on this species' valid event sample;
- `pFourPIDCharged`: distinct PID-A, charged-A, PID-B, charged-B moment
  with harmonics `+2,+2,-2,-2`;
- the corresponding `*ByGroup` TProfile2D objects (centrality, subsample);
- `hValidEvents` and `hSumPIDPairs/hSumChargedPairs/hSumMixedQuadruplets`.

Only events with at least one valid mixed quadruplet contribute to all three
moments. Correlations are evaluated with the bundled GFW cumulant framework.
`PidChargedScCorrConfigManager` in `include/corrConfigManager.h` configures the charged,
PID and overlap regions. For example, the pion mixed four-track config is
`scPoiPiA scRefA | scOlPiA {2 2} scPoiPiB scRefB | scOlPiB {-2 -2}`.
GFW recursively subtracts repeated tracks using the actual selection overlap
on each side. `Calculate(config, 0, false)` supplies the numerator and
`Calculate(config, 0, true)` the distinct tuple count. All four tracks are
distinct, including when PID is included in the charged sample. No
event-by-event square root or POI-reference ratio is used.

With the default `event_weight="combinations"`, each moment uses its own
distinct pair/quadruplet count, as the other flow macros do. The optional
`"mixed_quadruplets"` mode weights all three moments by the mixed quadruplet
count, for a covariance with one common multiplicity-weighted event measure.
Neither mode uses unit event weights. Do not mix modes when merging results.

Downstream, form SC = `pFourPIDCharged - pTwoPID*pTwoCharged` in the original
narrow centrality bins, then combine the results with an explicit weight
convention. NSC divides SC by `pTwoPID*pTwoCharged` when that denominator is
valid. Use the same operation for each subsample to obtain statistical
uncertainties. With native tuple weights, the three averages have different
event weights: this is the conventional correlator-weighted SC estimator,
rather than an exact covariance under one common event probability measure.
The two-subevent moments also retain any longitudinal flow decorrelation.

`hEventCount/hCent` are unweighted event-count QA histograms. Fixed `TNamed`
metadata record the GFW engine, weight mode, harmonic, layout, event sample, subsample
count and analysis JSON. Only mergeable upstream components are saved; SC,
NSC and their uncertainties are left to downstream processing.

The numeric regression macro `test/test_pid_charged_sc.cpp` independently
enumerates all distinct tuples, checks partial overlaps and unequal pT cuts,
and verifies both weight modes and subsample sums. Run it from `test/` with
`root -n -l -b -q 'test_pid_charged_sc.cpp("../config/calculate_pid_charged_sc.json")'`.

## Configuration

Configuration files live in `config/`. Input-file lists such as
`cent_cfg_ampt.json` and `cent_cfg_hydro.json` remain separate from analysis
settings. `config/condor/submit_<task>_<dataset>.conf` holds Condor submission
settings for each task and AMPT/hydro dataset.
Each analysis macro defaults to its own file:

| Macro | Analysis configuration | Output section |
| --- | --- | --- |
| `calculate_v2ptrho` | `config/calculate_v2ptrho.json` | `v2_pt_rho_output` |
| `calculate_c22deltapt` | `config/calculate_c22deltapt.json` | `c22_delta_pt_output` |
| `calculate_pidptcorrelations` | `config/calculate_pidptcorrelations.json` | `pid_pt_correlations_output` |
| `calculate_flowGfwOmegaXi` | `config/calculate_flowGfwOmegaXi.json` | Fixed O2 axes in the macro |
| `calculate_flowPbpbPikp` | `config/calculate_flowPbpbPikp.json` | `flowPbpbPikp_output` |
| `calculate_ptspectra` | `config/calculate_ptspectra.json` | `pt_spectra_output` |
| `calculate_pid_v2_rp_gap_variance` | `config/calculate_pid_v2_rp_gap_variance.json` | `pid_v2_rp_gap_variance_output` |
| `calculate_pid_charged_sc` | `config/calculate_pid_charged_sc.json` | `pid_charged_sc_output` |

Each file independently contains `selection`,
`centrality_from_impact_parameter`, and `bootstrap`, plus its own output
section where applicable. Edit the file for the task you are running;
changes to pT ranges, eta cuts, centrality conversion or bootstrap seed do
not affect other tasks. Existing parameter values were preserved when the
shared configuration was split.

Direct macro calls can still pass an explicit analysis JSON path.
`run_parallel.sh` defaults to `../config/<macro>.json`, and
the supplied Condor configurations set `ANALYSIS_JSON` to
`$REPO_DIR/config/$MACRO.json`. Both retain
support for a custom analysis JSON. Each macro with configurable output
requires its own output section, while unrelated output sections are optional.

`v2_pt_rho_output.qa_axes` controls `hCent/hPt/hPhi/hEta` independently of
the analysis axes. `pid_pt_correlations_output` controls strict pT/eta
boundaries, centrality bins, and bootstrap subsamples for
`calculate_pidptcorrelations.cpp`. Every axis uses one of these two forms:

```json
{"binning": "uniform", "bins": 300, "min": 0.0, "max": 3.0}
{"binning": "variable", "edges": [0.0, 0.2, 0.5, 1.0, 3.0]}
```

## Structure

- `script/` contains the ROOT analysis macros, merge macro, and local and Condor launchers.
- `script/input/` contains the AMPT and Hydro input-list generators for local files and EOS. The scripts resolve their default JSON output relative to this checkout.
- `script/condor/` contains the worker and submit templates copied into each Condor run.
- `include/` contains the analysis configuration, streaming reader, selection, correlation and merge helpers.
- `dataFrame/` contains the particle and event types, input-list reader, and bundled JSON parser.
- `config/` contains analysis settings and input lists. Condor job settings are under `config/condor/`.
- `external/o2physics/` contains the bundled ROOT-only flow dependencies and license.
- `test/` contains ROOT verification macros.
- `results/` contains untracked local ROOT output, logs, and shard lists. Existing downstream paths under `script/` may be local symlinks to these results.

The flow eta gap and mean-pT eta interval are independent. Species-specific
pT ranges are also independent, even where their current defaults are equal.
