# Spherical-mode network models for antennas

A MATLAB/Python toolbox that turns a full-wave antenna simulation into a **circuit model of the
antenna and the space around it**. The radiated field is expanded in TE/TM spherical modes,
and each dominant mode becomes a port of an N-port S-parameter network. The antenna feed and any
internal load ports (switches, varactors, loads) stay as ordinary circuit ports. The result is a
Touchstone file that a circuit simulator can use like any other component. It reproduces the
antenna's input behaviour and its radiated field in every direction, in both the frequency and
time domains.

This lets you study effects that are hard to set up in a field solver but easy in a circuit
simulator: time-varying loads, nonlinear drivers, transmitter–receiver links at arbitrary
distances and orientations, and arbitrary excitation waveforms. Each run takes seconds instead
of a full-wave re-simulation. The toolbox was developed for the paper *Spherical-Mode Network
Modeling of Antennas: Applications to Direct Antenna Modulation and Ultra-Wideband
Communications* (see [Citing](#citing)).

### What it does

- **Imports full-wave results** from Altair FEKO (near fields, far fields, spherical-mode Q
  coefficients or surface currents), CST Studio Suite and Ansys HFSS (far fields per port), and
  solves designs of the MATLAB_EFIE toolbox with its frequency-domain MoM (currents).
- **Extracts spherical-mode coefficients** by inner-product integration over the sphere. It
  ranks the (l, m, TE/TM) modes by how much power each couples to the feed and keeps the dominant
  ones. The coefficients can also be computed directly from the antenna's surface currents
  (FEKO `.out` current tables, treated as continuous RWG currents), via the reciprocity
  integral with the regular standing waves (`use_currents_method` in the FEKO workflows), or from
  the currents of the frequency-domain MoM of the MATLAB_EFIE toolbox (`mode_coeffs_from_EFIE_currents`).
  Symmetry planes are applied through the modes' parity (so the modes a plane forbids are
  exactly zero and not computed, e.g. a PEC xy plane keeps only TM with l+m odd and TE with l+m even),
  and an infinite ground plane through
  its image currents (the expansion of the antenna and its image, physical above the ground).
- **Builds the spherical-mode network** for single-port antennas, or multi-port antennas with
  internal load ports. It also compares the modal wave impedances with their Chu
  equivalent ladder circuits.
- **Exports to circuit simulators**: Touchstone `.sNp`; rational fits with SPICE netlists (the
  better of `rational` and `rationalfit`; the light-speed delay τ = (a − max|r_port|)/c of the
  mode ports, recorded in the SnP header, is taken out before fitting and put back as matched
  delay lines in the netlist, which is then checked against the data); Python
  scripts that build the Tx–Rx link schematics in **Keysight ADS**, and a builder for the same
  link in **Simulink** (RF Blockset by default, Simscape Electrical optional).
- **Applications included**: on–off-keyed **direct antenna modulation** (a switch on an internal
  load port, driven in the time domain) and **ultra-wideband** pulse transmission (a
  Gaussian-modulated sine) with the radiated field computed in any direction.
- **Validates itself**: scripts compare the circuit models with the full-wave results (input
  impedance, far fields, time-domain radiated fields and OOK waveforms), and regression tests
  cover the special functions, harmonics, rotations and mode extraction.

Typical flow:

```
FEKO / CST / HFSS export, MATLAB_EFIE MoM ─► spherical-mode expansion ─► S-parameter network (.sNp)
                                                                           ├─► rational fit ─► SPICE
                                                                           ├─► Keysight ADS Tx–Rx link
                                                                           └─► Simulink Tx–Rx link / Tx radiated field
```

## Workflow

Which scripts and functions to use at each step. Colours: yellow = import from the EM solver,
green = spherical-mode expansion, S-parameters and rational-fit SPICE, red = ADS,
blue = Simulink, indigo = comparison with the full-wave results, dashed grey = optional.
The same diagrams as one page: [`docs/workflows/workflow_guide.html`](docs/workflows/workflow_guide.html)
(open it in a browser).

![From a full-wave simulation to a network model](docs/workflows/workflow_1_model_from_fullwave.png)

![Build and simulate the link in Keysight ADS](docs/workflows/workflow_2_ads.png)

![Build and simulate the link in Simulink](docs/workflows/workflow_3_simulink.png)

![Compare the circuit models with the full-wave results](docs/workflows/workflow_4_validation.png)

## Repository layout

For an interactive version, open [`docs/repo_tree.html`](docs/repo_tree.html) in a browser (download it first; GitHub shows HTML files as source). It colour-codes every file by workflow stage, using the colours of the block diagrams, and has a search box and per-stage filters.

| Folder | Contents |
|---|---|
| `matlab/workflows/` | Entry-point scripts: mode extraction for FEKO (single port, load ports, Q-only), CST, HFSS and the MATLAB_EFIE MoM (`general_vector_spherical_modes_EFIE`, from its currents); modal impedances; rational fitting; Simulink link, pulse-driven Tx and OOK (`ook/`) simulations |
| `matlab/sphmodes/` | Spherical harmonics, vector spherical waves (`Spherical_Mode_Field_Longitudinal` = r·Λ, `Spherical_Mode_Field_Transverse` = r·Γ), mode-coefficient extraction from fields or currents (`mode_expansion/`) |
| `matlab/bessel_functions/` | Spherical Bessel/Hankel and Riccati–Bessel functions and derivatives |
| `matlab/simulink/` | Simulink Tx–Rx link builder (RF Blockset or Simscape) and Tx radiated-field simulation. Modes as ports of the S-parameters block, or as a state space for any number of modes (see below) |
| `matlab/rotation/` | Vector-field and coordinate rotations |
| `matlab/io/` | Readers for FEKO (`.out` incl. surface currents, `.efe`, `.hfe`, `.ffe`, `.sph`, `.cfx`), TICRA `.sph`, HFSS and CST exports (fields, port and time signals); MATLAB_EFIE MoM currents (`io/efie`); ADS MDF writer and CSV readers (`io/ads`) |
| `matlab/snp/` | Touchstone utilities, causality checks, rational-fit netlist post-processing |
| `matlab/analytic/bicon/` | Analytic biconical-antenna model, incl. conical harmonics (`conical/`) |
| `matlab/plotting/` | Field comparison plots |
| `python/ads/` | Keysight ADS Python-console scripts that build the circuit cells and link schematics |
| `python/hfss/` | HFSS script (`ExportFarFields.py`) that exports the per-port far fields read by the HFSS workflow |
| `mathematica/` | Wolfram Language scripts generating the equation tables in `mathematica/tables/` |
| `validation/` | Comparisons and plots: FEKO vs ADS, CST vs ADS (incl. time domain and OOK), Simulink vs CST/ADS; mode coefficients from FEKO and MATLAB_EFIE currents (`feko_currents/`, `efie_currents/`) |
| `docs/` | Workflow block diagrams (`docs/workflows`) and an interactive repository map (`docs/repo_tree.html`) |
| `tests/` | Verification scripts for the Bessel functions, harmonics, rotations, vector spherical waves (`test_Lambda_Gamma`, `test_recon_maxwell`) mode extraction (`test_mode_coeffs_currents`) and the Simulink link's state-space modes (`test_link_statespace`, no data files needed) |
| `third_party/` | Code by other authors, with original attribution — see `third_party/README.md` |

## Simulink link: any number of modes

RF Blockset's S-parameters block takes at most 65 ports. `build_tx_rx_link_simulink` has `'ModeModel'`:

| `'ModeModel'` | Modes | Ports |
| --- | --- | --- |
| `'sparam'` | every mode a port of the S-parameters block | 65 at most, error above |
| `'statespace'` | one Discrete State-Space block per antenna, transmitting and receiving; the S-parameters block keeps the feed and internal ports | any number |
| `'auto'` (default) | `'sparam'` up to 65 ports, `'statespace'` above | |

- The state space uses that the mode ports are matched: nothing comes back from them to the antenna (`mode_statespace`, one state per pole and
  antenna port). At the same step it is the more accurate of the two, exact for an input that is linear over the step.
- The S-parameters block reads the Touchstone file and uses the reference impedance written there.
- Settings are base-workspace variables: `dt_sim` (step of the solver, the RF blocks and the state space), `rel_tol`, `t_exc`. Change them and
  run again, no rebuild. `'PropDelay', false` (Tx only) leaves out the path delay and the time to simulate it.
- One run gives the field in every direction: `[e, t] = tx_field_from_modes(out, [theta phi; ...])`.
- Keep the excitation, switch edges included, inside the file's band: above its last frequency either model only extrapolates.

## Requirements

- MATLAB (developed on R2025a) with RF Toolbox. Symbolic Math Toolbox for the analytic
  biconical scripts and the optional `'symbolic'` Legendre evaluation; Simulink and RF Blockset for `matlab/simulink` and `validation/simulink` (Simscape Electrical only for
  the optional Simscape variant).
- Keysight ADS with its Python design-environment API, for `python/ads`.
- Ansys HFSS (Electronics Desktop) to export far fields with `python/hfss/ExportFarFields.py`, for the HFSS workflow.
- Wolfram Mathematica only to regenerate `mathematica/tables` (generated tables are included).
- The MATLAB_EFIE toolbox only for importing its MoM currents (`matlab/io/efie`).
- Simulation data from FEKO, CST or HFSS. No simulation data is included in this repository.

## Getting started

1. Clone the repository and, in MATLAB, run `setup` from the repository root (the workflow
   scripts also call it themselves).
2. Open a workflow script in `matlab/workflows/`, edit its **USER SETTINGS** block (location of
   your simulation exports, antenna name, number of modes) and run it. Touchstone files are
   written to `output/SnP/`.
3. Optionally run `generate_rationalfit_spice.m` to produce SPICE netlists. By default
   (`mode_delay = "auto"`) it reads the mode-port delay from the SnP header; set
   `mode_delay = 0` for a netlist without delay lines (needed for the Simulink fit-file mode).
4. In the ADS Python console, run `python/ads/start_console.py` (see `python/ads/README.md`)
   and build the cells and link schematics.

All paths other than those in the USER SETTINGS blocks are relative to the repository, and all
generated files go to `output/`, which is not tracked by git.

## Conventions

Time dependence e^{+jωt}. The radiated field is expanded as

- TM: **E** = √η₀ b Λ⁺, **H** = −b Γ⁺/√η₀
- TE: **E** = √η₀ b Γ⁺, **H** = b Λ⁺/√η₀

with power-normalised real (tesseral) harmonics without the Condon–Shortley phase and
phase-normalised Riccati–Hankel functions ĥ⁺ = ĥ⁽²⁾/j^{ℓ+1}, ĥ⁻ = ĥ⁽¹⁾/(−j)^{ℓ+1}, so the radiated
power is ½ Σ|b|². Λ (`Spherical_Mode_Field_Longitudinal`) carries the radial component and also
has transverse components; Γ (`Spherical_Mode_Field_Transverse`) is purely transverse. The
`prop_dir` argument selects `"+"` (outgoing), `"-"` (incoming), `"0"` (standing, regular at the
origin) or `"-1"` (standing, singular at the origin). `Spherical_Mode_Field` is kept for older
scripts and returns the earlier "jrF" normalisation.

## Citing

If you use this toolbox, please cite the associated paper (see `CITATION.cff`):

D. Schwartz, "Spherical-Mode Network Modeling of Antennas: Applications to Direct Antenna
Modulation and Ultra-Wideband Communications" (not yet published; the reference will be
completed on publication).

## Licence

MIT — see `LICENSE`. Files in `third_party/` keep their own licences.
