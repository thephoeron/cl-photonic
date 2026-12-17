# cl-photonic build plan

This is the implementation plan from [PITCH.md](PITCH.md), laid out as a
hierarchy three levels deep:

1. **Milestones** (`M1`, `M2`, ...): each becomes a GitHub milestone.
2. **Features** (`F1.1`, `F1.2`, ...): each becomes an issue in its milestone.
3. **Tasks** (the bullets under a feature): each becomes a sub-issue of
   that feature's issue. A feature with only one task stays a single issue,
   with no sub-issue.

Each milestone starts only after Colin approves it, as the pitch says. Pitch
step 0 (the novelty survey) is done; see [SURVEY.md](SURVEY.md). Pitch step 9
(the open-blackfire back end) changes open-blackfire, not this repository (D4
below), so it is listed under "Outside this repository" and has no milestone
here.

Every feature's tests use cl-falsify and follow the same evidence standard as
Colin's other public libraries: every exported symbol tested, branch coverage
measured on SBCL with sb-cover, and each test shown able to fail.

## Decisions

Colin decided these on 2026-12-17.

- **D1, the name** (before M1): the library keeps the name `cl-photonic`. The
  pitch's alternatives were `cl-linear-optics`, `interferometry` and
  `cl-boson`.
- **D2, linear algebra** (before M2): pure Common Lisp, with no magicl or
  other foreign libraries in v0.1. Matrices are plain two-dimensional arrays
  of complex double-floats at the API, so magicl can be added later if it is
  ever needed.
- **D3, raw sample records** (before M8): raw sample records are the device
  protocol's main output, and probability tables are computed from them.
  Each record keeps the full occupation of every mode, not a qubit reading.
- **D4, where the open-blackfire adapter lives** (before the open-blackfire
  work): on the open-blackfire side, as a photonic back end. cl-photonic
  does not depend on open-blackfire or protocol-phi.

## M1. Skeleton

### F1.1 System, packages and conditions

- Add `cl-photonic.asd` and the `cl-photonic/tests` system, with Claude as
  `:author`, Colin as `:maintainer`, the MIT licence and a SemVer version.
- Add one package per layer (matrices, meshes, permanents, photons,
  sampling, hardware, devices, reports) and a top-level package.
- Define the library's condition hierarchy.
- Add `docs/` with one stub page per layer.

### F1.2 Test harness

- Load cl-falsify from source in the test system.
- Add one passing test per package so the harness runs end to end.

### F1.3 Continuous integration

- Add the GitHub Actions workflow used across Colin's libraries: the same
  seven Lisps, the most recent binary releases, and only SBCL required to
  pass.
- Add a README table of each implementation, its version and its result.

## M2. Matrices

### F2.1 Complex matrix core

- Represent complex double-float matrices, with specialised arrays where the
  implementation offers them.
- Implement products, adjoints, identity and permutation matrices.

### F2.2 Factorisation and checks

- Implement Householder QR.
- Implement unitarity checks with a stated tolerance.

### F2.3 Haar-random unitaries

- Implement Mezzadri's method on top of QR.
- Test the output distribution statistically, with the significance stated.

## M3. Meshes

### F3.1 Cell conventions

- Model TBS + PS cells, with QuiX's TBS-then-PS cell as the default.
- Make the cell convention selectable.

### F3.2 Clements decomposition

- Compile an N×N unitary to Clements phases.
- Rebuild the unitary from Clements phases, and test the round trip.

### F3.3 Reck decomposition

- Compile an N×N unitary to Reck phases.
- Rebuild the unitary from Reck phases, and test the round trip.

### F3.4 Permutation programming

- Program a permutation as a special case of the decompositions.

## M4. Permanents

### F4.1 Exact permanents

- Implement Ryser's formula with Gray-code ordering.
- Implement Glynn's formula with Gray-code ordering.
- Implement the naive permanent, used only in tests.

### F4.2 Cross-checks and timing

- Test Ryser, Glynn and the naive permanent for agreement on random
  matrices.
- Record a timing table on SBCL, and set the photon count past which the
  library refuses or samples.

## M5. Photons

### F5.1 Fock inputs and detection

- Represent Fock-state inputs and output patterns.
- Compute output probabilities by permanents.
- Model number-resolving and threshold detection.

### F5.2 Loss

- Handle loss exactly by unitary dilation of T to 2N modes and
  marginalising.
- Add the uniform-loss shortcut for mode-independent loss.

### F5.3 Partial distinguishability

- Model internal states through a Gram matrix (Tichy and Shchesnovich).
- Test that an HOM dip's visibility below 1 comes out of the model.

### F5.4 Ancillas, heralding and postselection

- Expose ancilla modes in the mode-level API.
- Support heralding and postselection on detection patterns, with success
  probabilities (needed by the open-blackfire back end).

## M6. Sampling

### F6.1 Exact boson sampling

- Implement Clifford–Clifford sampling.
- Test samples against exact distributions by χ² tests, with the
  significance stated.

### F6.2 Lossy and partially distinguishable sampling

- Choose the sampler method from the literature (pitch step 0 left this
  open), and record the source.
- Implement it, and test it against exact results on small cases.

## M7. Hardware model

### F7.1 Processor descriptions

- Describe a processor: mode count, cell layout, per-element phase
  response, reflectivity errors, thermal crosstalk, facet and propagation
  loss.
- Compute the sub-unitary transfer matrix T for a phase setting.

### F7.2 QuiX presets

- Add the 20-mode Si₃N₄ processor preset from its published figures.
- Add the Alquor 2.0 8-, 20- and 32-mode envelopes.
- Record each preset's source, and mark every unpublished parameter as an
  assumption the user sets.
- Test that the presets reproduce their published loss figures.

### F7.3 Programming under imperfections

- Find phase settings whose T best matches a target U, starting from
  Clements phases and refining locally (a generic method, not QuiX's).

### F7.4 Simulated characterisation

- Simulate coherent-light characterisation with optional shot and detector
  noise, and estimate |T|.
- Compute QuiX's amplitude fidelity exactly as the paper defines it.
- Add optional full complex reconstruction from two-input interference.

## M8. Device protocol

### F8.1 Generic functions

- Define the device protocol: modes, programmable unitaries or meshes, phase
  setting, input injection, detection and characterisation.

### F8.2 Simulated QuiX device

- Implement the protocol for a simulated QuiX device on the M7 hardware
  model, with the detector model set by the user.
- Test that simulation-backed runs match the M5 and M6 results.

### F8.3 Sample records

- Return raw sample records as the protocol's main output (D3), each with the
  detection pattern per mode, the detector model, the device and its phase
  setting, a calibration reference, a timestamp and a simulated-or-live
  flag, and compute probability tables from them.

## M9. Experiments and reports

### F9.1 Ready-made experiments

- Add the HOM dip on any cell.
- Add multi-photon interference across a programmed unitary.
- Add quantum walks.

### F9.2 Reports

- Return probability tables, sample lists and fidelity reports as
  s-expressions.
- Export a phase setting as plain data.

## M10. Docs and first release

### F10.1 Documentation

- Complete `docs/` for every exported symbol.
- Write the README with sources, limits and the "About this library"
  section.
- Run every example in a fresh SBCL.
- Verify the physics references against the papers: those in
  `docs/photons.md` and `src/photons.lisp` (Scheel; Halmos; Tichy;
  Shchesnovich) were cited from memory in M5.

### F10.2 Release readiness

- Confirm full branch coverage, or list each branch not reached with the
  reason.
- Set the release version by SemVer. Colin makes the tag.

## Outside this repository

- **open-blackfire back end** (pitch step 9): maps protocol-phi's qubits onto
  modes through Colin's hyperlattice formalism. It would be planned with
  Colin separately, in open-blackfire, as D4 decides.
- **Live QuiX device**: waits for QuiX's documentation of Alquor 2.0's Python
  interface, which isn't public as far as the survey found.
