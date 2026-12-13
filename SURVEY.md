# Novelty survey: cl-photonic (working name)

Date: 2026-12-13 · Step 2 of the daily routine (step-by-step test run), plan approved by "the Phoeron" Colin J.E. Lupton <thephoeron@protonmail.com>
Author: Claude

## Summary

**This is a metadata survey, not a full-text one.** It matched library names, descriptions and a handful of READMEs, and grepped three closely related release archives. A feature buried inside a larger library under another name could be missed.

Within that limit, **I found no Common Lisp library that simulates linear-optical or photonic quantum circuits, models programmable interferometers, or computes matrix permanents or hafnians.** Every CL quantum library I found works with qubits:

- **quilc and qvm** (Rigetti; in both dists): a qubit compiler and simulator. Their release archives contain no permanent, hafnian, boson, photon, interferometer, beam splitter or Fock-state code; the only text hits were a licence file and one unrelated scheduling file.
- **magicl** (in both dists): dense linear algebra, with optional BLAS, LAPACK and Expokit back ends. No permanent or hafnian in its source.
- **cl-quantum** (GitHub, Gap1512), **quant_clq** (GitHub, panadestein) and **QuantumLisp** (GitHub, fwcd): small qubit-gate simulators or interpreters; none mentions photonics.
- **open-blackfire** (GitHub, thephoeron, MIT, 2022): Colin's own "vendor-agnostic Quantum Computing framework for Common Lisp". Its `blackfire.lisp` is a 6-line package stub; I couldn't read its `quantum-cloud/` folder (refused to the page reader). I found nothing photonic in what I could read, but I didn't see all of it.
- **protocol-phi** (Ultralisp, thephoeron, 2022): Colin's own "generic interface for defining virtual quantum systems for OPEN-BLACKFIRE". Release archive `thephoeron-protocol-phi-20220325144109` (MD5 ok, read, deleted): generic functions for qubit gates (Pauli, CNOT, U, unitary over a quantum register, adjoint and controlled functors). Qubit-only; nothing photonic.

Outside CL, the idea is well established: Perceval (Quandela), Piquasso, Lightworks (Aegiq), BosonSampling.jl (Julia) and SOQCS all simulate linear-optical circuits. None of them is in Lisp, and I didn't read any of them beyond search-result titles and abstracts.

**Verdict: novel in Common Lisp (by metadata), with established prior art in other languages, as the pitch expected.**

## What was searched

- **Quickdocs** (covers Quicklisp 2026-11-29), by name and description: `permanent`, `quantum`, `optics`, `unitary`, `photon`. Only `quantum` returned anything: rpcq and qvm.
- **Ultralisp website search** (rerun at 12:02 UTC after Colin added ultralisp.org to the allowlist; the first attempt was refused): photonic, photon, optics, "linear optics", boson, "boson sampling", permanent, hafnian, interferometer, "beam splitter", fock, hong-ou-mandel, "quantum walk", clements, unitary, quantum; and `package:"…"` for permanent, hafnian, beam-splitter, interferometer, haar-random-unitary, clements-decomposition, unitary. Single words returned nothing photonic. Multi-word queries match on either word, so they returned unrelated libraries (statistics, linear programming, web servers). `quantum` and `unitary` returned only qvm, magicl, mnas-graph (a graph library), and Colin's own open-blackfire and protocol-phi. Every `package:"…"` query returned nothing. A sanity check, `package:"alexandria"`, returned only alexandria-plus, so I can't confirm that this syntax searches exported symbols rather than package names; plain-word searches do return individual symbols with their docstrings, so symbol names and docs were covered that way. Ultralisp's `systems.txt` (dist 20261209015000) was also grepped, as before.
- **Dist indexes** (`systems.txt` and `releases.txt`) for Quicklisp 2026-11-29 and Ultralisp 20261209015000, grepped for photon, optic, boson, permanent, hafnian, interfero, fock, quantum, qubit, quil, qvm, unitary, magicl, beam and walk. Hits: magicl, quilc and its subsystems, qvm and its subsystems, coalton's `quil-coalton`, opticl (image processing, unrelated), and unrelated "walk" and "beam" matches.
- **Release archives read** (from beta.quicklisp.org, each MD5-checked against `releases.txt`, extracted into its own new empty folder, grepped, then deleted, never loaded): `magicl-v0.11.0` (MD5 ok), `qvm-20260101-git` (MD5 ok), `quilc-20260101-git` (MD5 ok). Later, after the Ultralisp rerun: `thephoeron-protocol-phi-20220325144109` from dist.ultralisp.org (MD5 ok).
- **GitHub search API: failed.** Every repository search, including one retry, returned HTTP 502 (a server error, not a refusal). I used web searches limited to github.com instead.
- **Web searches:** "common lisp" with boson sampling, linear optics and photonic simulator; "common lisp" with matrix permanent, Ryser and Glynn; site:github.com "Common Lisp" with photon, boson, permanent and quantum optics.
- **READMEs read** (through the page reader or a repository aggregator): open-blackfire, cl-quantum, quant_clq, QuantumLisp. Some came from stored copies whose date the reader didn't give.

## Dist hits worth noting

- **magicl**: the natural place for a permanent in CL, and it has none. If the library later wants BLAS speed for the non-permanent parts, magicl is the candidate (the pitch's open design choice).
- **quilc / qvm**: qubit-only. quilc's chip library describes qubit topologies, not optical meshes.
- **opticl**: image processing; the name match is a coincidence.

## GitHub hits worth noting

- **open-blackfire** (Colin's own): a stub framework meant to be vendor-agnostic. It isn't prior art for the simulator, but it could be a home for it, as a photonic back end. That's a design question for Colin, raised in the pitch.
- **cl-quantum, quant_clq, QuantumLisp**: qubit simulators, small, apparently inactive (QuantumLisp last pushed 2018, quant_clq 2024; cl-quantum's date not shown).

## Other-language prior art (not read beyond titles and abstracts)

- **Perceval** (Python; Quantum journal)
- **Piquasso** (Python; arXiv:2403.04006)
- **Lightworks** (Python; PyPI)
- **BosonSampling.jl** (Julia; Quantum 8, 1378 (2024), arXiv:2212.09537)
- **SOQCS** (GitHub; language not checked)

None of these is used as a model in the pitch; the pitch is built on QuiX's published hardware and the primary literature. A Rosetta Code task, "Determinant and permanent", came up in the permanent search; I didn't check whether it has a CL entry, and a code snippet wouldn't be a library.

## Demand

Not assessed this run, beyond the fact that five maintained photonic simulators exist in other languages.

## Naming check

Not run. `photonic` and `cl-photonic` don't appear in either dist's `systems.txt`; GitHub names unchecked.

## What this changes in the pitch

- Adds a prior-art note to the status line: novel in CL by metadata; established in other languages.
- Adds BosonSampling.jl and SOQCS to the list of other-language simulators.
- Raises open-blackfire as a possible home, for Colin to decide.

## Limitations

- Metadata only: names, descriptions and a few READMEs. A permanent or an interferometer model inside a larger maths or physics library under another name would be missed.
- Ultralisp's `package:"…"` syntax may search package names, not exported symbols (unconfirmed); plain-word searches covered symbol names and docstrings.
- GitHub code and repository search wasn't run (HTTP 502); web search over github.com is a much weaker substitute.
- open-blackfire's `quantum-cloud/` folder wasn't read.

## Verdict

**Novel in Common Lisp** as far as a metadata survey can tell: no CL photonic simulator, interferometer model, permanent or hafnian found. **Prior art exists in other languages**, so the pitch's novelty claim is "first in CL", not "first anywhere". Confidence is moderate, lowered mainly by the failed GitHub search. The Ultralisp rerun (after Colin added ultralisp.org) found nothing new beyond protocol-phi, which is qubit-only.
