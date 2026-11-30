# M3 — Structures and pockets

**Scope:** give every selected protein a usable structure and at least one defined pocket, or mark it undockable.

## Inputs

`proteins[]` where `triage.selected` is true, plus their `xrefs`.

## Outputs

- `structures[]`: feature_id, `source` (pdb | afdb | predicted), accession or job ID, path under `runs/<id>/structures/`, `confidence` (mean pLDDT, PAE summary, or experimental resolution), `holo_template` (PDB ID + ligand if one aligned), `pockets[]` (id, residues, score, method, `aligned_to_known_site` bool), `usable_for_docking` (bool + reason).
- `analyses[]` entries for anything computed here (normal modes, electrostatics).

## Tools

| Need | Pick |
| --- | --- |
| Existing structures | **Reuse PDB / AlphaFold DB from M2 first** — only fold what has nothing |
| Prediction | Wired: local ESMFold-style CLI via `--predict` (see below). Planned: **BV-BRC Protein Structure Prediction** (Boltz-2, OpenFold 3, Chai-1, ESMFold, ESMFold2, AlphaFold 2 — web/CLI/API); ESMFold or Boltz-2 locally on ANL GPUs for throughput |
| Cleanup | PDBFixer (missing atoms, hydrogens), PDB2PQR (protonation), OpenBabel or Meeko (PDBQT for Vina) |
| Pockets | **P2Rank** (fast, ML-based) and/or fpocket; align the holo template with US-align or TM-align to transfer its ligand site |
| Optional biophysics | ProDy normal modes (flexibility), APBS for electrostatic surface — both cheap, both go in `analyses[]` |

## Pockets (issue #14)

The primary method needs no external tool and no network, because the evidence is already in
hand. M2 names the ligands and metals bound in every qualifying PDB entry, and M3 downloads
that entry's coordinates, so the site is read out of the file M3 already has: the residues of
*our* entity's chains within **4.5 Å** of the named component's atoms.

| Rule | Why |
| --- | --- |
| Only the components M2 named define a site | M2 already dropped waters, cryoprotectants and glycans (`classify_components`). M3 re-filters nothing by name. |
| At least 3 lining residues | Fewer is a surface brush, not a pocket. |
| Only our entity's chains line it | An entry can hold dozens of chains; a ligand bound to a neighbour is not our homolog's site. Chains come from `_struct_asym`. |
| A metal site is a site, flagged `cofactor_required` | pitfalls #2. A predicted model will not contain the Mg²⁺ or Zn²⁺, so M4 must be told the site is incomplete rather than dock into a hole. |
| A drug-like ligand outranks a metal | Both mark a real site; only the ligand shows the site takes a drug-sized molecule. |
| A ubiquitous cofactor is its own kind, `component_kind: "cofactor"` | ADP, FAD, NAD, heme and the like mark real, well-defined sites — but the site belongs to the cofactor. A hit there competes with it, and the host's own enzymes have the same site, so selectivity is the first question asked of the result. Ranked below a plain ligand and above a metal. The list is `COFACTOR_COMPONENTS` in `pockets.py`. |
| Reject a pocket whose own residues are poorly modelled | A pocket in a low-confidence region is not a pocket. Mean pLDDT over the pocket's residues, not the model's global mean. Only applied to AlphaFold models, where `B_iso_or_equiv` holds pLDDT; in an experimental entry the same column is a B-factor and no confidence is claimed. |

**The template M3 collects is the one it reads the site from.** M2 records the best
qualifying hit *and* the best hit that binds something (`flags.holo_template`); these are
often not the same entry. M3 prefers the holo one, because a site to transfer is worth more
than the last points of sequence identity (pitfalls #2), and records the swap and its
`identity_drop` in `template_preference`. On `runs/mgen_G37` this is the difference between
14 and 41 of 50 selected proteins having anything to transfer.

**No site is invented.** A site is only ever read from the entry that binds the component, so
no superposition is involved and `aligned_to_known_site` is true exactly when the collected
structure *is* that entry. A protein whose homolog binds nothing gets no pocket and a stated
reason — uncovered, not "no pocket exists", the distinction issue #90 draws. Those proteins
are what a detector such as P2Rank is for; `find_pockets` is where it plugs in, discovered on
`PATH` like M2's annotation providers rather than required.

### How far this reaches

Measured on the two genomes run so far, over the 50 selected proteins each, with
`python scripts/pocket_coverage_report.py runs/<id> --organism '<genus species>'`:

| | *M. genitalium* G37 | *K. pneumoniae* HS11286 |
| --- | ---: | ---: |
| Holo template found | 41 (82%) | 49 (98%) |
| …site of a non-cofactor ligand | 15 | 36 |
| …site of a ubiquitous cofactor | 3 | 12 |
| …metal only | 23 | 1 |
| No holo template (all have an apo hit) | 9 | 1 |
| Median template identity | 79% | 96% |
| Templates from outside the query genus | 9 of 41 | 36 of 49 |

HS11286 is the case the method was supposed to struggle with: its own proteins are largely
not in the PDB. It does better than G37 anyway, because *E. coli* supplies 31 of its 49
templates — and at near-identical orthology, median 96%, so the transfer is sound rather
than a stretch. G37 has its own entries and still does worse, with nearly half its sites
defined by a bare metal.

The lesson is that pocket yield tracks **how well-studied the clade is**, not whether the
genome itself has been solved. An organism with no model-organism relative is therefore
still the untested case, and it is what the P2Rank route is for.

## Prediction (issue #54)

`collect.py` ends with a `prediction_required` record for every selected protein it found no
existing PDB or AFDB structure for. That record names a gap and stops. `--predict` fills it.

    python -m s2f.m3_fold --run runs/<id> --predict
    python -m s2f.m3_fold --run runs/<id> --dry-run --predict     # offline, no GPU

**Prediction is opt-in.** M3 collecting structures must not quietly start predicting them
because a gap appeared: a predicted model is weaker evidence than an experimental one, and a
run that silently mixes the two is a run whose coverage figure means nothing. Without
`--predict`, a gap stays a declared gap.

**Nothing that already has a structure is ever predicted.** `plan_predictions` is the only
place that decides what is eligible, it accepts only `prediction_required` records, and it is
tested directly. This is the guarantee that makes the coverage numbers comparable between
runs.

**A backend is discovered, never assumed.** `available_backend()` looks for `esmfold` or
`esm-fold` on PATH and returns None when neither is there, the same contract
`receptor.available_tool` keeps. A machine with nothing installed reports that it predicted
nothing and why — it does not fail, and it does not record a failure. "We could not try" and
"we tried and it did not work" are different claims, and `run.json` keeps them apart:

| Outcome | `collection_status` | `usable_for_docking` |
| --- | --- | --- |
| Model predicted and gated | `predicted` | `true` or `false` |
| Backend ran and failed | `prediction_failed` | `null` — the gate never ran |
| No backend installed | `prediction_required` | `null`, plus `prediction.attempted: false` |

That `null` matters. A failed prediction is not a model judged unusable, and collapsing the
two would reproduce exactly the "not run reads as zero" defect #90 was filed about.

### How often this actually fires

Measured on `runs/mgen_G37`, 542 proteins, reusing the run's own M2 evidence:

| | |
| --- | --- |
| Reusable experimental structure (PDB) | 336 |
| AlphaFold DB model | 163 |
| **Nothing to reuse** | **43** (8%) |

All 43 are proteins with **no UniProt cross-reference**, out of 66 such proteins in the run.
That is the whole story: AlphaFold DB is keyed on UniProt and covers it comprehensively, so a
protein that reaches UniProt almost always has a model waiting. Prediction is for the ones
that do not.

**On this genome, none of the 43 are in the selected top 50**, so `--predict` would do nothing
on the default run. That is not an argument that the path is unnecessary — it is a statement
of where it becomes necessary:

- sequence-only and viral input (#94, #95), where there is no BV-BRC annotation and so often
  no UniProt xref at all;
- novel or poorly-studied genomes, where the hypothetical-protein fraction is high;
- any run whose triage promotes uncharacterized proteins, which M2's `annotation_gap` weight
  is explicitly designed to do.

The honest summary for *M. genitalium* G37 is that its structural coverage is already 92%
without predicting anything, and prediction is insurance against the genomes where that is
not true. Re-measure this on a less-studied organism before treating the figure as general.

### The gate for a predicted model

Predicted models reuse the pLDDT reasoning of the AFDB gate, with two differences that are
the reason `_assess_predicted` exists separately rather than calling the AFDB path.

**Coverage means something else here.** The model was built from the query sequence itself,
so coverage is not a homology measurement — it can only detect a backend that returned a
truncated or partial model. It is therefore held to a stricter default, `0.90` against the
AFDB route's `0.80`. A backend returning half a protein at pLDDT 95 would otherwise look
like one of the best models in the run.

**Mean pLDDT is computed when the backend does not report one**, from the per-residue values
in the coordinates, and `observed.mean_plddt_source` records which happened. A backend that
reports no summary confidence is still gated rather than waved through.

Low-confidence residues are recorded as masked ranges **in the model's own numbering**, and
the coordinate file is never rewritten. A mask that renumbers residues makes every pocket and
every docking result downstream refer to the wrong positions.

Coordinates are read from mmCIF or PDB, sniffed by content: AlphaFold DB serves mmCIF, while
ESMFold and the BV-BRC service write PDB with pLDDT in the B-factor column. The PDB reader
uses the format's fixed columns rather than splitting on whitespace, because adjacent
coordinate fields run together as soon as one is wide enough — routine, not pathological.

### What is recorded

Every attempt writes `prediction`: backend, version, parameters, seed, job id, UTC timestamp
and elapsed seconds — successes and failures alike. A coordinate file whose origin cannot be
reconstructed is not evidence. `run.json` gains a `prediction` block with the counts, the
failures with reasons, and `still_without_structure`, so a run says plainly which proteins it
never managed to give a structure to.

### Not done here

Pocket search on a predicted model. #14 reads a site from a holo template, and a prediction
has none, so a predicted record carries `pockets: []` rather than an invented site. Finding
sites on apo and predicted structures is P2Rank's job and is still open. PAE is not retrieved
from any backend yet, and the record says so rather than leaving the field blank.

## Receptors and search boxes (issue #14, part B)

Two of the three things M4 needs can be produced exactly, with nothing installed:

- **The receptor.** Our entity's polymer chains, first model, no waters, no ligands, no
  hydrogens, written as PDB. The bound components stay in the collected structure file,
  which is never modified — docking into a site that still holds its ligand finds the ligand.
- **The search box**, per pocket, drawn round the site's *own* atoms (the lining residues and
  the bound component together) with 4 Å of padding and a 16 Å floor on each axis. A fixed
  cube at the pocket centre is the usual shortcut, and it either clips an elongated site or
  spends the search on empty volume. A Vina config is written beside it; M3 runs no docking.

**The PDBQT is the part that cannot be faked.** Assigning atom types and adding the polar
hydrogens Vina needs is what Meeko, OpenBabel and PDB2PQR exist for, and a homemade
substitute that merely parses is a receptor that docks and lies about it. So:

| `receptor.fidelity` | When | What M4 should do |
| --- | --- | --- |
| `full` | a preparation tool was on `PATH` (`mk_prepare_receptor.py`, then `obabel`) | use it |
| `pdb_only` | no tool, the default | prepare it yourself; M3 wrote no PDBQT rather than approximating one |
| `reduced` | `--pdbqt-fallback` was passed | smoke test only, never a reported result |
| `none` | no polymer atoms could be read | nothing to dock |

`--pdbqt-fallback` turns on the built-in converter adapted from Ping Hu's
`bacteria_structure_docking.py`: AutoDock atom types, no added hydrogens, zero partial
charges. Every record it writes says so. `--no-receptors` skips this step entirely.

Receptors are prepared only for structures that passed the quality gate. Preparing one M3
has already called unusable would hand M4 something to dock that M3 said not to.

## Steps

1. `collect_existing()` — copy or download PDB/AFDB structures; prefer experimental, prefer holo.
2. `predict_missing()` — built (#54), opt-in behind `--predict`: one job per protein, recording backend, version, seed, job id and runtime for every attempt.
3. `quality_gate()` — mean pLDDT and per-region confidence; trim or mask low-confidence tails; if the whole model is poor, set `usable_for_docking: false`.
4. `find_pockets()` — read the holo template's own site (above). P2Rank for the rest, and superposition for a site held in an entry other than the collected one, are not built yet.
5. `prep_receptors()` — receptor PDB and search box per pocket, always; PDBQT where a
   preparation tool exists (above). Protonation and PDB2PQR are not built yet.

## Acceptance checks

- Every selected protein has a structure record or an explicit `usable_for_docking: false` with a reason.
- A protein with no existing structure is predicted, or carries a reason it was not:
  a named backend failure, or no backend installed. It is never silently dropped, and
  `usable_for_docking` stays `null` in both cases, because the gate did not run.
- An existing PDB or AFDB structure is never resubmitted for prediction.
- `--dry-run --predict` exercises the whole prediction path with no network, no
  credentials and no GPU.
- Pocket residues are written out, not just a score — M4 needs a box or residue list. Each
  residue carries chain and author numbering, because a bare residue number is ambiguous
  once an entry has more than one chain.
- A protein with no pocket says which case it fell into, in `pocket_search.reason`.
- 50 proteins complete within one working session; log wall-clock per protein.

## Pitfalls

- **Missing cofactors.** Predicted models have no Mg²⁺, Zn²⁺, heme or nucleotide. If the homolog's site needs one, the pocket is incomplete: mark it, and prefer aligning to a holo template.
- **Membrane proteins** fold and dock badly. Use the M2 membrane flag; deprioritize rather than silently including them.
- A pocket in a low-confidence or disordered region is not a pocket. Gate on local confidence, not just the global mean.
- Do not re-fold something AlphaFold DB already has. `plan_predictions` enforces this;
  it is not left to the caller to remember.
- **A truncated model is not a bad model, and both are not a failed prediction.** All
  three look alike if only the mean pLDDT is checked. Coverage separates the first,
  and a `null` `usable_for_docking` separates the third.

## Kickoff prompt

> Read `00-architecture.md` and `03-m3-fold.md`. Implement `s2f/m3_fold`: collect existing structures, predict only the gaps via the BV-BRC structure service (or local ESMFold), apply the confidence gate, run P2Rank pockets, transfer holo-template sites by superposition, and prepare receptors for AutoDock Vina. Write the `structures` section exactly as specified, including `usable_for_docking` reasons. `--dry-run` from fixtures.
