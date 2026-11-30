# M3 structure fixtures

The mmCIF files are real entries, trimmed, so a test that passes against them is a test
against what the RCSB actually serves. The one exception is `predictions/`, which is
synthetic and says so below; nothing else here is invented.

| File | Entry | What it is | Trimming |
| --- | --- | --- | --- |
| `1YDX.cif` | [1YDX](https://www.rcsb.org/structure/1YDX) | Type-I restriction-modification S subunit, *M. genitalium*. Apo: the entry binds nothing. | Header only. It exists so the collector has a file to fetch; no geometry is read from it. |
| `7P6Z.cif` | [7P6Z](https://www.rcsb.org/structure/7P6Z) | *M. pneumoniae* ribosome. Supplies two ribosomal-protein entities. | Header only, as above. |
| `6MU0.cif` | [6MU0](https://www.rcsb.org/structure/6MU0) | Probable ribose-5-phosphate isomerase B, *M. genitalium* G37, 1.1 Å, with ribose-5-phosphate (`5RP`) bound. The holo case issue #14 turns on. | Atoms within 12 Å of the ligand, waters dropped. 344 atoms of 1,447. |

`6MU0_1` is a real hit for `fig|243273.25.peg.463` in `runs/mgen_G37`: 100% identity over full
coverage. The pocket M3 reads from it — Asp10, His11, Thr12 and the rest of the lining —
is RpiB's active site, so the expected result in `tests/test_m3_pockets.py` is checkable
against the literature rather than against our own output.

## Regenerating `6MU0.cif`

A 12 Å shell is enough for a 4.5 Å contact cutoff and keeps the fixture small. To rebuild it:

```python
from math import sqrt
from s2f.m3_fold.mmcif import read_atoms

payload = open("6MU0.cif", "rb").read()          # from https://files.rcsb.org/download/6MU0.cif
atoms = [a for a in read_atoms(payload) if a.has_coordinates and a.comp_id != "HOH"]
ligand = [a for a in atoms if a.comp_id == "5RP"]
near = lambda a: min(sqrt((a.x - l.x) ** 2 + (a.y - l.y) ** 2 + (a.z - l.z) ** 2) for l in ligand)
keep = {(a.chain, a.seq_id, a.auth_seq_id) for a in atoms if near(a) <= 12.0}
```

then write the kept atoms back as an `_atom_site` loop, with the `_struct_asym` loop that
says which chains belong to which entity. The trimmed file keeps author numbering, so the
residue numbers in the tests are the ones the PDB entry uses.

## What these fixtures cannot test

They are single-model, single-conformer excerpts. Alternate locations, multiple models and
assembly generation are untested here, and a structure whose site spans a crystallographic
symmetry mate would need the full entry.

## `predictions/` — synthetic, and deliberately so

`predictions/fig_243273.25.peg.777_predicted.pdb` **is not a real prediction.** It is a
generated CA-only backbone with a hand-written pLDDT profile, used by `--dry-run --predict`
and by `tests/test_m3_predict.py` to exercise the issue-54 path with no backend, no network,
no credentials and no GPU.

It is synthetic on purpose rather than for convenience. Committing a real ESMFold model would
mean committing a file nobody can regenerate without a GPU, and whose pLDDT values we would
then be asserting against without being able to say where they came from. A fixture whose
every number is chosen and explained is more useful for testing a *gate* than a real model
whose numbers we cannot justify.

| | |
| --- | --- |
| Sequence | 60 residues, in `sequences/proteins.faa`, for `fig\|243273.25.peg.777` |
| Coverage | 60 of 60 residues modelled, so the coverage check passes |
| Mean pLDDT | 83.32, above the provisional 70 gate |
| Low-confidence | residues 1–4 and 58–60, so the masking path is exercised, not merely present |

The accompanying `.json` supplies the provenance a real backend would report — backend name,
version, seed, mean pLDDT — so the record written in a dry run has the same shape as one from
a real run.

`fig|243273.25.peg.777` exists in `fixtures/report.fixture.json` for this purpose: it is
selected by triage and has no PDB hit, no AFDB model and no UniProt cross-reference. Before
it was added, every selected protein in the fixture had a reusable structure, which is not a
situation this pipeline will often meet and made the prediction path untestable end to end.

What this fixture cannot test: real folding, PAE, multi-chain models, and whether any
particular backend's CLI contract matches `local_esmfold_predictor`. That last one is checked
against the real tool or not at all.
