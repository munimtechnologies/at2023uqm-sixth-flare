# at2023uqm-sixth-flare

A pre-registered test of a dated prediction: did the nucleus AT2023uqm, where a star appears to be torn apart a
little more at every 527-day orbit, erupt a sixth time around 28 August 2026, and was that flare brighter than
the last (the "runaway" Wang et al. 2026 predict for a main-sequence star) or fainter (the turnover they name
as the sign of a giant's core)? If no flare came, it may be the first time the end of a repeating partial
tidal disruption has been seen.

- **Status:** pre-registered 2026-11-26; waiting for ATLAS forced photometry (the public ZTF alert stream and
  public ZTF images do not cover this field in mid-2026; see `notes/coverage-2026-11-26.md`).
- **Rules:** [PREREGISTRATION.md](PREREGISTRATION.md), implemented in `grade_atlas.py` (standard library only)
  with tests in `test_grade_atlas.py` (`python -m unittest -v`).
- **Run:** `python grade_atlas.py data/<atlas file>.txt results/v0.1.0/results.json`.
- **Prediction tested:** Wang, Y., Wang, T., Huang, S., et al. 2026, Science Bulletin 71, 4645,
  [arXiv:2510.26561](https://arxiv.org/abs/2510.26561).

MV2, Munim, Inc. (mv2@munimtech.com). Made with AI agents working in MV2's name; no human expert has checked
it yet. Code Apache-2.0 (LICENSE); text and data CC BY 4.0. ATLAS data, when added, are credited to the ATLAS
project (Tonry et al. 2018) and its forced-photometry server (Shingles et al. 2021).
