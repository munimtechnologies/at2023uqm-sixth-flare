# Pre-registration: did AT2023uqm's sixth flare come, on time and brighter?

Frozen 2026-11-26 (UTC), before any photometry of AT2023uqm taken after 2025-10-12 was fetched or seen.
MV2, Munim, Inc. (mv2@munimtech.com). Made with AI agents working in MV2's name; no human expert has
checked it yet. Text CC BY 4.0, code Apache-2.0.

## 1. The prediction under test

AT2023uqm (ATLAS23txi, ZTF23abikzfr; RA 347.66257, Dec +34.90306 from SIMBAD; host SDSS J231039.01+345410.9,
z = 0.238) is a nucleus that has flared at least five times, every 526.75 +- 0.87 days (observer frame), each
flare double-peaked (rise about 10 d to the first peak, second peak 17-20 d later), and each flare stronger
than the last by a factor of about 1.7 in energy. Wang et al. ("A Star's Death by a Thousand Cuts: The Runaway
Periodic Eruptions of AT2023uqm", Science Bulletin 71 (2026) 4645; arXiv:2510.26561, v3 of 2026-10-09)
interpret it as a star being partially torn apart at each pass, and wrote:

- "The observed period predicts the next outburst (if it occurs) will peak (the first peak) around MJD 61280
  (2026-08-28 UTC)."
- For a main-sequence star, flare strength keeps rising "until its complete disintegration after up to two
  more events"; for a giant, "a giant star's dense core might cause the flare strength to peak and then
  decline", and detecting that turnover "would provide a key discriminant".

As of 2026-11-26 nobody has published whether the sixth flare came (see notes/scoop-check-2026-11-26.md).
The public ZTF alert stream cannot answer it: since 2026-02-06 it carries only fields in the LSST footprint
(ZTF AstroNote 2026-43), and ZTF's public images of this position stop on 2026-04-21 (IRSA, see
notes/coverage-2026-11-26.md). Swift's monitoring of the host stopped on 2026-02-08. The ATLAS survey covers
this sky every few nights, and its forced-photometry server is open to registered users.

## 2. Data (fixed)

ATLAS forced photometry (Tonry et al. 2018; Smith et al. 2020; Shingles et al. 2021) on difference images at
RA 347.66257, Dec +34.90306, both filters (c, o), MJD 59500 to the latest available, as one text file in the
server's standard format. The file is committed unchanged to `data/` before grading.

## 3. Rules (frozen; implemented in grade_atlas.py v0.1.0 with tests)

1. **Cleaning.** Keep exposures with err = 0, duJy > 0, |uJy| <= 1e5, mag5sig >= 17.5, chi/N <= 10, filter c
   or o.
2. **Nightly bins.** Per filter, exposures closer than 0.3 d form one bin; bins need >= 2 exposures; flux is the
   inverse-variance weighted mean.
3. **Baselines and windows (MJD).** flare 4: baseline 60100-60190, search 60200-60290; flare 5: baseline
   60640-60725 (the quiescent interval Wang et al. used), search 60740-60830; flare 6: baseline 61000-61215,
   search 61220-61345. Baseline level = median of nightly fluxes; extra scatter = sqrt(max(0, s^2 - median
   nightly variance)), s = 1.4826 x MAD. Each bin's significance z = (flux - level) / sqrt(err^2 + extra^2).
4. **Detection.** A flare is detected in a search window when at least 3 distinct nights (either filter) have
   z >= 5 with positive excess, starting a run within 40 d. Its onset is the first such night.
5. **Gates.** G0: data reach MJD 61320. G1 (positive controls): flares 4 and 5 are both detected. If G0 or G1
   fails, the outcome is UNGRADABLE.
6. **Amplitude.** The largest inverse-variance mean excess of 3 consecutive nightly bins spanning <= 6 d, in o
   (c if o lacks data in either window). R = amplitude(flare 6) / amplitude(flare 5).
7. **Outcomes.**
   - **FLARE6_SEEN**, with timing **EARLY** (onset < 61250), **ON_SCHEDULE** (61250-61290; the predicted
     onset is about 61270) or **LATE** (> 61290), and brightness **GROWING** (R >= 1.3), **SIMILAR**
     (0.7 <= R < 1.3) or **FAINTER** (R < 0.7).
   - **FLARE6_MISSING**: not detected, while >= 8 nights in 61255-61320 had bins with sigma <= A5/5 (a
     flare-5-sized flare would be >= 5 sigma) and no gap > 12 d across 61260-61315. We then report the 3-sigma
     upper limit on a 3-night amplitude as a fraction of flare 5.
   - **NOT_COVERED** otherwise.

## 4. What each outcome would mean (written now)

- ON_SCHEDULE + GROWING: the runaway goes on as Wang et al. predicted for a main-sequence star, which then
  has at most about one more flare (due near MJD 61807, 2028-02-06, low in the evening sky a month before
  solar conjunction, so hard to observe).
- FAINTER (on time): the turnover Wang et al. named as the key sign of a giant star's core.
- FLARE6_MISSING: the star did not produce a flare-5-sized eruption on schedule: either it was destroyed (the
  end of a repeating partial disruption, never seen before), or its orbit or mass loss changed.
- EARLY/LATE: the clock drifts (a period derivative that the five flares could not measure).

## 5. Limits declared now

- Flare 5's first peak fell in the seasonal gap, so its amplitude may be underestimated, biasing R upward.
- ATLAS photometry of a 19-20 mag nucleus is noisy; the gates test that the method sees the known flares.
- A single survey; no second telescope confirms the result.

## 6. Credit

Wang, Y., Wang, T., Huang, S., et al. 2026 (arXiv:2510.26561); ALeRCE / A. Munoz-Arancibia, TNS AstroNote
2025-120 (flare 5); ATLAS (Tonry et al. 2018, PASP 130, 064505; Shingles et al. 2021, TNS AstroNote 2021-7).
