# Polarization correction for XFEL stills: geometry, conventions, and LCLS before/after 2020

This note explains the polarization correction applied to integrated intensities. It covers the angles and vectors it uses, the conventions of dxtbx, DIALS and PRIME, and why LCLS hard X-ray data changed in 2020. Every number in the worked example comes from one real reflection of run 47 of LCLS experiment mfxl1013621 (CXIDB 246, photosystem II): frame `r47_2148`, Miller index (−32, 56, 124).

## 1. The lab frame and the detector axes

dxtbx and DIALS use one laboratory frame:

```
  x : horizontal
  y : up
  z : pointing back toward the X-ray source  (so the beam travels along −z)
```

Diagrams here are drawn standing at the crystal, looking at the detector, with the beam going into the screen (⊗). From there, +x points right and +y points up.

**Fast and slow axes.** A detector image is stored row after row:

```
  memory:  [row 0: pixel 0, 1, 2, ... 2559][row 1: pixel 0, 1, 2, ... 2559][row 2: ...
            fast: the next number is the next pixel along the row
            slow: you move down one row only every 2,560 numbers
```

"Fast" and "slow" come from memory order, not physics. Which lab direction each points in depends only on how the detector is mounted.

The run-47 detector (one panel, 2,560 × 2,560 pixels of 0.1328 mm, 199.9 mm from the crystal) has:

```
  fast axis = ( 1.000,  0.000, −0.001)   → lab horizontal, pointing right
  slow axis = ( 0.000, −1.000, −0.004)   → lab vertical,   pointing down
```

So, seen from the crystal, the image reads like a page: pixel (0,0) is top-left, fast runs left to right and slow runs top to bottom.

```
            seen from the crystal, beam going INTO the screen

  pixel (0,0)
     ┌───────────────── fast → (column grows to the right) ────────────────┐
     │                                                                      │
  s  │                                                                      │
  l  │                                ⊗  beam centre                        │
  o  │                                   row 1278, column 1283             │
  w  │                                                                      │
  ↓  │ ★  spot (−32, 56, 124)                                               │
     │    row 1780, column 15                                               │
     │                                                                      │
     └──────────────────────────────────────────────────────────────────────┘
                                                              pixel (2559,2559)
```

**Legacy pickles store spots as (slow, fast).** cctbx.xfel / ConstructFrame integration pickles store `mapped_predictions` as (slow, fast) pixel coordinates. The writer reverses `xyzcal.px` with `[1::-1]` at
`serialtbx/util/construct_frame.py:140`. The shared PRIME read boundary
(`prime/postrefine/geometry.py:read_geometry`) names these explicitly:

| Stored value | Geometry field | Units |
|---|---|---|
| `mapped_predictions[0]` component 0 | `pred_slow_px` | pixels |
| `mapped_predictions[0]` component 1 | `pred_fast_px` | pixels |
| `ybeam` | `beam_slow_mm` | mm |
| `xbeam` | `beam_fast_mm` | mm |
| `beam_s0`, `s1_vec[0]` | `s0`, `s1` | Å⁻¹, lab frame |

The writer assigns `xbeam,ybeam` directly from `Panel.get_beam_centre(s0)`
at line 69 in (fast, slow) order. DIALS `xyzcal.px` is (fast, slow, scan).
The read boundary handles each order once. Predictions and beam centre serve
only the geometry diagnostic; post-refinement uses the stored rays.

Previously PRIME subtracted a fast beam component from a slow prediction and
vice versa. It also compared detector coordinates with lab coordinates in Txy.
The current post-refinement path uses neither subtraction. The stored pickle
format is unchanged. Older standalone tools retain their old arithmetic; they
have not been converted to this boundary.

## 2. The scattering angle 2θ: how far the ray is bent

Side view, with the beam going left to right:

```
                                                detector
                                                   │
                                                   │ ★  spot
                               scattered ray   ╱   │  ↑
                                          ╱        │  │ 181.1 mm
                                     ╱             │  │ (beam centre to spot)
                                ╱   2θ ≈ 42°       │  │
  X-rays  ──────────────────● crystal ─────────────⊙  ↓  beam centre
                            │←──── 199.9 mm ──────→│
```

- 2θ is the angle between the incoming beam and the scattered ray.
- On a flat detector square to the beam, tan 2θ = 181.1 / 199.9, which gives 2θ ≈ 42.2°. The exact value from the beam vectors (§4) is 42.16°. The value PRIME computes from the unit cell and Miller index is 42.2°.
- Spots near the beam centre have small 2θ (low resolution). Spots near the edge have large 2θ (high resolution); this detector reaches about 50° at its corners.

**Why it is called 2θ.** In Bragg's picture the X-rays reflect off lattice planes like light off a mirror, hitting them at angle θ. A mirror bends a ray by twice the angle of incidence, so the total bend is 2θ.

```
                     ╲ incoming        outgoing ╱
                      ╲  θ            θ        ╱
          ═════════════╲══ lattice planes ════╱═══════   spacing d
                   total bend away from the original direction = 2θ
```

Bragg's law gives the plane spacing: λ = 2d sin θ. With λ = 1.3168 Å and θ = 21.08°, d = 1.83 Å.

## 3. The azimuth φ: which direction around the beam

Front view, from the crystal, with the beam going into the screen:

```
                         ⊗  beam centre
                        ╱│
                      ╱  │
          168.3 mm  ╱    │  66.8 mm down (slow axis)
            left  ╱      │
                ╱ 68.4°  │   ← azimuth, measured from the downward vertical
              ╱          │
            ★ ─ ─ ─ ─ ─ ─┘

   tan φ = 168.3 / 66.8  →  φ = 68.4°;   distance from beam centre = √(66.8² + 168.3²) = 181.1 mm
```

The diagram shows physical offsets paired with the correct centre components;
its 68.4° is measured from downward vertical. PRIME now measures the signed
azimuth from lab horizontal using the transverse components of `s1`:
`phi = atan2(s1_vertical, s1_horizontal)`. For this spot it is approximately
−158.4°; its folded angle `alpha` is about 21.6°. The old pixel expression gave
about 68.5° because it used the slow axis and mismatched beam-centre components.

2θ says how far from the centre a spot is (which ring it lies on). φ says where on that ring it sits, like the hand of a clock. They are independent: every spot on one ring has the same 2θ and a different φ.

## 4. The beam vectors s0 and s1

- **s0** is the incoming beam. It points along the beam, and its length is 1/λ.
- **s1** is the diffracted beam. It points from the crystal to the spot, and its length is also 1/λ (scattering does not change the wavelength).

The values stored in the run-47 pickle for this spot (`beam_s0`, `s1_vec`), in Å⁻¹:

```
  s0 = ( 0.000,  0.000, −0.7594)        |s0| = 0.7594 = 1/λ  (λ = 1.3168 Å)
  s1 = (−0.474, −0.188, −0.563)         |s1| = 0.7594
  ŝ1 = s1/|s1| = (−0.624, −0.247, −0.741)
```

Read ŝ1 component by component:
- −0.624 in x: to the left;
- −0.247 in y: a little down;
- −0.741 in z: downstream, toward the detector.

That is the same spot as in §3: 168.3 mm left and 66.8 mm down.

```
                                                 detector
                                                    │ ★
                                        s1      ╱   │
                                           ╱        │
                                      ╱   2θ        │
   X-rays ───────────● crystal ────────── s0 ──────→⊙
                     (both arrows start at the crystal; both have length 1/λ)
```

What the two vectors give:

```
  cos 2θ = ŝ0 · ŝ1 = 0.741               →  2θ = 42.16°
  q = s1 − s0 = (−0.474, −0.188, +0.197)   (the scattering vector, i.e. the reciprocal-lattice point)
  |q| = 0.546 Å⁻¹ = 1/d                  →  d = 1.83 Å
```

Vectors are better than (row, column) because they are real lab directions. They do not depend on how the detector is mounted, which way its rows run, whether it is tilted, or how many panels it has.

## 5. The polarization factor

X-rays from an undulator are almost completely linearly polarized: the electric field oscillates along one direction **e**, at right angles to the beam. Each electron then re-radiates like a small antenna along **e**. It sends nothing along **e** and the most at right angles to it. The measured intensity is therefore multiplied by

```
  P = 1 − (e · ŝ1)²                                   (fully polarized)
```

Corrected intensity = measured intensity / P. DIALS stores lp = 1/P for stills, where the Lorentz factor is 1, and multiplies by it.

Written with the two angles, with φ_e the azimuth measured from the field direction:

```
  P = 1 − sin²2θ · cos²φ_e
      └─ size of the effect    └─ which spots get it
```

- At the beam centre, sin²2θ = 0, so no correction is needed.
- At this spot, sin²2θ = 0.451, so the factor can lie anywhere from 0.549 to 1.0 depending on φ.
- Spots in line with the field (φ_e = 0) are dimmed most; spots at right angles (φ_e = 90°) are not dimmed.

**Partly polarized beam (dxtbx/DIALS).** The beam model stores two numbers and a direction:

| dxtbx beam field | meaning |
|---|---|
| `polarization_normal` **n** | the direction the field does **not** point. The field lies at right angles to both **n** and the beam: **e** = ŝ0 × **n**. |
| `polarization_fraction` **p** | the share of the intensity with its field along **e**. 1 = fully polarized; 0.5 = unpolarized. This is the XDS convention. MOSFLM instead uses 0 for unpolarized. |

The factor is then a weighted mix of the two perpendicular field directions:

```
  P = 1 − p·(e·ŝ1)² − (1−p)·(n·ŝ1)²
```

DIALS writes the same thing in another form (`dials/algorithms/integration/corrections.h`, `polarization_correction`, L65–79):

```
  P = (1 − 2p)·(1 − (n·ŝ1)²) + p·(1 + (ŝ0·ŝ1)²)
```

The two are identical because (e·ŝ1)² + (n·ŝ1)² + (ŝ0·ŝ1)² = 1.

**PRIME's deprecated explicit legacy form** (`prime/postrefine/postrefine.py`) uses one number,
`polarization_horizontal_fraction` (hf), for both pickle and DIALS inputs when
`scireview.polarization.model=legacy` is explicitly selected. Prefer the default
vector mode, which uses the beam metadata:

```
  phi = atan2(s1_vertical, s1_horizontal)
  P   = hf     * (sin²phi + cos²phi * cos²2theta)
      + (1-hf) * (cos²phi + sin²phi * cos²2theta)
```

Horizontal is lab +x projected perpendicular to `s0`; vertical completes the
transverse basis. The azimuth therefore does not depend on detector mounting.
The remaining approximation is `2theta` from the unit cell and Miller index,
rather than the stored predicted ray. Unlike vector mode, legacy mode uses hf directly
and does not take the DIALS beam's fractional polarization automatically.

The old run-47 maximum absolute factor difference was 0.002424. With hf=0,
the new maximum is 0.000417 (§7), compared with the beam's p=0.999. These are
absolute factor differences, not relative intensity errors or an acceptance
threshold.

### Worked example: spot (−32, 56, 124)

The field is vertical (after 2020), so **e** = ŝ0 × **n** = (0, −1, 0). Then e·ŝ1 = 0.247, so the ray points only slightly along the field:

| beam setting | n | p | P (divide by this) | DIALS lp = 1/P |
|---|---|---|---|---|
| after 2020 (run 47) | (1,0,0) | 0.999 | **0.938** | 1.066 |
| fully vertical | (1,0,0) | 1.0 | 0.939 | 1.065 |
| unpolarized | any unit normal perpendicular to s0 | 0.5 | 0.775 | 1.291 |
| before 2020 | (0,1,0) | 0.999 | 0.611 | 1.637 |
| fully horizontal | (0,1,0) | 1.0 | 0.611 | 1.637 |

The original pixel-based legacy example gave 0.939 with hf = 0 and 0.610 with the default hf = 1.0. The current legacy calculation uses ray azimuth and retains 2θ from the unit cell.

Assume the wrong plane and this spot is divided by 0.611 instead of 0.938, which makes it 54% too bright. A spot straight above the beam would be wrong the other way. Because the error depends on where the spot falls, equivalent reflections recorded at different places disagree. The error is systematic, so averaging more images does not remove it.

## 6. LCLS hard X-ray polarization before and after 2020

| | before July 2020 | from July 2020 |
|---|---|---|
| source | LCLS-I fixed-gap undulator | hard X-ray undulator (HXU), variable gap |
| electric field | horizontal | vertical |
| dxtbx `polarization_normal` n | (0, 1, 0) | (1, 0, 0) |
| dxtbx `polarization_fraction` p | 0.999 | 0.999 |
| field direction e = ŝ0 × n | (±1, 0, 0) | (0, ±1, 0) |
| spots dimmed most | left and right of the beam | above and below the beam |
| PRIME `polarization_horizontal_fraction`, legacy model, lab horizontal | 1.0 (legacy parameter default) | **0** (legacy parameter default is wrong) |
| s0, s1, 2θ, φ | unchanged | unchanged |

In this comparison the assumed field direction turns by 90°. The detector geometry is held fixed; this does not assert that real beamline geometry was unchanged between eras.

**Where the values come from:**
- **dxtbx's XTC reader applies a date rule.** `dxtbx/format/FormatXTC.py` (L739–742) sets n = (1, 0, 0) for events from July 2020 on, and otherwise leaves the beam default.
- **The default beam is horizontal.** `dxtbx.model.Beam()` gives n = (0, 1, 0), p = 0.999. A non-XTC reader that retains those defaults can mislabel vertically polarized data. Other readers can supply or override beam metadata; the XTC date rule does not establish their behavior.
- **The XTC date rule has no hard/soft-X-ray distinction.** For soft-X-ray or otherwise uncertain beam provenance, validate the actual polarization independently. Override the reader geometry or set PRIME `scireview.polarization.normal` when needed.
- **The fraction 0.999 is a default,** not a measured value, in both eras. Changing it to 0.99 changes P by at most 0.009 in absolute value for valid transverse normals; the relative change depends on scattering direction and can be much larger near P=0. A later fit to equivalent reflections versus azimuth would need to distinguish polarization from scale, partiality and detector effects.
- **The run-47 beam models record n = (1, 0, 0), p = 0.999,** checked in three .expt files.
- **Available legacy metadata.** This build's ConstructFrame writer stores `beam_s0` and `beam_polarization_normal` at lines 58–59 and `s1_vec[0]` at line 133, but no fraction. Older or different writers may omit the vectors: inspect the actual keys rather than infer their presence from the event date. This code inspection does not establish the first historical writer version containing them.

## 7. Check on run 47

The original B5 check used `check_b5_polarization.py`. The slow/fast validation
matches the same allowed `.refl`/`.expt` products by Miller index and compares
factors with 1/lp. Here are the hf=0 results (vertical polarization), with the
DIALS p=0.999 beam model held fixed:

| Frame | Old max absolute difference | Old mean | New max | New mean |
|---|---:|---:|---:|---:|
| r47_2148 | 0.002424100 | 0.000772215 | 0.000416567 | 0.000146483 |
| r47_0001 | 0.002424035 | 0.000810670 | 0.000416658 | 0.000151628 |

For hf=1 (the retained legacy parameter default), new max/mean differences are
0.416151/0.146337 on r47_2148 and 0.416241/0.151477 on r47_0001.
That legacy setting remains inappropriate for the recorded vertical polarization;
the default vector model instead uses the recorded beam metadata.
Vector factors remain bit-identical before/after on both frames and the five
frozen regression frames. No pass threshold is assigned to legacy differences.

## 8. Pitfalls checklist

1. **Correcting twice.** If DIALS lp was applied upstream, keep PRIME's `flag_LP_correction=False`. The frozen run-47 protocol does exactly this.
2. **The default vector model uses stored beam metadata.** The deprecated `polarization_horizontal_fraction` applies to intensity correction only in explicit `model=legacy`. Its retained default hf=1 assumes lab-horizontal polarization; run-47's vertical beam requires hf=0 for the legacy approximation. Prefer vector mode.
3. **Explicit legacy correction also applies to DIALS input when LP is on.** Preflight warns when stored beam metadata contradicts the configured legacy horizontal fraction; it does not change that fraction. This warning is limited to explicit legacy mode. The optional `check_consistency` guard still compares hf with the stored plane in either model.
4. **Non-XTC readers and soft X-ray runs can carry the wrong stored direction** (§6).
5. **Ray azimuth removes detector-axis dependence**, but legacy 2θ still comes from the unit cell. Vector mode uses the stored predicted ray throughout.
6. **Old pickles without vectors are rejected in every mode**, including LP off. Reprocess with current DIALS or wait for a separate converter tool; there is no pixel fallback.

## 9. Default vector correction and compatibility

The default is now `scireview.polarization.model=vector`. This reverses PR #4's
opt-in decision after validation of the geometry and exact vector-factor parity.
With `flag_LP_correction=True` (the library default), merged intensities can
change from the former legacy default. The frozen run-47 protocol has LP off
and retains its output-identity requirement. This is a default-policy change,
not a change to the vector polarization formula.

With `.fraction=None`, DIALS input reads the fraction from its `.expt` beam.
Supported converter pickles store no fraction, so they use **0.999**, dxtbx's
own default, and log its source as **default**. It is not a measured fraction.
An explicit `scireview.polarization.fraction` overrides either source and is
logged as PHIL. `.normal=None` uses the stored normal; setting three components
overrides it and logs the override. No default normal is substituted for
missing metadata. For explicit legacy correction, set `model=legacy` and an
appropriate `polarization_horizontal_fraction`; hf is retained for existing
PHIL files and standalone tools but deprecated for intensity correction.

The `.expt` stem must match the `.refl` stem, or the legacy
`<prefix>_refined_experiments.json` convention can be used. PRIME expects one
experiment per frame input. Use a reflection directory, a `*.refl` glob, a text
list of frame paths, or an individual `.refl` file as `data`. Matching `.expt`
and legacy experiments-JSON companions are excluded from the frame list.

The implementation calls DIALS `lp_correction(s0, normal, fraction, s1)` through
its four-argument stills binding and takes its reciprocal. It neither applies
QE nor adds a rotation Lorentz factor. See `prime/postrefine/polarization.py`,
`resolve` and `factors`, and `prime/postrefine/mod_input.py` for PHIL.

Missing normal metadata must be supplied using `.normal` for vector correction.
Missing `beam_s0` or `s1_vec` requires restoring the actual ray vectors; normal
and fraction alone cannot replace them. Legacy mode and LP off also require
both vectors; neither supplies a fallback. The optional
`.check_consistency=True` retains its semantics in both models: it stops when
the stored plane contradicts the horizontal
fraction; missing stored normals are logged as "cannot verify". The guard uses
the explicit PHIL fraction when supplied, otherwise the .expt fraction. Fractions
below 0.5 reverse the dominant plane; 0.5 is unpolarized and has no dominant
plane to check. When a legacy pickle supplies no fraction and no explicit value
is given, the guard checks the nominal plane implied by its stored normal.

Dataset preflight logs each distinct normal/fraction and its source once,
plus the known timestamp date range (or "unknown"). It warns about the default
normal on known July-2020-or-later data. A warning is a metadata check, not proof
of a particular reader or physical polarization. Frozen run-47 pickles contain
no timestamp, so their input-level date range is reported as unknown.

Keep `flag_LP_correction=False` if DIALS lp has already been applied upstream.
The frozen run-47 protocol remains unchanged. Tests on its two example frames
and the five frozen software-test pickles reproduce DIALS factors exactly in
this build; software parity does not establish broader scientific acceptance.

## References

- Kahn, R., Fourme, R., Gadet, A., Janin, J., Dumas, C. & André, D. (1982). Macromolecular crystallography with synchrotron radiation: photographic data collection and polarization correction. *J. Appl. Cryst.* 15, 330–337. https://doi.org/10.1107/S0021889882012060
- Kabsch, W. (1988). Evaluation of single-crystal X-ray diffraction data from a position-sensitive detector. *J. Appl. Cryst.* 21, 916–924, section "Data correction and scaling" (the XDS fraction convention cited in DIALS `corrections.h`). https://doi.org/10.1107/S0021889888007903
- Code locations for the B5 implementation (branch `codex/prime-b5-polarization`, based on 009dc7a2; DIALS and dxtbx reuse the unchanged build):
  - `dials/algorithms/integration/corrections.h` L52–79;
  - `dxtbx/format/FormatXTC.py` L739–742;
  - `prime/postrefine/postrefine.py` L92–127;
  - `xfel/command_line/cxi_merge.py` L561–580.


## 10. Geometry checks, alpha and positional residuals

Before creating a run directory, PRIME validates every frame through
`read_geometry`. DIALS inputs compare `xyzcal.px` with exact intersections of
stored `s1` with the reflection's assigned detector panel, including tilted
and multi-panel geometry. Maximum radial error must not exceed
`scireview.geometry.max_prediction_error_px=0.1` pixels. Missing panel IDs on
a multi-panel input or inconsistent predictions stop the run.

Legacy pickles lack the detector models needed for that exact check. Their
beam-perpendicular projection and affine map are approximate: **valid tilted
panels and mixed panel-local coordinates can fail the diagnostic**. The defaults
remain `scireview.geometry.max_affine_rms_mm=0.4`,
`max_intercept_error_mm=0.4`, and `legacy_on_failure=stop`. Limits must be finite
and positive. After checking source geometry, explicitly adjust the limits or
set `scireview.geometry.legacy_on_failure=warn` to report failed affine/rank/
intercept checks and continue with the stored rays. This warning mode never
bypasses missing/nonfinite rays, count checks, or forward-ray validation.

Across the seven permitted run-47 inputs, radial RMS is 0.211–0.237 mm and
intercept error is 0.149–0.181 mm. Synthetic swapped/reversed r47_2148 metadata
gives a 0.900 mm intercept error. Residual alone cannot detect permutations;
near-equal centre components can hide a swap. On r47_0001, exact panel
predictions agree but a synthetic 0.410° panel tilt gives 0.421 mm affine RMS.
The legacy defaults therefore establish a convention check for the calibrated
geometry, not a physical validity test for arbitrary detectors.

The `s1` column used here contains stored predicted rays from the integration
model. Txy restrains the trial model toward those predictions; it does not fit
observed centroids. Changing that target is separate work.

`alpha = atan2(abs(s1_vertical), abs(s1_horizontal))` is the angle from lab
horizontal folded into [0, π/2], in radians. Both input routes now produce the
same alpha for the same rays; the previous DIALS path used zero. It affects
partiality only when beam divergence is enabled. The beam-aligned azimuth basis
does not change PRIME's existing model convention `S0=(0,0,-1/wavelength)`;
the model still assumes that incoming lab direction.

Per-reflection **Txy is `|s1 - (A* h + S0)|` in Å⁻¹**, for both input types.
It includes the full three-component ray difference, not only its transverse
part. The aggregate printed `R_xy` is the square root of the sum of squared Txy
values, in Å⁻¹.
`residual_threshold_xy` retains its default value and percent-increase meaning
for the sum of squares (Å⁻²). It is used in sequential (`allparams=False`) step acceptance;
it is inactive for the allparams path. With allparams=True, beam divergence
False and LP off, neither the new Txy nor alpha changes the intensity target.

The low-level partiality function retains its explicit positional arguments
for standalone tools and the frozen partiality oracle. Only callers that
explicitly pass `s1_obs` get vector Txy; there is no coordinate-sum type test.
The main read boundary always requires the vectors. Converting the standalone
tools is separate work.
