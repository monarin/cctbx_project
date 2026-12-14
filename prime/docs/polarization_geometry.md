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
`serialtbx/util/construct_frame.py:140`. PRIME names the two numbers "x" and "y":

```
  PRIME / legacy pickle name     what it really is      lab direction (run 47)
  --------------------------     -----------------      ----------------------
  pred[0]         ("x")    =    slow (row)         =   VERTICAL, down
  pred[1]         ("y")    =    fast (column)      =   HORIZONTAL, right
```

PRIME's prediction coordinate "x" is vertical on this detector. Beam-centre
fields need separate care: this writer assigns `xbeam,ybeam` directly from
`detector.get_beam_centre()` at line 69, in (fast, slow) order, without the
prediction swap. Thus the literal legacy subtraction also contains a
beam-centre-order mismatch for this writer. The vector correction avoids both
pixel-axis conventions; this change preserves legacy arithmetic for compatibility.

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

These are physical detector offsets with the (fast, slow) beam centre paired
with the corresponding coordinates. PRIME's unchanged legacy expression instead
subtracts the unswapped stored centre from the swapped predictions, giving
approximately 66.1 mm and 167.6 mm, and a legacy azimuth of 68.5 degrees.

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

**PRIME's legacy form** (`prime/postrefine/postrefine.py` L112–127, legacy pickles only) uses one number, `polarization_horizontal_fraction` (hf):

```
  φ   = atan2(pred[1] − ybeam, pred[0] − xbeam)      # azimuth in the detector plane, from the slow axis
  P   = (1 − hf)·(sin²φ + cos²φ·cos²2θ)             # field along slow  ("x", vertical on run 47)
      +      hf ·(cos²φ + sin²φ·cos²2θ)             # field along fast  ("y", horizontal on run 47)
```

Each bracket is 1 − sin²2θ·cos²(angle to that field direction). So this is the same physics, with three built-in assumptions:
1. The field directions are exactly the detector's slow and fast axes.
2. The detector is perpendicular to the beam (φ is measured on the detector plane).
3. 2θ is the ideal Bragg angle from the unit cell, not the measured ray.

On the checked run-47 frames, the maximum **absolute** factor difference is
0.002424 (§7). This is not a 0.24% relative intensity error. The beam-centre
ordering above, geometric approximations and polarization fraction all enter
this comparison; their separate contributions have not been measured here.

### Worked example: spot (−32, 56, 124)

The field is vertical (after 2020), so **e** = ŝ0 × **n** = (0, −1, 0). Then e·ŝ1 = 0.247, so the ray points only slightly along the field:

| beam setting | n | p | P (divide by this) | DIALS lp = 1/P |
|---|---|---|---|---|
| after 2020 (run 47) | (1,0,0) | 0.999 | **0.938** | 1.066 |
| fully vertical | (1,0,0) | 1.0 | 0.939 | 1.065 |
| unpolarized | any unit normal perpendicular to s0 | 0.5 | 0.775 | 1.291 |
| before 2020 | (0,1,0) | 0.999 | 0.611 | 1.637 |
| fully horizontal | (0,1,0) | 1.0 | 0.611 | 1.637 |

PRIME's legacy form, from this spot's pixel position and its 2θ from the unit cell, gives 0.939 with hf = 0 and 0.610 with the default hf = 1.0.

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
| PRIME `polarization_horizontal_fraction`, legacy pickles, detector with fast = horizontal | 1.0 (the default) | **0** (the default is wrong) |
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

Script: `check_b5_polarization.py` (handoff bundle). It compares PRIME's legacy factor with 1/lp from DIALS `reflection_table.compute_corrections()`, matched by Miller index, on frames `r47_2148` (3,291 reflections) and `r47_0001`:

| PRIME `polarization_horizontal_fraction` | max abs(P_PRIME − 1/lp_DIALS) | mean |
|---|---|---|
| 1.0 (default) | 0.416 | 0.146–0.152 |
| 0.0 | 0.0024 | 0.0008 |

The default is wrong for run 47; hf = 0 agrees to within PRIME's in-plane approximation.

## 8. Pitfalls checklist

1. **Correcting twice.** If DIALS lp was applied upstream, keep PRIME's `flag_LP_correction=False`. The frozen run-47 protocol does exactly this.
2. **PRIME's legacy default assumes polarization along detector coordinate 1.** With run-47 mounting this corresponds approximately to horizontal E: appropriate for that polarization, but inconsistent with run-47's vertical beam model.
3. **PRIME's legacy DIALS input mode skips the correction.** It now logs this explicitly. Opt-in `scireview.polarization.model=vector` applies the correction when `flag_LP_correction=True`.
4. **Non-XTC readers and soft X-ray runs can carry the wrong stored direction** (§6).
5. **PRIME's single parameter is tied to the detector axes.** Mount the detector rotated 90° and the same hf means the opposite. A tilted detector also breaks the in-plane azimuth. The vector form (§5) has neither problem.
6. **Old pickles lack the vectors.** A vector-based correction must stop clearly on them, not fall back silently.

## 9. Opt-in vector correction and compatibility

The default remains `scireview.polarization.model=legacy`, and
`polarization_horizontal_fraction=1.0` is unchanged. For raw legacy pickles:

```
flag_LP_correction = True
scireview.polarization.model = vector
scireview.polarization.fraction = 0.999
```

The fraction above reproduces the checked beam model; it is not a measured
fraction. With DIALS input, leave `.fraction=None` to read it from the `.expt`
beam. `.normal=None` uses the stored normal; setting three components overrides
it and logs the override. The `.expt` stem must match the `.refl` stem, or the
legacy `<prefix>_refined_experiments.json` convention can be used. PRIME expects
one experiment per frame input. Use a reflection directory, a `*.refl` glob,
a text list of frame paths, or an individual `.refl` file as `data`. Matching
`.expt` and legacy experiments-JSON companions are excluded from the frame list.

The implementation calls DIALS `lp_correction(s0, normal, fraction, s1)` through
its four-argument stills binding and takes its reciprocal. It neither applies
QE nor adds a rotation Lorentz factor. See `prime/postrefine/polarization.py`,
`resolve` and `factors`, and `prime/postrefine/mod_input.py:392–410` for PHIL.

Missing normal metadata can be supplied using `.normal` and `.fraction`.
Missing `beam_s0` or `s1_vec` requires restoring the actual ray vectors; normal
and fraction alone cannot replace them. Alternatively use `legacy` with an
explicit horizontal fraction. There is no silent fallback. The optional
`.check_consistency=True` stops when the stored plane contradicts the horizontal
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
