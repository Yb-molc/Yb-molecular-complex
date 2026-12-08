# Yb(III) SOCF Toolkit (version 8): what the code does, step by step

This document describes the single-file browser tool (`yb_toolkit_v8.html`, "Yb Molecular Complex Toolkit") that contains two tabs:

1. Crystal-field splitting (SOCF): a spin-orbit-coupled crystal-field model of Yb(III) (4f¹³) built from a CIF, fitted to measured absorption peaks, with optional 4f–5d mixing and E1 + M1 oscillator strengths. Version 8 also shows every level gap, an energy-level diagram, a figure comparing experiment with calculation for every extractable gap, and lets you move donor atoms with the mouse to see how the levels respond (Sections 12 to 15).
2. Oscillator strength: absorption cross section, oscillator strength f₁₂ and FWHM from an absorption spectrum (summarised at the end).

Everything runs locally in the browser in plain JavaScript. Nothing is uploaded.

The method follows Li et al., *Chem. Sci.* 2024, 15, 12451 and its Supplementary Information (SI). Where this code makes its own choice, or differs from the paper, it is stated explicitly (see "Limitations").

---

## 1. Overview of the pipeline

```
CIF ──► Yb + donor atoms ──► point charges ──► crystal-field matrices H_k (k = 1..6)
                                                       │
absorption CSV ──► peak search ──► target energies     │
emission CSV   ──► ground-splitting candidate          ▼
                                       Stage 0: fit <r^k> = a·ρ^k  (H = −ξ l·s + H_CF)
                                       Stage 1: crude rigid-rotation scan (72 orientations)
                                       Stage 2: random charge sampling, <r^k> re-fitted each time
                                       (optional) 4f–5d mixing: E1 + M1 oscillator strengths,
                                                  5d/4f gap matched to a measured f
                                       Stage 3: fine rigid-rotation scan (288 orientations)
                                                       │
                                                       ▼
                       levels, residuals, percent error, spectra overlay, tables, JSON/CSV export
```

---

## 2. Inputs (left panel)

| Panel | Input | Meaning |
|---|---|---|
| 1. Files | CIF | Crystal structure of the complex. |
| | Absorption CSV (x, y) + unit | Two columns. The x unit can be nm, µm, Å, THz, GHz, cm⁻¹, eV or meV. The x values are converted to eV on reading. |
| | Emission CSV (optional) + unit | Same unit choices. Used only to propose the ground-state splitting. |
| | "Load example (thiolfan)" | Loads the 6 donor positions of SI Table S10 and the energies of Table S11. The element assignment (1 Cl, 3 O, 2 S) is a simplification, so results will not match the paper. |
| 2. Structure | Coordination cutoff (Å, default 3.0), Yb atom | Which donors count as the first coordination sphere. |
| 3. Target energies | Peak window (eV), prominence, peaks to skip | Controls the automatic peak search. Default window 1.25–1.50 eV. |
| | E(9,10), E(11,12), E(13,14) − E(1,2) (eV) | The three experimental transition energies. E(11,12) may be left empty. At least two are required, and E(9,10) is mandatory. |
| | Ground splitting E(3,4) − E(1,2) (meV) and checkbox | Optional fit target. |
| | ξ (cm⁻¹, default 2870) | Spin–orbit constant. |
| 4. Fitting stages | Charge sampling (on/off), samples (200), seed (1), sampling range | Stage 2 settings. |
| | Rigid rotation scan (on/off) | Stages 1 and 3. |
| 5. 4f–5d mixing | Calculate E1 + M1 (on/off) | Enables the optics part. |
| | Measured f for E(9,10) | Target for the 5d/4f gap match. Blank means 1×10⁻⁶ (the SI default). |
| | Refractive index n_r (1.406), temperature (300 K) | Used in the strengths and the "with k_BT" column. |
| | ⟨4f\|r\|5d⟩, ⟨4f\|r³\|5d⟩, ⟨4f\|r⁵\|5d⟩ (Å, Å³, Å⁵) | Radial integrals of the odd-parity field. They are inputs, not computed. |
| | 5d crystal field ⟨r²⟩, ⟨r⁴⟩ (Å², Å⁴) | 0 means a degenerate 5d shell. |

Press Run calculation. Progress is shown in the status line.

---

## 3. Step 1: Geometry from the CIF

1. The CIF is parsed for the cell parameters, the symmetry operations and the atom list (labels, element, fractional coordinates, occupancy).
2. The cell parameters are converted to a Cartesian cell matrix.
3. One Yb atom is chosen (the *Yb atom* menu; the first one by default).
4. For every atom of a donor element (O, N, Cl, Br, I, F, S, P), every symmetry operation is applied, the difference to the Yb position is wrapped into the nearest cell, and the 27 neighbouring cell translations (−1, 0, +1 in each direction) are tried.
5. Every image with 0.1 Å < r < cutoff becomes a donor. Duplicates closer than 0.1 Å to an already accepted one are dropped.
6. Donors are sorted by distance. At least three are required.

Each donor is then written in spherical coordinates (R, θ, φ) with Yb at the origin.

A table of donors (label, element, distance) and an interactive 3D view (drag to rotate, wheel to zoom) are shown.

---

## 4. Step 2: Point charges (SI section 1)

- Each donor gets a raw charge −χ/4, where χ is the Pauling electronegativity (O 3.50, Cl 3.16, N 3.04, S 2.58, F 3.98, Br 2.96, I 2.66, P 2.19, C 2.55).
- The set is scaled so that the total charge is −3 e.
- Example for 3 O + 3 Cl: O = −0.526 e, Cl = −0.474 e.

---

## 5. Step 3: Crystal-field matrices

For each rank k = 1…6 and q = −k…k:

A_q^k = K · Σᵢ (−1)^q Qᵢ · C_{−q}^k(θᵢ, φᵢ) / Rᵢ^(k+1), with K = 116140.6 cm⁻¹·Å.

(C_q^k are the Racah-normalised spherical harmonics.) These are combined with the 4f Racah tensor matrix elements ⟨3 m′|C_q^k|3 m⟩ (computed exactly by Gauss–Legendre quadrature) into one complex 7 × 7 matrix H_k per rank, *with ⟨r^k⟩ set to 1*. The full crystal-field Hamiltonian is later

H_CF = Σ_k ⟨r^k⟩ · H_k.

Because H_k is built once per charge set and orientation, changing the radial parameters afterwards is cheap.

---

## 6. Step 4: Hamiltonian and energy levels

1. Basis: 14 functions |m_l, m_s⟩ (m_l = −3…3, m_s = ±½).
2. H = −ξ l·s + H_CF, a 14 × 14 Hermitian matrix. H_CF acts on the spatial part only and is the same for both spin directions.
3. The Hermitian matrix A + iB is embedded in a real symmetric 28 × 28 matrix [[A, −B], [B, A]] and diagonalised with cyclic Jacobi rotations. Every level appears twice.
4. Kramers doublets: the 28 eigenvalues are sorted and each group of four is averaged, giving 7 doublets:
   - (1,2), (3,4), (5,6), (7,8): ground manifold ²F₇/₂
   - (9,10), (11,12), (13,14): excited manifold ²F₅/₂
5. Free-ion check (no crystal field): −1.5 ξ (×8) and +2 ξ (×6).

Quantities derived from the doublets (definitions as in SI Table S13):

| Quantity | Definition |
|---|---|
| Ground splitting | E(3,4) − E(1,2) |
| Excited splitting | E(11,12) − E(9,10) |
| Transition energies | E(9,10), E(11,12), E(13,14) − E(1,2) |
| Excited-band width | E(13,14) − E(9,10) (reported; useful when E(11,12) is not observed) |

---

## 7. Step 5: Radial parameters and the fit

The SI does not give numerical ⟨r^k⟩ values. This tool therefore uses its own parameterisation:

⟨r^k⟩ = a · ρ^k, k = 1…6, with two fit parameters a ∈ [10⁻⁴, 50] and ρ ∈ [0.05, 1.5].

Only even k enter the 4f–4f energies. Odd k enter only the 4f–5d mixing (Section 10).

Cost function. The sum of squared residuals in meV between calculated and measured: each available transition energy (E(9,10), E(11,12), E(13,14), each minus E(1,2)) and, if enabled, the ground splitting. Parameters outside the bounds are penalised.

Optimiser. Nelder–Mead, run from 9 starting points (a₀ ∈ {0.3, 1, 3} × ρ₀ ∈ {0.2, 0.4, 0.6}, up to 400 iterations each); the best is kept.

---

## 8. Step 6: The three fitting stages (SI section 4)

| Stage | What is done | Details in this code |
|---|---|---|
| 0 | Fit a, ρ with the electronegativity charges | 9 Nelder–Mead starts. |
| 1 | Crude rigid-rotation scan at the fitted ⟨r^k⟩ | 72 orientations: φ = 0…330° and θ = 0…150°, both in 30° steps. Energies only. Reports the spread of the percent error. |
| 2 | Random charge sampling, ⟨r^k⟩ re-fitted for each sample (checkbox) | N samples (default 200, seeded generator). For each sample ⟨r^k⟩ is re-fitted starting from the current best (150 Nelder–Mead iterations). Samples whose fit runs into a parameter bound are skipped. If a sample beats the stage-0 cost, it is adopted and a full 9-start fit is repeated with those charges. |
| 3 | Fine rigid-rotation scan | 288 orientations: φ = 0…345°, θ = 0…165°, both in 15° steps. Includes the oscillator strength if optics are enabled. |

Charge sampling rule (SI rule). A charge whose −χ/4 value is ≤ −0.625 e (the carbon reference) is moved toward −1 e by a random fraction of the distance; all others are moved toward 0 e. The set is rescaled so that the total stays −3 e, and a sample is rejected if any charge leaves [−1, 0]. The alternative "Uniform in [−1, 0] e" draws each charge independently. Up to 500 tries are made per sample.

Rotation scan (SI eq. S20, S21). All donor coordinates are rotated together: R_z(φ) first, then R_x(θ). Because a rigid rotation does not change the level energies or the orientation-averaged oscillator strengths, the percent error should be the same for every orientation. The scan is therefore a numerical diagnostic (spread ≈ 0 means the code is consistent), not an optimisation.

Percent error (SI eq. S22): the mean of |calc − expt| / |expt| over all targets (transition energies and ground splitting), in %.

Number of parameters. 2 (a, ρ), plus (number of donors − 1) if the sampled charges were adopted. A warning is shown when the number of targets is not larger than the number of parameters (under-determined), or exceeds it by only one.

---

## 9. Step 7: Peak search (absorption and emission)

Absorption. The spectrum is converted to eV (E = 1239.842 / λ[nm]; E = ν[THz] / 241.79892; E = ν̃[cm⁻¹] / 8065.544; µm, Å, GHz and meV are scaled accordingly) and sorted by energy. Inside the chosen window:

1. a 7-point quadratic smoothing filter is applied (coefficients −2, 3, 6, 7, 6, 3, −2 over 21);
2. the minimum is subtracted;
3. local maxima whose prominence is at least *min. prominence* × (maximum) are kept.

Peaks are listed in order of increasing energy. After skipping the requested number, the first three fill the boxes E(9,10), E(11,12), E(13,14). Clear a box if that line is absent or is a hot band. Default lower limit is 1.25 eV so that lower-energy features (for example a feature near 1.20 eV) are not picked up automatically.

Emission (optional). Peaks are searched within [E(9,10) − 0.25 eV, E(9,10) + 0.03 eV]. The peak nearest to E(9,10) (within 30 meV) is the reference. The highest-energy peak at least 15 meV below it is taken as the lowest-lying line. Their difference is entered as the ground-splitting candidate. At room temperature this may be a vibrational shoulder, so it should be confirmed at low temperature.

---

## 10. Step 8: 4f–5d mixing and oscillator strengths (SI sections 2 and 3)

This part is optional (panel 5). It explains how a parity-forbidden 4f–4f transition gets electric-dipole intensity.

### 10.1 Idea

The odd-k (k = 1, 3, 5) part of the ligand field mixes opposite-parity 5d states into each 4f state (Judd–Ofelt picture). Each perturbed state is

|η_i⟩ = N_i ( |4f_i⟩ + Σ_j c_ij |5d_j⟩ ), with |d_i⟩ = (E_i − H_5d)⁻¹ H_LF |4f_i⟩ (SI eq. S16),

where E_i are the 4f energies from Step 4, H_5d is the 5d Hamiltonian (a constant gap Δ, optionally plus a spin-free crystal field for k = 2, 4; 5d spin–orbit is neglected as in the SI), and N_i = 1/√(1 + Σ|c_ij|²). The 5d admixture is 100·n²/(1 + n²) % (SI eq. S19).

### 10.2 Ingredients

- H_LF: ⟨5d m′ s| H_LF |4f m s⟩ built from A_q^k (k = 1, 3, 5) with the input radial integrals ⟨4f|rᵏ|5d⟩ and the 5d–4f Racah tensor matrix elements.
- Electric dipole: ⟨4f|r_q|5d⟩ with radial factor ⟨4f|r|5d⟩ and q = −1, 0, +1.
- Magnetic dipole: operators l + 2s within the 4f shell (14 × 14).

### 10.3 Strengths (per transition between doublets I → F)

Both members of each Kramers doublet and all three polarisations q are summed (orientation-averaged strength, as in solution or powder):

- E1 = [2 mₑ ΔE n_r / (3 ħ² g₁)] · Σ |⟨η_b| r_q |η_a⟩|², with g₁ = 2 and
 ⟨η_b|r_q|η_a⟩ = N_a N_b ( ⟨4f_b|r_q|d_a⟩ + ⟨d_b|r_q|4f_a⟩ ) (SI eq. S5).
- M1 uses the same prefactor times μ_B² / (e² c²) times Σ |⟨η_b|(l + 2s)|η_a⟩|² (SI eq. S18).
- f = E1 + M1 (no interference term).
- "with k_BT": f · exp(−E_initial / k_BT), with E_initial the energy of the initial doublet above (1,2) and k_BT = 0.695035 cm⁻¹/K × T.

### 10.4 Matching the 5d/4f gap

The only free quantity in H_5d is the gap Δ. It is scanned on a logarithmic grid of 160 points from a lower limit to 9 eV. The lower limit is max(0.72 eV, the value that keeps every 5d level at least 0.05 eV above every 4f level). The Δ for which the (1,2) → (9,10) strength is closest to the target f (measured value, or 1×10⁻⁶ if blank) is selected and refined by bisection. If the best value is at either end of the scan, a warning says the target could not be reached.

### 10.5 Outputs

A table in the layout of SI Table S11 (all (initial → final) pairs among 4 ground and 3 excited doublets), a plot of f versus gap, and a table of the 7 doublet energies with their 5d mixing percentage.

---

## 11. Results shown

- Energy-level plot of the 7 doublets (ground and excited manifolds) next to the spectra.
- All level gaps table and the combined energy-level diagram (Section 12), and the experiment-versus-calculation figure and table (Section 13).
- Structure change and symmetry descent card, and the live level panel next to the 3D structure (Sections 14 and 15).
- Absorption plot with the calculated transitions overlaid as lines.
- Emission plot with detected peaks and the proposed ground splitting.
- Results table: a, ρ, calculated and experimental splittings and transition energies, residuals (meV), charges used, number of targets and parameters, percent error, warnings (residual > 10 meV, a parameter at its bound, too few targets, sampled charges adding free parameters).
- Fitting-stage table: spread of the percent error in the crude and fine rotation scans, and the charge-sampling statistics (samples tried, accepted, skipped at bounds, whether the best sample was adopted).
- Oscillator-strength block (if enabled), as in Section 10.
- Downloads: JSON (donors, charges, parameters, energies, residuals, doublets) and CSV (calculated vs experimental summary).

---

## 12. All level gaps and the energy-level diagram

All gaps. After a calculation, a table lists E(final) − E(initial) for every pair among the 7 doublets (21 pairs). The unit can be meV, cm⁻¹ or eV. The gaps that were used as fit targets (the measured values you entered) are shaded; every other gap is a model prediction. The table can be exported as CSV.

Energy-level diagram. One picture shows the 4 ground doublets at the bottom and the 3 excited doublets above them in the same column, on one meV scale measured from the lowest doublet of each manifold. The large gap between the manifolds (about 1.26 eV) is drawn as an axis break.

- Left brackets give every within-manifold gap in meV: the adjacent gaps, and the wider spans (for example (1,2) to (5,6) and (1,2) to (7,8)).
- A table on the right gives the 12 ground-to-excited gaps in eV.
- Measured values you entered are drawn as purple dashed lines next to the calculated levels.
- Clicking two levels draws an arrow between them and shows the gap in meV, cm⁻¹ and eV. If the start level is not (1,2), a note says that the line is a hot band appearing below the corresponding (1,2) line by the thermal energy of the start level.

---

## 13. Experiment vs calculation: every extractable gap in one figure

This card compares the calculated levels with the levels that can be read from your own spectra, and lists the difference for every gap that can be formed.

Which experimental levels are used.

1. Excited manifold. E(9,10), E(11,12) and E(13,14) are the transition energies from (1,2) that you entered or that the peak search found. The excited gaps follow from them, for example E(13,14) − E(9,10).
2. Ground manifold, (3,4). The ground-splitting value is used (entered by hand, or filled in automatically from the emission spectrum).
3. Ground manifold, (5,6) and (7,8). If an emission spectrum is loaded, the peaks lying below the reference line (the line near E(9,10)) by at least 15 meV are taken in order of decreasing energy as candidates for (3,4), (5,6) and (7,8). These levels are marked as tentative (dashed line and an asterisk), because such peaks can be vibronic side bands. If the ground-splitting value you entered differs from the first emission gap by more than 3 meV, the emission candidates for (5,6) and (7,8) are not used, so that inconsistent values are not mixed.
4. Levels that were not observed are left out.

The figure.

- Left column: calculated levels (blue). Right column: experimental levels (purple, solid for input or absorption values, dashed for emission candidates). The ground manifold is at the bottom and the excited manifold above it, on one meV scale measured from the lowest doublet of each manifold.
- Middle: the difference calculated − experiment in meV for each level, coloured green below 5 meV, amber from 5 to 15 meV and orange above 15 meV. The (1,2) → (9,10) line shows both energies in eV and their difference.
- Both outer sides: the adjacent gaps in meV.

The table.

- It lists every gap that can be formed from the experimental levels: within the ground manifold, within the excited manifold, and between the manifolds. A between-manifold gap from (1,2) uses the absorption energy directly. A gap from another ground level, for example (3,4) → (9,10), is the absorption energy minus the experimental position of that ground level, so it carries the uncertainty of the emission candidate.
- Columns: calculated gap (meV), experimental gap (meV), calculated − experimental (meV and cm⁻¹), and the experimental basis.

Downloads. PNG (twice the screen resolution, white background), SVG, and the table as CSV.

The experimental levels are read when the calculation is run. If you load or change an emission spectrum afterwards, run the calculation again to update the figure.

---

## 14. Structure change and moving atoms with the mouse

This part answers the question "what happens to the levels if one atom moves?" It does not refit anything. The charges and ⟨r^k⟩ (a and ρ) from the last fit stay fixed, and only the donor positions (and, if you choose, one charge scale) change. The crystal-field matrices H_k and the levels are recomputed exactly as in Steps 3 and 4.

Controls in the card "Structure change and symmetry descent":

- Atom(s) to change: one donor, all donors of one element, or all donors.
- Direction: along the Yb–atom bond, or Cartesian x, y, z.
- Displacement: a slider from −0.6 to +0.6 Å.
- Charge of the changed atom(s): 0 to 150 % of the fitted charge.

Mouse dragging in the 3D view:

1. After a calculation, press on a donor atom and drag. Dragging empty space still rotates the view, and the wheel zooms.
2. The drag is converted from the screen plane to a displacement in the molecule frame, using the inverse of the current view rotation. With "Constrain the drag to the Yb–atom bond" switched on, only the component along the Yb–atom direction is kept, so the Yb–atom distance changes and the direction does not. A donor cannot be pulled closer than 1 Å to Yb.
3. The moved positions are stored as a manual geometry. The sliders are applied on top of it. "Reset positions" removes the manual geometry.
4. While dragging, only the levels and the gap table are recomputed (about one eigenvalue problem per frame). When the mouse is released, the symmetry table and the scan below are recomputed too.

Live panel. To the right of the 3D structure, the original levels (grey) and the changed levels (orange) are drawn with the change in meV, followed by a table of six key gaps (original, now, change) and a line such as "Cl1: 1.896 → 2.345 Å". Old positions are drawn in the 3D view as dotted circles with a red dashed line to the new position.

Gap and level changes. The card also gives a table of eight gaps with their changes in meV and cm⁻¹, and a scan from −0.5 to +0.5 Å (21 points) of the change of six gaps for the selected atom and direction. The current displacement is marked by a vertical line.

---

## 15. Symmetry descent

Symmetry descent means following how the point-group symmetry of the donor set is lost when an atom moves. Two things are reported, for the original and the changed structure.

Point group. For a chosen tolerance (0.02 to 0.5 Å, plus your own value), the code tests whether a symmetry operation maps every donor onto another donor of the same element within the tolerance (optionally also requiring equal charges).

1. Candidate axes are built from the donor vectors: single vectors, sums and differences of pairs, cross products of pairs, and sums of triples (up to 12 donors).
2. For each axis, rotations by 2π/n (n = 6, 5, 4, 3, 2) and the mirror plane perpendicular to it are tested. The inversion is tested too.
3. The point group is assigned from the highest rotation axis, the number of perpendicular C2 axes, and the mirror planes: Cs, Ci, Cn, Cnv, Cnh, Dn, Dnh, Dnd, S2n, or "cubic-type" when two axes of order three or higher exist.
4. The count of rotation axes, mirror planes and an inversion centre is printed next to the name.

A real crystal structure usually has no exact symmetry. The table over several tolerances shows how the apparent symmetry changes with tolerance and what remains after the atom is moved.

Crystal-field indicators.

- Rhombicity η: the k = 2 crystal-field tensor T = Σ Qᵢ (3 n n^T − 1) / R³ is diagonalised, with principal values ordered |T_z| ≥ |T_y| ≥ |T_x|, and η = (T_x − T_y) / T_z. η = 0 means axial symmetry. The tilt of the principal axis between the original and changed structure is also given.
- Rotation-invariant strength N_k = ⟨r^k⟩ · sqrt( Σ_q |A_q^k|² / (2k + 1) ) for k = 2, 4, 6, in cm⁻¹. It does not depend on how the axes are chosen.

Individual A_q^k values are not listed, because they depend on the choice of axes. Kramers degeneracy remains for any symmetry (odd electron number), so the doublets never split further. Only the gaps between them change.

---

## 16. Tab 2: Oscillator strength (summary)

Fits a Lorentzian and a Gaussian plus a baseline (linear by default) to one absorption line in frequency space, then:

1. α = −ln(I_out / I_in) / L (log₁₀ absorbance is multiplied by ln 10 first).
2. ν = c/λ. Fit window = peak wavelength ± window (nm).
3. ∫α dω = 2π²·A·γ (Lorentzian, γ = HWHM in Hz) or 2π·A·w·√(π / (4 ln 2)) (Gaussian, w = FWHM).
4. ∫σ dω = ∫α dω / N, with N = concentration (mM) × N_A (1 mM = 1 mol/m³).
5. f₁₂ = [2 ε₀ mₑ c n_r / (π e²)] · ∫σ dω (prefactor 8.4315×10⁴ m⁻² s for n_r = 1.406).

Inputs: solvent (n_r), concentration (mM), path length (cm), peak wavelength (nm), y type (log₁₀ absorbance or −ln T), baseline, window. This tab was checked against a line-by-line port of the user's MATLAB script `analyze_oscillator_strength.m` on synthetic data. The x-axis unit menu in this tab offers nm, eV, cm⁻¹ and THz. The standalone oscillator-strength page (oscillator_strength.html) also accepts µm, Å, GHz, Hz, meV and rad/s.

---

## 17. Limitations and cautions

1. Point-charge model. No covalency, vibronic coupling or charge transfer. Charges are heuristic (−χ/4 scaled to −3 e).
2. Radial parameterisation is this tool's own. ⟨r^k⟩ = a·ρ^k is not from the SI. The fit has two parameters (plus charges if sampled) against three or four targets, so there is almost no redundancy. a and ρ are strongly correlated and have no separate physical meaning.
3. Convention mismatch with the paper. The coefficients and signs used here (including the B_q^k convention) reproduce the paper's tables only partly. The splittings obtained with the paper's own tabulated B_q^k can differ from this code's by roughly 12 %.
4. Radial integrals for 4f–5d are placeholders. Only the combination (radial integrals)⁴ / gap² is constrained by a single measured f. The matched gap and the 5d % cannot be interpreted in absolute terms. If the matched gap sits at the end of the scan, the radial integrals must be changed.
5. Relative E1 strengths are not reproduced. Even with the radial integrals implied by the paper's tables, the strengths of (1,2) → (11,12) and (13,14) do not match SI Table S11. Treat the absolute size of (1,2) → (9,10) as the only quantity to compare with experiment, and compare the others only qualitatively.
6. No 4f–4f E1 without 5d mixing. With the optics switched off, only the energy levels are produced. The magnetic-dipole part alone is about 3–5 % of the measured f₁₂ for the (1,2) → (9,10) line of this type of complex.
7. Rotation scans are diagnostics. A non-zero spread would signal a bug; it does not improve the fit.
8. Room-temperature spectra contain hot bands and broad lines. Low-temperature absorption and emission are needed to assign E(11,12) and to confirm the ground splitting.
9. Solution vs crystal. The CIF is a crystal structure. The absorption spectrum is usually measured in solution, where the first coordination sphere may differ.
10. Structure changes (Sections 14 and 15) show trends only. Charges and ⟨r^k⟩ are held at the fitted values, other atoms do not relax, covalency does not change with distance, and the 5d gap is not recomputed. The 4f–5d part is not repeated for a moved structure.
11. Charges are not distinguished by donor type beyond electronegativity, so ligands that mix anionic and neutral donors (for example phenoxide O and amine N) are described less reliably than a set of similar donors.
12. The spin-orbit constant ξ is a fixed input (2870 cm⁻¹). It is close to the free-ion value and changes only by a few percent with the environment, but it sets the size of the gap between the two manifolds.
13. Experimental ground-manifold levels beyond (3,4) come from emission peaks and are tentative (Section 13). A peak that is really a vibronic side band or a hot band would be assigned to the wrong level, so confirm them at low temperature if the comparison matters.

---

## 18. Reference

- Li et al., *Chem. Sci.* 2024, 15, 12451, and its Supplementary Information (SOCF method, 4f–5d mixing, fitting stages).

## 19. Privacy

All parsing, fitting and plotting runs in the browser. No data leaves the computer.
