# Supplemental movies

Both MP4 files render saved nonlinear C trajectories from the conservative equal-mass chain. They use N=643, j=5, L=648, g=0.0001 and g=0.01, the full nonlinear velocity-Verlet integrator, primary step 0.1, and an initial mean core speed of 0.003. The injected kinetic energies differ because the two equilibrium profiles have different collective inertias. Each source trajectory contains 801 saved frames from reduced time tau=0 to 4000 at interval 5. Each movie selects 201 of those frames, at 18 frames per playback second. Rendering performs no new numerical time integration and imposes no harmonic-mode motion.

## Movie S1 — Five discommensurations along the full straight chain

**File:** `five_solitons_straight_chain.mp4` (1920 × 1080 pixels).

Each weak/strong view shows all 643 particles and five tracked cores along a straight segment of length 648 substrate periods. The underlying twisted periodic boundary is retained; this is a straight display of the periodic chain, not an open-boundary simulation. Every particle has its actual horizontal coordinate x=n+u modulo L. Green ticks mark fixed substrate minima; five colored tags follow half-integer roots at physical centers X=c+level. Separate normalized topological bond-density curves reveal the discommensurations. Their heights are diagnostic graphics and are not transverse particle displacements.

Horizontal displacements are not magnified. The lower core traces use explicitly different vertical ranges. At g=0.0001 the pattern advances by approximately 12 substrate periods, whereas at g=0.01 its cores remain in bounded oscillation over the observed interval, with maximum absolute displacement approximately 0.177243 period.

**Canonical original:** `runs/stage04_multisoliton_movie/five_solitons_straight_chain.mp4` in `Codes/FK_Chain`. The original `movie_metadata.json`, `provenance.json`, `audit.json`, and `inputs/source_motion_results.json` specify frame mapping, display conventions, and input checksums. The movie audit independently extracts all displayed cores from the saved profiles.

## Movie S2 — Local registry during collective motion

**File:** `collective_motion_weak_vs_strong.mp4` (1280 × 860 pixels).

Local registry views compare the same two trajectories with the normalized substrate display potential U/g=1−cos(2πx). Horizontal positions are actual integrated coordinates. Display heights and red bars project scalar positions graphically; they do not represent a second displacement coordinate, director orientation, or calculated three-dimensional smectic texture. The fixed physical windows have different, labeled widths. No horizontal displacement magnification is applied.

**Canonical original:** `runs/interpretation_visuals/motion/collective_motion_weak_vs_strong.mp4`. Original `movie_metadata.json`, `registry_snapshot_metadata.json`, and `visual_manifest.json` retain source hashes and rendering conventions.

## Interpretation and units

- The displayed time is tau=t sqrt(K/m), not laboratory seconds. MP4 playback duration is a presentation choice.
- The two experiments have matched initial mean core speed, not matched injected energy, and fixed separate values of g. There is no g ramp, thermostat, external force, or damping.
- A finite kick that produces translation does not establish an exact zero gap, a vanishing static depinning threshold, or a minimum migration barrier. A separate intermediate-coupling trajectory in Fig. S1 travels despite a resolved positive small-amplitude gap.
- Bounded motion over the finite window is an observed response, not an excitation-lifetime measurement. No decay rate or thermal melting criterion is inferred.
- The structural coordinates belong to the effective longitudinal mechanical model. The movies do not directly simulate a three-dimensional liquid crystal or random aerogel.

## Shared source trajectory checksums

The two movies use the same archived NPZ inputs:

| Case | SHA-256 |
|---|---|
| `N643_jp5_g0d0001_base.npz` | `580659f57936305e1f1142eb06175a86d452041a20caaf1dfdef98a993ba83ac` |
| `N643_jp5_g0d01_base.npz` | `7982a81c1dc8e26dd5eb9a6081cd39700c0e4cebdbf829d92dc4873a8f08f8f1` |

Re-encoding a movie can change its output checksum while preserving its input coordinates and frame mapping. Input, metadata, and packaged output checksums should therefore be retained separately.
