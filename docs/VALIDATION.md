# Completed validation scope

CPU validation completed on 23 December 2026 with Python 3.14.4, GCC 15.2 and the pinned CPU environment. All 771 retained original scientific source/build paths retain their original bytes. New public drivers create isolated output and new provenance.

| Validation | Completed result |
|---|---|
| Original C validation | 31 scientific checks; no failures |
| Original equilibrium C contract | 6 checks; no failures |
| Original Python suite | 174 tests run; one optional CUDA test skipped; no failures |
| Package integrity and isolation | 10 checks, including original identities, output-root rejection, immutable-reference extraction/corruption rejection, Git selection and release seal |
| Stage1 baseline | 31 C and 7 analysis checks; original plots regenerated |
| Propagation controls | 3 cases, 51/51 checks |
| Fresh Stage2 full | 204 sectors, 3,847 attempts, 463/463 checks |
| Fresh Stage2 extension | 2 sectors, 20 attempts, 8/8 checks |
| Fresh Stage3 | 556 sectors in 11 groups; all declared sector ranges covered |
| Stage3 import / production / independent audit | 27,687 / 15,293 / 9,687 checks, all passed; final report and seal completed |
| Static density correlations | 177 states, 5,168/5,168 checks; validated decay lengths: 0; no exponent assigned |
| Frozen-equilibrium CPU spectra | 28 states, 756/756 original checks; all 28 archived comparisons passed |
| Fresh pinning campaign | 28 states from 324 original C attempts, 756/756 checks |
| Fresh constrained mean-phase scan | 28 states, 588 points, 1,820/1,820 checks |
| Derived static/dispersion diagnostics | 84/84 checks |
| Analytic and immutable historical controls | 229/229 checks; original historical SHA guard retained |
| Independent final pinning audit | 24,535/24,535 checks across 140 mode files; final report generated |
| Exact-input full motion replay | All 14 cases to reduced time 4000; 50/50 original and 546/546 independent checks |
| Fresh-search to full motion handoff | All 14 cases; 50/50 original and 546/546 independent checks |
| Movie S1 | Original full rendering; 4,465/4,465 independent frame/core checks |
| Movie S2 | Original local-registry renderer completed on fresh C trajectories |
| Separate precision reference | 18 cells at paired decimal precisions; 54/54 checks |
| Paper figures and data | Three main figures regenerated from thirteen accepted CSV tables; three original supplementary vectors retained |

The frozen-input motion comparison covers every saved core track and actual u/v snapshots at the beginning, midpoint and end. The maximum measured difference was exactly zero for these primary arrays. The separate frozen-equilibrium spectral comparison retained signed modes and resolution classifications; its largest signed lowest-eigenvalue difference was 8.72e-14. These are separate comparisons from the fresh multistart route, whose optimizer history and near-soft representatives need not be byte-identical to the archive.

The selected files were checked in a separate Git checkout without depending on the original archive. Original software checks, bounded motion/spectra, immutable controls, figure replotting and table extraction passed there. The final sealed checkout also runs all ten package checks. GitHub CI repeats the bounded workflow; it does not rerun expensive full production campaigns on every push.

`provenance/PUBLIC_VALIDATION.json` records scope, counts and compact output hashes. Bulk new outputs and unsuccessful original optimization attempts remain outside Git. Historical certificates are identified separately and are not reissued as new results.

The dense/banded FP64 CPU comparison covers N=128,643,2701 and retains original residual/orthogonality checks. Its dedicated invocation and observed timings are in the machine-readable validation record. One solve per case/backend, including first-use setup, does not establish a universal speedup or an entire-campaign memory bound.

The original report templates may retain their historical footer dates; new run times are in their provenance. The optional manuscript TeX build was not exercised: original author-review PDFs, editable TeX and supplied support files are retained. Research GPU execution was not validated; the optional CUDA test was skipped. No tolerance, signed-mode classification, global-minimum limitation or unresolved numerical interpretation was relaxed.

The release selection was revised after the author requested removal of the unused fluid reference programme and its duplicate. The full production validation record retains its original source-manifest hash; `provenance/SELECTION_CHANGES.json` links it to the revised 771-path selection. The scientific kernels, configurations and numerical inputs are unchanged. Current package checks and CI verify the revised release.

The reader PDFs were subsequently renamed to journal-neutral paths without changing either file's bytes. `provenance/PUBLICATION_UPDATES.json` records these path changes and the before/after input-manifest hashes. Original full scientific validation records retain their original hashes; all numerical sources and inputs remain unchanged.
