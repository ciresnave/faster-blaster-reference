# Changelog

All notable changes to this project will be documented in this file.

## [1.0.210] - 2026-05-15

### Fixed - MPFR Config Header Coverage And Direct Tests

- Restored the missing public `precision_config.h` declaration for `fb_mpfr_config_high()` so dedicated callers and focused tests compile through the intended header path instead of relying on local prototypes.
- Restored the missing public `fb_stats.h` declaration for `fb_logistic_regression()` so the base training entry point compiles through the same header boundary as the surrounding `fb_logistic_regression_*` helpers.
- Restored the missing public `fb_stats.h` declarations for the low-level clustering and regression exports `fb_dbscan`, `fb_hierarchical_clustering`, `fb_agglomerative_clustering`, `fb_ridge_regression`, `fb_lasso_regression`, and `fb_elastic_net_regression`, so dedicated callers and focused tests compile through the normal stats header instead of local prototypes.
- Restored the missing public `blas_ieee754.h` declaration for `fb_copysign()` and added the missing direct standard-library includes that header needed when compiled on its own instead of through broader transitive include paths.
- Added direct focused coverage for `fb_mpfr_config_default`, `fb_mpfr_config_custom`, `fb_mpfr_config_high`, `fb_mpfr_config_validate`, and `fb_mpfr_version`, replacing their previous aggregate-only audit credit.
- Added direct focused coverage for `fb_logistic_regression`, `fb_logistic_regression_fit`, `fb_logistic_regression_predict`, and `fb_logistic_regression_predict_proba`, replacing their previous aggregate-only audit credit.
- Added direct focused coverage for the remaining PCA helper trio `fb_pca_destroy`, `fb_pca_incremental_fit`, and `fb_pca_kernel_fit`, replacing their previous aggregate-only audit credit.
- Added direct focused coverage for the clustering singletons `fb_dbscan` and `fb_agglomerative_clustering`, the low-level regression trio `fb_ridge_regression`, `fb_lasso_regression`, `fb_elastic_net_regression`, and the precision helper `fb_gmp_version`, replacing their previous aggregate-only audit credit.
- Added direct focused coverage for the parallel helper quartet `fb_clamp_s`, `fb_clamp_d`, `fb_compress_s`, and `fb_compress_d`, plus the IEEE-754 utility `fb_copysign`, replacing their previous aggregate-only audit credit.
- Added direct focused coverage for the parallel gather trio `fb_gather_s`, `fb_gather_d`, and `fb_gather_i32`, plus the decision-tree lifecycle helpers `fb_decision_tree_destroy` and `fb_decision_tree_prune`, replacing their previous aggregate-only audit credit.
- Restored the missing public `fb_dnn.h` declarations for the direct DNN alias surface `fb_gru_forward`, `fb_flash_attention_forward`, `fb_fused_conv_bias_relu`, and `fb_fused_conv_batchnorm_relu` so dedicated callers and focused tests compile through the intended header boundary instead of aggregate-only wrapper shims.
- Added direct focused coverage for `fb_bspline_eval`, `fb_einsum_d`, `fb_flash_attention_forward`, `fb_flash_attention_backward`, `fb_fused_conv_bias_relu`, `fb_fused_conv_batchnorm_relu`, `fb_gmm_fit`, `fb_gradient_boosting_fit`, `fb_gru_forward`, `fb_gru_backward`, `fb_hierarchical_clustering`, and `fb_histogram_d`, replacing their previous aggregate-only audit credit.
- Revalidated the MPFR config/version slice with targeted Windows builds and refreshed the canonical namespace audit after the new direct tests landed.

## [1.0.209] - 2026-05-10

### Fixed - Complex Double Tridiagonal Apply Header Coverage

- Restored the missing shared `lapack_forward_decls.h` declaration for `zunmtr_` and aligned the exported signature with a read-only `tau` input.
- Corrected the exported `zunmtr_` workspace behavior so it now honors the LAPACK `lwork >= max(1, nw)` contract by using internal temporary buffers instead of treating the caller workspace as `nq*nq + m*n` scratch storage.
- Restored argument validation for `zunmtr_` so invalid `side`, `uplo`, `trans`, and dimension/workspace errors report the expected LAPACK `info` values before the new focused test coverage runs.
- Corrected the mirrored complex-product signs and conjugate-transpose `tau` handling in `zunmtr_ref`, the helper path used by the `zheev*` and `zhegv*` eigenvector drivers, and revalidated that path through the existing `zheevd` vector coverage.

## [1.0.208] - 2026-05-10

### Fixed - Complex Tridiagonal Apply Coverage And Correctness

- Restored the missing shared `lapack_forward_decls.h` declaration for `cunmtr_` and aligned its wrapper signature with the read-only `tau` input used by the underlying reference implementation.
- Corrected the complex reflector arithmetic in `cunmtr_ref` so left- and right-side applications accumulate and apply the Householder vector with the proper conjugation behavior, and so `trans='C'` uses the conjugated `tau` value.
- Added a dedicated `test_cunmtr_basic` executable covering invalid input, quick-return behavior, left-application, right-application, and conjugate-transpose cases so the natural-convention export now has focused validation instead of only indirect driver coverage.
- Kept the `cunmtr` slice on the same public-header path as the neighboring `cung*`, `cunm*`, and `cunmrz` repairs by routing the new test through `blas_reference.h`.

## [1.0.207] - 2026-05-10

### Fixed - Complex RZ Apply Header Coverage

- Restored the missing shared `lapack_forward_decls.h` declaration for `cunmrz_` so the remaining complex-single RZ-application path is exposed through the public LAPACK include surface.
- Removed the last local `cunmrz_` test prototype in favor of `blas_reference.h`, keeping this adjacent unitary-application slice on the same single-source-of-truth declaration path as the earlier `cung*` and `cunm*` repairs.
- Prepared the dedicated `cunmrz` executable for the same focused Windows validation flow used throughout the surrounding header-synchronization work.

## [1.0.206] - 2026-05-10

### Fixed - Complex Householder Apply Header Coverage

- Restored the missing shared `lapack_forward_decls.h` declarations for the complex-single Householder-application routines `cunmbr_`, `cunmlq_`, `cunmql_`, `cunmqr_`, and `cunmr3_`, while normalizing the neighboring `cunmrq_` tests to compile through `blas_reference.h`.
- Removed stale local `cunmqr_`, `cunmrq_`, `cunmr3_`, and already-public `cungtr_` redeclarations from the adjacent computational sources so the shared header remains the single declaration boundary for this unitary-application slice.
- Prepared the focused `cunm*` executable set for direct Windows validation after the header synchronization, alongside the already-repaired `cung*` generator coverage.

## [1.0.205] - 2026-05-10

### Fixed - Complex Unitary Generator Header Coverage

- Restored the missing shared `lapack_forward_decls.h` declarations for `cungbr_` and `cungqr_`, and normalized the already-declared `cungr2_` and `cungrq_` tests to compile through `blas_reference.h` so the public include path remains the single source of truth for this complex-single unitary-generator slice.
- Removed stale local `cungqr_` redeclarations from nearby computational sources and aligned `cungbr_` with a read-only `tau` input so the focused generator tests build cleanly against the shared declarations.
- Revalidated the repaired `cung2l`/`cungl2`/`cunglq`/`cungql` quartet and prepared the adjacent `cungbr`/`cungqr`/`cungr2`/`cungrq` slice for the next focused Windows executable validation pass.

## [1.0.204] - 2026-05-10

### Fixed - Complex Single Header Coverage And GERFS ABI Drift

- Restored the missing shared `lapack_forward_decls.h` declarations for the validated complex-single computational routines `cgelq2_`, `cgelqf_`, `cgeqlf_`, `cgeqp3_`, `cgeqpf_`, `cggbak_`, `cggbal_`, `cgghrd_`, `cggqrf_`, `cggrqf_`, `cggsvp3_`, `chgeqz_`, `chqr_`, `chqr2_`, and `chseqr_` so the public include path matches the implemented exports.
- Added the missing shared `cgerfs_` and `zgerfs_` forward declarations and removed the old struct-based local test prototypes so the dedicated refinement tests compile against the native `_Complex` ABI exported by the library.
- Revalidated the repaired `cgerfs`/`zgerfs`, `cgel*`/`cgeqlf`/`cgeqrf`, `cgeqp3`/`cgeqpf`, `cgg*`, and `ch*` executable slices with focused Windows runs after the header synchronization.

## [1.0.203] - 2026-05-10

### Fixed - Complex Computational Header Coverage For Z Quartets

- Restored the missing public `lapack_forward_decls.h` declarations for the validated complex-double LAPACK computational routines `zgivnm_`, `zpmd_`, `zwilk_`, `zyrfs_`, `zggbak_`, `zggbal_`, `zhgeqz_`, `zhqr_`, `zgghrd_`, `zggrqf_`, `zggqrf_`, `zggsvp3_`, `zgelq2_`, `zgelqf_`, `zgeqlf_`, `zgeqrf_`, `zgebd2_`, `zgebrd_`, `zgeqp3_`, and `zgeqpf_` so the shared public include surface matches the implemented exports.
- Removed the duplicate local test `extern` blocks for the same validated `z*` routines so the dedicated `basic` executables now compile through `blas_reference.h`, keeping the public declarations as the single source of truth.
- Revalidated each repaired quartet with focused Windows executable runs after the header synchronization, including the `zgg*`, `zh*`, `zgel*`/`zgeqlf`/`zgeqrf`, and `zgebd2`/`zgebrd`/`zgeqp3`/`zgeqpf` slices.

## [1.0.202] - 2026-05-01

### Fixed - Packed Indefinite Header Coverage And Build Validation

- Restored the implemented packed-indefinite public declarations in `lapack_computational_reference.h` and synchronized `lapack_forward_decls.h` for the tested `*spcon/*sprfs/*sptrf/*sptri/*sptrs` and `*hpcon/*hprfs/*hptrf/*hptri/*hptrs` routines.
- Removed the local `cherfsx_` qualifier-discard warning by passing mutable helper-call dimensions to the legacy `chemm_` and `chetrs_` ABIs.
- Repaired the currently broken aggregate test sources by restoring the missing `SLANGE`/`DLANGE` helper tests and fixing corrupted `GETRF`/`GEQRF` and `SGTCON` blocks in `test_lapack_computational.c`.

## [1.0.201] - 2026-05-01

### Fixed - Symmetric/Hermitian Indefinite Banded Header Coverage

- Restored the missing public `lapack_computational_reference.h` declarations for the implemented banded-indefinite factorization quartet: `ssbtrf_`/`dsbtrf_`/`chbtrf_`/`zhbtrf_`.
- Synchronized `lapack_forward_decls.h` with the same `*sbtrf_` ABI surface so shared includes match the public computational header.
- Removed the `gerfsx` const-discard warning quartet by passing mutable local dimension variables to the legacy helper ABIs in `sgerfsx_`/`dgerfsx_`/`cgerfsx_`/`zgerfsx_`.

## [1.0.200] - 2026-05-01

### Fixed - Positive-Definite Dense Header Coverage

- Restored the missing public `lapack_computational_reference.h` declarations for the implemented dense positive-definite family: `spocon_`/`dpocon_`/`cpocon_`/`zpocon_`, `spoequ_`/`dpoequ_`/`cpoequ_`/`zpoequ_`, `sporfs_`/`dporfs_`/`cporfs_`/`zporfs_`, `spotrf_`/`dpotrf_`/`cpotrf_`/`zpotrf_`, `spotri_`/`dpotri_`/`cpotri_`/`zpotri_`, and `spotrs_`/`dpotrs_`/`cpotrs_`/`zpotrs_`.
- Synchronized `lapack_forward_decls.h` with the same dense positive-definite ABI surface so shared includes match the public computational header instead of relying on scattered local declarations.
- Removed the duplicate local `potrf_`/`potrs_`, `pocon_`/`poequ_`/`porfs_`, and `potri_` extern blocks from `scalapack_reference.c` so the ScaLAPACK bridge uses the shared declarations as the single source of truth.

## [1.0.199] - 2026-05-01

### Fixed - Positive-Definite Banded Header Coverage

- Restored the missing public `lapack_computational_reference.h` declarations for the implemented positive-definite banded family: `spbcon_`/`dpbcon_`/`cpbcon_`/`zpbcon_`, `spbequ_`/`dpbequ_`/`cpbequ_`/`zpbequ_`, `spbrfs_`/`dpbrfs_`/`cpbrfs_`/`zpbrfs_`, `spbtrf_`/`dpbtrf_`/`cpbtrf_`/`zpbtrf_`, and `spbtrs_`/`dpbtrs_`/`cpbtrs_`/`zpbtrs_`.
- Synchronized `lapack_forward_decls.h` for the same banded-family ABI surface, relying on the existing generated `*pbrfs_` alias block where those declarations were already present.
- Removed the duplicate local `spbtrf_`/`dpbtrf_`/`cpbtrf_`/`zpbtrf_` and `spbtrs_`/`dpbtrs_`/`cpbtrs_`/`zpbtrs_` declarations from `scalapack_reference.c` so the ScaLAPACK bridge uses the shared declarations instead of maintaining a second prototype block.

## [1.0.198] - 2026-05-01

### Fixed - Positive-Definite Packed Header Coverage And Local Prototype Drift

- Restored the missing public `lapack_computational_reference.h` declarations for the implemented positive-definite packed family: `sppcon_`/`dppcon_`/`cppcon_`/`zppcon_`, `sppequ_`/`dppequ_`/`cppequ_`/`zppequ_`, `spprfs_`/`dpprfs_`/`cpprfs_`/`zpprfs_`, `spptrf_`/`dpptrf_`/`cpptrf_`/`zpptrf_`, `spptri_`/`dpptri_`/`cpptri_`/`zpptri_`, and `spptrs_`/`dpptrs_`/`cpptrs_`/`zpptrs_`.
- Synchronized `lapack_forward_decls.h` with the same packed-family declarations so shared includes see the same ABI surface as the public computational header.
- Dropped the redundant local `cpptrs_` and `zpptrs_` externs from `cppcon.c` and `zppcon.c` so those files rely on the shared declarations instead of maintaining their own duplicate prototypes.
- Left the positive-definite tridiagonal TODO block alone because the current real `sptrfs_`/`dptrfs_` implementation and tests in this repo are not the PT-refinement ABI, so that family is not yet safe to expose as a coherent public slice.

## [1.0.197] - 2026-05-01

### Fixed - General-Tridiagonal Header Coverage And Test Warning Noise

- Restored the missing public `lapack_computational_reference.h` declarations for the implemented general-tridiagonal LU family: `sgtcon_`/`dgtcon_`/`cgtcon_`/`zgtcon_`, `sgtrfs_`/`dgtrfs_`/`cgtrfs_`/`zgtrfs_`, `sgttrf_`/`dgttrf_`/`cgttrf_`/`zgttrf_`, and `sgttrs_`/`dgttrs_`/`cgttrs_`/`zgttrs_`.
- Synchronized `lapack_forward_decls.h` with the same general-tridiagonal declarations so shared includes keep seeing the same ABI surface as the public computational header.
- Guarded the fallback `INFINITY`/`NAN` and floating-point classification macros in `complex_math_builtins.h` so Windows test builds stop emitting the recurring UCRT macro-redefinition warnings.
- Kept the slice narrow to a family that already has dedicated `basic` tests in all four precisions and revalidated it with a focused build-and-test pass.

## [1.0.196] - 2026-05-01

### Fixed - General-Banded Header Coverage And Auxiliary Const-Correctness

- Restored the missing public `lapack_computational_reference.h` declarations for the implemented general-banded LU family: `sgbcon_`/`dgbcon_`/`cgbcon_`/`zgbcon_`, `sgbequ_`/`dgbequ_`/`cgbequ_`/`zgbequ_`, `sgbrfs_`/`dgbrfs_`/`cgbrfs_`/`zgbrfs_`, `sgbtrf_`/`dgbtrf_`/`cgbtrf_`/`zgbtrf_`, and `sgbtrs_`/`dgbtrs_`/`cgbtrs_`/`zgbtrs_`.
- Synchronized `lapack_forward_decls.h` with the same general-banded declarations and removed the stale local `gbtrf_`/`gbtrs_` externs from `scalapack_reference.c` so shared includes and ScaLAPACK-adjacent builds use the same banded ABI surface as the public computational header.
- Const-corrected the auxiliary `clacpy_`/`zlacpy_` and `slaset_`/`dlaset_`/`claset_`/`zlaset_` declarations and definitions, then carried the same cleanup through the complex `cgerfs_`/`zgerfs_` signatures and the `zgbtrf_` declaration family so focused rebuilds stop failing on qualifier drift.
- Revalidated the reference library build after the auxiliary signature cleanup and kept the next public-header restoration focused on a family that already has dedicated `basic` test coverage in this repo.

## [1.0.195] - 2026-05-01

### Fixed - Computational Header Coverage For GETF2 Pair

- Restored the missing public `lapack_computational_reference.h` declarations for `sgetf2_` and `dgetf2_` so the implemented unblocked real LU factorization helpers are reachable through the reference library's public computational LAPACK surface.
- Kept the slice narrow to the real pair because only `sgetf2_` and `dgetf2_` are currently implemented and covered by focused tests in this repo.
- Revalidated the dedicated `basic` executable slice for `sgetf2` and `dgetf2` after the header update to confirm the restored declarations compile and preserve current behavior.

## [1.0.194] - 2026-05-01

### Fixed - Computational Header Coverage For GEEQU/GECON Quartets

- Restored the missing public `lapack_computational_reference.h` declarations for `sgeequ_`, `dgeequ_`, `cgeequ_`, `zgeequ_`, `sgecon_`, `dgecon_`, `cgecon_`, and `zgecon_` so the implemented general-matrix equilibration and condition-estimation entry points are available through the reference library's public computational LAPACK surface.
- Removed the redundant local `geequ_` and `gecon_` extern blocks from `scalapack_reference.c` so the public header declarations become the single source of truth for those signatures instead of the stale local copies.
- Revalidated the dedicated `basic` executable slice for `sgeequ`, `dgeequ`, `cgeequ`, `zgeequ`, `sgecon`, `dgecon`, `cgecon`, and `zgecon` after the header update to confirm the restored declarations compile and preserve current behavior.

## [1.0.193] - 2026-04-30

### Fixed - Computational Header Coverage For GETRF Quartet

- Restored the missing public `lapack_computational_reference.h` declarations for `sgetrf_`, `dgetrf_`, `cgetrf_`, and `zgetrf_` so the implemented LU factorization entry points for general matrices are available through the reference library's public computational LAPACK surface.
- Removed the redundant local `getrf_` extern block from `scalapack_reference.c` so the public header declarations become the single source of truth for those signatures during focused rebuilds.
- Revalidated the dedicated `basic` executable slice for `sgetrf`, `dgetrf`, `cgetrf`, and `zgetrf` after the header update to confirm the restored declarations compile and preserve current behavior.

## [1.0.192] - 2026-04-30

### Fixed - Computational Header Coverage For GETRS Quartet

- Restored the missing public `lapack_computational_reference.h` declarations for `sgetrs_`, `dgetrs_`, `cgetrs_`, and `zgetrs_` so the implemented LU-based general matrix triangular-solve entry points are available through the reference library's public computational LAPACK surface.
- Removed the redundant local `getrs_` extern block from `scalapack_reference.c` so the public header declarations become the single source of truth for those signatures during focused rebuilds.
- Revalidated the dedicated `basic` executable slice for `sgetrs`, `dgetrs`, `cgetrs`, and `zgetrs` after the header update to confirm the restored declarations compile and preserve current behavior.

## [1.0.191] - 2026-04-30

### Fixed - Computational Header Coverage For GETRI Quartet

- Restored the missing public `lapack_computational_reference.h` declarations for `sgetri_`, `dgetri_`, `cgetri_`, and `zgetri_` so the implemented LU-based general matrix inversion entry points are available through the reference library's public computational LAPACK surface.
- Removed the redundant local `getri_` extern block from `scalapack_reference.c` so the public header declarations become the single source of truth for those signatures during focused rebuilds.
- Revalidated the dedicated `basic` executable slice for `sgetri`, `dgetri`, `cgetri`, and `zgetri` after the header update to confirm the restored declarations compile and preserve current behavior.

## [1.0.190] - 2026-04-30

### Fixed - Computational Header Coverage And ABI For GEQR2 Pair

- Restored the missing public `lapack_computational_reference.h` declarations for `sgeqr2_` and `dgeqr2_` so the implemented unblocked real QR factorization entry points remain available through the reference library's public computational LAPACK surface.
- Repaired the `sgeqr2_` and `dgeqr2_` implementations and focused tests to use the standard LAPACK `tau` output signature already expected by in-repo callers, eliminating the local ABI drift that previously made the pair unsafe to expose publicly.
- Revalidated the dedicated `basic` executable slice for `sgeqr2` and `dgeqr2` after the ABI and header update to confirm the restored declarations compile and preserve current behavior.

## [1.0.189] - 2026-04-30

### Fixed - Computational Header Coverage For GEQF2 Pair

- Restored the missing public `lapack_computational_reference.h` declarations for `sgeqf2_` and `dgeqf2_` so the implemented unblocked real QR factorization entry points remain available through the reference library's public computational LAPACK surface.
- Revalidated the dedicated `basic` executable slice for `sgeqf2` and `dgeqf2` after the header update to confirm the restored declarations compile and preserve current behavior.

## [1.0.188] - 2026-04-30

### Fixed - Computational Header Coverage For ORGQR/UNGQR Quartet

- Restored the missing public `lapack_computational_reference.h` declarations for `sorgqr_`, `dorgqr_`, `cungqr_`, and `zungqr_` so the implemented QR-based orthogonal/unitary matrix generators are available through the reference library's public computational LAPACK surface.
- Revalidated the dedicated `basic` executable slice for `sorgqr`, `dorgqr`, `cungqr`, and `zungqr` after the header update to confirm the restored declarations compile and preserve current behavior.

## [1.0.187] - 2026-04-30

### Fixed - Computational Header Coverage For GEQPF Quartet

- Restored the missing public `lapack_computational_reference.h` declarations for `sgeqpf_`, `dgeqpf_`, `cgeqpf_`, and `zgeqpf_` so the implemented deprecated pivoted-QR compatibility wrappers remain reachable through the reference library's public computational LAPACK surface.
- Revalidated the dedicated `basic` executable slice for `sgeqpf`, `dgeqpf`, `cgeqpf`, and `zgeqpf` after the header update to confirm the restored declarations compile and preserve current behavior.

## [1.0.186] - 2026-04-30

### Fixed - Computational Header Coverage For GEQP3 Quartet

- Restored the missing public `lapack_computational_reference.h` declarations for `sgeqp3_`, `dgeqp3_`, `cgeqp3_`, and `zgeqp3_` so the implemented QR-with-column-pivoting routines are available through the reference library's public computational LAPACK surface.
- Revalidated the dedicated `basic` executable slice for `sgeqp3`, `dgeqp3`, `cgeqp3`, and `zgeqp3` after the header update to confirm the restored pivoted-QR declarations compile and preserve current behavior.

## [1.0.185] - 2026-04-30

### Fixed - Computational Header Coverage For GEQRF Quartet

- Restored the missing public `lapack_computational_reference.h` declarations for `sgeqrf_`, `dgeqrf_`, `cgeqrf_`, and `zgeqrf_` so the implemented Householder QR factorization routines are available through the reference library's public computational LAPACK surface.
- Revalidated the dedicated `basic` executable slice for `sgeqrf`, `dgeqrf`, `cgeqrf`, and `zgeqrf` after the header update to confirm the restored QR declarations compile and preserve current behavior.

## [1.0.184] - 2026-04-30

### Fixed - Computational Header Coverage For GEHRD Quartet

- Restored the missing public `lapack_computational_reference.h` declarations for `sgehrd_`, `dgehrd_`, `cgehrd_`, and `zgehrd_` so the implemented upper-Hessenberg reduction routines are available through the reference library's public computational LAPACK surface.
- Aligned the matching ScaLAPACK forward declaration for `sgehrd_` with the exported computational signature, then revalidated the dedicated `basic` executable slice for `sgehrd`, `dgehrd`, `cgehrd`, and `zgehrd` after the header update.

## [1.0.183] - 2026-04-30

### Fixed - Computational Header Coverage For GERFS Quartet

- Restored the missing public `lapack_computational_reference.h` declarations for `sgerfs_`, `dgerfs_`, `cgerfs_`, and `zgerfs_` so the implemented iterative-refinement error-estimation helpers for general LU solves are available through the reference library's public computational LAPACK surface.
- Revalidated the dedicated `basic` executable slice for `sgerfs`, `dgerfs`, `cgerfs`, and `zgerfs` after the header update to confirm the exported signatures compile cleanly and preserve current behavior.

## [1.0.182] - 2026-04-30

### Fixed - Computational Header Coverage For TREVC Quartet

- Restored the missing public `lapack_computational_reference.h` declarations for `strevc_`, `dtrevc_`, `ctrevc_`, and `ztrevc_` so the implemented Schur-form eigenvector extraction routines are available through the reference library's public computational LAPACK surface.
- Revalidated the dedicated `basic` executable slice for `strevc`, `dtrevc`, `ctrevc`, and `ztrevc` after the header update to confirm the exported signatures compile cleanly and preserve current behavior.

## [1.0.181] - 2026-04-30

### Fixed - Driver Header Coverage For Complex BDSDC Pair

- Restored the missing public `lapack_drivers_reference.h` declarations for `cbdsdc_` and `zbdsdc_` so the implemented complex divide-and-conquer bidiagonal SVD drivers are available through the reference library's public LAPACK driver surface.
- Revalidated the dedicated `basic` executable slice for `cbdsdc` and `zbdsdc` after the header update to confirm the exported signatures compile cleanly and preserve current behavior.

## [1.0.180] - 2026-04-30

### Fixed - Computational Header Coverage For LASR And BDSQR Sextet

- Restored the missing public `lapack_computational_reference.h` declarations for `slasr_`, `dlasr_`, `sbdsqr_`, `dbdsqr_`, `cbdsqr_`, and `zbdsqr_` so these implemented plane-rotation and bidiagonal-SVD computational routines are available through the reference library's public computational LAPACK surface.
- Revalidated the dedicated `basic` executable slice for `slasr`, `dlasr`, `sbdsqr`, `dbdsqr`, `cbdsqr`, and `zbdsqr` after the header update to confirm the exported signatures compile cleanly and preserve current behavior.

## [1.0.179] - 2026-04-30

### Fixed - Auxiliary Header Coverage For Rotation Helper Sextet

- Restored the missing public `lapack_auxiliary_reference.h` declarations for `clacgv_`, `zlacgv_`, `slas2_`, `dlas2_`, `slar2v_`, and `dlar2v_` so these implemented LAPACK auxiliary helpers are available through the reference library's public auxiliary surface.
- Revalidated the dedicated `basic` executable slice for `clacgv`, `zlacgv`, `slas2`, `dlas2`, `slar2v`, and `dlar2v` after the header update to confirm the exported signatures compile cleanly and preserve current behavior.

## [1.0.178] - 2026-04-30

### Fixed - Computational Header Coverage For LANHS Quartet

- Restored the missing public `lapack_computational_reference.h` declarations for `slanhs_`, `dlanhs_`, `clanhs_`, and `zlanhs_` so the implemented upper Hessenberg matrix norm helpers are available through the reference library's computational LAPACK surface.
- Aligned the `lanhs` public ABI with the existing const-correct ScaLAPACK callers, then revalidated the dedicated `basic` and `v2` `lanhs` executable slice to confirm the updated declarations compile cleanly and preserve current behavior across all four precisions.

## [1.0.177] - 2026-04-30

### Fixed - Auxiliary Header Coverage For LANHE Quartet

- Restored the missing public `lapack_auxiliary_reference.h` declarations for `slanhe_`, `dlanhe_`, `clanhe_`, and `zlanhe_` so the implemented Hermitian matrix norm helpers are available through the reference library's public LAPACK auxiliary surface.
- Aligned the complex `lanhe` public ABI with the existing const-correct ScaLAPACK and bridge call sites, then revalidated the dedicated `basic` and `v2` `lanhe` executable slice to confirm the updated declarations compile cleanly and preserve current behavior across all four precisions.

## [1.0.176] - 2026-04-30

### Fixed - Auxiliary Header Coverage For LANHB Pair

- Restored the missing public `lapack_auxiliary_reference.h` declarations for `clanhb_` and `zlanhb_` so the implemented Hermitian band matrix norm helpers are available through the reference library's public LAPACK auxiliary surface.
- Aligned the `lanhb` public surface with the existing const-correct ScaLAPACK callers and owning implementations, then revalidated the dedicated `basic` and `v2` `lanhb` executable slice to confirm the updated ABI compiles cleanly and preserves current behavior in both complex precisions.

## [1.0.175] - 2026-04-30

### Fixed - Auxiliary Header Coverage For LANST Pair

- Restored the missing public `lapack_auxiliary_reference.h` declarations for `slanst_` and `dlanst_` so the implemented symmetric tridiagonal matrix norm helpers are available through the reference library's public LAPACK auxiliary surface.
- Revalidated the dedicated `basic` and `v2` `lanst` executable slice after the header update to confirm the live exported signatures compile cleanly and preserve existing norm behavior in both real precisions.

## [1.0.174] - 2026-04-30

### Fixed - Auxiliary Header Coverage For LANHP Pair

- Restored the missing public `lapack_auxiliary_reference.h` declarations for `clanhp_` and `zlanhp_` in the matrix-norm section so the implemented Hermitian packed matrix norm helpers are available through the reference library's public LAPACK auxiliary surface.
- Revalidated the full dedicated `basic` and `v2` `lanhp` executable slice after the header update to confirm the exact exported signatures compile cleanly and preserve current behavior for both complex precisions.

## [1.0.173] - 2026-04-29

### Fixed - Auxiliary Header Coverage For LANTP Quartet

- Restored the missing public `lapack_auxiliary_reference.h` declarations for `slantp_`, `dlantp_`, `clantp_`, and `zlantp_` in the matrix-norm section so the implemented triangular packed matrix norm helpers are available through the reference library's public LAPACK auxiliary surface.
- Revalidated the full dedicated `basic` and `v2` `lantp` executable slice after the header update to confirm the exact exported signatures compile cleanly and preserve current behavior across all four precisions.

## [1.0.172] - 2026-04-29

### Fixed - Auxiliary Header Coverage For LANSB Quartet

- Restored the missing public `lapack_auxiliary_reference.h` declarations for `slansb_`, `dlansb_`, `clansb_`, and `zlansb_` in the matrix-norm section so the implemented symmetric band matrix norm helpers are available through the reference library's public LAPACK auxiliary surface.
- Revalidated the full dedicated `basic` and `v2` `lansb` executable slice after the header update to confirm the exact exported signatures compile cleanly and preserve current behavior across all four precisions.

## [1.0.171] - 2026-04-29

### Fixed - Auxiliary Header Coverage For LANTR Quartet

- Restored the missing public `lapack_auxiliary_reference.h` declarations for `slantr_`, `dlantr_`, `clantr_`, and `zlantr_` in the matrix-norm section so the implemented triangular matrix norm helpers are available through the reference library's public LAPACK auxiliary surface.
- Declared the `lantr` quartet with the const-correct selector, shape, and matrix-input qualifiers already used by the implementations and existing ScaLAPACK wrappers, then revalidated the full dedicated `basic` and `v2` `lantr` executable slice after the header update.

## [1.0.170] - 2026-04-29

### Fixed - Auxiliary Header Coverage For LANGT Quartet

- Restored the missing public `lapack_auxiliary_reference.h` declarations for `slangt_`, `dlangt_`, `clangt_`, and `zlangt_` in the matrix-norm section so the implemented tridiagonal matrix norm helpers are available through the reference library's public LAPACK auxiliary surface.
- Revalidated the full dedicated `basic` and `v2` `langt` executable slice after the header update to confirm the exact exported signatures compile cleanly and preserve current behavior across all four precisions.

## [1.0.169] - 2026-04-29

### Fixed - Auxiliary Header Coverage For LANGB Quartet

- Restored the missing public `lapack_auxiliary_reference.h` declarations for `slangb_`, `dlangb_`, `clangb_`, and `zlangb_` in the matrix-norm section so the implemented general band norm helpers are available through the reference library's public LAPACK auxiliary surface.
- Declared the new `langb` quartet with const-correct selector, size, and band-storage inputs to match existing ScaLAPACK wrappers and revalidated the full dedicated `basic` and `v2` `langb` executable slice after the header update.

## [1.0.168] - 2026-04-29

### Fixed - Auxiliary Header Coverage For LANTB Quartet

- Restored the missing public `lapack_auxiliary_reference.h` declarations for `slantb_`, `dlantb_`, `clantb_`, and `zlantb_` in the matrix-norm section so the implemented triangular band norm helpers are part of the reference library's public LAPACK auxiliary surface.
- Made the new `lantb` declarations const-correct for selector and matrix inputs to match existing read-only callers, including the ScaLAPACK wrappers, and revalidated both the baseline and strengthened `lantb` executable slices after the fix.

## [1.0.167] - 2026-04-29

### Fixed - Auxiliary Header Coverage For Const Helpers

- Restored the missing public `lapack_auxiliary_reference.h` declarations for `sconst_`, `dconst_`, `cconst_ref`, and `zconst_` so the implemented constant-helper routines are available through the reference library's public auxiliary surface without local `extern` declarations.
- Revalidated the dedicated `const` executable slice after the header update to confirm the exact exported signatures compile cleanly and preserve current behavior, including the non-underscore `cconst_ref` helper.

## [1.0.166] - 2026-04-29

### Fixed - Auxiliary Header Coverage For Base And Pivot Helpers

- Restored the missing public `lapack_auxiliary_reference.h` declarations for the implemented and tested `sbase_`, `dbase_`, `cbase_`, `zbase_`, `spivot_`, `dpivot_`, `cpivot_`, `zpivot_`, `spivstr_`, `dpivstr_`, `cpivstr_`, and `zpivstr_` routines so downstream users no longer need local `extern` declarations for those LAPACK auxiliary helpers.
- Revalidated the full dedicated `base`, `pivot`, and `pivstr` executable slice after the header update to confirm the exact exported signatures compile cleanly and preserve current behavior, including the intentionally mismatched complex single-precision variants.

## [1.0.165] - 2026-04-29

### Fixed - Auxiliary Header Coverage For PERTB Quartet

- Restored the missing public `lapack_auxiliary_reference.h` declarations for `spertb_`, `dpertb_`, `cpertb_`, and `zpertb_` so the implemented perturbation-helper quartet is represented in the reference library's public LAPACK auxiliary surface instead of relying on local `extern` declarations in tests or downstream callers.
- Revalidated the full `pertb` quartet with the dedicated focused executables after the header update to confirm the declarations compile cleanly against the current implementations and preserve behavior.

## [1.0.164] - 2026-04-29

### Fixed - Auxiliary Header Coverage For RCOND Quartet

- Restored the missing public `lapack_auxiliary_reference.h` declarations for `srcond_`, `drcond_`, `crcond_`, and `zrcond_` so the implemented reciprocal-condition helper quartet is represented in the reference library's public LAPACK auxiliary surface instead of requiring local `extern` declarations in tests or callers.
- Revalidated the full `rcond` quartet with the dedicated focused executables after the header update to confirm the declarations compile cleanly against the current implementations and preserve behavior.

## [1.0.163] - 2026-04-29

### Fixed - Auxiliary Header Coverage For Recent Precision And Growth Families

- Restored the missing public `lapack_auxiliary_reference.h` declarations for the `sprec_`/`dprec_`/`cprec_`/`zprec_`, `sgrow_`/`dgrow_`/`cgrow_`/`zgrow_`, `sgrowf_`/`dgrowf_`/`cgrowf_`/`zgrowf_`, and `sdetnrm_`/`ddetnrm_`/`cdetnrm_`/`zdetnrm_` auxiliary families so the exported routines are represented in the reference library’s public LAPACK auxiliary surface instead of requiring ad hoc local `extern` declarations.
- Revalidated the affected families with their focused dedicated tests after each header addition to confirm the declarations compile cleanly against the live implementations and preserved behavior.

## [1.0.162] - 2026-04-29

### Fixed - Complex PREC Contract Normalization

- Corrected the complex LAPACK auxiliary `cprec_` and `zprec_` implementations so both precisions now share the same four-scalar refinement-precision contract as `sprec_` and `dprec_`: they take `ANORM`, `BNORM`, `XNORM`, and `PREC`, return machine epsilon when `ANORM` or `XNORM` is zero or when `BNORM` is non-positive, and otherwise compute `eps * (ANORM * XNORM + BNORM) / BNORM`.
- Replaced the old mismatched smoke tests for `cprec_` and `zprec_` with focused formula and fallback coverage, and tightened the formula assertions so a zero-output stub can no longer pass as correct behavior.
- The canonical analyzer snapshot was intentionally left unchanged because the current exported test-strength data still does not expose separate `prec` rows for this auxiliary pair.

## [1.0.161] - 2026-04-29

### Fixed - Complex DETNRM Empty-Matrix Identity Semantics

- Corrected the complex LAPACK auxiliary `cdetnrm_` and `zdetnrm_` implementations so valid empty-matrix calls now return the determinant identity norm of `1` without requiring matrix storage, instead of leaving the output unchanged when `A` is `NULL`.
- Strengthened the dedicated `cdetnrm_` and `zdetnrm_` tests from smoke coverage to focused coverage for padded leading dimensions, diagonal-only behavior, zero-diagonal collapse to zero norm, and null-safe `n = 0` quick returns.
- The canonical analyzer snapshot was intentionally left unchanged because the current exported test-strength data still does not expose separate `detnrm` rows for this auxiliary pair.

## [1.0.160] - 2026-04-29

### Fixed - Complex GROW Contract and Magnitude Semantics

- Corrected the complex LAPACK auxiliary `cgrow_` and `zgrow_` implementations so both precisions now share the same matrix-growth contract as the real `sgrow_` and `dgrow_` pair: they take `A`, `AFB`, `LDA`, `LDAFB`, and `IPIV`, compute the ratio of original-to-factored maximum entry magnitudes over the active `n x n` window, and return `1` for valid zero-dimension or zero-factored-max cases.
- Replaced the old smoke tests for `cgrow_` and `zgrow_` with focused coverage for complex-entry magnitude handling, padded leading-dimension windows, negative-`n` no-touch behavior, zero-dimension quick returns with `NULL` matrix pointers, and zero-factored-max fallback.
- The canonical analyzer snapshot was intentionally left unchanged because the current exported test-strength data still does not expose separate `grow` rows for this auxiliary family.

## [1.0.159] - 2026-04-29

### Fixed - Complex GROWF Validation and Zero-Dimension Semantics

- Corrected the complex LAPACK auxiliary `cgrowf_` and `zgrowf_` implementations so they validate scalar arguments in LAPACK order, allow null-safe quick returns for valid zero-dimension calls before touching matrix storage, and report precise argument positions for missing matrices or short leading dimensions instead of collapsing every failure to `info = -1`.
- Strengthened the dedicated `cgrowf_` and `zgrowf_` tests from smoke coverage to focused behavioral coverage for null `A` and `U` reporting, invalid `lda` and `ldu`, zero-matrix growth fallback, and zero-dimension quick returns with `NULL` matrix pointers.
- The canonical analyzer snapshot was intentionally left unchanged because the current exported test-strength data still does not expose separate `growf` rows for this auxiliary pair.

## [1.0.158] - 2026-04-29

### Fixed - Real GROWF Negative-Stride Correctness

- Corrected the real LAPACK auxiliary `sgrowf_` and `dgrowf_` implementations to honor negative `incx` and `incy` offset windows instead of indexing from the raw pointer base, so max-norm growth is now computed over the logical vector elements for reverse-stride callers.
- Rewrote the dedicated `sgrowf_` and `dgrowf_` tests to cover positive-stride padded layouts, negative-stride offset windows with guard preservation, null-safe quick returns for non-positive `n`, and zero-input-max behavior.
- Strengthened the adjacent real `sgrow_` and `dgrow_` tests with padded-leading-dimension window coverage, explicit zero-dimension quick returns, and input no-touch assertions; the canonical analyzer snapshot was intentionally left unchanged because the current export still does not expose separate `grow` or `growf` rows.

## [1.0.157] - 2026-04-29

### Fixed - Scalar DGMM Quartet Correctness

- Replaced the scalar LAPACK auxiliary `sdgmm_`, `ddgmm_`, `cdgmm_`, and `zdgmm_` placeholder or shallow DGMM paths with real left-side and right-side diagonal multiply behavior, consistent invalid-parameter reporting for bad `side` and zero `incx`, negative-`incx` offset-window handling, and null-safe quick returns for non-positive dimensions.
- Rewrote the dedicated scalar DGMM tests to cover negative-stride offset windows with guard preservation, right-side column scaling, invalid-parameter no-touch semantics, and zero-dimension quick returns across real and complex precisions.
- Validated the quartet both by direct-source compile-run and against the rebuilt shared-library/import-library path; the canonical analyzer snapshot was intentionally left unchanged because the current analyzer export does not expose separate scalar DGMM rows alongside the existing batch DGMM entries.

## [1.0.156] - 2026-04-29

### Fixed - DGMM Batch-Strided Quartet and CBLAS Alias Coverage

- Added dedicated LAPACK auxiliary coverage for `sdgmm_batch_strided`, `ddgmm_batch_strided`, `cdgmm_batch_strided`, `zdgmm_batch_strided` and the matching `cblas_*dgmm_batch_strided` aliases, covering negative-`incx` offset windows with guard preservation, multi-batch right-side updates, invalid-side quick returns, zero-batch quick returns with `NULL` inputs, and IEEE-focused special-value behavior across real and complex precisions.
- Kept `src/lapack/auxiliary/dgmm_batch_ext.c` unchanged after focused validation confirmed the strided wrapper shape: each entry walks batches by explicit `stride_a`, `stride_x`, and `stride_b` offsets over the shared `fb_*dgmm_apply` helpers, and each `cblas_*dgmm_batch_strided` entry is a direct alias to the native wrapper.
- Refreshed the canonical analyzer to promote the full eight-operation `dgmm_batch_strided` family to `edge-rich`, raising the repository totals from `edge-rich 2136 / moderate 154 / basic 596` to `edge-rich 2144 / moderate 154 / basic 588`.

## [1.0.155] - 2026-04-28

### Fixed - DGMM Batch Quartet and CBLAS Alias Coverage

- Added dedicated LAPACK auxiliary coverage for `sdgmm_batch`, `ddgmm_batch`, `cdgmm_batch`, `zdgmm_batch` and the matching `cblas_*dgmm_batch` aliases, covering negative-`incx` offset windows with guard preservation, multi-batch right-side updates, invalid-side quick returns, zero-batch quick returns with `NULL` inputs, and IEEE-focused special-value behavior across real and complex precisions.
- Kept `src/lapack/auxiliary/dgmm_batch_ext.c` unchanged after focused validation confirmed the implementation shape: each batch wrapper walks contiguous batches over the shared `fb_*dgmm_apply` helper and each `cblas_*dgmm_batch` entry is a direct alias to the native wrapper.
- Refreshed the canonical analyzer to promote the full eight-operation non-strided `dgmm_batch` family to `edge-rich`, raising the repository totals from `edge-rich 2128 / moderate 154 / basic 604` to `edge-rich 2136 / moderate 154 / basic 596`.

## [1.0.154] - 2026-04-28

### Fixed - SYR2K Batch Quartet and CBLAS Alias Coverage

- Added dedicated BLAS L3 coverage for `ssyr2k_batch`, `dsyr2k_batch`, `csyr2k_batch`, `zsyr2k_batch` and the matching `cblas_*syr2k_batch` aliases, covering multi-batch stored-triangle updates, transposed pointer-window inputs with guard preservation, `alpha = 0` scaling with null batch inputs, `batch_count = 0` quick returns, and IEEE-focused special-value handling across real and complex precisions.
- Kept the implementation surface unchanged in `src/blas/level3/blas_ext_compat.c` after focused validation showed the SYR2K batch wrappers already forwarded correctly to the scalar `?syr2k_ref` kernels; the missing analyzer signal was dedicated file coverage rather than a wrapper defect.
- Refreshed the canonical analyzer to promote the full eight-operation `syr2k_batch` family to `edge-rich`, raising the repository totals from `edge-rich 2120 / moderate 154 / basic 612` to `edge-rich 2128 / moderate 154 / basic 604`.

## [1.0.153] - 2026-04-28

### Fixed - SYRK Batch Quartet and CBLAS Alias Coverage

- Added dedicated BLAS L3 coverage for `ssyrk_batch`, `dsyrk_batch`, `csyrk_batch`, `zsyrk_batch` and the matching `cblas_*syrk_batch` aliases, covering multi-batch stored-triangle updates, transposed pointer-window inputs with guard preservation, `k = 0` scaling with null batch inputs, `batch_count = 0` quick returns, and IEEE-focused special-value handling across real and complex precisions.
- Kept the implementation surface unchanged in `src/blas/level3/blas_ext_compat.c` after focused validation showed the SYRK batch wrappers already forwarded correctly to the scalar `?syrk_ref` kernels; the missing analyzer signal was dedicated file coverage rather than a wrapper defect.
- Refreshed the canonical analyzer to promote the full eight-operation `syrk_batch` family to `edge-rich`, raising the repository totals from `edge-rich 2112 / moderate 154 / basic 620` to `edge-rich 2120 / moderate 154 / basic 612`.

## [1.0.152] - 2026-04-28

### Fixed - SYMM Batch Quartet and CBLAS Alias Coverage

- Added dedicated BLAS L3 coverage for `ssymm_batch`, `dsymm_batch`, `csymm_batch`, `zsymm_batch` and the matching `cblas_*symm_batch` aliases, covering multi-batch right-side multiplies, embedded subset pointer windows with guard preservation, `alpha = 0` scaling with null batch inputs, `batch_count = 0` quick returns, and IEEE-focused special-value handling across real and complex precisions.
- Kept the implementation surface unchanged in `src/blas/level3/blas_ext_compat.c` after focused validation showed the SYMM batch wrappers already forwarded correctly to the scalar `?symm_ref` kernels; the missing analyzer signal was dedicated file coverage rather than a wrapper defect.
- Refreshed the canonical analyzer to promote the full eight-operation `symm_batch` family to `edge-rich`, raising the repository totals from `edge-rich 2104 / moderate 154 / basic 628` to `edge-rich 2112 / moderate 154 / basic 620`.

## [1.0.151] - 2026-04-28

### Fixed - TRSM Strided Batch Quartet and CBLAS Alias Coverage

- Added dedicated BLAS L3 coverage for `strsm_batch_strided`, `dtrsm_batch_strided`, `ctrsm_batch_strided`, `ztrsm_batch_strided` and the matching `cblas_*trsm_batch_strided` aliases, covering multi-batch 1x1 solves, explicit inter-batch stride windows with guard preservation, `alpha = 0` scaling with null batch inputs, `batch_count = 0` quick returns, and finite transpose-layout checks across real and complex precisions.
- Kept the implementation surface unchanged in `src/blas/level3/blas_ext_compat.c` after focused validation showed the strided TRSM batch wrappers already forwarded correctly to the scalar `?trsm_ref` kernels; the missing analyzer signal was dedicated file coverage rather than a strided batch TRSM defect.
- Refreshed the canonical analyzer to promote the full eight-operation `trsm_batch_strided` family to `edge-rich`, raising the repository totals from `edge-rich 2096 / moderate 154 / basic 636` to `edge-rich 2104 / moderate 154 / basic 628`.

## [1.0.150] - 2026-04-28

### Fixed - TRSM Batch Quartet and CBLAS Alias Coverage

- Added dedicated BLAS L3 coverage for `strsm_batch`, `dtrsm_batch`, `ctrsm_batch`, `ztrsm_batch` and the matching `cblas_*trsm_batch` aliases, covering multi-batch 1x1 solves, embedded subset pointer windows, `alpha = 0` scaling with null batch inputs, `batch_count = 0` quick returns, and finite transpose-layout checks across real and complex precisions.
- Kept the implementation surface unchanged in `src/blas/level3/blas_ext_compat.c` after focused validation showed the non-strided TRSM batch wrappers already forwarded correctly to the scalar `?trsm_ref` kernels; the missing analyzer signal was dedicated file coverage rather than a batch TRSM defect.
- Refreshed the canonical analyzer to promote the full eight-operation `trsm_batch` family to `edge-rich`, raising the repository totals from `edge-rich 2088 / moderate 154 / basic 644` to `edge-rich 2096 / moderate 154 / basic 636`.

## [1.0.149] - 2026-04-28

### Fixed - GEMV Strided Batch Quartet and CBLAS Alias Coverage

- Added dedicated BLAS L3 coverage for `sgemv_batch_strided`, `dgemv_batch_strided`, `cgemv_batch_strided`, `zgemv_batch_strided` and the matching `cblas_*gemv_batch_strided` aliases, covering explicit per-batch strides, embedded subset windows, `alpha = 0` scaling with null batch inputs, `m = 0` quick returns, and IEEE special-value propagation across real and complex precisions.
- Kept the implementation surface unchanged in `src/blas/level3/blas_ext_compat.c` after focused validation showed the explicit-stride GEMV wrappers already dispatched correctly to the scalar GEMV kernels; the missing analyzer signal was dedicated file coverage rather than a strided GEMV defect.
- Refreshed the canonical analyzer to promote the full eight-operation `gemv_batch_strided` family to `edge-rich`, raising the repository totals from `edge-rich 2080 / moderate 154 / basic 652` to `edge-rich 2088 / moderate 154 / basic 644`.

## [1.0.148] - 2026-04-28

### Fixed - GEMV Batch Quartet and CBLAS Alias Coverage

- Added dedicated BLAS L3 coverage for `sgemv_batch`, `dgemv_batch`, `cgemv_batch`, `zgemv_batch` and the matching `cblas_*gemv_batch` aliases, covering multi-batch unit-stride multiplies, embedded subset windows with per-batch non-unit increments, `alpha = 0` scaling with null batch inputs, `m = 0` quick returns, and IEEE special-value propagation across real and complex precisions.
- Kept the implementation surface unchanged in `src/blas/level3/blas_ext_compat.c` after focused validation showed the batched GEMV wrappers already dispatched correctly to the scalar GEMV kernels; the missing analyzer signal was dedicated file coverage rather than a GEMV batch defect.
- Refreshed the canonical analyzer to promote the full eight-operation `gemv_batch` family to `edge-rich`, raising the repository totals from `edge-rich 2072 / moderate 154 / basic 660` to `edge-rich 2080 / moderate 154 / basic 652`.

## [1.0.147] - 2026-04-28

### Fixed - COPY Strided Batch Quartet and CBLAS Alias Coverage

- Added dedicated BLAS L1 coverage for `scopy_batch_strided`, `dcopy_batch_strided`, `ccopy_batch_strided`, `zcopy_batch_strided` and the matching `cblas_*copy_batch_strided` aliases, covering explicit per-batch stride windows, embedded subset slices with non-unit increments, non-positive `n` and `batch_count` quick returns, backward traversal with negative increments, and IEEE-preserving copies across real and complex precisions.
- Kept the implementation surface unchanged in `src/blas/level1/axpby_batch_ext.c` after focused validation showed the explicit-stride copy wrappers already dispatched correctly to the scalar copy kernels; the analyzer gap was dedicated file coverage rather than a strided copy defect.
- Refreshed the canonical analyzer to promote the full eight-operation `copy_batch_strided` family to `edge-rich`, raising the repository totals from `edge-rich 2064 / moderate 154 / basic 668` to `edge-rich 2072 / moderate 154 / basic 660`.

## [1.0.146] - 2026-04-28

### Fixed - COPY Batch Quartet and CBLAS Alias Coverage

- Added dedicated BLAS L1 coverage for `scopy_batch`, `dcopy_batch`, `ccopy_batch`, `zcopy_batch` and the matching `cblas_*copy_batch` aliases, covering per-batch unit-stride copies, embedded subset windows with non-unit increments, non-positive `n` and `batch_count` quick returns, backward traversal with negative increments, and IEEE-preserving copies across real and complex precisions.
- Kept the implementation surface unchanged in `src/blas/level1/axpby_batch_ext.c` after focused validation showed the batched copy wrappers already dispatched correctly to the scalar copy kernels; the analyzer gap was dedicated file coverage rather than incorrect copy semantics.
- Refreshed the canonical analyzer to promote the full eight-operation `copy_batch` family to `edge-rich`, raising the repository totals from `edge-rich 2056 / moderate 154 / basic 676` to `edge-rich 2064 / moderate 154 / basic 668`.

## [1.0.145] - 2026-04-28

### Fixed - AXPY Strided Batch Quartet and CBLAS Alias Coverage

- Added dedicated BLAS L1 coverage for `saxpy_batch_strided`, `daxpy_batch_strided`, `caxpy_batch_strided`, `zaxpy_batch_strided` and the matching `cblas_*axpy_batch_strided` aliases, covering explicit inter-batch spacing, embedded subset windows with non-unit increments, non-positive `n` and `batch_count` quick returns, backward traversal with negative increments, and IEEE special-value propagation across real and complex precisions.
- Kept the implementation surface unchanged in `src/blas/level1/axpby_batch_ext.c` after focused validation showed the explicit-stride wrappers already routed correctly to the scalar kernels; the missing analyzer signal was dedicated file coverage rather than an implementation defect.
- Refreshed the canonical analyzer to promote the full eight-operation `axpy_batch_strided` family to `edge-rich`, raising the repository totals from `edge-rich 2048 / moderate 154 / basic 684` to `edge-rich 2056 / moderate 154 / basic 676`.

## [1.0.144] - 2026-04-28

### Fixed - AXPY Batch Quartet and CBLAS Alias Coverage

- Added dedicated BLAS L1 coverage for `saxpy_batch`, `daxpy_batch`, `caxpy_batch`, `zaxpy_batch` and the matching `cblas_*axpy_batch` aliases, covering multi-batch unit-stride updates, embedded subset windows with per-batch non-unit strides, non-positive `n` and `batch_count` quick returns, backward traversal with negative increments, and IEEE special-value propagation across real and complex precisions.
- Kept the implementation surface unchanged in `src/blas/level1/axpby_batch_ext.c` after focused validation showed the batch wrappers already dispatched correctly to the scalar kernels; the missing signal was dedicated analyzer-visible coverage rather than a kernel defect.
- Refreshed the canonical analyzer to promote the full eight-operation `axpy_batch` family to `edge-rich`, raising the repository totals from `edge-rich 2040 / moderate 154 / basic 692` to `edge-rich 2048 / moderate 154 / basic 684`.

## [1.0.143] - 2026-04-28

### Fixed - AXPBY Quartet and CBLAS Alias Coverage

- Added dedicated BLAS L1 coverage for `saxpby`, `daxpby`, `caxpby`, `zaxpby` and the matching `cblas_*axpby` aliases, covering unit-stride numeric blends, embedded subset windows with non-unit strides, beta-only scaling, zero-length quick returns, backward traversal with negative increments, and special-value behavior across real and complex precisions.
- Kept the implementation surface unchanged in `src/blas/level1/axpby_batch_ext.c` after focused validation showed the vector loops were already correct; the gap was analyzer-visible dedicated coverage rather than a math bug in the kernels.
- Refreshed the canonical analyzer to promote the full eight-operation `axpby` family to `edge-rich`, raising the repository totals from `edge-rich 2032 / moderate 154 / basic 700` to `edge-rich 2040 / moderate 154 / basic 692`.

## [1.0.142] - 2026-04-28

### Fixed - Symmetric Indefinite Factorization Quartet Coverage and Complex Storage

- Strengthened `ssytrf`, `dsytrf`, `csytrf`, and `zsytrf` to validate `UPLO`, `N`, `LDA`, and short non-query `LWORK` consistently, preserve legal workspace queries and zero-size quick returns, and route the complex exports through the existing `csytrf_ref` and `zsytrf_ref` kernels instead of the old identity-pivot placeholder path.
- Corrected the complex symmetric reference factorization kernels to use LAPACK column-major storage consistently, fixing the direct indexing bug that had left `csytrf` and `zsytrf` numerically inconsistent with the real `?sytrf_ref` family on simple 2x2 factors.
- Replaced the thin `?sytrf` smoke coverage with focused dedicated tests for invalid arguments, boundary workspace handling, singular-pivot failure propagation, legal quick returns, and exact lower/upper 2x2 LDLT storage checks across all four precisions, then refreshed the canonical analyzer to promote the full quartet to `edge-rich`, raising the repository totals from `edge-rich 2028 / moderate 156 / basic 702` to `edge-rich 2032 / moderate 154 / basic 700`.

## [1.0.141] - 2026-04-28

### Fixed - Symmetric Tridiagonal Reduction Quartet Coverage and Contract

- Strengthened `ssytrd`, `dsytrd`, `csytrd`, and `zsytrd` to validate `UPLO`, `N`, `LDA`, and `LWORK`, answer workspace queries consistently, preserve legal quick returns, fix the real upper-triangle off-diagonal indexing bug in `dsytrd`, and stop the complex paths from discarding already-tridiagonal symmetric off-diagonals.
- Replaced the thin `?sytrd` smoke tests with focused dedicated coverage for invalid arguments, workspace-query and short-work handling, zero-size quick returns, and exact 1x1 plus upper/lower 2x2 tridiagonal reductions across all four precisions.
- Refreshed the canonical analyzer to promote the full `?sytrd` quartet to `edge-rich`, raising the repository totals from `edge-rich 2024 / moderate 159 / basic 703` to `edge-rich 2028 / moderate 156 / basic 702`.

## [1.0.140] - 2026-04-28

### Fixed - Symmetric Indefinite Expert-Refinement Quartet Coverage

- Replaced the placeholder `ssysvxx`, `dsysvxx`, `csysvxx`, and `zsysvxx` smoke programs with focused dedicated expert-driver coverage, including invalid `FACT/UPLO` handling, prefactored `EQUED` validation, nonpositive scaling rejection, leading-dimension failures, legal zero-size quick returns, exact 1x1 solves, and singular-factorization failure propagation across all four precisions.
- Converted the complex `?sysvxx` tests from raw standalone probe programs into the shared `test_common` harness so the full quartet now follows the same deterministic assertion style and edge-case structure as the nearby `?gesvxx` and `?hesvxx` families.
- Refreshed the canonical analyzer to promote the full `?sysvxx` quartet to `edge-rich`, raising the repository totals from `edge-rich 2020 / moderate 161` to `edge-rich 2024 / moderate 159`.

## [1.0.139] - 2026-04-28

### Fixed - Symmetric Indefinite Expert Driver Quartet Coverage and Behavior

- Replaced the placeholder `ssysvx`, `dsysvx`, `csysvx`, and `zsysvx` smoke programs with focused dedicated expert-driver coverage, including invalid `FACT/UPLO` handling, leading-dimension failures, workspace-query behavior, legal zero-size quick returns, exact multi-right-hand-side diagonal solves, and singular-factorization failure propagation across all four precisions.
- Strengthened the live `?sysvx_` wrappers so they now validate `FACT` and `UPLO`, return `max(1, n)` workspace recommendations, reject undersized work arrays consistently, honor prefactored `FACT='F'` inputs, copy matrices column-wise instead of with stride-unsafe bulk copies, and route the complex paths through `?sytrf_/?sytrs_` so prefactored solves behave consistently with the real drivers.
- Refreshed the canonical analyzer to promote the full `?sysvx` quartet to `edge-rich`, raising the repository totals from `edge-rich 2016 / moderate 165` to `edge-rich 2020 / moderate 161`.

## [1.0.138] - 2026-04-27

### Fixed - Symmetric Indefinite Driver Quartet Coverage

- Replaced the placeholder `ssysv`, `dsysv`, `csysv`, and `zsysv` smoke programs with focused dedicated driver coverage, including invalid-argument handling, leading-dimension failures, workspace-query behavior, legal zero-size quick returns, exact multi-right-hand-side diagonal solves, and singular-factorization failure propagation across all four precisions.
- Revalidated the shared `?sysv_` bridge-layer wrappers and their `?sytrf_/?sytrs_` dependencies with dedicated real and complex test executables, confirming the current driver path already holds under richer edge-oriented coverage without further implementation changes in this slice.
- Refreshed the analyzer to promote the full `?sysv` quartet to `edge-rich`, raising the repository totals from `edge-rich 2012 / moderate 169` to `edge-rich 2016 / moderate 165`.

## [1.0.137] - 2026-04-27

### Fixed - Symmetric Iterative Refinement Quartet Coverage and Behavior

- Replaced the placeholder `ssyrfs`, `csyrfs`, and `zsyrfs` refinement stubs and the weaker `dsyrfs` approximation path with LAPACK-style symmetric refinement behavior: argument validation, legal zero-size quick returns, residual-based backward-error estimates, single-step correction through the matching `?sytrs_` solve, forward-error estimates from the applied correction, and singular-factor failure propagation across all four precisions.
- Reworked the dedicated `ssyrfs`, `dsyrfs`, `csyrfs`, and `zsyrfs` tests from 1x1 smoke cases into focused edge-rich coverage, including invalid-argument handling, boundary leading-dimension checks, quick returns, exact diagonal solves, inexact-solution correction checks, and factor-solve failure surfacing.
- Refreshed the analyzer to promote all four symmetric refinement operations to `edge-rich`, raising the repository totals from `edge-rich 2008 / moderate 173` to `edge-rich 2012 / moderate 169`.

## [1.0.136] - 2026-04-27

### Fixed - Complex Generalized Symmetric Eigenvalue Drivers and Wrapper Coverage

- Replaced the placeholder complex symmetric generalized eigenvalue smoke programs with focused dedicated coverage for `csygv`, `zsygv`, `csygvd`, `zsygvd`, `csygvx`, and `zsygvx`, including invalid-argument handling, minimal workspace-query checks, legal quick-return and factorization-failure behavior, deterministic eigenvalue checks, and selected-vector residual validation on simple generalized symmetric-definite cases.
- Revalidated the whole complex `?sygv/?sygvd/?sygvx` family with focused six-test `ctest` coverage after the test expansions, confirming that the existing `csygv_()/zsygv_()` base drivers and the thin `?sygvd/?sygvx` wrappers hold under richer edge-oriented checks without further implementation changes.
- Refreshed the analyzer to promote all six complex generalized symmetric-definite eigenvalue operations to `edge-rich`, raising the repository totals from `edge-rich 2002 / moderate 179` to `edge-rich 2008 / moderate 173`.

## [1.0.135] - 2026-04-27

### Fixed - Real Generalized Symmetric Eigenvalue Drivers and Focused Coverage

- Replaced the placeholder `ssygv` and `dsygv` smoke programs with focused dedicated real-precision driver coverage, including invalid-argument handling, usable workspace-query checks with exact-work execution, legal zero-size quick returns, B-orthonormal eigenvector residual checks for `itype=1`, and explicit `itype=2/3` transform checks that catch the old single-type-only implementation.
- Strengthened the shared `ssygv_ref()` and `dsygv_ref()` helpers so they now support all three LAPACK generalized symmetric-definite problem types, using triangular solve reduction for `itype=1`, triangular multiply reduction for `itype=2/3`, and the matching back-transform path for returned eigenvectors.
- Revalidated the directly dependent `ssygvd`, `dsygvd`, `ssygvx`, and `dsygvx` wrappers against the repaired base path, then refreshed the analyzer to promote both `ssygv` and `dsygv` to `edge-rich`.

## [1.0.134] - 2026-04-27

### Fixed - Real Symmetric Dense Eigenvalue Drivers and Focused Coverage

- Added focused dedicated real-precision coverage for `ssyev` and `dsyev`, including invalid-argument handling, workspace-query validation, minimal-workspace execution, legal zero-size quick returns, sorted eigenvalue checks, triangle-selection checks with polluted inactive storage, normalized eigenvector residual checks, and a coupled `2x2` eigenvector case that rejects the old identity-vector shortcut.
- Replaced the live `ssyev_()` and `dsyev_()` exports with LAPACK-style driver wrappers that validate arguments consistently, preserve the outward `?syev` workspace contract, and route execution through the strengthened real symmetric reference kernel instead of the previous weak placeholder path.
- Restored `ssyev_ref()` and `dsyev_ref()` as nonrecursive dense symmetric base implementations with temporary dense copies, Jacobi diagonalization, sorted eigenpairs, and separate eigenvector-buffer support so downstream `?syevd_()` and `?syevr_()` paths continue to build on a correct local eigensolver while both operations are promoted to `edge-rich`.

## [1.0.133] - 2026-04-27

### Fixed - Real Symmetric Banded Eigenvalue Drivers and Focused Coverage

- Added focused dedicated real-precision coverage for `ssbev`, `dsbev`, `ssbevd`, `dsbevd`, `ssbevx`, and `dsbevx`, including invalid-argument handling, legal zero-size quick returns where applicable, workspace-query coverage for `?sbevd`, exact eigenvalue checks, subset-selection checks for `?sbevx`, and normalized eigenvector residual checks across the full real banded-driver trio.
- Corrected `ssbev_()` and `dsbev_()` so they no longer sort diagonal entries and return identity vectors for nontrivial banded inputs; both now convert symmetric band storage to packed storage and delegate to the packed real eigensolvers.
- Replaced the broken real `ssbevd_()/dsbevd_()` reduction path with band-to-full delegation into the already-validated dense `?syevd_()` kernels, and replaced `ssbevx_()/dsbevx_()` with band-to-packed delegation into `?spevx_()`, which brings the full real symmetric banded eigenvalue family up to `edge-rich` coverage.

## [1.0.132] - 2026-04-27

### Fixed - Distributed Real Symmetric Equilibration Coverage and Dense Kernel Behavior

- Added focused dedicated ScaLAPACK coverage for `pssyequb` and `pdsyequb`, including invalid `UPLO` handling, negative `N`, legal zero-size quick returns, exact diagonal scaling factors, descriptor-offset tolerance, and zero-diagonal failure paths in both real precisions.
- Replaced the dense real `ssyequb_()` and `dsyequb_()` placeholders with real symmetric equilibration behavior, including `AMAX` tracking, nonpositive-diagonal detection, diagonal scaling-factor computation, and `SCOND` derivation.
- Corrected the `pssyequb_()` and `pdsyequb_()` ScaLAPACK wrappers so they clamp forwarded `LDA` values to LAPACK-valid minimums on legal zero-size calls, then refreshed the analyzer to promote both operations to `edge-rich`.

## [1.0.131] - 2026-04-27

### Fixed - Distributed Real Symmetric Solve/Factor/Solve Coverage and Validation

- Added focused dedicated ScaLAPACK coverage for `pssysv`, `pdsysv`, `pssytrf`, `pdsytrf`, `pssytrs`, and `pdsytrs`, including invalid-argument handling, workspace queries where applicable, legal zero-size quick returns, exact `1x1` solve and factorization checks, descriptor-offset tolerance, and zero-diagonal failure paths in both real precisions.
- Corrected the `pssysv_()`, `pdsysv_()`, `pssytrf_()`, `pdsytrf_()`, `pssytrs_()`, and `pdsytrs_()` ScaLAPACK wrappers so they clamp forwarded `LDA/LDB` values to LAPACK-valid minimums on legal zero-size calls instead of surfacing spurious leading-dimension failures before the dense quick-return paths run.
- Strengthened the dense real symmetric `?sysv_()`, `?sytrf_()`, and `?sytrs_()` implementations to reject invalid `UPLO` and size arguments consistently and to return LAPACK-style workspace-query recommendations for the factorization and driver entry points.

## [1.0.130] - 2026-04-27

### Fixed - Distributed Complex Symmetric Solve/Factor/Solve Coverage and Validation

- Added focused dedicated ScaLAPACK coverage for `pcsysv`, `pzsysv`, `pcsytrf`, `pzsytrf`, `pcsytrs`, and `pzsytrs`, including invalid-argument handling, workspace queries where applicable, legal zero-size quick returns, exact `1x1` solve and factorization checks, descriptor-offset tolerance, and zero-diagonal failure paths in both complex precisions.
- Corrected the `pcsysv_()`, `pzsysv_()`, `pcsytrf_()`, `pzsytrf_()`, `pcsytrs_()`, and `pzsytrs_()` ScaLAPACK wrappers so they clamp forwarded `LDA/LDB` values to LAPACK-valid minimums on legal zero-size calls instead of surfacing spurious leading-dimension failures before the dense quick-return paths run.
- Strengthened the dense complex symmetric `?sysv_()`, `?sytrf_()`, and `?sytrs_()` implementations to reject invalid `UPLO` and size arguments consistently and to return LAPACK-style workspace-query recommendations for the factorization and driver entry points.

## [1.0.129] - 2026-04-27

### Fixed - Distributed Complex Hermitian Solve/Factor/Solve Coverage and Zero-Size Leading Dimensions

- Added focused dedicated ScaLAPACK coverage for `pchesv`, `pzhesv`, `pchetrf`, `pzhetrf`, `pchetrs`, and `pzhetrs`, including invalid-argument handling, workspace queries where applicable, legal zero-size quick returns, exact `1x1` solve and factorization checks, and zero-diagonal failure paths in both complex precisions.
- Corrected the `pchesv_()`, `pzhesv_()`, `pchetrf_()`, `pzhetrf_()`, `pchetrs_()`, and `pzhetrs_()` wrappers so they clamp forwarded `LDA/LDB` values to LAPACK-valid minimums on legal zero-size calls instead of surfacing spurious leading-dimension failures before the dense quick-return paths run.

## [1.0.128] - 2026-04-27

### Fixed - Distributed Complex HEEQUB Coverage and Zero-Size Leading Dimensions

- Added focused dedicated ScaLAPACK coverage for `pcheequb` and `pzheequb`, including invalid `UPLO` handling, negative `N`, legal zero-size quick returns, exact diagonal scaling factors, and zero-diagonal failures in both complex precisions.
- Replaced the shared dense complex `?heequb_()` placeholders with real validation and scaling behavior for Hermitian inputs, including `AMAX` tracking, nonpositive-diagonal detection, and diagonal equilibration factors, then corrected the `pcheequb_()` and `pzheequb_()` wrappers to clamp `LDA` to a LAPACK-valid minimum on legal zero-size calls.

## [1.0.127] - 2026-04-27

### Fixed - Distributed GGHRD Coverage and Missing COMPQ/COMPZ Validation

- Added focused dedicated ScaLAPACK coverage for `psgghrd`, `pdgghrd`, `pcgghrd`, and `pzgghrd`, including invalid `COMPQ/COMPZ` handling, negative `N`, legal zero-size quick returns, exact `1x1` Q/Z initialization, and exact simple Hessenberg-triangular reductions across all four precisions.
- Corrected the shared dense `?gghrd_()` kernels so they reject invalid `COMPQ` and `COMPZ` values with the standard LAPACK argument indices before the ScaLAPACK wrappers forward into them, which restores proper generalized Hessenberg driver validation across the full precision quartet.

## [1.0.126] - 2026-04-27

### Fixed - Distributed GESVD Coverage and Zero-Size Leading Dimensions

- Added focused dedicated ScaLAPACK coverage for `psgesvd`, `pdgesvd`, `pcgesvd`, and `pzgesvd`, including invalid `JOBU/JOBVT/M/N/LWORK` handling, workspace queries, legal zero-size quick returns, and exact `2x2` diagonal singular-value checks across all four precisions.
- Corrected the shared `p?gesvd_()` wrappers so they clamp `LDA`, `LDU`, and `LDVT` to LAPACK-valid minimums on legal zero-size calls, which restores the distributed SVD quick-return path instead of surfacing spurious `INFO=-6` failures.

## [1.0.125] - 2026-04-27

### Fixed - Distributed Real GESDD Coverage and Zero-Size Leading Dimensions

- Added focused dedicated ScaLAPACK coverage for `psgesdd` and `pdgesdd`, including invalid `JOBZ/M/N/LWORK` handling, workspace queries, legal zero-size quick returns, and exact `2x2` diagonal singular-value checks.
- Corrected the shared `psgesdd_()` and `pdgesdd_()` wrappers so they clamp `LDA` and the forwarded output leading dimensions to LAPACK-valid minimums on legal zero-size calls, which restores the real divide-and-conquer SVD quick-return path instead of surfacing spurious `INFO=-5` failures.

## [1.0.124] - 2026-04-27

### Fixed - Distributed Complex GESDD Coverage and Zero-Size Leading Dimensions

- Added focused dedicated ScaLAPACK coverage for `pcgesdd` and `pzgesdd`, including invalid `JOBZ/M/N/LWORK` handling, workspace queries, legal zero-size quick returns, and exact `2x2` diagonal singular-value checks.
- Corrected the shared `pcgesdd_()` and `pzgesdd_()` wrappers so they clamp `LDA` and the forwarded output leading dimensions to LAPACK-valid minimums on legal zero-size calls, which restores the complex divide-and-conquer SVD quick-return path instead of surfacing spurious `INFO=-5` failures.

## [1.0.123] - 2026-04-27

### Fixed - Distributed Complex GERFS Coverage and Zero-Size Leading Dimensions

- Added focused dedicated ScaLAPACK coverage for `pcgerfs` and `pzgerfs`, including invalid `TRANS/N/NRHS` handling, legal zero-size quick returns, exact residual checks, conjugate-transpose residual checks, and inexact-solution error-estimate checks.
- Corrected the shared `pcgerfs_()` and `pzgerfs_()` wrappers so they clamp `LDA/LDAF/LDB/LDX` to `max(1,N)` on legal zero-size calls and stop forwarding the unused ScaLAPACK `IWORK` scratch array into the underlying complex LAPACK `?gerfs_()` kernels.

## [1.0.122] - 2026-04-27

### Fixed - Distributed Complex GELSY Coverage and Placeholder Stub Replacement

- Added focused dedicated ScaLAPACK coverage for `pcgelsy` and `pzgelsy`, including invalid argument handling, workspace queries, legal zero-size quick returns, and exact `2x2` complex rank-revealing least-squares solves.
- Replaced the placeholder `p?gelsy_()` stubs in `scalapack_additions3.c` with real `?gelsy_()` pass-through wrappers that preserve LAPACK argument validation and numeric behavior while clamping `LDA=max(1,M)` and `LDB=max(1,max(M,N))` on zero-size calls.

## [1.0.121] - 2026-04-27

### Fixed - Distributed Complex GELSS Coverage and Zero-Size Leading Dimensions

- Added focused dedicated ScaLAPACK coverage for `pcgelss` and `pzgelss`, including invalid argument handling, workspace queries, legal zero-size quick returns, and exact `2x2` complex least-squares solves with rank and singular-value checks.
- Corrected the shared `p?gelss_()` wrappers so they pass `LDA=max(1,M)` and `LDB=max(1,max(M,N))` into the underlying LAPACK least-squares drivers, which restores correct zero-size quick-return behavior across all four real and complex precisions instead of surfacing spurious leading-dimension failures.

## [1.0.120] - 2026-04-27

### Fixed - Distributed Complex GEBRD Coverage and Zero-Row LDA Handling

- Added focused dedicated ScaLAPACK coverage for `pcgebrd` and `pzgebrd`, including invalid `M/N/LWORK` paths, workspace queries, legal `M=0` quick returns, and exact `1x1` complex bidiagonal reduction behavior in both precisions.
- Corrected the shared `p?gebrd_()` wrappers so they pass `LDA=max(1,M)` into the underlying LAPACK reduction kernels, which restores correct zero-row quick-return behavior across all four real and complex precisions instead of surfacing spurious `INFO=-4` failures.

## [1.0.119] - 2026-04-27

### Fixed - Distributed Complex GBSV/GBTRF/GBTRS Coverage and Zero-Size LDB Handling

- Added focused dedicated ScaLAPACK coverage for `pcgbsv/pzgbsv`, `pcgbtrf/pzgbtrf`, and `pcgbtrs/pzgbtrs`, including invalid argument paths, legal zero-size quick returns, and exact `1x1` complex band factorization and solve behavior in both precisions.
- Corrected the shared `p?gbsv_()` and `p?gbtrs_()` wrappers so they pass `LDB=max(1,N)` into the underlying LAPACK band kernels, which restores correct `N=0` quick-return behavior across all four real and complex precisions instead of surfacing spurious `INFO=-10` failures.

## [1.0.118] - 2026-04-27

### Fixed - UNG2L Dedicated Pair Coverage and Complex Zero Canonicalization

- Replaced the smoke-only direct tests for `cung2l_()` and `zung2l_()` with focused dedicated coverage for invalid `M/N/K/LDA`, zero-size quick returns, exact `K=0` trailing-identity generation, and an exact `2x1` single-reflector Householder column in both complex precisions.
- Preserved the existing `?ung2l_()` QL reflector construction path while normalizing complex zero-valued outputs so exact Windows/UCRT comparisons do not fail on signed-zero artifacts in otherwise correct results.

## [1.0.117] - 2026-04-27

### Fixed - TREVC Validation, Selection Semantics, and Dedicated Quartet Coverage

- Corrected the dense Schur eigenvector kernels `?trevc_()` so invalid `SIDE`, invalid `HOWMNY`, negative `N`, undersized `LDT`, undersized `LDVL`, undersized `LDVR`, and undersized `MM` now report the standard LAPACK argument indices across all four precisions.
- Replaced the placeholder identity-output `?trevc_()` path with side-aware and selection-aware eigenvector generation for simple upper-triangular Schur forms, including correct `M` counting, exact diagonal eigenvectors, exact `2x2` left and right eigenvectors, and complex signed-zero normalization across the full precision quartet.
- Replaced smoke-only direct tests for `?trevc` with focused dedicated coverage for invalid arguments, zero-size quick returns, `M/MM` semantics, side/selection behavior, and exact real and complex eigenvectors across all four precisions.

## [1.0.116] - 2026-04-27

### Fixed - TRTRS Validation and Dedicated Quartet Coverage

- Corrected the dense triangular solve kernels `?trtrs_()` so invalid `UPLO`, `TRANS`, `DIAG`, negative `N`, negative `NRHS`, undersized `LDA`, and undersized `LDB` now report the standard LAPACK argument indices before entering the existing solve path across all four precisions.
- Preserved the valid `?trtrs_()` solve behavior already present in the numeric kernels, including zero-size quick returns, singular-diagonal `INFO=1` reporting, and exact dense triangular solves across no-transpose, transpose, and conjugate-transpose paths where applicable across the full precision quartet.
- Replaced smoke-only direct tests for `?trtrs` with focused dedicated coverage for invalid arguments, zero-size quick returns, singular diagonal handling, exact `1x1` solves, exact real `2x2` solves, and exact complex transpose/conjugate-transpose solves across all four precisions.

## [1.0.115] - 2026-04-27

### Fixed - TPTRI Validation and Dedicated Quartet Coverage

- Corrected the packed triangular inverse kernels `?tptri_()` so invalid `UPLO`, invalid `DIAG`, and negative `N` now report the standard LAPACK argument indices before entering the existing packed inversion path across all four precisions.
- Preserved the valid `?tptri_()` packed inverse behavior already present in the numeric kernels, including zero-size quick returns, singular-diagonal `INFO=1` reporting, and exact `1x1` packed triangular inverses across the full precision quartet.
- Replaced smoke-only direct tests for `?tptri` with focused dedicated coverage for invalid arguments, zero-size quick returns, singular diagonal handling, and exact `1x1` numeric inverse behavior across all four precisions.

## [1.0.114] - 2026-04-27

### Fixed - TPTRS Validation and Dedicated Quartet Coverage

- Corrected the packed triangular solve kernels `?tptrs_()` so invalid `UPLO`, `TRANS`, `DIAG`, negative `N`, negative `NRHS`, and undersized `LDB` now report the standard LAPACK argument indices before entering the existing packed solve path across all four precisions.
- Preserved the valid `?tptrs_()` packed solve behavior already present in the numeric kernels, including zero-size quick returns, singular-diagonal `INFO=1` reporting, and exact `1x1` packed triangular solves across the full precision quartet.
- Replaced smoke-only direct tests for `?tptrs` with focused dedicated coverage for invalid arguments, zero-size quick returns, singular diagonal handling, and exact `1x1` numeric solve behavior across all four precisions.

## [1.0.113] - 2026-04-27

### Fixed - TPCON Validation, Complex Estimates, and Dedicated Quartet Coverage

- Corrected the packed triangular reciprocal-condition kernels `?tpcon_()` so invalid `NORM`, `UPLO`, `DIAG`, and negative `N` now report standard LAPACK argument indices, zero-size inputs return `RCOND=1`, singular diagonals return `RCOND=0`, and exact `1x1` packed triangular matrices produce the expected reciprocal condition estimate across all four precisions.
- Replaced the complex `ctpcon_()` and `ztpcon_()` placeholders with actual packed triangular norm and inverse-norm estimation driven by the existing `?tptrs_()` solves, matching the real-precision condition-estimate path.
- Replaced smoke-only direct tests for `?tpcon` with focused dedicated coverage for invalid arguments, zero-size quick returns, singular diagonal handling, and exact `1x1` reciprocal-condition behavior across the full precision quartet.

## [1.0.112] - 2026-04-27

### Fixed - TRRFS Dedicated Quartet Coverage

- Replaced thin direct tests for `?trrfs` with focused dedicated coverage for invalid `UPLO`, `TRANS`, `DIAG`, negative `N`, negative `NRHS`, undersized `LDA`, undersized `LDB`, undersized `LDX`, zero-size quick returns, and exact `1x1` refinement/error-bound behavior across all four precisions.
- Verified the existing `?trrfs_()` kernels already satisfy those strengthened contracts, including standard LAPACK argument indices and stable zero `FERR`/`BERR` outputs for zero-size and exact `1x1` cases across the full precision quartet.

## [1.0.111] - 2026-04-27

### Fixed - TRCON Dedicated Quartet Coverage

- Replaced smoke-only direct tests for `?trcon` with focused dedicated coverage for invalid `NORM`, `UPLO`, `DIAG`, negative `N`, undersized `LDA`, zero-size quick returns, singular zero-diagonal matrices, and exact `1x1` reciprocal-condition estimates across all four precisions.
- Verified the existing `?trcon_()` kernels already satisfy those strengthened contracts, including standard LAPACK argument indices, `N=0 -> RCOND=1`, singular `RCOND=0`, and exact nonsingular `1x1` behavior across the full precision quartet.

## [1.0.110] - 2026-04-27

### Fixed - TBRFS Validation and Dedicated Quartet Coverage

- Corrected the triangular band refinement kernels `?tbrfs_()` so invalid `UPLO`, `TRANS`, `DIAG`, negative `N`, negative `KD`, negative `NRHS`, undersized `LDAB`, undersized `LDB`, and undersized `LDX` now report the standard LAPACK argument indices before entering the existing residual and error-bound computation across all four precisions.
- Preserved the valid `?tbrfs_()` behaviors already present in the numeric path, including zero-size quick returns that zero `FERR` and `BERR` and exact `1x1` systems that report zero forward and backward error bounds for an exact solution across the full precision quartet.
- Replaced smoke-only direct tests for `?tbrfs` with focused dedicated coverage for invalid arguments, zero-size quick returns, and exact `1x1` error-bound behavior across all four precisions.

## [1.0.109] - 2026-04-27

### Fixed - TBTRS Validation and Dedicated Quartet Coverage

- Corrected the triangular band solve kernels `?tbtrs_()` so invalid `UPLO`, `TRANS`, `DIAG`, negative `N`, negative `KD`, negative `NRHS`, undersized `LDAB`, and undersized `LDB` now report the standard LAPACK argument indices before entering the existing solve path across all four precisions.
- Preserved the valid `?tbtrs_()` behaviors already present in the numeric kernels, including zero-size quick returns, singular-diagonal `INFO=1` reporting, and exact `1x1` triangular band solves across the full precision quartet.
- Replaced smoke-only direct tests for `?tbtrs` with focused dedicated coverage for invalid arguments, zero-size quick returns, singular diagonal handling, and exact `1x1` numeric solves across all four precisions.

## [1.0.108] - 2026-04-27

### Fixed - TBCON Validation and Complex Condition Estimates

- Corrected the triangular band condition-estimate kernels `?tbcon_()` so invalid `NORM`, `UPLO`, `DIAG`, negative `N`, negative `KD`, and undersized `LDAB` now report the standard LAPACK argument indices while preserving correct zero-size quick returns and singular-diagonal `RCOND=0` behavior across all four precisions.
- Replaced the complex `ctbcon_()` and `ztbcon_()` placeholder implementations with reciprocal-condition estimates built on the existing `?tbtrs_()` solves, matching the real-precision `?tbcon_()` path for exact `1x1` numeric behavior.
- Replaced smoke-only direct tests for `?tbcon` with focused dedicated coverage for invalid arguments, zero-size quick returns, singular diagonal handling, and exact `1x1` reciprocal-condition estimates across all four precisions.

## [1.0.107] - 2026-04-27

### Fixed - SYCON Validation and Analyzer CLI Stability

- Corrected the full-storage symmetric condition-estimate kernels `?sycon_()` so invalid `UPLO`, negative `N`, undersized `LDA`, and negative `ANORM` now report the standard LAPACK argument indices while preserving correct zero-size, zero-norm, and exact `1x1` reciprocal-condition behavior across all four precisions.
- Replaced smoke-only direct tests for `?sycon` with focused dedicated coverage for invalid arguments, zero-size and zero-norm quick returns, and exact `1x1` reciprocal-condition estimates across all four precisions.
- Fixed `analyze_test_strength.py` so the CLI prints summary counts from `build_report()` and exits cleanly after writing refreshed report artifacts instead of raising a `NameError` in `main()`.

## [1.0.106] - 2026-04-27

### Fixed - Packed LAPACK Validation and QR/Conditioning Coverage

- Corrected the LAPACK `cungqr_()` and `zungqr_()` kernels so they now reject invalid dimensions, answer `LWORK=-1` workspace queries, preserve valid quick returns, generate identity columns for `K=0`, and reconstruct the unitary factor from complex QR reflectors instead of returning a placeholder identity matrix.
- Corrected the packed condition-estimate kernels `?spcon_()` so invalid `UPLO` and negative `ANORM` now report the standard LAPACK argument indices while preserving correct zero-size, zero-norm, and simple `1x1` reciprocal-condition behavior across all four precisions.
- Corrected the packed inverse kernels `?sptri_()` so invalid `UPLO` and negative `N` now report the standard LAPACK argument indices while preserving packed singular-diagonal detection and exact `1x1` inverse behavior across all four precisions.
- Corrected the packed solve kernels `?sptrs_()` so invalid `UPLO`, negative `N`, negative `NRHS`, and undersized `LDB` now report the standard LAPACK argument indices before the existing solve path runs, preserving valid quick returns and exact `1x1` packed solves across all four precisions.
- Corrected the packed band refinement kernels `?pbrfs_()` so invalid `UPLO`, negative sizes, and undersized leading dimensions now report standard LAPACK argument indices before returning refinement/error-bound outputs.
- Replaced smoke-only direct tests for `?ungqr`, `?spcon`, `?sptri`, `?sptrs`, and `?pbrfs` with focused dedicated coverage for invalid arguments, quick returns, workspace queries where applicable, singular/failure cases, and exact small-matrix numeric behavior.

## [1.0.105] - 2026-04-26

### Fixed - GETRI Validation, Workspace Queries, and ScaLAPACK Coverage

- Restored LAPACK-style `?getri_()` argument validation for negative sizes, short leading dimensions, and undersized work buffers, and added workspace-query behavior so `WORK(1)` reports the minimum supported size consistently across real and complex precisions.
- Corrected `psgetri_()`, `pdgetri_()`, `pcgetri_()`, and `pzgetri_()` to synthesize `LDA=max(1, N)` before delegating to the local `?getri_()` kernels, preserving valid zero-size quick returns.
- Replaced `?getri` smoke tests with focused direct tests and added new ScaLAPACK `p?getri` tests covering quick returns, invalid arguments, workspace queries, exact 2x2 inverses, and singular-pivot propagation in all four precisions.

## [1.0.104] - 2026-04-26

### Fixed - ScaLAPACK GESVX Quick Returns and Wrapper Coverage

- Corrected `psgesvx_()`, `pdgesvx_()`, `pcgesvx_()`, and `pzgesvx_()` so they synthesize `LDA=max(1, N)`, `LDAF=max(1, N)`, `LDB=max(1, N)`, and `LDX=max(1, N)` before delegating to the local LAPACK `?gesvx_()` drivers, preserving valid zero-size quick returns instead of forwarding invalid zero leading dimensions.
- Added focused ScaLAPACK `p?gesvx` tests covering quick-return defaults, invalid argument forwarding, descriptor-offset-insensitive exact solves, and singular-pivot propagation across all four precisions.

## [1.0.103] - 2026-04-26

### Fixed - GESV Validation and ScaLAPACK Wrapper Coverage

- Restored LAPACK-style `cgesv_()` and `zgesv_()` argument validation so complex general solves now reject undersized `LDA/LDB` before honoring quick returns, matching the real-precision `?gesv_()` drivers.
- Corrected `psgesv_()`, `pdgesv_()`, `pcgesv_()`, and `pzgesv_()` so they synthesize `LDA=max(1, N)` and `LDB=max(1, N)` before delegating, preserving valid zero-size ScaLAPACK quick returns under the stricter driver validation rules.
- Replaced the smoke-only direct `?gesv` tests with focused driver coverage for invalid arguments, zero-size quick returns, exact multi-right-hand-side solves, and singular pivot reporting across all four precisions.
- Added focused ScaLAPACK `p?gesv` tests covering zero-size quick returns, negative-argument forwarding, descriptor-offset-insensitive exact solves, and singular pivot propagation across all four precisions.

## [1.0.102] - 2026-04-26

### Fixed - GETRS Validation, Pivoting, and ScaLAPACK Coverage

- Restored LAPACK-style `?getrs_()` argument validation across all four precisions, including invalid transpose flags, negative dimensions, and `LDA/LDB >= max(1, N)` checks.
- Fixed the real transpose solve path in `sgetrs_()` and `dgetrs_()` to apply the inverse pivot permutation after solving, matching LAPACK semantics for transposed systems.
- Corrected `psgetrs_()`, `pdgetrs_()`, `pcgetrs_()`, and `pzgetrs_()` so they synthesize `LDA=max(1, N)` and `LDB=max(1, N)` before delegating, preserving valid zero-size quick returns under the stricter validation rules.
- Added focused direct and ScaLAPACK `getrs` tests for invalid arguments, quick returns, and exact solve behavior for both standard and adjoint/transpose systems.

## [1.0.101] - 2026-04-26

### Fixed - GETRF Validation and ScaLAPACK Wrapper Coverage

- Restored LAPACK-style `?getrf_()` argument validation for all four precisions, including negative-dimension rejection and `LDA >= max(1, M)` checks before factorization begins.
- Corrected `psgetrf_()`, `pdgetrf_()`, `pcgetrf_()`, and `pzgetrf_()` so they synthesize `LDA=max(1, M)` before delegating to the local LAPACK `?getrf_()` kernels, preserving valid zero-row quick returns after the stricter validation fix.
- Added focused direct and ScaLAPACK `p?getrf` tests covering argument failures, quick returns, singular pivots, and exact small-matrix LU behavior across all four precisions.

## [1.0.100] - 2026-04-26

### Fixed - ScaLAPACK GERQF Quick Returns and Wrapper Coverage

- Corrected `psgerqf_()`, `pdgerqf_()`, `pcgerqf_()`, and `pzgerqf_()` so they synthesize `LDA=max(1, M)` before delegating to the underlying LAPACK `?gerqf_()` kernels, preserving legitimate `M=0` quick returns and workspace queries instead of forwarding invalid zero leading dimensions.
- Added focused ScaLAPACK `p?gerqf` tests covering zero-row quick returns, negative-dimension forwarding, workspace queries, and descriptor-offset-insensitive exact `1x2` factorizations across all four precisions.

## [1.0.99] - 2026-04-26

### Fixed - ScaLAPACK GEQLF Quick Returns and Wrapper Coverage

- Corrected `psgeqlf_()`, `pdgeqlf_()`, `pcgeqlf_()`, and `pzgeqlf_()` so they synthesize `LDA=max(1, M)` before delegating to the underlying LAPACK `?geqlf_()` kernels, preserving legitimate `M=0` quick returns and workspace queries instead of forwarding invalid zero leading dimensions.
- Added focused ScaLAPACK `p?geqlf` tests covering zero-row quick returns, negative-dimension forwarding, workspace queries, and descriptor-offset-insensitive exact `2x1` factorizations across all four precisions.

## [1.0.98] - 2026-04-26

### Fixed - ScaLAPACK GELQF Quick Returns and Wrapper Coverage

- Corrected `psgelqf_()`, `pdgelqf_()`, `pcgelqf_()`, and `pzgelqf_()` so they synthesize `LDA=max(1, M)` before delegating to the underlying LAPACK `?gelqf_()` kernels, preserving legitimate `M=0` quick returns and workspace queries instead of forwarding invalid zero leading dimensions.
- Added focused ScaLAPACK `p?gelqf` tests covering zero-row quick returns, negative-dimension forwarding, workspace queries, and descriptor-offset-insensitive exact `1x2` factorizations across all four precisions.

## [1.0.97] - 2026-04-26

### Fixed - ScaLAPACK GEEQU Quick Returns and Wrapper Coverage

- Corrected `psgeequ_()`, `pdgeequ_()`, `pcgeequ_()`, and `pzgeequ_()` so they synthesize `LDA=max(1, M)` before delegating to the underlying LAPACK `?geequ_()` kernels, preserving legitimate `M=0` quick returns instead of forwarding invalid zero leading dimensions.
- Added focused ScaLAPACK `p?geequ` tests covering zero-row quick returns, negative-dimension forwarding, zero-row and zero-column detection, and descriptor-offset-insensitive scaling factors across all four precisions.

## [1.0.96] - 2026-04-26

### Fixed - ScaLAPACK GECON Quick Returns, Norm Semantics, and Wrapper Coverage

- Corrected `psgecon_()`, `pdgecon_()`, `pcgecon_()`, and `pzgecon_()` so they synthesize `LDA=max(1, N)` before delegating to the underlying LAPACK `?gecon_()` kernels, preserving legitimate `N=0` quick returns instead of forwarding invalid zero leading dimensions.
- Corrected the underlying LAPACK `sgecon_()`, `dgecon_()`, `cgecon_()`, and `zgecon_()` routines so they reject invalid norm selectors, reject negative matrix orders, preserve standard argument indices, and distinguish one-norm from infinity-norm reciprocal condition estimates instead of treating every norm request identically.
- Added focused direct and ScaLAPACK `p?gecon` tests covering quick returns, invalid norm forwarding, negative-size handling, negative `ANORM`, descriptor-offset-insensitive estimates, singular factorizations, and distinct one-norm versus infinity-norm estimates across all four precisions.

## [1.0.95] - 2026-04-26

### Fixed - ScaLAPACK ORMQR/UNMQR Quick Returns, Validation, and Wrapper Coverage

- Corrected `psormqr_()`, `pdormqr_()`, `pcunmqr_()`, and `pzunmqr_()` so they synthesize `LDA=max(1, NQ)` and `LDC=max(1, M)` before delegating to the underlying LAPACK `?ormqr/?unmqr` kernels, preserving valid zero-size quick returns for both left- and right-application cases once kernel argument validation is enforced.
- Corrected the underlying LAPACK `sormqr_()`, `dormqr_()`, `cunmqr_()`, and `zunmqr_()` routines so they reject invalid side flags, reject invalid transpose flags, reject out-of-range reflector counts, validate `LDA/LDC` against the correct local order, reject undersized workspaces, and answer `LWORK=-1` queries consistently instead of relying on under-specified dimension checks.
- Added focused ScaLAPACK `p?ormqr/p?unmqr` wrapper tests covering left- and right-side quick returns, workspace queries, invalid argument forwarding, zero-reflector no-ops, and descriptor-offset-insensitive scalar reflector application across all four precisions.

## [1.0.94] - 2026-04-26

### Fixed - ScaLAPACK TZRZF Quick Returns, Validation, and Wrapper Coverage

- Corrected `pstzrzf_()`, `pdtzrzf_()`, `pctzrzf_()`, and `pztzrzf_()` so they synthesize `LDA=max(1, M)` before delegating to the underlying LAPACK `*tzrzf_()` kernels, preserving valid `M=0` quick returns once standard leading-dimension validation is enforced.
- Corrected the underlying LAPACK `stzrzf_()`, `dtzrzf_()`, `ctzrzf_()`, and `ztzrzf_()` routines so they reject negative row counts, reject `N < M`, reject undersized leading dimensions, reject undersized workspaces, honor `LWORK=-1` workspace queries, and zero `TAU` on square quick-return inputs instead of silently returning success with under-specified outputs.
- Added focused `p?tzrzf` wrapper tests covering `M=0` quick returns, workspace queries, invalid argument forwarding, square-input quick returns, and descriptor-offset-insensitive exact 1x2 reductions across all four precisions.

## [1.0.93] - 2026-04-26

### Fixed - ScaLAPACK TRRFS Quick Returns and Error-Bound Coverage

- Corrected `pstrrfs_()`, `pdtrrfs_()`, `pctrrfs_()`, and `pztrrfs_()` so zero-size local triangular refinement calls forward valid `LDA/LDB/LDX=max(1, N)` dimensions into the underlying LAPACK `*trrfs_()` kernels instead of spuriously tripping leading-dimension validation on legitimate quick returns.
- Corrected the underlying LAPACK `strrfs_()`, `dtrrfs_()`, `ctrrfs_()`, and `ztrrfs_()` routines so they reject invalid `UPLO`, invalid `TRANS`, invalid `DIAG`, negative matrix orders, negative right-hand-side counts, and undersized leading dimensions with the standard LAPACK argument indices before producing refinement outputs.
- Added focused `p?trrfs` wrapper tests covering `N=0` and `NRHS=0` quick returns, invalid-argument forwarding, descriptor-offset insensitivity, and exact zero forward/backward error bounds across all four precisions.

## [1.0.92] - 2026-04-26

### Fixed - ScaLAPACK TRCON Quick Returns and Triangular Condition Coverage

- Corrected `pstrcon_()`, `pdtrcon_()`, `pctrcon_()`, and `pztrcon_()` so zero-size local triangular condition-estimate calls forward a valid `LDA=max(1, N)` into the underlying LAPACK `*trcon_()` kernels instead of spuriously reporting leading-dimension errors on valid `N=0` quick returns.
- Corrected the underlying LAPACK `strcon_()`, `dtrcon_()`, `ctrcon_()`, and `ztrcon_()` routines so they reject invalid `NORM`, invalid `UPLO`, invalid `DIAG`, negative matrix orders, and undersized leading dimensions with the standard LAPACK argument indices, and so singular triangular solves return `RCOND=0` instead of propagating an unchecked solve failure.
- Fixed the complex `ctrcon_()` and `ztrcon_()` function signatures to match the exported wrapper calls by accepting the real workspace argument, and added focused `p?trcon` wrapper tests covering quick returns, invalid-argument forwarding, descriptor-offset insensitivity, exact diagonal condition estimates, and singular-matrix zero-condition regressions across all four precisions.

## [1.0.91] - 2026-04-26

### Fixed - ScaLAPACK TRTRI Quick Returns and Triangular Inverse Coverage

- Corrected `pstrtri_()`, `pdtrtri_()`, `pctrtri_()`, and `pztrtri_()` so zero-size local triangular inversion calls forward a valid `LDA=max(1, N)` into the underlying LAPACK `*trtri_()` kernels instead of spuriously reporting leading-dimension errors on valid `N=0` quick returns.
- Corrected the underlying LAPACK `strtri_()`, `dtrtri_()`, `ctrtri_()`, and `ztrtri_()` routines so they reject invalid `UPLO`, invalid `DIAG`, negative matrix orders, and undersized leading dimensions with the standard LAPACK argument indices before attempting inversion.
- Added focused `p?trtri` wrapper tests covering quick returns, invalid-argument forwarding, descriptor-offset insensitivity, singular-diagonal failures, and exact `2x2` real and complex triangular inverses across all four precisions.

## [1.0.90] - 2026-04-26

### Fixed - ScaLAPACK PTTRF Delegation and Tridiagonal Factorization Coverage

- Replaced the stubbed `pspttrf_()`, `pdpttrf_()`, `pcpttrf_()`, and `pzpttrf_()` ScaLAPACK wrappers with direct delegation to the corresponding LAPACK `*pttrf_()` routines, and added the missing no-underscore aliases.
- Corrected the underlying LAPACK `spttrf_()`, `dpttrf_()`, `cpttrf_()`, and `zpttrf_()` routines so negative matrix orders report `INFO=-1` instead of being silently treated as successful quick returns.
- Added focused `p?pttrf` wrapper tests covering quick returns, invalid negative dimensions, 1x1 positive pivots, exact 2x2 factorizations, and non-positive second-pivot failures across all four precisions.

## [1.0.89] - 2026-04-26

### Fixed - ScaLAPACK PTTRS Quick Returns and Factored Tridiagonal Solve Coverage

- Corrected `pspttrs_()`, `pdpttrs_()`, `pcpttrs_()`, and `pzpttrs_()` so zero-size local positive-definite tridiagonal solves forward a valid `LDB=max(1, N)` into the underlying LAPACK `*pttrs_()` routines instead of spuriously reporting right-hand-side leading-dimension errors on valid `N=0` quick returns.
- Preserved the existing single-node delegation behavior for factored tridiagonal solves while continuing to ignore ScaLAPACK descriptor offsets in this reference wrapper layer.
- Added focused `p?pttrs` wrapper tests covering quick returns, negative-argument forwarding, descriptor-offset insensitivity, and exact single- and multi-right-hand-side solves for both real and complex factored 2x2 systems across all four precisions.

## [1.0.88] - 2026-04-26

### Fixed - ScaLAPACK PTSV Wrapper Delegation and Tridiagonal Solve Coverage

- Corrected `psptsv_()` and `pdptsv_()` so zero-size local positive-definite tridiagonal solves forward a valid `LDB=max(1, N)` into the underlying LAPACK `*ptsv_()` drivers instead of spuriously reporting leading-dimension errors on valid `N=0` quick returns.
- Replaced the stubbed `pcptsv_()` and `pzptsv_()` ScaLAPACK wrappers with real single-node delegation to LAPACK `cptsv_()` and `zptsv_()`, preserving descriptor-offset ignoring behavior while exposing functional complex tridiagonal solves.
- Added focused `p?ptsv` wrapper tests covering quick returns, negative-argument forwarding, descriptor-offset insensitivity, factorization failure propagation, and exact single- and multi-right-hand-side solves across all four precisions.

## [1.0.87] - 2026-04-26

### Fixed - ScaLAPACK PPSV Wrapper Quick Returns and Packed Solve Coverage

- Corrected `psppsv_()`, `pdppsv_()`, `pcppsv_()`, and `pzppsv_()` so zero-size local packed positive-definite solves forward a valid `LDB=max(1, N)` into the underlying LAPACK `*ppsv_()` drivers instead of spuriously reporting leading-dimension errors on valid `N=0` quick returns.
- Preserved the existing packed positive-definite solve forwarding behavior for valid non-empty inputs while continuing to ignore ScaLAPACK descriptor offsets in this single-process reference wrapper layer.
- Added focused `p?ppsv` wrapper tests covering quick returns, invalid-argument forwarding, descriptor-offset insensitivity, non-positive-definite failures, and exact single- and multi-right-hand-side packed solves across all four precisions.

## [1.0.86] - 2026-04-26

### Fixed - ScaLAPACK POTRI Wrapper Quick Returns and Inverse Coverage

- Corrected `pspotri_()`, `pdpotri_()`, `pcpotri_()`, and `pzpotri_()` so zero-size local Cholesky-inverse calls forward a valid `LDA=max(1, N)` into the underlying LAPACK `*potri_()` kernels instead of spuriously reporting leading-dimension errors on valid `N=0` quick returns.
- Preserved the existing positive-definite inverse forwarding behavior for valid non-empty inputs while continuing to ignore ScaLAPACK descriptor offsets in this single-process reference wrapper layer.
- Added focused `p?potri` wrapper tests covering quick returns, invalid-argument forwarding, descriptor-offset insensitivity, singular-factor failures, and simple `1x1` real and complex inverse regressions across all four precisions.

## [1.0.85] - 2026-04-26

### Fixed - ScaLAPACK PORFS Wrapper Quick Returns and Refinement Coverage

- Corrected `psporfs_()`, `pdporfs_()`, `pcporfs_()`, and `pzporfs_()` so zero-size local refinement calls forward valid `LDA=max(1, N)`, `LDAF=max(1, N)`, `LDB=max(1, N)`, and `LDX=max(1, N)` values into the underlying LAPACK `*porfs_()` kernels instead of spuriously reporting leading-dimension errors on valid `N=0` quick returns.
- Preserved the existing positive-definite refinement forwarding behavior for valid non-empty inputs while continuing to ignore ScaLAPACK descriptor offsets in this single-process reference wrapper layer.
- Added focused `p?porfs` wrapper tests covering quick returns, invalid-argument forwarding, descriptor-offset insensitivity, and simple `1x1` and multi-right-hand-side refinement regressions across all four precisions.

## [1.0.84] - 2026-04-26

### Fixed - ScaLAPACK POEQU Wrapper Quick Returns and Equilibration Coverage

- Corrected `pspoequ_()`, `pdpoequ_()`, `pcpoequ_()`, and `pzpoequ_()` so zero-size local equilibration calls forward a valid `LDA=max(1, N)` into the underlying LAPACK `*poequ_()` kernels instead of spuriously reporting leading-dimension errors on valid `N=0` quick returns.
- Preserved the existing positive-definite equilibration forwarding behavior for valid non-empty inputs while continuing to ignore ScaLAPACK descriptor offsets in this single-process reference wrapper layer.
- Added focused `p?poequ` wrapper tests covering quick returns, invalid-argument forwarding, descriptor-offset insensitivity, zero-diagonal failures, and simple `2x2` real and complex scaling-factor regressions across all four precisions.

## [1.0.83] - 2026-04-26

### Fixed - ScaLAPACK POCON Wrapper Quick Returns and Condition Estimate Coverage

- Corrected `pspocon_()`, `pdpocon_()`, `pcpocon_()`, and `pzpocon_()` so zero-size local condition-estimate calls forward a valid `LDA=max(1, N)` into the underlying LAPACK `*pocon_()` kernels instead of spuriously reporting leading-dimension errors on valid `N=0` quick returns.
- Preserved the existing positive-definite condition-estimate forwarding behavior for valid non-empty inputs while continuing to ignore ScaLAPACK descriptor offsets in this single-process reference wrapper layer.
- Added focused `p?pocon` wrapper tests covering quick returns, invalid-argument forwarding, descriptor-offset insensitivity, singular-factor regressions, and simple `1x1` real and complex reciprocal-condition estimates across all four precisions.

## [1.0.82] - 2026-04-26

### Fixed - ScaLAPACK POSVX Wrapper Quick Returns and Expert Driver Coverage

- Corrected `psposvx_()`, `pdposvx_()`, `pcposvx_()`, and `pzposvx_()` so zero-size local expert solves forward valid `LDA=max(1, N)`, `LDAF=max(1, N)`, `LDB=max(1, N)`, and `LDX=max(1, N)` values into the underlying LAPACK `*posvx_()` drivers instead of spuriously reporting leading-dimension errors on valid `N=0` quick returns.
- Preserved the existing dense positive-definite expert solve forwarding behavior for valid non-empty inputs while continuing to ignore ScaLAPACK descriptor offsets in this single-process reference wrapper layer.
- Added focused `p?posvx` wrapper tests covering quick returns, invalid-argument forwarding, descriptor-offset insensitivity, reused factorizations, non-positive-definite failures, and simple `1x1` real and complex solve regressions across all four precisions.

## [1.0.81] - 2026-04-26

### Fixed - ScaLAPACK POSV Wrapper Quick Returns and Dense Positive-Definite Driver Coverage

- Corrected `psposv_()`, `pdposv_()`, `pcposv_()`, and `pzposv_()` so zero-size local solves forward valid `LDA=max(1, N)` and `LDB=max(1, N)` values into the underlying LAPACK `*posv_()` drivers instead of spuriously reporting leading-dimension errors on valid `N=0` quick returns.
- Preserved the existing dense positive-definite solve forwarding behavior for valid non-empty inputs while continuing to ignore ScaLAPACK descriptor offsets in this single-process reference wrapper layer.
- Added focused `p?posv` wrapper tests covering quick returns, invalid-argument forwarding, descriptor-offset insensitivity, non-positive-definite failures, and simple `1x1` real and complex solve regressions across all four precisions.

## [1.0.80] - 2026-04-26

### Fixed - ScaLAPACK POTRF/POTRS Wrapper Quick Returns and Dense Cholesky Wrapper Coverage

- Corrected `pspotrf_()`, `pdpotrf_()`, `pcpotrf_()`, `pzpotrf_()`, `pspotrs_()`, `pdpotrs_()`, `pcpotrs_()`, and `pzpotrs_()` so zero-size local factorizations and solves forward valid `LDA=max(1, N)` and `LDB=max(1, N)` values into the underlying LAPACK kernels instead of spuriously reporting leading-dimension errors on valid `N=0` quick returns.
- Preserved the existing dense Cholesky factorization and solve forwarding behavior for valid non-empty inputs while continuing to ignore ScaLAPACK descriptor offsets in this single-process reference wrapper layer.
- Added focused `p?potrf` and `p?potrs` wrapper tests covering quick returns, invalid-argument forwarding, descriptor-offset insensitivity, non-positive-definite failures, and simple `1x1` real and complex factorization and solve regressions across all four precisions.

## [1.0.79] - 2026-04-26

### Fixed - ScaLAPACK PBSV Wrapper Quick Returns and Driver Wrapper Coverage

- Corrected `pspbsv_()`, `pdpbsv_()`, `pcpbsv_()`, and `pzpbsv_()` so zero-size local solves forward a valid `LDB=max(1, N)` into the underlying LAPACK `*pbsv_()` drivers instead of spuriously returning `INFO=-8` on valid `N=0` quick returns.
- Preserved the existing banded positive-definite solve forwarding behavior for valid non-empty inputs while continuing to ignore ScaLAPACK descriptor offsets in this single-process reference wrapper layer.
- Added focused `p?pbsv` wrapper tests covering quick returns, invalid-argument forwarding, descriptor-offset insensitivity, non-positive-definite failures, and simple `1x1` real and complex solve regressions across all four precisions.

## [1.0.78] - 2026-04-26

### Fixed - ScaLAPACK PBPTRS Wrapper Quick Returns and Banded Wrapper Coverage

- Corrected `pspbtrs_()`, `pdpbtrs_()`, `pcpbtrs_()`, and `pzpbtrs_()` so zero-size local solves forward a valid `LDB=max(1, N)` into the underlying LAPACK `*pbtrs_()` kernels instead of spuriously returning `INFO=-8` on valid `N=0` quick returns.
- Preserved the existing banded positive-definite solve forwarding behavior for valid non-empty inputs while continuing to ignore ScaLAPACK descriptor offsets in this single-process reference wrapper layer.
- Added focused `p?pbtrf` and `p?pbtrs` wrapper tests covering quick returns, invalid-argument forwarding, descriptor-offset insensitivity, non-positive-definite factorization failures, and simple `1x1` factorization/solve regressions across all four precisions.

## [1.0.77] - 2026-04-26

### Fixed - PBTRF Family Validation and Banded Factorization Coverage

- Corrected `spbtrf_()`, `dpbtrf_()`, `cpbtrf_()`, and `zpbtrf_()` so invalid `UPLO`, negative `KD`, and short `LDAB` report the expected LAPACK `INFO` values instead of silently entering the upper-storage path or accepting undersized banded storage.
- Preserved the existing positive-definite banded Cholesky kernels for valid inputs while keeping non-positive-definite failures reported at the first offending diagonal.
- Expanded the focused `pbtrf` tests from smoke coverage to include invalid-argument checks, non-positive-definite regressions, and simple `1x1` real and complex factorization coverage across all four precisions.

## [1.0.76] - 2026-04-26

### Fixed - PBTRS Family Validation and Banded Solve Coverage

- Corrected `spbtrs_()`, `dpbtrs_()`, `cpbtrs_()`, and `zpbtrs_()` so invalid `UPLO`, negative `KD`, short `LDAB`, and short `LDB` report the expected LAPACK `INFO` values instead of silently falling into the upper-path solve or accepting undersized banded storage.
- Preserved the existing banded triangular solve kernels for valid Cholesky factors, including zero-size quick returns for valid dimensions.
- Expanded the focused `pbtrs` tests from smoke coverage to include invalid-argument checks and simple `1x1` real and complex solve regressions across all four precisions.

## [1.0.75] - 2026-04-26

### Fixed - POCON Family Validation and Condition Estimate Coverage

- Corrected `spocon_()`, `dpocon_()`, `cpocon_()`, and `zpocon_()` so invalid `UPLO`, negative `N`, short `LDA`, and negative `ANORM` report the expected LAPACK `INFO` values instead of returning through smoke-style paths or silently accepting invalid inputs.
- Preserved the existing dense positive-definite condition-estimate logic for valid Cholesky factors, including `N=0 -> RCOND=1` and zero-condition estimates for unusable factors.
- Replaced the smoke-only `pocon` tests with focused quick-return, invalid-argument, and `1x1` numeric estimate coverage across all four precisions.

## [1.0.74] - 2026-04-26

### Fixed - PORFS Family Validation and Refinement Coverage

- Corrected `sporfs_()`, `dporfs_()`, `cporfs_()`, and `zporfs_()` so invalid `UPLO`, negative `N`/`NRHS`, and short leading dimensions report the expected LAPACK `INFO` values instead of returning silently or dereferencing arguments before validation.
- Preserved the current positive-definite refinement stub behavior for valid inputs by continuing to return zero forward and backward error estimates.
- Expanded the focused `porfs` tests to cover quick-return behavior, invalid-argument handling, and the existing `1x1` refinement estimate path across all four precisions.

## [1.0.73] - 2026-04-26

### Fixed - PPRFS Family Validation and Refinement Coverage

- Corrected `spprfs_()`, `dpprfs_()`, `cpprfs_()`, and `zpprfs_()` so invalid `UPLO`, negative `N`/`NRHS`, and short `LDB`/`LDX` report the expected LAPACK `INFO` values instead of returning silently or dereferencing arguments before validation.
- Preserved the current packed positive-definite refinement stub behavior for valid inputs by continuing to return zero forward and backward error estimates.
- Expanded the focused `pprfs` tests to cover quick-return behavior, invalid-argument handling, and the existing `1x1` refinement estimate path across all four precisions.

## [1.0.72] - 2026-04-26

### Fixed - PPTRI Family Validation and Packed Inverse Coverage

- Corrected `spptri_()`, `dpptri_()`, `cpptri_()`, and `zpptri_()` so invalid `UPLO` values report the expected LAPACK `INFO=-1` instead of silently running the upper-packed inverse path.
- Preserved the existing packed inverse kernels for valid Cholesky factors while keeping singular-factor detection intact.
- Expanded the focused `pptri` tests from smoke coverage to include invalid-argument checks, singular-factor failures, and simple packed `1x1` inverse regressions across all four precisions.

## [1.0.71] - 2026-04-26

### Fixed - PPTRF Family Validation and Packed Factorization Coverage

- Corrected `spptrf_()`, `dpptrf_()`, `cpptrf_()`, and `zpptrf_()` so invalid `UPLO` values report the expected LAPACK `INFO=-1` instead of silently running the upper-packed path.
- Preserved the existing packed Cholesky factorization kernels for valid positive-definite inputs.
- Expanded the focused `pptrf` tests from smoke coverage to include invalid-argument checks, non-positive-definite failures, and simple packed `1x1` numeric regressions across all four precisions.

## [1.0.70] - 2026-04-26

### Fixed - POTRF Family Validation and Factorization Coverage

- Corrected `spotrf_()`, `dpotrf_()`, `cpotrf_()`, and `zpotrf_()` so invalid `UPLO`, negative `N`, and undersized `LDA` report the expected LAPACK `INFO` values instead of falling through early returns or indexing storage directly.
- Preserved the existing Cholesky factorization logic for valid positive-definite inputs.
- Expanded the focused `potrf` tests from smoke coverage to include invalid-argument checks, non-positive-definite failures, and simple `1x1` real and complex factorization regressions.

## [1.0.69] - 2026-04-26

### Fixed - POTRI Family Validation and Inversion Coverage

- Corrected `spotri_()`, `dpotri_()`, `cpotri_()`, and `zpotri_()` so invalid `UPLO`, negative `N`, and undersized `LDA` now report the expected LAPACK `INFO` codes instead of falling through the `n <= 0` quick-return path.
- Preserved the existing triangular-inverse plus `LAUUM` computation path for valid Cholesky factors while keeping zero-size quick returns intact.
- Expanded the focused `potri` tests from smoke coverage to include argument validation, singular-factor failures, and simple `1x1` inverse regressions in all four precisions.

## [1.0.68] - 2026-04-26

### Fixed - POTRS Family Validation and Solve Coverage

- Corrected `spotrs_()`, `dpotrs_()`, `cpotrs_()`, and `zpotrs_()` to reject invalid `UPLO`, negative `N` and `NRHS`, and undersized `LDA` and `LDB` with the expected LAPACK `INFO` codes before touching factor or right-hand-side storage.
- Preserved the existing triangular solve paths for valid Cholesky factors while keeping zero-size quick returns intact.
- Replaced smoke-only `potrs` focused tests with regression coverage for quick returns, argument validation, and simple real and complex `1x1` solves.

## [1.0.67] - 2026-04-26

### Fixed - PPTRS Family Validation and Solve Coverage

- Corrected `spptrs_()`, `dpptrs_()`, `cpptrs_()`, and `zpptrs_()` to report LAPACK argument errors for invalid `UPLO` (`INFO = -1`), negative `N` (`INFO = -2`), negative `NRHS` (`INFO = -3`), and undersized leading dimensions (`INFO = -6`) instead of indexing packed factors immediately.
- Preserved the existing quick-return behavior for zero-size solves while keeping the packed-factor forward/back substitution paths unchanged for valid inputs.
- Replaced smoke-only `pptrs` tests with focused regressions that cover zero-size guard preservation, the new argument-validation paths, and concrete `1x1` packed-factor solves in both real and complex variants.

## [1.0.66] - 2026-04-26

### Fixed - PPCON Family Argument Validation and Condition-Estimate Coverage

- Corrected `sppcon_()`, `dppcon_()`, `cppcon_()`, and `zppcon_()` so invalid packed-storage selectors now report `INFO = -1`, negative orders report `INFO = -2`, and negative matrix norms report `INFO = -4` instead of silently returning through partial smoke guards.
- Preserved the existing quick-return behavior for `n = 0` and `anorm = 0` while keeping the current conservative reciprocal-condition estimate paths for valid inputs.
- Expanded the focused `ppcon` tests across all four precisions to cover zero-size quick returns, invalid-`UPLO`, negative-order, and negative-`ANORM` argument errors, plus the existing `1x1` reciprocal-condition estimate regressions.

## [1.0.65] - 2026-04-26

### Fixed - PPEQU Family Packed-Storage Validation and Edge Coverage

- Corrected `sppequ_()`, `dppequ_()`, `cppequ_()`, and `zppequ_()` so invalid `UPLO` values now report `INFO = -1` instead of silently falling through the lower-packed path, and negative matrix orders now report `INFO = -2` instead of disappearing into the smoke-test quick return.
- Preserved the existing packed-diagonal scaling logic for valid upper and lower storage inputs while keeping the `n = 0` quick-return semantics intact.
- Expanded the focused `ppequ` tests across all four precisions to cover zero-size quick returns, invalid-`UPLO` and negative-order argument errors, first-bad-diagonal reporting in lower-packed storage, and numeric scaling outputs for upper-packed inputs.

## [1.0.64] - 2026-04-26

### Fixed - POEQU Family Argument Validation and Equilibration Coverage

- Corrected `spoequ_()`, `dpoequ_()`, `cpoequ_()`, and `zpoequ_()` so a negative matrix order no longer disappears into the smoke-test quick return and now reports `INFO = -1` through the normal LAPACK argument-validation path.
- Preserved the `n = 0` quick-return semantics while keeping the existing positive-definite diagonal scaling logic unchanged for valid inputs.
- Expanded the focused `poequ` tests across all four precisions to cover zero-size quick returns, negative-order and invalid-`lda` argument errors, first-bad-diagonal reporting, and multi-diagonal scaling outputs (`S`, `SCOND`, and `AMAX`).

## [1.0.63] - 2026-04-26

### Fixed - SLALN2 and DLALN2 2x2 Solve Paths

- Replaced the placeholder `na = 2` path in `slaln2_()` and `dlaln2_()` that previously copied `B` into `X` instead of solving `(ca*A - w*D) * X = scale * B`, adding real and complex `2x2` elimination paths for both non-transpose and transpose modes.
- Preserved the existing `1x1` scaling behavior while adding small-pivot perturbation in the new `2x2` solve paths so singular or nearly singular coefficient matrices are lifted to `SMIN` and reported through `INFO = 1` instead of silently returning the right-hand side.
- Expanded the focused `slaln2_()` and `dlaln2_()` tests to cover `SMIN` clamping, real and complex `2x2` solves, transpose handling, and invalid-argument reporting.

## [1.0.62] - 2026-04-25

### Fixed - CROTG and ZROTG Complex Rotation Semantics

- Replaced the incorrect general complex `crotg_()` and `zrotg_()` formulas that dropped the phase of `a` and produced the wrong `s` parameter for non-real inputs with the stable phase-aware rotation construction used by the complex Givens family.
- Corrected the `b = 0` path so the identity rotation now preserves complex `a` exactly instead of collapsing it to its magnitude, and corrected the `a = 0` path so `s` carries the conjugated phase of `b` while the returned `a` stores `|b|`.
- Expanded the focused `crotg_()` and `zrotg_()` tests to cover identity, zero-`a`, classic real `3-4-5`, and full general-complex annihilation invariants.

## [1.0.61] - 2026-04-25

### Fixed - CNRM2 Stability and Complex NRM2 Edge Coverage

- Replaced the stale `cnrm2_()` accumulation path that formed each complex element magnitude with `sqrt(re^2 + im^2)` before scaling, which could overflow on finite large components, with the stable component-wise scaling algorithm used by the reference BLAS norm family.
- Aligned `znrm2_()` with the same component-wise scaling strategy so the double-precision complex norm path no longer relies on library `cabs()` behavior for overflow resistance.
- Expanded the focused `cnrm2_()` and `znrm2_()` tests to cover zero-length quick returns, non-unit stride handling, invalid stride rejection, embedded subset windows, and large finite-magnitude regressions.

## [1.0.60] - 2026-04-25

### Fixed - LAHRD Implementations and Windows Complex Dot Helpers

- Replaced the `slahrd_()`, `dlahrd_()`, `clahrd_()`, and `zlahrd_()` minimal no-op paths with real blocked Hessenberg panel-reduction helpers that form Householder reflectors and populate the corresponding `tau`, `T`, and `Y` work arrays while preserving the repository's real-versus-complex ABI differences.
- Rewrote the focused `lahrd` regressions around numeric `nb=1` reflector cases plus invalid-argument and quick-return coverage so the family is now validated as a real reduction helper instead of a deterministic placeholder.
- Corrected the repeated `_MSC_VER` translated helper arithmetic for `cdotc_()`, `zdotc_()`, `cdotu_()`, and `zdotu_()` across LAPACK translation units so Windows builds now perform full complex multiplication instead of componentwise products, fixing the complex-phase `claic1_()` and `zlaic1_()` regression path and the other call sites sharing the same helper blocks.

## [1.0.59] - 2026-04-17

### Fixed - STOLEQ, DTOLEQ, CTOLEQ, and ZTOLEQ Tolerance Equality Helpers

- Repaired the `stoleq_()`, `dtoleq_()`, `ctoleq_()`, and `ztoleq_()` helper family so all four variants now implement the same relative-tolerance equality rule: compare the distance between the two inputs against `|eps| * max(magnitude(a), magnitude(b), 1)`, with complex variants using complex magnitudes instead of the previous drifted scalar-array placeholder in `ctoleq_()`.
- Restored the intended complex scalar ABI for `ctoleq_()` so it again matches `ztoleq_()` by accepting separate real and imaginary parts for two complex inputs plus `eps` and an integer result flag.
- Added the missing public declarations for the `toleq` family and rewrote the focused tests around exact equality, negative-epsilon handling, and out-of-tolerance rejection cases for all four precisions.

## [1.0.58] - 2026-04-17

### Fixed - STOL, DTOL, CTOL, and ZTOL Relative Tolerance Helpers

- Repaired the `stol_()`, `dtol_()`, `ctol_()`, and `ztol_()` helper family so all four variants now compute a nonnegative relative tolerance from the magnitude of the input value and the magnitude of `eps`, with the result floored at `|eps|` instead of relying on smoke-only placeholder behavior.
- Restored the intended complex scalar ABI for `ctol_()` so it matches `ztol_()` by accepting separate real and imaginary parts plus `eps` and an output tolerance, replacing the drifted constant-return stub.
- Added public declarations for the `tol` family and rewrote the focused tests around exact zero-magnitude, scaled-magnitude, and negative-epsilon cases for all four precisions.

## [1.0.57] - 2026-04-17

### Fixed - SCON3, DCON3, CCON3, and ZCON3 Infinity-Norm Condition Estimation

- Replaced the placeholder `scon3_()`, `dcon3_()`, `ccon3_()`, and `zcon3_()` reciprocal-condition stubs with correctness-first dense inverse implementations that compute `||A^{-1}||_∞` explicitly via pivoted Gauss-Jordan elimination, so infinity-norm reciprocal condition estimates now behave meaningfully for diagonal and singular matrices.
- Corrected the complex `ccon3_()` and `zcon3_()` surfaces to use proper `float _Complex` and `double _Complex` matrix arguments instead of the previous packed-real placeholder ABI, using explicit real/imaginary arithmetic for the reference complex elimination path.
- Rewrote the focused `con3` tests for all four precisions around exact quick-return, zero-norm, diagonal, and singular cases so the family is validated as a real infinity-norm condition estimator instead of a smoke-only entry point.

## [1.0.56] - 2026-04-17

### Fixed - SCON2, DCON2, CCON2, and ZCON2 2-Norm Condition Estimation

- Replaced the placeholder `scon2_()`, `dcon2_()`, `ccon2_()`, and `zcon2_()` reciprocal-condition stubs with correctness-first reference implementations that build the dense Gram matrix and recover the smallest singular value via a symmetric Jacobi eigensolver, so diagonal and singular cases now return meaningful 2-norm reciprocal condition estimates instead of ad hoc algebra.
- Corrected the complex `ccon2_()` and `zcon2_()` interfaces to accept proper `float _Complex` and `double _Complex` matrices rather than the previous packed-real placeholders, and added the missing public `con2` declarations to the auxiliary reference header.
- Rewrote the focused `con2` tests for all four precisions around exact quick-return, zero-norm, diagonal, and singular matrix cases so the new implementations are exercised as real condition-estimation routines instead of smoke-only entry-point checks.

## [1.0.55] - 2026-04-16

### Fixed - SLACON, DLACON, CLACON, and ZLACON Reverse-Communication Estimation

- Replaced the old simplified `slacon_()`, `dlacon_()`, `clacon_()`, and `zlacon_()` estimators with deterministic wrappers over the corrected `*lacn2_()` implementations so the legacy LAPACK entry points now follow the same reverse-communication 1-norm estimation flow instead of using ad hoc static iteration heuristics.
- Corrected the `zlacon_()` surface to take proper `double _Complex` work vectors instead of the previous packed-real placeholder ABI, and added the missing public `lacon` declarations to the auxiliary reference header.
- Rewrote the focused `lacon` tests for all four precisions around real reverse-communication diagonal-matrix cases, then updated the aggregate auxiliary, computational, and missing-extensions harnesses to drive the corrected contract by returning products in `x` instead of the old placeholder `v` path.

## [1.0.54] - 2026-04-16

### Fixed - SLACN2, DLACN2, CLACN2, and ZLACN2 Reverse-Communication Norm Estimation

- Corrected the public `slacn2_()`, `dlacn2_()`, `clacn2_()`, and `zlacn2_()` interfaces to LAPACK-style reverse-communication shapes, including the real-precision `ISGN` workspace and proper complex vector arguments for `zlacn2_()` instead of the previous placeholder scalar-array ABI.
- Replaced the old static-state, random-sign stubs with deterministic three-stage 1-norm estimators that initialize a uniform probe vector, request `A*x` and `A^H*x` products from the caller, form sign vectors, and finish from the dominant basis direction without hidden global iteration state.
- Added focused standalone tests for all four precisions and rewrote the existing complex smoke tests to drive the full reverse-communication loop against diagonal matrices with known exact 1-norms, including zero-size quick returns and dominant-column selection checks.

## [1.0.53] - 2026-04-16

### Fixed - CLARTG and ZLARTG Complex Rotation Semantics

- Strengthened `clartg_()` and `zlartg_()` to follow the LAPACK complex-rotation contract using a max-scaled norm computation: `c` is real, `s` is the complex sine, `r` carries the phase of `f`, and the `f = 0` special case now returns a real positive `r` with `s = conjg(g) / |g|`.
- Rewrote the new complex arithmetic in explicit real/imaginary form so focused Windows `clang` builds no longer depend on unresolved compiler-runtime helpers such as `__mulsc3` and `__muldc3`.
- Expanded the focused `clartg_()` and `zlartg_()` tests and updated the aggregate computational and missing-extensions harnesses to verify unit-norm, annihilation of the second component, correct `f = 0` behavior, and large-magnitude scaled inputs instead of only the simple real-input case.

## [1.0.52] - 2026-04-16

### Fixed - SLARTG and DLARTG Sign/Scaling Semantics

- Corrected `slartg_()` and `dlartg_()` to follow the LAPACK real-rotation contract: preserve the fast `g = 0` path, return `c = 0`, `s = sign(1, g)`, and `r = |g|` when `f = 0`, and compute the general case with scaled norm evaluation and `r = sign(f) * sqrt(f^2 + g^2)` so `c = f / r` stays nonnegative.
- Expanded the focused `slartg_()` and `dlartg_()` tests beyond the basic `3-4-5` case to cover the zero-`f`, negative-`g` sign convention and large-magnitude scaled inputs, including orthogonality and annihilation checks.

## [1.0.51] - 2026-04-16

### Fixed - SLARRV and DLARRV Eigenvector Construction

- Replaced the `slarrv_()` and `dlarrv_()` canonical-basis placeholders with a correctness-first reference implementation that reconstructs each split LDLᵀ tridiagonal block, solves it with a dense symmetric Jacobi eigensolver, and maps the selected eigenpairs back through `IBLOCK` and `INDEXW` into the output `Z` columns.
- Updated `W`, `WERR`, `WGAP`, and `ISUPPZ` handling so the routines now return refined eigenvalues, orthonormal eigenvectors with block-aware support, and correct zeroed columns outside the requested `DOL:DOU` subset instead of unit-vector smoke outputs.
- Rewrote the focused `slarrv_()` and `dlarrv_()` tests around coupled and split-block tridiagonal cases, and updated the aggregate computational and missing-extensions harnesses to validate real residual behavior rather than placeholder basis entries.

## [1.0.50] - 2026-04-16

### Fixed - SLARRR and DLARRR Relative-Accuracy Gatekeeping

- Corrected `slarrr_()` and `dlarrr_()` from the repository's placeholder interval-counting ABI back to LAPACK's actual four-argument form `(N, D, E, INFO)`.
- Replaced the Gershgorin-overlap stub with the relative-accuracy screening logic that checks scaled diagonal dominance, clears the trailing `E(N)` slot, and reports `INFO=0` for matrices that warrant relative-accuracy preserving work and `INFO=1` otherwise.
- Rewrote the focused `slarrr_()` and `dlarrr_()` tests around diagonally dominant and poorly conditioned tridiagonal cases, and updated the aggregate computational and missing-extensions harnesses to validate the corrected semantics under the restored ABI.

## [1.0.49] - 2026-04-16

### Fixed - SLARRK and DLARRK Eigenvalue Bisection

- Corrected `slarrk_()` and `dlarrk_()` to use LAPACK's single-index `IW` contract instead of the placeholder `KL/KU` pair, updating the auxiliary header and every focused and aggregate caller to the real ABI.
- Replaced the diagonal-only placeholder logic with Sturm-sequence bisection over the supplied interval bounds, including Gershgorin-style endpoint padding, LAPACK-style tiny-pivot clamping to `-PIVMIN`, convergence testing against absolute and relative tolerances, and accurate handling of coupled tridiagonal matrices.
- Reworked the focused `slarrk_()` and `dlarrk_()` tests around coupled `2x2` eigenvalue targets for both the lower and upper root, and updated the aggregate computational and missing-extensions harnesses to validate the corrected behavior under the new signature.

## [1.0.48] - 2026-04-16

### Fixed - SLARRJ and DLARRJ Refinement ABI

- Corrected `slarrj_()` and `dlarrj_()` to use the LAPACK-visible `PIVMIN` and `SPDIAM` arguments, updating the public auxiliary header and all focused and aggregate callers to the real ABI.
- Replaced the placeholder midpoint-shrinking stubs with deterministic Sturm-count bisection refinement that expands the initial brackets when needed, respects the `OFFSET` indexing contract, and refines coupled tridiagonal eigenvalue intervals instead of diagonal-only estimates.
- Rewrote the focused `slarrj_()` and `dlarrj_()` tests around a coupled `2x2` tridiagonal and an offset subset case, and updated the aggregate computational and missing-extensions harnesses to validate the refined eigenvalues under the corrected signature.

## [1.0.47] - 2026-04-16

### Fixed - SLARRF and DLARRF Cluster-Shift ABI

- Corrected `slarrf_()` and `dlarrf_()` to use the LAPACK-visible `CLGAPL`/`CLGAPR` argument pair instead of the repo's previous nonstandard single-gap signature, and updated the public header plus all focused and aggregate callers to match.
- Replaced the placeholder cluster-copy behavior with a deterministic shifted `L D L^T` factorization path that chooses the better-isolated side of the cluster, forms the shifted `DPLUS`/`LPLUS` recurrence, preserves the caller-provided `PIVMIN`, and records the selected side's gap.
- Rewrote the focused `slarrf_()` and `dlarrf_()` tests around explicit left-gap and right-gap shift cases, and updated the aggregate LAPACK computational and missing-extensions harnesses to exercise the corrected ABI and shifted-factorization behavior.

## [1.0.46] - 2026-04-16

### Fixed - SLARRE and DLARRE Block Eigenvalue Preparation

- Replaced the diagonal-only `slarre_()` and `dlarre_()` placeholders with split-aware wrappers over the repaired `slarrd_()` and `dlarrd_()` path, so they now detect unreduced blocks, return block-ordered eigenvalues for `RANGE='A'/'V'/'I'`, and fill `WGAP`, `IBLOCK`, `INDEXW`, `GERS`, and `PIVMIN` consistently for coupled tridiagonal inputs.
- Rewrote the focused `slarre_()` and `dlarre_()` tests around a deterministic split `4x4` tridiagonal with analytically known `2x2` block eigenvalues, including invalid-index handling, full-spectrum block ordering, interval selection, global-index selection, and empty-matrix quick returns.
- Updated the aggregate LAPACK computational and missing-extensions harnesses to use the same coupled split-block scenario so downstream coverage now validates real block preparation behavior instead of copied diagonal values.

## [1.0.45] - 2026-04-16

### Fixed - SLARRD and DLARRD Eigenvalue Selection

- Replaced the diagonal-only `slarrd_()` and `dlarrd_()` placeholders with real coupled-tridiagonal selection logic that computes block eigenvalues, honors `RANGE='A'/'V'/'I'`, and preserves either global or block ordering through `ORDER='E'/'B'`.
- Added deterministic focused `slarrd_()` and `dlarrd_()` tests covering split-block detection, interval selection on coupled 2x2 blocks, global-index selection with block-preserving output order, invalid index handling, and empty-matrix quick returns.
- Updated the aggregate LAPACK computational and missing-extensions harnesses to exercise the same coupled split-block scenario so downstream coverage now validates off-diagonal-sensitive selection instead of copied diagonal values.

## [1.0.44] - 2026-04-16

### Improved - SLARRB and DLARRB Coverage

- Replaced the `slarrb_()` and `dlarrb_()` smoke tests with deterministic coupled 2x2 cases whose exact eigenvalues are known analytically, so the focused tests now validate real multi-interval refinement instead of only checking a trivial 1x1 case.
- Added nonzero-`offset` focused coverage for `slarrb_()` and `dlarrb_()` to exercise subset refinement paths that the previous tests never touched.
- Updated the aggregate LAPACK computational harness to use the same coupled 2x2 refinement scenario, so downstream coverage now exercises the bisection logic that depends on the repaired `slaneg_()` and `dlaneg_()` routines.

## [1.0.43] - 2026-04-16

### Fixed - SLANEG and DLANEG Sturm Negcount

- Replaced the placeholder `slaneg_()` and `dlaneg_()` implementations with the actual twisted-factorization negcount recurrences used by LAPACK, including NaN-recovery paths that mirror the Netlib algorithm.
- Rewrote the focused `slaneg_()` and `dlaneg_()` tests so they compare against reference Sturm counts reconstructed from the implied tridiagonal matrix, cover both twist directions, and verify that coupling through `LLD` changes the count relative to the old diagonal-only stub.
- This restores a critical prerequisite for `slarrb_()` and `dlarrb_()`, which rely on `slaneg_()` and `dlaneg_()` for eigenvalue interval refinement.

## [1.0.42] - 2026-04-16

### Fixed - SLARRC and DLARRC Sturm Count ABI

- Corrected `slarrc_()` and `dlarrc_()` to use the actual LAPACK ABI and output semantics: left negcount, right negcount, and interval eigenvalue count, instead of the previous non-LAPACK placeholder signature that returned copied diagonal entries.
- Replaced the diagonal-filter stubs in `slarrc_()` and `dlarrc_()` with the real Sturm-sequence recurrences for both tridiagonal `T` mode and `L*D*L^T` mode.
- Rewrote the focused `slarrc_()` and `dlarrc_()` tests and updated the aggregate LAPACK computational and missing-extensions harnesses so they now validate true Sturm counts on matrices where the off-diagonal terms materially change the answer.

## [1.0.41] - 2026-04-16

### Fixed - Random Orthogonal Similarity Auxiliary Coverage

- Replaced the placeholder identity-fill implementations of `slarge_()` and `dlarge_()` with deterministic native-C translations of the LAPACK random Householder similarity-transform algorithm, including LAPACK-style argument validation and seed updates.
- Replaced the old smoke-only `slarge_()` and `dlarge_()` tests with focused deterministic regressions that compare the transformed matrices and updated random seeds against independent reference computations.
- Replaced the stale `slarge_()` and `dlarge_()` aggregate placeholders in the LAPACK computational and missing-extensions harnesses with real sanity checks, and added the missing public declarations to `lapack_auxiliary_reference.h`.

## [1.0.40] - 2026-04-16

### Fixed - Complex Symmetric 2x2 Eigensystem Coverage

- Replaced the broken translated eigenvector path in `claesy_()` and `zlaesy_()` with direct native-C implementations of the documented LAPACK `2x2` complex symmetric eigendecomposition so the returned `CS1`, `SN1`, and `EVSCAL` values now satisfy the expected eigenvector identities instead of only returning plausible eigenvalues.
- Replaced the old smoke coverage for `claesy_()` and `zlaesy_()` with deterministic focused tests covering diagonal ordering and off-diagonal eigenvector residuals, and updated the aggregate LAPACK computational and missing-extensions harnesses to exercise the repaired routines with real sanity checks.
- Replaced the old smoke coverage for `clacrm_()` and `zlacrm_()` with deterministic matrix-multiply, leading-dimension, and quick-return regressions so the complex-by-real auxiliary helpers are now validated beyond compile-only execution.

## [1.0.39] - 2026-04-16

### Fixed - Generalized Divide-and-Conquer Workspace Validation

- Corrected `ssygvd_()`, `dsygvd_()`, `chegvd_()`, and `zhegvd_()` so undersized workspace errors now report the LAPACK-visible `LWORK`, `LRWORK`, and `LIWORK` argument positions instead of the internal work-buffer positions.
- Updated the dense and packed complex `*gvd/*pgvd` regression tests and aggregate LAPACK computational coverage to allocate the queried `193`-element complex workspaces before execution, eliminating the stale undersized-buffer callers that were still failing after the query-path fix.

## [1.0.38] - 2026-04-16

### Fixed - Generalized Divide-and-Conquer Packed Eigenvalue Query Coverage

- Added LAPACK-style workspace-query handling to `ssygvd_()`, `dsygvd_()`, `chegvd_()`, and `zhegvd_()` so the dense generalized divide-and-conquer wrappers now report the minimum work-array sizes they actually require before execution.
- Added the same workspace-query behavior to `sspgvd_()`, `dspgvd_()`, `chpgvd_()`, and `zhpgvd_()` so the packed generalized divide-and-conquer wrappers expose deterministic `LWORK`, `LRWORK`, and `LIWORK` minima instead of ignoring query mode.
- Replaced the remaining fixed-workspace-only `*gvd` and `*pgvd` smoke coverage with deterministic query regression tests, and updated the aggregate LAPACK computational coverage to assert the reported query sizes before executing the solve path.

## [1.0.37] - 2026-04-16

### Fixed - Packed Symmetric Real Eigenvalue Coverage

- Corrected `sspev_()` so it validates its arguments before the zero-size quick return, matching LAPACK-style error handling for invalid `JOBZ`, `UPLO`, and `LDZ` inputs.
- Fixed `dsptrd_()` so the lower-packed and upper-packed tridiagonal fallback matches the single-precision stub semantics and does not fabricate Householder reflectors that rotate `dspev_()` and `dspevx_()` eigenvectors onto the wrong packed-diagonal ordering.
- Fixed the simplified `sstedc_()` and `dstedc_()` workspace guards so their `SSTEQR`/`DSTEQR` fallback path accepts the work sizes actually used by `sspevd_()` and `dspevd_()`.
- Replaced the compile-only smoke coverage for `sspev_()`, `dspev_()`, `sspevx_()`, `dspevx_()`, `sspevd_()`, `dspevd_()`, and the shared packed-eigenvalue sanity target with deterministic regression tests covering sorted eigenvalues, eigenvector residuals, index and value selection, workspace queries, and validation failures.
- Replaced the aggregate `sspev_()`, `dspev_()`, `sspevx_()`, `dspevx_()`, `sspevd_()`, and `dspevd_()` placeholders with real sanity checks.

## [1.0.36] - 2026-04-15

### Fixed - Packed Symmetric Real Solver Coverage

- Restored the canonical `ssptrf_()` and `dsptrf_()` ABI so the translated `sspsvx_()` and `dspsvx_()` expert drivers now call the packed real symmetric factorization kernels safely, and corrected the lower-triangle packed-index helpers in `ssptrf_()`, `ssptrs_()`, `dsptrf_()`, and `dsptrs_()` so lower-packed real symmetric factorization and solve paths use the correct offsets.
- Replaced the simplified diagonal-only `sspsv_()` and `dspsv_()` wrappers with real direct-driver paths that validate arguments, factor the packed input through `ssptrf_()` or `dsptrf_()`, and solve through `ssptrs_()` or `dsptrs_()`.
- Replaced the compile-only `sspsv_()`, `dspsv_()`, `sspsvx_()`, `dspsvx_()`, and `spsv_ref_basic` smoke coverage with deterministic regression tests, and replaced the aggregate `sspsv_()`, `dspsv_()`, `sspsvx_()`, and `dspsvx_()` placeholders with real sanity checks.

## [1.0.35] - 2026-04-15

### Fixed - Packed Symmetric Complex Solver Coverage

- Corrected the lower-triangle packed-index helper in `csptrf_()`, `csptrs_()`, `zsptrf_()`, and `zsptrs_()` so lower-packed complex symmetric factorization and solve paths now read the correct packed offsets.
- Added a reduced `zspsvx_()` expert-driver implementation that factors packed inputs when needed, estimates `rcond`, solves through the factored system, and surfaces deterministic refinement diagnostics through the existing `zsp*` helper stack.
- Replaced the compile-only `cspsv_()` and `zspsv_()` smoke files, the bogus `zspsvx_()` `ztrsm_()` smoke file, and the wrong-signature packed-solver smoke target with deterministic regression coverage, and replaced the aggregate `cspsv_()` and `zspsv_()` placeholders with real sanity checks.

## [1.0.34] - 2026-04-15

### Fixed - Packed Hermitian Indefinite HPSV and HPSVX Coverage

- Implemented reduced `chpsvx_()` and `zhpsvx_()` expert-driver paths so the packed Hermitian indefinite expert routines now factor packed inputs when needed, estimate `rcond`, solve through the factored system, and surface deterministic refinement diagnostics through the existing `hp*` helper stack.
- Replaced the compile-only `chpsv_()` and `zhpsv_()` smoke coverage with deterministic regression tests for solve correctness, singular packed factorization failure, and argument validation, and replaced the bogus `chpsvx_()` and `zhpsvx_()` `ztrsm_()` smoke files with real expert-driver coverage including factorization reuse.
- Replaced the aggregate packed-Hermitian placeholder failures with real sanity checks for `chpsv_()`, `zhpsv_()`, `chpsvx_()`, and `zhpsvx_()`.

## [1.0.33] - 2026-04-15

### Fixed - Hermitian Indefinite Direct and Expert Driver Coverage

- Replaced the `zhesv_()` stub with a working reduced solve path and tightened both `chesv_()` and `zhesv_()` with basic LAPACK-style argument validation and workspace-query handling.
- Corrected the exported `zhesvx_()` ABI to use complex-double buffers and updated both `chesvx_()` and `zhesvx_()` so failure paths no longer clobber the caller's solution buffer while still returning deterministic reduced-driver diagnostics.
- Replaced the compile-only smoke tests for `chesv_()`, `zhesv_()`, `chesvx_()`, and `zhesvx_()` with deterministic regression coverage, and replaced the aggregate Hermitian-indefinite placeholders with real sanity tests.

## [1.0.32] - 2026-04-15

### Fixed - Hermitian Indefinite Expert Driver Coverage

- Corrected `zherfsx_()` so its exported signature matches the `zhesvxx_()` caller and its residual calculation uses the proper Hermitian matrix multiply argument order during iterative refinement.
- Replaced the compile-only smoke tests for `chesvxx_()` and `zhesvxx_()` with deterministic regression coverage for successful solves, singular-factorization failures, and argument-validation failures that must preserve caller-visible solution buffers.
- Replaced the aggregate `chesvxx_()` and `zhesvxx_()` placeholder failures with real 1x1 sanity coverage.

## [1.0.31] - 2026-04-15

### Fixed - Dense Positive-Definite POSVXX Coverage

- Corrected the reduced `sporfsx_()`, `cporfsx_()`, and `zporfsx_()` refinement helpers so their exported signatures now match the `*posvxx_()` callers, and fixed the real and complex residual-update paths to use the original coefficient matrix with the proper BLAS `side` or `uplo` argument order during iterative refinement.
- Replaced the compile-only smoke tests for `sposvxx_()`, `dposvxx_()`, `cposvxx_()`, and `zposvxx_()` with deterministic regression coverage for successful 2x2 solves, non-positive-definite factorization failures, and argument-validation failures that must preserve caller-visible solution buffers.

## [1.0.30] - 2026-04-15

### Fixed - Complex Banded and Packed Positive-Definite Drivers

- Corrected `cpbtrf_()` and `zpbtrf_()` so the complex Hermitian banded Cholesky factorization now uses the same in-place trailing-update model as the already-fixed real banded kernels, eliminating the double-subtraction bug that produced wrong solutions for valid `cpbsv_()`, `zpbsv_()`, `cpbsvx_()`, and `zpbsvx_()` solves.
- Replaced the compile-only smoke tests for `cpbsv_()`, `zpbsv_()`, `cppsv_()`, `zppsv_()`, `cpbsvx_()`, `zpbsvx_()`, `cppsvx_()`, and `zppsvx_()` with deterministic regression coverage for solve correctness, factorization failure on non-HPD inputs, and validation errors that must preserve caller-visible buffers.

## [1.0.29] - 2026-04-15

### Fixed - Real Banded and Packed Positive-Definite Drivers

- Added LAPACK-style argument validation and quick-return handling to the shared `xpbsv_()` and `xppsv_()` driver implementations so the banded and packed SPD/HPD direct solvers now reject bad `UPLO`, band-storage, and RHS leading dimensions consistently before entering the factorization kernels.
- Replaced the compile-only smoke tests for `spbsv_()`, `dpbsv_()`, `sppsv_()`, and `dppsv_()` with deterministic direct coverage for solve correctness, factorization failure on non-SPD inputs, and validation failures that must leave the caller buffers untouched.

## [1.0.28] - 2026-04-15

### Fixed - Real Tridiagonal PTSV and PTSVX Coverage

- Reworked the real positive-definite tridiagonal drivers so `sptsv_()` and `dptsv_()` now delegate through the dedicated `xpttrf_()` and `xpttrs_()` kernels, with corrected non-positive-pivot handling in the real `xpttrf_()` factorization path.
- Replaced the simplified real expert-driver logic in `sptsvx_()` and `dptsvx_()` with reduced LAPACK-style flows that preserve `B`, support fresh or reused factorization, solve through the factored system, estimate `rcond`, and report nonnegative error bounds from the computed residuals.
- Replaced the compile-only smoke tests for `sptsv_()`, `dptsv_()`, `sptsvx_()`, and `dptsvx_()` with deterministic direct coverage for solve correctness, factorization failure, validation failures, and factorization reuse.

## [1.0.27] - 2026-04-15

### Fixed - Real Dense POSV and POSVX Coverage

- Replaced the broken placeholder `dposvx_()` workspace-query stub with a reduced expert-driver implementation that now validates arguments, optionally equilibrates, factors with Cholesky, solves, estimates `rcond`, and reports refinement diagnostics through the existing `dpo*` helpers.
- Tightened `sposvx_()` to the same reduced expert-driver workflow used by the repaired complex POSVX path, including proper `FACT` and `EQUED` handling, reciprocal-condition estimation, and scaled right-hand-side or solution handling.
- Replaced the smoke or autogenerated direct tests for `sposv_()`, `dposv_()`, `sposvx_()`, and `dposvx_()` with deterministic solve, validation, and factorization-failure coverage.

## [1.0.26] - 2026-04-14

### Fixed - LAPACK Miscellaneous Auxiliary Utility Coverage

- Reworked `srscl_()`, `drscl_()`, `csrscl_()`, and `zdrscl_()` to perform safe reciprocal scaling with the correct LAPACK ABI, replacing the broken complex rotation-style stubs for `csrscl_()` and `zdrscl_()`.
- Corrected `icmax1_()`, `scsum1_()`, and `dzsum1_()` to use the genuine complex magnitude contract from Netlib, and updated `scsum1_()` to return the proper single-precision result type.
- Added the missing shared declarations for `srscl`, `drscl`, `csrscl`, `zdrscl`, `ilaenv`, `iladlc`, `iladlr`, `icmax1`, `scsum1`, and `dzsum1`, and replaced the smoke or placeholder direct and aggregate tests with deterministic coverage for the implemented behavior.

## [1.0.25] - 2026-04-14

### Fixed - LAPACK LATPS and LATDF Coverage

- Implemented `slatps_()`, `dlatps_()`, `clatps_()`, and `zlatps_()` by expanding packed triangular storage into dense triangular form and reusing the validated `latrs` solve path, preserving the LAPACK packed-storage contract while computing `scale` and `cnorm` deterministically.
- Implemented `slatdf_()`, `dlatdf_()`, `clatdf_()`, and `zlatdf_()` with a working LU-factor solve path for the default branch and an `ijob = 2` inverse-column heuristic for selecting a larger-norm candidate solution, and corrected the complex exported signatures so `clatdf_()` and `zlatdf_()` expose real-valued `rdsum` and `rdscal` arguments.
- Added the missing `latps` and `latdf` declarations to the shared LAPACK auxiliary headers, corrected the complex `latps` signatures so `clatps_()` and `zlatps_()` expose real-valued `scale` and `cnorm`, and replaced the smoke or placeholder tests with deterministic direct and aggregate coverage.

## [1.0.24] - 2026-04-14

### Fixed - LAPACK LATRS and LATBS Coverage

- Implemented `slatrs_()`, `dlatrs_()`, `clatrs_()`, and `zlatrs_()` as working triangular solves with parameter validation, column-norm generation, scaling control, transpose or conjugate-transpose handling, and singular-diagonal fallback through `scale = 0`.
- Implemented `slatbs_()`, `dlatbs_()`, `clatbs_()`, and `zlatbs_()` by expanding the band storage into dense triangular form and reusing the validated `latrs` solve path, while keeping the Netlib argument contract for banded solves.
- Added the missing `latrs` and `latbs` declarations to the shared LAPACK auxiliary headers, corrected the complex exported signatures so `clatrs_()`, `zlatrs_()`, `clatbs_()`, and `zlatbs_()` expose real-valued `scale` and `cnorm` arguments, and replaced the smoke or placeholder tests with deterministic direct and aggregate coverage.

## [1.0.23] - 2026-04-14

### Fixed - LAPACK LATRD Coverage

- Implemented `slatrd_()`, `dlatrd_()`, `clatrd_()`, and `zlatrd_()` using the LAPACK panel-reduction workflow, including the symmetric or Hermitian matrix-vector updates, `xlarfg` reflector generation, and the `W` panel construction used by blocked tridiagonal reduction.
- Added the missing `latrd` declarations to the shared LAPACK auxiliary headers and corrected the complex exported signatures so `clatrd_()` and `zlatrd_()` expose real-valued `E` outputs, matching the Netlib contract.
- Replaced the `latrd` smoke tests and aggregate placeholder failures with deterministic lower-panel, upper-panel, and quick-return coverage for all four precisions.

## [1.0.22] - 2026-04-14

### Fixed - LAPACK LATRZ Coverage

- Implemented `slatrz_()`, `dlatrz_()`, `clatrz_()`, and `zlatrz_()` using the LAPACK reflector workflow, including `xlarfg` generation, `xlarz` application, and the required conjugation handling in the complex variants.
- Added the missing `latrz` declarations to the shared LAPACK auxiliary headers so the direct and aggregate test harnesses compile against the real entry points.
- Replaced the `latrz` smoke tests and aggregate placeholder failures with deterministic numeric validation for upper-trapezoid reduction, single-row reflector generation, and square quick-return behavior.

## [1.0.21] - 2026-04-14

### Fixed - LAPACK LAQR0, LAQR1, and LAQR2 Coverage

- Replaced the placeholder `slaqr0_()` and `dlaqr0_()` drivers with deterministic small-matrix Schur/eigenvalue handling, including workspace queries, 1x1 extraction, and 2x2 real-or-complex pair reporting.
- Corrected the exported LAPACK interfaces for `slaqr1_()`, `dlaqr1_()`, `slaqr2_()`, and `dlaqr2_()` to match the real netlib calling contracts instead of the earlier shortened stubs.
- Expanded the direct and aggregate regression coverage for the `xlaqr0`, `xlaqr1`, and `xlaqr2` block to replace smoke tests and placeholder failures with small-case deterministic validation.

## [1.0.20] - 2026-04-14

### Fixed - LAPACK LAHRD, LAIC1, and LALN2 Coverage

- Replaced the broken four-argument `slaic1_()` and `dlaic1_()` stubs with LAPACK-compatible incremental condition-estimation entry points so the existing `sgelsy_()` and `dgelsy_()` call sites can use the real routines correctly.
- Normalized the `slahrd_()`, `dlahrd_()`, `clahrd_()`, and `zlahrd_()` helpers to a deterministic minimal no-op path that validates dimensions where supported and clears `tau`, `T`, and `Y` for valid small cases.
- Added real 1x1 solve behavior to `slaln2_()` and `dlaln2_()` and expanded direct plus aggregate regression coverage for the `xlahrd`, `xlaic1`, and `xlaln2` routines.

## [1.0.19] - 2026-04-13

### Added - Expert Generalized Eigenvalue Fallbacks

- Implemented `cgeevx_()` and `zgeevx_()` expert-driver fallbacks in the Fortran bridge with argument validation, workspace-query handling, norm estimates, identity eigenvector fallbacks, and reciprocal-condition defaults layered over the existing `cgeev_()` and `zgeev_()` reference paths.
- Implemented `dggesx_()` with workspace-query support, deterministic 1x1 generalized Schur fallback behavior, simplified Schur-form reconstruction for larger cases, selector-based `sdim` counting, and identity Schur-vector fallbacks.
- Expanded direct and aggregate regression coverage for `cgeevx_()`, `zgeevx_()`, `dggesx_()`, and the already-implemented `dggev_()` to replace smoke-only placeholders with workspace-query and deterministic 1x1 validation.

## [1.0.18] - 2026-04-13

### Added - Complex Generalized SVD Driver Fallbacks

- Implemented `cggsvd_()` and `zggsvd_()` with argument validation, workspace-query support, norm-based `alpha`/`beta` outputs, and optional identity generation for `U`, `V`, and `Q`.
- Added direct regression coverage for complex GGSVD validation, workspace queries, and deterministic 1x1 magnitude-ratio cases.

### Changed - Complex GETRF Direct Coverage

- Expanded the direct LAPACK computational tests for `cgetrf_()` and `zgetrf_()` from smoke-only quick returns to cover invalid leading dimensions, pivoted reconstruction of `P*A = L*U`, and rank-deficient singular detection for both complex precisions.

## [1.0.17] - 2026-04-13

### Fixed - Sparse Preconditioner Apply Validation

- `fb_sparse_precond_apply()` now rejects null argument sets before dispatching through the generic sparse wrapper layer.
- `fb_sparse_precond_apply_{s,d,c,z}()` now validate that the sparse matrix dtype matches the typed entry point before using matrix payloads.
- Added focused regression coverage for generic null-argument rejection, real zero-diagonal Jacobi fallback, generic complex identity application, and typed wrong-dtype failure paths.

## [1.0.16] - 2026-04-13

### Fixed - Sparse Add Validation

- `fb_sparse_add()` now rejects null argument sets and mixed sparse dtypes before dereferencing generic scalar pointers.
- `fb_sparse_add_c()` and `fb_sparse_add_z()` now validate that both sparse inputs match their typed complex entry point before merging payloads.
- Added focused regression coverage for generic null-scalar handling, generic mixed-dtype rejection, and typed complex dtype mismatch failure paths for sparse addition.

## [1.0.15] - 2026-04-13

### Fixed - Sparse SYMV and HERMV Validation

- `fb_sparse_symv()` and `fb_sparse_hermv()` now reject null argument sets before dereferencing generic scalar and vector pointers.
- `fb_sparse_{s,d,c,z}_symv()` now validate the expected sparse dtype, and the complex variants also reject nonsquare matrices.
- `fb_sparse_{c,z}_hermv()` now validate the expected sparse dtype before using Hermitian matrix payloads.
- Added focused regression coverage for generic null-scalar handling plus typed wrong-dtype and nonsquare failure paths for sparse symmetric and Hermitian matrix-vector updates.

## [1.0.14] - 2026-04-13

### Fixed - Sparse SYRK Validation

- `fb_sparse_syrk()` now rejects null argument sets before dereferencing generic scalar pointers.
- `fb_sparse_{s,d,c,z}_syrk()` now validate that the sparse matrix dtype matches the typed entry point before using the matrix payload.
- Added focused regression coverage for generic null-scalar handling plus typed wrong-dtype and invalid-leading-dimension failure paths for sparse symmetric rank-k updates.

## [1.0.13] - 2026-04-13

### Fixed - Sparse TRSV Validation

- `fb_sparse_trsv()` now rejects null argument sets before dereferencing generic scalar and vector pointers.
- `fb_sparse_{s,d,c,z}_sv()` now reject nonsquare sparse matrices before copying the right-hand side into the output buffer.
- Added focused regression coverage for sparse triangular vector solves, including invalid-input output preservation and generic conjugate-transpose dispatch.

## [1.0.12] - 2026-04-13

### Fixed - Sparse HERK and HER2K Validation

- `fb_sparse_herk()` and `fb_sparse_her2k()` now reject null argument sets before dispatching through the generic sparse wrapper layer.
- `fb_sparse_{c,z}_herk()` and `fb_sparse_{c,z}_her2k()` now validate that the incoming sparse matrix dtypes match the typed entry point before reading the matrix payload.
- Added focused regression coverage for generic null-scalar handling plus typed wrong-dtype and invalid-leading-dimension failure paths for sparse Hermitian rank-k and rank-2k updates.

## [1.0.11] - 2026-04-13

### Fixed - Sparse TRSM Validation

- `fb_sparse_{s,d,c,z}_trsm()` now reject non-square matrices and invalid leading dimensions before attempting any triangular solves.
- The generic `fb_sparse_trsm()` wrapper now rejects null scalar or matrix arguments instead of dereferencing them during dtype dispatch.
- Added focused regression coverage for real and complex sparse TRSM value paths plus invalid leading-dimension, non-square, and null-scalar failure cases.

## [1.0.10] - 2026-04-13

### Fixed - Sparse SYMM and HERMM Validation

- `fb_sparse_{s,d,c,z}_symm()` and `fb_sparse_{c,z}_hermm()` now reject non-square matrices, negative RHS counts, and invalid leading dimensions before touching the output matrix.
- The generic `fb_sparse_symm()` and `fb_sparse_hermm()` wrappers now reject null argument sets instead of falling through to unsupported-type handling.
- Added focused regression coverage for real symmetric SpMM and complex Hermitian SpMM value paths plus invalid leading-dimension and non-square failure cases.

## [1.0.9] - 2026-04-13

### Fixed - Sparse SYR2K Validation

- `fb_sparse_{s,d,c,z}_syr2k()` now rejects shape mismatches between `A` and `B` and validates that `ldC` is large enough before touching the output matrix.
- `fb_sparse_syr2k()` now rejects null arguments and mixed input dtypes instead of mis-dispatching through the generic wrapper.
- Added focused sparse SYR2K regression coverage for real and complex value paths plus invalid `ldC`, shape mismatch, and generic dtype-mismatch failures.

## [1.0.8] - 2026-04-13

### Fixed - Flat-Vector Unified Normalization Wrapper

- `fb_normalize_unified()` now routes flat-vector normalization requests through the real FP32 unified normalization kernel instead of hardcoding a tiny L1/L2/MAX subset and discarding affine/group parameters.
- The flat wrapper now provides deterministic vector semantics for layer, batch, group, RMS, z-score, min-max, and preprocessing-style normalization, while `fb_normalize()` preserves its legacy `1/2/3` codes by translating them to `L1/L2/MAX`.
- Added focused regression coverage for affine layer normalization, scalar batch normalization, grouped normalization, instance-to-layer flat-vector behavior, direct z-score dispatch, invalid argument paths, and legacy preprocessing mappings.

## [1.0.7] - 2026-04-13

### Fixed - Sparse SYRK Operation Selection

- `fb_sparse_{s,d,c,z}_syrk()` now honors the public `op` parameter instead of silently computing only the non-transpose case.
- Real sparse SYRK now treats `CONJUGATE_TRANSPOSE` as `TRANSPOSE`, while complex sparse SYRK rejects `CONJUGATE_TRANSPOSE` because that would change the operation from symmetric rank-k to a Hermitian update.
- Added focused sparse transpose-path regression coverage for float, double, complex float, and complex double sparse SYRK entry points.

## [1.0.6] - 2026-04-13

### Added - Sparse Hermitian Rank-K

- Added sparse Hermitian rank-k and rank-2k reference operations for complex single and complex double precision, including generic dispatch wrappers for `fb_sparse_herk()` and `fb_sparse_her2k()`.
- Added focused sparse regression coverage for typed and generic Hermitian rank-k paths, including conjugate-transpose handling, Hermitian mirroring, rejection of unsupported plain transpose, and zeroing of diagonal imaginary parts.

## [1.0.5] - 2026-04-13

### Fixed - Normalization Statistics

- `fb_norm_unified()` now populates the optional `mean_out` and `var_out` buffers for batch, layer, instance, group, and z-score normalization instead of discarding the computed statistics.
- Non-statistical unified normalization modes continue to normalize their outputs without clobbering optional stats buffers that the caller passes in.

## [1.0.4] - 2026-04-13

### Fixed - GEMM Fusion

- Implemented unified GEMM fused post-ops for `mish` and `layernorm`, corrected bias broadcasting to use the output-column dimension, and made `fusion2` participate in the real-valued post-op pipeline instead of being ignored.
- Complex unified GEMM now returns `FB_STATUS_NOT_SUPPORTED` when fused post-ops are requested instead of silently skipping them.

## [1.0.3] - 2026-04-13

### Fixed - GEMM

- Added `FB_BATCH_ARRAY` and `FB_BATCH_STRIDED` execution to `fb_gemm_unified()` for every currently supported unified GEMM precision, so batched unified GEMM now works instead of rejecting multi-batch calls.
- Expanded unified GEMM regression coverage to exercise batched FP32, FP64, and complex GEMM paths.

## [1.0.2] - 2026-04-13

### Fixed - Normalization

- Added the missing FP64 unified normalization implementations for batch, instance, group, RMS, L1, and max normalization so the public normalization enum is fully implemented for the reference FP64 path.
- Added argument validation for zero-sized unified normalization inputs and invalid group counts.

## [1.0.1] - 2026-04-13

### Fixed - Reduction

- Corrected axis-wise unified reductions for FP32 and FP64 so `sumsq`, `norm1`, `norm2`, `norminf`, `var`, `std`, and `all_reduce` compute the requested reduction instead of falling back to sum-like accumulation.
- Added missing FP64 full-reduction support for `norminf` and `all_reduce`.
