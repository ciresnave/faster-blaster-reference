/* posv_pbsv_ppsv_impl.c - Symmetric/Hermitian positive-definite system solvers
 *
 * SPOSV/DPOSV/CPOSV/ZPOSV   - Dense SPD/HPD: Cholesky factor then solve
 * SPBSV/DPBSV/CPBSV/ZPBSV   - Banded SPD/HPD: banded Cholesky factor then solve
 * SPPSV/DPPSV/CPPSV/ZPPSV   - Packed SPD/HPD: packed Cholesky factor then solve
 *
 * Algorithm: xPOTRF / xPBTRF / xPPTRF (factorize), then
 *            xPOTRS / xPBTRS / xPPTRS (triangular solve).
 */

#include <string.h>
#include <fbr_export.h>

/* ============================================================================
 * External declarations for computational routines
 * ============================================================================ */

/* Dense Cholesky */
extern void spotrf_(const char *, const int *, float *, const int *, int *);
extern void spotrs_(const char *, const int *, const int *, const float *, const int *, float *, const int *, int *);
extern void dpotrf_(const char *, const int *, double *, const int *, int *);
extern void dpotrs_(const char *, const int *, const int *, const double *, const int *, double *, const int *, int *);
extern void cpotrf_(const char *, const int *, float _Complex *, const int *, int *);
extern void cpotrs_(const char *, const int *, const int *, const float _Complex *, const int *, float _Complex *,
                    const int *, int *);
extern void zpotrf_(const char *, const int *, double _Complex *, const int *, int *);
extern void zpotrs_(const char *, const int *, const int *, const double _Complex *, const int *, double _Complex *,
                    const int *, int *);

/* Banded Cholesky */
extern void spbtrf_(const char *, const int *, const int *, float *, const int *, int *);
extern void spbtrs_(const char *, const int *, const int *, const int *, const float *, const int *, float *,
                    const int *, int *);
extern void dpbtrf_(const char *, const int *, const int *, double *, const int *, int *);
extern void dpbtrs_(const char *, const int *, const int *, const int *, const double *, const int *, double *,
                    const int *, int *);
extern void cpbtrf_(const char *, const int *, const int *, float _Complex *, const int *, int *);
extern void cpbtrs_(const char *, const int *, const int *, const int *, const float _Complex *, const int *,
                    float _Complex *, const int *, int *);
extern void zpbtrf_(const char *, const int *, const int *, double _Complex *, const int *, int *);
extern void zpbtrs_(const char *, const int *, const int *, const int *, const double _Complex *, const int *,
                    double _Complex *, const int *, int *);

/* Packed Cholesky */
extern void spptrf_(const char *, const int *, float *, int *);
extern void spptrs_(const char *, const int *, const int *, const float *, float *, const int *, int *);
extern void dpptrf_(const char *, const int *, double *, int *);
extern void dpptrs_(const char *, const int *, const int *, const double *, double *, const int *, int *);
extern void cpptrf_(const char *, const int *, float _Complex *, int *);
extern void cpptrs_(const char *, const int *, const int *, const float _Complex *, float _Complex *, const int *,
                    int *);
extern void zpptrf_(const char *, const int *, double _Complex *, int *);
extern void zpptrs_(const char *, const int *, const int *, const double _Complex *, double _Complex *, const int *,
                    int *);

/* ============================================================================
 * SPOSV / DPOSV / CPOSV / ZPOSV  — Dense positive-definite solve
 *   A * X = B  where A is symmetric/Hermitian positive-definite (stored as
 *   upper or lower triangular).
 * ============================================================================ */

FBR_EXPORT void sposv_(char *uplo, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, int *info) {
    spotrf_(uplo, n, a, lda, info);
    if (*info != 0)
        return;
    spotrs_(uplo, n, nrhs, a, lda, b, ldb, info);
}

FBR_EXPORT void dposv_(char *uplo, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, int *info) {
    dpotrf_(uplo, n, a, lda, info);
    if (*info != 0)
        return;
    dpotrs_(uplo, n, nrhs, a, lda, b, ldb, info);
}

FBR_EXPORT void cposv_(char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *b, int *ldb, int *info) {
    cpotrf_(uplo, n, a, lda, info);
    if (*info != 0)
        return;
    cpotrs_(uplo, n, nrhs, a, lda, b, ldb, info);
}

FBR_EXPORT void zposv_(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *b, int *ldb, int *info) {
    zpotrf_(uplo, n, a, lda, info);
    if (*info != 0)
        return;
    zpotrs_(uplo, n, nrhs, a, lda, b, ldb, info);
}

/* ============================================================================
 * SPBSV / DPBSV / CPBSV / ZPBSV  — Banded positive-definite solve
 *   A * X = B  where A is symmetric/Hermitian positive-definite banded
 *   (stored in band storage format, kd super/sub-diagonals).
 * ============================================================================ */

FBR_EXPORT void spbsv_(char *uplo, int *n, int *kd, int *nrhs, float *ab, int *ldab, float *b, int *ldb, int *info) {
    spbtrf_(uplo, n, kd, ab, ldab, info);
    if (*info != 0)
        return;
    spbtrs_(uplo, n, kd, nrhs, ab, ldab, b, ldb, info);
}

FBR_EXPORT void dpbsv_(char *uplo, int *n, int *kd, int *nrhs, double *ab, int *ldab, double *b, int *ldb, int *info) {
    dpbtrf_(uplo, n, kd, ab, ldab, info);
    if (*info != 0)
        return;
    dpbtrs_(uplo, n, kd, nrhs, ab, ldab, b, ldb, info);
}

FBR_EXPORT void cpbsv_(char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *ldab, float _Complex *b, int *ldb,
            int *info) {
    cpbtrf_(uplo, n, kd, ab, ldab, info);
    if (*info != 0)
        return;
    cpbtrs_(uplo, n, kd, nrhs, ab, ldab, b, ldb, info);
}

FBR_EXPORT void zpbsv_(char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab, double _Complex *b, int *ldb,
            int *info) {
    zpbtrf_(uplo, n, kd, ab, ldab, info);
    if (*info != 0)
        return;
    zpbtrs_(uplo, n, kd, nrhs, ab, ldab, b, ldb, info);
}

/* ============================================================================
 * SPPSV / DPPSV / CPPSV / ZPPSV  — Packed positive-definite solve
 *   A * X = B  where A is symmetric/Hermitian positive-definite in packed
 *   storage (upper or lower triangle stored column-wise in 1-D array).
 * ============================================================================ */

FBR_EXPORT void sppsv_(char *uplo, int *n, int *nrhs, float *ap, float *b, int *ldb, int *info) {
    spptrf_(uplo, n, ap, info);
    if (*info != 0)
        return;
    spptrs_(uplo, n, nrhs, ap, b, ldb, info);
}

FBR_EXPORT void dppsv_(char *uplo, int *n, int *nrhs, double *ap, double *b, int *ldb, int *info) {
    dpptrf_(uplo, n, ap, info);
    if (*info != 0)
        return;
    dpptrs_(uplo, n, nrhs, ap, b, ldb, info);
}

FBR_EXPORT void cppsv_(char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *b, int *ldb, int *info) {
    cpptrf_(uplo, n, ap, info);
    if (*info != 0)
        return;
    cpptrs_(uplo, n, nrhs, ap, b, ldb, info);
}

FBR_EXPORT void zppsv_(char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *b, int *ldb, int *info) {
    zpptrf_(uplo, n, ap, info);
    if (*info != 0)
        return;
    zpptrs_(uplo, n, nrhs, ap, b, ldb, info);
}

/* cpbsv: no-underscore C alias for Fortran-convention cpbsv_ */
FBR_EXPORT void cpbsv(char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *ldab, float _Complex *b, int *ldb,
            int *info) {
    cpbsv_(uplo, n, kd, nrhs, ab, ldab, b, ldb, info);
}

/* cposv: no-underscore C alias for Fortran-convention cposv_ */
FBR_EXPORT void cposv(char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *b, int *ldb, int *info) {
    cposv_(uplo, n, nrhs, a, lda, b, ldb, info);
}

/* cppsv: no-underscore C alias for Fortran-convention cppsv_ */
FBR_EXPORT void cppsv(char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *b, int *ldb, int *info) {
    cppsv_(uplo, n, nrhs, ap, b, ldb, info);
}

/* dpbsv: no-underscore C alias for Fortran-convention dpbsv_ */
FBR_EXPORT void dpbsv(char *uplo, int *n, int *kd, int *nrhs, double *ab, int *ldab, double *b, int *ldb, int *info) {
    dpbsv_(uplo, n, kd, nrhs, ab, ldab, b, ldb, info);
}

/* dposv: no-underscore C alias for Fortran-convention dposv_ */
FBR_EXPORT void dposv(char *uplo, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, int *info) {
    dposv_(uplo, n, nrhs, a, lda, b, ldb, info);
}

/* dppsv: no-underscore C alias for Fortran-convention dppsv_ */
FBR_EXPORT void dppsv(char *uplo, int *n, int *nrhs, double *ap, double *b, int *ldb, int *info) {
    dppsv_(uplo, n, nrhs, ap, b, ldb, info);
}

/* spbsv: no-underscore C alias for Fortran-convention spbsv_ */
FBR_EXPORT void spbsv(char *uplo, int *n, int *kd, int *nrhs, float *ab, int *ldab, float *b, int *ldb, int *info) {
    spbsv_(uplo, n, kd, nrhs, ab, ldab, b, ldb, info);
}

/* sposv: no-underscore C alias for Fortran-convention sposv_ */
FBR_EXPORT void sposv(char *uplo, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, int *info) {
    sposv_(uplo, n, nrhs, a, lda, b, ldb, info);
}

/* sppsv: no-underscore C alias for Fortran-convention sppsv_ */
FBR_EXPORT void sppsv(char *uplo, int *n, int *nrhs, float *ap, float *b, int *ldb, int *info) {
    sppsv_(uplo, n, nrhs, ap, b, ldb, info);
}

/* zpbsv: no-underscore C alias for Fortran-convention zpbsv_ */
FBR_EXPORT void zpbsv(char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab, double _Complex *b, int *ldb,
            int *info) {
    zpbsv_(uplo, n, kd, nrhs, ab, ldab, b, ldb, info);
}

/* zposv: no-underscore C alias for Fortran-convention zposv_ */
FBR_EXPORT void zposv(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *b, int *ldb, int *info) {
    zposv_(uplo, n, nrhs, a, lda, b, ldb, info);
}

/* zppsv: no-underscore C alias for Fortran-convention zppsv_ */
FBR_EXPORT void zppsv(char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *b, int *ldb, int *info) {
    zppsv_(uplo, n, nrhs, ap, b, ldb, info);
}
