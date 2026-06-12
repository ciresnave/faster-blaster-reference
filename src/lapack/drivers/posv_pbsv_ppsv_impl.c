/* posv_pbsv_ppsv_impl.c - Symmetric/Hermitian positive-definite system solvers
 *
 * SPOSV/DPOSV/CPOSV/ZPOSV   - Dense SPD/HPD: Cholesky factor then solve
 * SPBSV/DPBSV/CPBSV/ZPBSV   - Banded SPD/HPD: banded Cholesky factor then solve
 * SPPSV/DPPSV/CPPSV/ZPPSV   - Packed SPD/HPD: packed Cholesky factor then solve
 *
 * Algorithm: xPOTRF / xPBTRF / xPPTRF (factorize), then
 *            xPOTRS / xPBTRS / xPPTRS (triangular solve).
 */

#include <ctype.h>
#include <fbr_export.h>
#include <string.h>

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
extern void xerbla_(char *srname, int *info);

static int fb_posv_validate_inputs(char *routine_name, char uplo, int n, int nrhs, int lda, int ldb, int *info) {
    char upper_uplo = (char)toupper((unsigned char)uplo);

    *info = 0;
    if (upper_uplo != 'U' && upper_uplo != 'L') {
        *info = -1;
    } else if (n < 0) {
        *info = -2;
    } else if (nrhs < 0) {
        *info = -3;
    } else if (lda < ((n > 0) ? n : 1)) {
        *info = -5;
    } else if (ldb < ((n > 0) ? n : 1)) {
        *info = -7;
    }

    if (*info != 0) {
        int parameter_index = -*info;

        xerbla_(routine_name, &parameter_index);
        return 0;
    }

    return 1;
}

static int fb_pbsv_validate_inputs(char *routine_name, char uplo, int n, int kd, int nrhs, int ldab, int ldb,
                                   int *info) {
    char upper_uplo = (char)toupper((unsigned char)uplo);

    *info = 0;
    if (upper_uplo != 'U' && upper_uplo != 'L') {
        *info = -1;
    } else if (n < 0) {
        *info = -2;
    } else if (kd < 0) {
        *info = -3;
    } else if (nrhs < 0) {
        *info = -4;
    } else if (ldab < ((kd > 0) ? (kd + 1) : 1)) {
        *info = -6;
    } else if (ldb < ((n > 0) ? n : 1)) {
        *info = -8;
    }

    if (*info != 0) {
        int parameter_index = -*info;

        xerbla_(routine_name, &parameter_index);
        return 0;
    }

    return 1;
}

static int fb_ppsv_validate_inputs(char *routine_name, char uplo, int n, int nrhs, int ldb, int *info) {
    char upper_uplo = (char)toupper((unsigned char)uplo);

    *info = 0;
    if (upper_uplo != 'U' && upper_uplo != 'L') {
        *info = -1;
    } else if (n < 0) {
        *info = -2;
    } else if (nrhs < 0) {
        *info = -3;
    } else if (ldb < ((n > 0) ? n : 1)) {
        *info = -6;
    }

    if (*info != 0) {
        int parameter_index = -*info;

        xerbla_(routine_name, &parameter_index);
        return 0;
    }

    return 1;
}

/* ============================================================================
 * SPOSV / DPOSV / CPOSV / ZPOSV  — Dense positive-definite solve
 *   A * X = B  where A is symmetric/Hermitian positive-definite (stored as
 *   upper or lower triangular).
 * ============================================================================ */

FBR_EXPORT void sposv_(const char *uplo, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, int *info) {
    char routine_name[] = "SPOSV ";
    char uplo_ch;

    uplo_ch = *uplo;

    if (!fb_posv_validate_inputs(routine_name, uplo_ch, *n, *nrhs, *lda, *ldb, info) || *n == 0 || *nrhs == 0) {
        return;
    }

    spotrf_(&uplo_ch, n, a, lda, info);
    if (*info != 0)
        return;
    spotrs_(&uplo_ch, n, nrhs, a, lda, b, ldb, info);
}

FBR_EXPORT void dposv_(const char *uplo, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, int *info) {
    char routine_name[] = "DPOSV ";
    char uplo_ch;

    uplo_ch = *uplo;

    if (!fb_posv_validate_inputs(routine_name, uplo_ch, *n, *nrhs, *lda, *ldb, info) || *n == 0 || *nrhs == 0) {
        return;
    }

    dpotrf_(&uplo_ch, n, a, lda, info);
    if (*info != 0)
        return;
    dpotrs_(&uplo_ch, n, nrhs, a, lda, b, ldb, info);
}

FBR_EXPORT void cposv_(const char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *b, int *ldb,
                       int *info) {
    char routine_name[] = "CPOSV ";
    char uplo_ch;

    uplo_ch = *uplo;

    if (!fb_posv_validate_inputs(routine_name, uplo_ch, *n, *nrhs, *lda, *ldb, info) || *n == 0 || *nrhs == 0) {
        return;
    }

    cpotrf_(&uplo_ch, n, a, lda, info);
    if (*info != 0)
        return;
    cpotrs_(&uplo_ch, n, nrhs, a, lda, b, ldb, info);
}

FBR_EXPORT void zposv_(const char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *b, int *ldb,
                       int *info) {
    char routine_name[] = "ZPOSV ";
    char uplo_ch;

    uplo_ch = *uplo;

    if (!fb_posv_validate_inputs(routine_name, uplo_ch, *n, *nrhs, *lda, *ldb, info) || *n == 0 || *nrhs == 0) {
        return;
    }

    zpotrf_(&uplo_ch, n, a, lda, info);
    if (*info != 0)
        return;
    zpotrs_(&uplo_ch, n, nrhs, a, lda, b, ldb, info);
}

/* ============================================================================
 * SPBSV / DPBSV / CPBSV / ZPBSV  — Banded positive-definite solve
 *   A * X = B  where A is symmetric/Hermitian positive-definite banded
 *   (stored in band storage format, kd super/sub-diagonals).
 * ============================================================================ */

FBR_EXPORT void spbsv_(const char *uplo, int *n, int *kd, int *nrhs, float *ab, int *ldab, float *b, int *ldb,
                       int *info) {
    char routine_name[] = "SPBSV ";
    char uplo_ch;

    uplo_ch = *uplo;

    if (!fb_pbsv_validate_inputs(routine_name, uplo_ch, *n, *kd, *nrhs, *ldab, *ldb, info) || *n == 0 || *nrhs == 0) {
        return;
    }

    spbtrf_(&uplo_ch, n, kd, ab, ldab, info);
    if (*info != 0)
        return;
    spbtrs_(&uplo_ch, n, kd, nrhs, ab, ldab, b, ldb, info);
}

FBR_EXPORT void dpbsv_(const char *uplo, int *n, int *kd, int *nrhs, double *ab, int *ldab, double *b, int *ldb,
                       int *info) {
    char routine_name[] = "DPBSV ";
    char uplo_ch;

    uplo_ch = *uplo;

    if (!fb_pbsv_validate_inputs(routine_name, uplo_ch, *n, *kd, *nrhs, *ldab, *ldb, info) || *n == 0 || *nrhs == 0) {
        return;
    }

    dpbtrf_(&uplo_ch, n, kd, ab, ldab, info);
    if (*info != 0)
        return;
    dpbtrs_(&uplo_ch, n, kd, nrhs, ab, ldab, b, ldb, info);
}

FBR_EXPORT void cpbsv_(const char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *ldab, float _Complex *b,
                       int *ldb, int *info) {
    char routine_name[] = "CPBSV ";
    char uplo_ch;

    uplo_ch = *uplo;

    if (!fb_pbsv_validate_inputs(routine_name, uplo_ch, *n, *kd, *nrhs, *ldab, *ldb, info) || *n == 0 || *nrhs == 0) {
        return;
    }

    cpbtrf_(&uplo_ch, n, kd, ab, ldab, info);
    if (*info != 0)
        return;
    cpbtrs_(&uplo_ch, n, kd, nrhs, ab, ldab, b, ldb, info);
}

FBR_EXPORT void zpbsv_(const char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab, double _Complex *b,
                       int *ldb, int *info) {
    char routine_name[] = "ZPBSV ";
    char uplo_ch;

    uplo_ch = *uplo;

    if (!fb_pbsv_validate_inputs(routine_name, uplo_ch, *n, *kd, *nrhs, *ldab, *ldb, info) || *n == 0 || *nrhs == 0) {
        return;
    }

    zpbtrf_(&uplo_ch, n, kd, ab, ldab, info);
    if (*info != 0)
        return;
    zpbtrs_(&uplo_ch, n, kd, nrhs, ab, ldab, b, ldb, info);
}

/* ============================================================================
 * SPPSV / DPPSV / CPPSV / ZPPSV  — Packed positive-definite solve
 *   A * X = B  where A is symmetric/Hermitian positive-definite in packed
 *   storage (upper or lower triangle stored column-wise in 1-D array).
 * ============================================================================ */

FBR_EXPORT void sppsv_(char *uplo, int *n, int *nrhs, float *ap, float *b, int *ldb, int *info) {
    char routine_name[] = "SPPSV ";

    if (!fb_ppsv_validate_inputs(routine_name, *uplo, *n, *nrhs, *ldb, info) || *n == 0 || *nrhs == 0) {
        return;
    }

    spptrf_(uplo, n, ap, info);
    if (*info != 0)
        return;
    spptrs_(uplo, n, nrhs, ap, b, ldb, info);
}

FBR_EXPORT void dppsv_(char *uplo, int *n, int *nrhs, double *ap, double *b, int *ldb, int *info) {
    char routine_name[] = "DPPSV ";

    if (!fb_ppsv_validate_inputs(routine_name, *uplo, *n, *nrhs, *ldb, info) || *n == 0 || *nrhs == 0) {
        return;
    }

    dpptrf_(uplo, n, ap, info);
    if (*info != 0)
        return;
    dpptrs_(uplo, n, nrhs, ap, b, ldb, info);
}

FBR_EXPORT void cppsv_(char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *b, int *ldb, int *info) {
    char routine_name[] = "CPPSV ";

    if (!fb_ppsv_validate_inputs(routine_name, *uplo, *n, *nrhs, *ldb, info) || *n == 0 || *nrhs == 0) {
        return;
    }

    cpptrf_(uplo, n, ap, info);
    if (*info != 0)
        return;
    cpptrs_(uplo, n, nrhs, ap, b, ldb, info);
}

FBR_EXPORT void zppsv_(char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *b, int *ldb, int *info) {
    char routine_name[] = "ZPPSV ";

    if (!fb_ppsv_validate_inputs(routine_name, *uplo, *n, *nrhs, *ldb, info) || *n == 0 || *nrhs == 0) {
        return;
    }

    zpptrf_(uplo, n, ap, info);
    if (*info != 0)
        return;
    zpptrs_(uplo, n, nrhs, ap, b, ldb, info);
}

