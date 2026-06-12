/* Banded Symmetric Eigenvalue Problem (SBEV family)
 *
 * SBEV/DSBEV: Eigenvalue decomposition of banded symmetric/Hermitian matrices
 *             Mostly used for matrices with limited bandwidth
 *
 * Algorithm:
 *   1. Reduce banded matrix to tridiagonal (SBTRD)
 *   2. Apply tridiagonal eigenvalue solver (STEV)
 *   3. Back-transform eigenvectors if requested
 *
 * Input:
 *   - UPLO: 'U' (upper) or 'L' (lower) triangle
 *   - KD: Bandwidth (number of superdiagonals or subdiagonals)
 *   - AB: Banded matrix in packed storage
 */

#include <blas_reference.h>
#include <stdlib.h>

extern void sspev_(char *jobz, char *uplo, int *n, float *ap, float *w, float *z, int *ldz, float *work, int *info);
extern void dspev_(char *jobz, char *uplo, int *n, double *ap, double *w, double *z, int *ldz, double *work, int *info);

static int fb_sbev_wants_vectors(char jobz) {
    return jobz == 'V' || jobz == 'v';
}

static int fb_sbev_valid_jobz(char jobz) {
    return jobz == 'N' || jobz == 'n' || jobz == 'V' || jobz == 'v';
}

static int fb_sbev_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static int fb_sbev_min_ldz(int n, int want_vectors) {
    if (!want_vectors) {
        return 1;
    }
    return (n > 1) ? n : 1;
}

static void fb_ssbev_band_to_packed_upper(float *ap, const float *ab, int ldab, int n, int kd) {
    int index = 0;

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row <= col; ++row) {
            float value = 0.0F;

            if ((col - row) <= kd) {
                value = ab[(kd + row - col) + (col * ldab)];
            }
            ap[index++] = value;
        }
    }
}

static void fb_ssbev_band_to_packed_lower(float *ap, const float *ab, int ldab, int n, int kd) {
    int index = 0;

    for (int col = 0; col < n; ++col) {
        for (int row = col; row < n; ++row) {
            float value = 0.0F;

            if ((row - col) <= kd) {
                value = ab[(row - col) + (col * ldab)];
            }
            ap[index++] = value;
        }
    }
}

static void fb_dsbev_band_to_packed_upper(double *ap, const double *ab, int ldab, int n, int kd) {
    int index = 0;

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row <= col; ++row) {
            double value = 0.0;

            if ((col - row) <= kd) {
                value = ab[(kd + row - col) + (col * ldab)];
            }
            ap[index++] = value;
        }
    }
}

static void fb_dsbev_band_to_packed_lower(double *ap, const double *ab, int ldab, int n, int kd) {
    int index = 0;

    for (int col = 0; col < n; ++col) {
        for (int row = col; row < n; ++row) {
            double value = 0.0;

            if ((row - col) <= kd) {
                value = ab[(row - col) + (col * ldab)];
            }
            ap[index++] = value;
        }
    }
}

/* ============================================================================
 * SSBEV - Single precision banded symmetric eigenvalue solver
 * ============================================================================ */
FBR_EXPORT void ssbev_(char *jobz, char *uplo, int *n, int *kd, float *ab, int *ldab,
            float *w, float *z, int *ldz, float *work, int *info)
{
    const int nn = *n;
    const int want_vectors = fb_sbev_wants_vectors(*jobz);
    const int min_ldz = fb_sbev_min_ldz(nn, want_vectors);
    const size_t packed_count = ((size_t)nn * (size_t)(nn + 1)) / 2;
    float *ap = NULL;

    *info = 0;

    /* Validate inputs */
    if (!fb_sbev_valid_jobz(*jobz)) {
        *info = -1;
        return;
    }
    if (!fb_sbev_valid_uplo(*uplo)) {
        *info = -2;
        return;
    }
    if (nn < 0) {
        *info = -3;
        return;
    }
    if (*kd < 0) {
        *info = -4;
        return;
    }
    if (*ldab < (*kd + 1)) {
        *info = -6;
        return;
    }
    if (*ldz < min_ldz) {
        *info = -9;
        return;
    }
    if (nn == 0) {
        return;
    }

    ap = (float *)malloc(sizeof(float) * packed_count);
    if (ap == NULL) {
        *info = -100;
        return;
    }

    if (*uplo == 'U' || *uplo == 'u') {
        fb_ssbev_band_to_packed_upper(ap, ab, *ldab, nn, *kd);
    } else {
        fb_ssbev_band_to_packed_lower(ap, ab, *ldab, nn, *kd);
    }

    sspev_(jobz, uplo, n, ap, w, z, ldz, work, info);
    free(ap);
}

/* ============================================================================
 * DSBEV - Double precision banded symmetric eigenvalue solver
 * ============================================================================ */
FBR_EXPORT void dsbev_(char *jobz, char *uplo, int *n, int *kd, double *ab, int *ldab,
            double *w, double *z, int *ldz, double *work, int *info)
{
    const int nn = *n;
    const int want_vectors = fb_sbev_wants_vectors(*jobz);
    const int min_ldz = fb_sbev_min_ldz(nn, want_vectors);
    const size_t packed_count = ((size_t)nn * (size_t)(nn + 1)) / 2;
    double *ap = NULL;

    *info = 0;

    /* Validate inputs */
    if (!fb_sbev_valid_jobz(*jobz)) {
        *info = -1;
        return;
    }
    if (!fb_sbev_valid_uplo(*uplo)) {
        *info = -2;
        return;
    }
    if (nn < 0) {
        *info = -3;
        return;
    }
    if (*kd < 0) {
        *info = -4;
        return;
    }
    if (*ldab < (*kd + 1)) {
        *info = -6;
        return;
    }
    if (*ldz < min_ldz) {
        *info = -9;
        return;
    }
    if (nn == 0) {
        return;
    }

    ap = (double *)malloc(sizeof(double) * packed_count);
    if (ap == NULL) {
        *info = -100;
        return;
    }

    if (*uplo == 'U' || *uplo == 'u') {
        fb_dsbev_band_to_packed_upper(ap, ab, *ldab, nn, *kd);
    } else {
        fb_dsbev_band_to_packed_lower(ap, ab, *ldab, nn, *kd);
    }

    dspev_(jobz, uplo, n, ap, w, z, ldz, work, info);
    free(ap);
}

/* ============================================================================
 * CHBEV/ZHBEV - Banded Hermitian eigenvalue solvers (STUBS)
 * ============================================================================ */


/* ============================================================================
 * SBEVX/DBEVX - Expert banded eigenvalue solvers (STUBS)
 * ============================================================================ */


/* ============================================================================
 * SBEVD/DBEVD - Divide-and-conquer banded eigenvalue (STUBS)
 * ============================================================================ */


/* ============================================================================
 * SBEVR/DBEVR - RRR banded eigenvalue solvers (STUBS)
 * ============================================================================ */
