/* syequb.c - Symmetric/Hermitian matrix equilibration.
 * Used internally by ScaLAPACK routines (pssyequb, pdsyequb, pcheequb, pzheequb).
 */
#include <blas_reference.h>

#include <ctype.h>
#include <float.h>
#include <math.h>

static float cheequb_abs1(float _Complex value) {
    return fabsf(crealf(value)) + fabsf(cimagf(value));
}

static double zheequb_abs1(double _Complex value) {
    return fabs(creal(value)) + fabs(cimag(value));
}

LAPACK_KERNEL FBR_EXPORT void ssyequb_(const char *uplo, int *n, const float *a, int *lda,
                             float *s, float *scond, float *amax, float *work, int *info)
{
    (void)work;

    if (!uplo || !n || !lda || !info) {
        if (info) {
            *info = 0;
        }
        return;
    }

    int n_value = *n;
    int lda_value = *lda;
    char triangle = (char)toupper((unsigned char)*uplo);

    *info = 0;
    if (triangle != 'U' && triangle != 'L') {
        *info = -1;
        return;
    }
    if (n_value < 0) {
        *info = -2;
        return;
    }
    if (lda_value < ((n_value > 1) ? n_value : 1)) {
        *info = -4;
        return;
    }

    if (amax) {
        *amax = 0.0F;
    }
    if (n_value == 0) {
        if (scond) {
            *scond = 1.0F;
        }
        return;
    }

    float min_diagonal = FLT_MAX;
    float max_diagonal = 0.0F;
    int upper = (triangle == 'U');

    for (int column = 0; column < n_value; ++column) {
        int row_start = upper ? 0 : column;
        int row_end = upper ? column : (n_value - 1);

        for (int row = row_start; row <= row_end; ++row) {
            float magnitude = fabsf(a[row + ((long)column * lda_value)]);

            if (amax && magnitude > *amax) {
                *amax = magnitude;
            }
        }

        float diagonal = a[column + ((long)column * lda_value)];
        if (diagonal <= 0.0F) {
            *info = column + 1;
            return;
        }

        if (diagonal < min_diagonal) {
            min_diagonal = diagonal;
        }
        if (diagonal > max_diagonal) {
            max_diagonal = diagonal;
        }
        if (s) {
            s[column] = 1.0F / sqrtf(diagonal);
        }
    }

    if (scond) {
        *scond = (max_diagonal > 0.0F) ? sqrtf(min_diagonal / max_diagonal) : 0.0F;
    }
}

LAPACK_KERNEL FBR_EXPORT void dsyequb_(const char *uplo, int *n, const double *a, int *lda,
                             double *s, double *scond, double *amax, double *work, int *info)
{
    (void)work;

    if (!uplo || !n || !lda || !info) {
        if (info) {
            *info = 0;
        }
        return;
    }

    int n_value = *n;
    int lda_value = *lda;
    char triangle = (char)toupper((unsigned char)*uplo);

    *info = 0;
    if (triangle != 'U' && triangle != 'L') {
        *info = -1;
        return;
    }
    if (n_value < 0) {
        *info = -2;
        return;
    }
    if (lda_value < ((n_value > 1) ? n_value : 1)) {
        *info = -4;
        return;
    }

    if (amax) {
        *amax = 0.0;
    }
    if (n_value == 0) {
        if (scond) {
            *scond = 1.0;
        }
        return;
    }

    double min_diagonal = DBL_MAX;
    double max_diagonal = 0.0;
    int upper = (triangle == 'U');

    for (int column = 0; column < n_value; ++column) {
        int row_start = upper ? 0 : column;
        int row_end = upper ? column : (n_value - 1);

        for (int row = row_start; row <= row_end; ++row) {
            double magnitude = fabs(a[row + ((long)column * lda_value)]);

            if (amax && magnitude > *amax) {
                *amax = magnitude;
            }
        }

        double diagonal = a[column + ((long)column * lda_value)];
        if (diagonal <= 0.0) {
            *info = column + 1;
            return;
        }

        if (diagonal < min_diagonal) {
            min_diagonal = diagonal;
        }
        if (diagonal > max_diagonal) {
            max_diagonal = diagonal;
        }
        if (s) {
            s[column] = 1.0 / sqrt(diagonal);
        }
    }

    if (scond) {
        *scond = (max_diagonal > 0.0) ? sqrt(min_diagonal / max_diagonal) : 0.0;
    }
}

LAPACK_KERNEL FBR_EXPORT void cheequb_(const char *uplo, int *n, const float _Complex *a, int *lda,
                             float *s, float *scond, float *amax, float _Complex *work, int *info)
{
    (void)work;

    if (!uplo || !n || !lda || !info) {
        if (info) {
            *info = 0;
        }
        return;
    }

    int n_value = *n;
    int lda_value = *lda;
    char triangle = (char)toupper((unsigned char)*uplo);

    *info = 0;
    if (triangle != 'U' && triangle != 'L') {
        *info = -1;
        return;
    }
    if (n_value < 0) {
        *info = -2;
        return;
    }
    if (lda_value < ((n_value > 1) ? n_value : 1)) {
        *info = -4;
        return;
    }

    if (amax) {
        *amax = 0.0f;
    }
    if (n_value == 0) {
        if (scond) {
            *scond = 1.0f;
        }
        return;
    }

    float min_diagonal = FLT_MAX;
    float max_diagonal = 0.0f;
    int upper = (triangle == 'U');

    for (int column = 0; column < n_value; ++column) {
        int row_start = upper ? 0 : column;
        int row_end = upper ? column : (n_value - 1);

        for (int row = row_start; row <= row_end; ++row) {
            float magnitude = cheequb_abs1(a[row + (long)column * lda_value]);

            if (amax && magnitude > *amax) {
                *amax = magnitude;
            }
        }

        float diagonal = crealf(a[column + (long)column * lda_value]);
        if (diagonal <= 0.0f) {
            *info = column + 1;
            return;
        }

        if (diagonal < min_diagonal) {
            min_diagonal = diagonal;
        }
        if (diagonal > max_diagonal) {
            max_diagonal = diagonal;
        }
        if (s) {
            s[column] = 1.0f / sqrtf(diagonal);
        }
    }

    if (scond) {
        *scond = (max_diagonal > 0.0f) ? sqrtf(min_diagonal / max_diagonal) : 0.0f;
    }
}

LAPACK_KERNEL FBR_EXPORT void zheequb_(const char *uplo, int *n, const double _Complex *a, int *lda,
                             double *s, double *scond, double *amax, double _Complex *work, int *info)
{
    (void)work;

    if (!uplo || !n || !lda || !info) {
        if (info) {
            *info = 0;
        }
        return;
    }

    int n_value = *n;
    int lda_value = *lda;
    char triangle = (char)toupper((unsigned char)*uplo);

    *info = 0;
    if (triangle != 'U' && triangle != 'L') {
        *info = -1;
        return;
    }
    if (n_value < 0) {
        *info = -2;
        return;
    }
    if (lda_value < ((n_value > 1) ? n_value : 1)) {
        *info = -4;
        return;
    }

    if (amax) {
        *amax = 0.0;
    }
    if (n_value == 0) {
        if (scond) {
            *scond = 1.0;
        }
        return;
    }

    double min_diagonal = DBL_MAX;
    double max_diagonal = 0.0;
    int upper = (triangle == 'U');

    for (int column = 0; column < n_value; ++column) {
        int row_start = upper ? 0 : column;
        int row_end = upper ? column : (n_value - 1);

        for (int row = row_start; row <= row_end; ++row) {
            double magnitude = zheequb_abs1(a[row + (long)column * lda_value]);

            if (amax && magnitude > *amax) {
                *amax = magnitude;
            }
        }

        double diagonal = creal(a[column + (long)column * lda_value]);
        if (diagonal <= 0.0) {
            *info = column + 1;
            return;
        }

        if (diagonal < min_diagonal) {
            min_diagonal = diagonal;
        }
        if (diagonal > max_diagonal) {
            max_diagonal = diagonal;
        }
        if (s) {
            s[column] = 1.0 / sqrt(diagonal);
        }
    }

    if (scond) {
        *scond = (max_diagonal > 0.0) ? sqrt(min_diagonal / max_diagonal) : 0.0;
    }
}

/* No-underscore C aliases */
FBR_EXPORT void ssyequb(const char *uplo, int *n, const float *a, int *lda,
             float *s, float *scond, float *amax, float *work, int *info)
{ ssyequb_(uplo, n, a, lda, s, scond, amax, work, info); }

FBR_EXPORT void dsyequb(const char *uplo, int *n, const double *a, int *lda,
             double *s, double *scond, double *amax, double *work, int *info)
{ dsyequb_(uplo, n, a, lda, s, scond, amax, work, info); }

FBR_EXPORT void cheequb(const char *uplo, int *n, const float _Complex *a, int *lda,
             float *s, float *scond, float *amax, float _Complex *work, int *info)
{ cheequb_(uplo, n, a, lda, s, scond, amax, work, info); }

FBR_EXPORT void zheequb(const char *uplo, int *n, const double _Complex *a, int *lda,
             double *s, double *scond, double *amax, double _Complex *work, int *info)
{ zheequb_(uplo, n, a, lda, s, scond, amax, work, info); }
