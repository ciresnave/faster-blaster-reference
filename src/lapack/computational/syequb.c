/* syequb.c - Symmetric/Hermitian matrix equilibration (stub implementations)
 * Computes row and column scalings to equilibrate a symmetric matrix.
 * Used internally by ScaLAPACK routines (pssyequb, pdsyequb, pcheequb, pzheequb).
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void ssyequb_(const char *uplo, int *n, const float *a, int *lda,
                             float *s, float *scond, float *amax, float *work, int *info)
{
    (void)uplo; (void)a; (void)lda; (void)s; (void)scond; (void)amax; (void)work;
    *info = 0;
    if (*n == 0) return;
    /* Stub: set all scale factors to 1.0 */
    for (int i = 0; i < *n; i++) s[i] = 1.0f;
    if (scond) *scond = 1.0f;
    if (amax)  *amax  = 1.0f;
}

LAPACK_KERNEL FBR_EXPORT void dsyequb_(const char *uplo, int *n, const double *a, int *lda,
                             double *s, double *scond, double *amax, double *work, int *info)
{
    (void)uplo; (void)a; (void)lda; (void)s; (void)scond; (void)amax; (void)work;
    *info = 0;
    if (*n == 0) return;
    for (int i = 0; i < *n; i++) s[i] = 1.0;
    if (scond) *scond = 1.0;
    if (amax)  *amax  = 1.0;
}

LAPACK_KERNEL FBR_EXPORT void cheequb_(const char *uplo, int *n, const float _Complex *a, int *lda,
                             float *s, float *scond, float *amax, float _Complex *work, int *info)
{
    (void)uplo; (void)a; (void)lda; (void)s; (void)scond; (void)amax; (void)work;
    *info = 0;
    if (*n == 0) return;
    for (int i = 0; i < *n; i++) s[i] = 1.0f;
    if (scond) *scond = 1.0f;
    if (amax)  *amax  = 1.0f;
}

LAPACK_KERNEL FBR_EXPORT void zheequb_(const char *uplo, int *n, const double _Complex *a, int *lda,
                             double *s, double *scond, double *amax, double _Complex *work, int *info)
{
    (void)uplo; (void)a; (void)lda; (void)s; (void)scond; (void)amax; (void)work;
    *info = 0;
    if (*n == 0) return;
    for (int i = 0; i < *n; i++) s[i] = 1.0;
    if (scond) *scond = 1.0;
    if (amax)  *amax  = 1.0;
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
