/**
 * @file sspcon.c
 * @brief Reference implementation of SSPCON (float symmetric packed condition estimate)
 */
#include <blas_reference.h>
#include <math.h>

extern void ssptrs_(char *uplo, int *n, int *nrhs, float *ap, int *ipiv, float *b, int *ldb, int *info);

LAPACK_KERNEL FBR_EXPORT void sspcon_(char *uplo, int *n, const float *ap, const int *ipiv,
    float *anorm, float *rcond, float *work, int *iwork, int *info) {
    if (!uplo || !n || !anorm || !rcond || !work || !info) {
        return;
    }

    *info = 0;
    *rcond = 0.0F;
    if (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l') {
        *info = -1;
        return;
    }

    int nn = *n;
    (void)iwork;
    if (nn < 0) {
        *info = -2;
        return;
    }
    if (*anorm < 0.0F) {
        *info = -5;
        return;
    }
    if (nn == 0) {
        *rcond = 1.0F;
        return;
    }
    if (*anorm == 0.0F)
        return;

    /* Estimate ||A^{-1}||_1 by solving A*x = e_1 */
    int one = 1;
    int info2 = 0;
    for (int i = 0; i < nn; i++)
        work[i] = 0.0F;
    work[0] = 1.0F;
    ssptrs_(uplo, &nn, &one, (float *)ap, (int *)ipiv, work, &nn, &info2);
    if (info2 != 0)
        return;

    float ainvnorm = 0.0F;
    for (int i = 0; i < nn; i++)
        ainvnorm += (float)fabs((double)work[i]);
    if (ainvnorm == 0.0F)
        return;
    *rcond = 1.0F / ((*anorm) * ainvnorm);
    if (*rcond > 1.0F)
        *rcond = 1.0F;
}
