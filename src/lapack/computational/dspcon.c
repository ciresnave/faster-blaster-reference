/**
 * @file dspcon.c
 * @brief Reference implementation of DSPCON (double symmetric packed condition estimate)
 */
#include <blas_reference.h>
#include <math.h>

extern void dsptrs_(char *uplo, int *n, int *nrhs, double *ap, int *ipiv, double *b, int *ldb, int *info);

LAPACK_KERNEL FBR_EXPORT void dspcon_(char *uplo, int *n, const double *ap, const int *ipiv,
    double *anorm, double *rcond, double *work, int *iwork, int *info) {
    if (!uplo || !n || !anorm || !rcond || !work || !info) {
        return;
    }

    *info = 0;
    *rcond = 0.0;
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
    if (*anorm < 0.0) {
        *info = -5;
        return;
    }
    if (nn == 0) {
        *rcond = 1.0;
        return;
    }
    if (*anorm == 0.0)
        return;

    /* Estimate ||A^{-1}||_1 by solving A*x = e_1 */
    int one = 1;
    int info2 = 0;
    for (int i = 0; i < nn; i++)
        work[i] = 0.0;
    work[0] = 1.0;
    dsptrs_(uplo, &nn, &one, (double *)ap, (int *)ipiv, work, &nn, &info2);
    if (info2 != 0)
        return;

    double ainvnorm = 0.0;
    for (int i = 0; i < nn; i++)
        ainvnorm += fabs(work[i]);
    if (ainvnorm == 0.0)
        return;
    *rcond = 1.0 / ((*anorm) * ainvnorm);
    if (*rcond > 1.0)
        *rcond = 1.0;
}
