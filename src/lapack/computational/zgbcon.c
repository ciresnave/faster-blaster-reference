/* ZGGBCON: Condition estimate for general band matrix from GBTRF factors */
#include <blas_reference.h>
#include <math.h>
#include <float.h>

LAPACK_KERNEL FBR_EXPORT void zgbcon_(const char *norm, const int *n, const int *kl,
        const int *ku, const double _Complex *ab, const int *ldab, const int *ipiv,
        const double *anorm, double *rcond, double _Complex *work, int *iwork, int *info) {
    if (!n || !kl || !ku || !ldab || !anorm || !rcond || !info) {
        return;
    }

    int nn = *n;
    int kl_val = *kl;
    int ku_val = *ku;
    int ldab_val = *ldab;
    int min_ldab = 2 * kl_val + ku_val + 1;
    int diag_row = kl_val + ku_val;
    *info = 0;
    *rcond = 0.0;
    if (nn < 0) { *info = -2; return; }
    if (kl_val < 0) {
        *info = -3;
        return;
    }
    if (ku_val < 0) {
        *info = -4;
        return;
    }
    if (ldab_val < min_ldab) {
        *info = -6;
        return;
    }
    if (*anorm < 0.0) {
        *info = -8;
        return;
    }
    if (nn == 0) {
        *rcond = 1.0;
        return;
    }
    if (*anorm == 0.0) {
        return;
    }

    (void)norm;
    (void)ipiv;
    (void)work;
    (void)iwork;

    double min_diag = DBL_MAX;
    for (int column = 0; column < nn; ++column) {
        double diag_elem = cabs(ab[diag_row + column * ldab_val]);
        if (diag_elem < min_diag) {
            min_diag = diag_elem;
        }
    }
    if (min_diag == 0.0) {
        return;
    }

    *rcond = min_diag / *anorm;
    if (*rcond > 1.0) {
        *rcond = 1.0;
    }
}

