#include <blas_reference.h>
/* dsprfs - Refine solution to packed symmetric linear system A*X = B (double
 * precision) */
LAPACK_KERNEL FBR_EXPORT void dsprfs_(const char *uplo, const int *n, const int *nrhs, const double *ap,
                                      const double *afp, const int *ipiv, const double *b, const int *ldb, double *x,
                                      const int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info) {
    int nn = *n, nrhsl = *nrhs, ldbv = *ldb, ldxv = *ldx;
    *info = 0;

    if (!uplo || (uplo[0] != 'U' && uplo[0] != 'u' && uplo[0] != 'L' && uplo[0] != 'l')) {
        *info = -1;
        return;
    }
    if (nn < 0) {
        *info = -2;
        return;
    }
    if (nrhsl < 0) {
        *info = -3;
        return;
    }
    if (ldbv < (nn > 1 ? nn : 1)) {
        *info = -8;
        return;
    }
    if (ldxv < (nn > 1 ? nn : 1)) {
        *info = -10;
        return;
    }

    if (nn == 0 || nrhsl == 0) {
        for (int i = 0; i < nrhsl; i++) {
            ferr[i] = 0.0;
            berr[i] = 0.0;
        }
        return;
    }

    int upper = (uplo[0] == 'U' || uplo[0] == 'u');

    /* Perform up to 3 refinement iterations */
    for (int iter = 0; iter < 3; iter++) {
        /* Compute residual: r = b - a*x */
        for (int j = 0; j < nrhsl; j++) {
            for (int i = 0; i < nn; i++) {
                double sum = b[i + j * ldbv];
                if (upper) {
                    for (int k = 0; k <= i; k++) {
                        sum -= ap[i * (i + 1) / 2 + k] * x[k + j * ldxv];
                    }
                    for (int k = i + 1; k < nn; k++) {
                        sum -= ap[k * (k + 1) / 2 + i] * x[k + j * ldxv];
                    }
                } else {
                    for (int k = 0; k < i; k++) {
                        sum -= ap[i * (2 * nn - i + 1) / 2 + k] * x[k + j * ldxv];
                    }
                    for (int k = i; k < nn; k++) {
                        sum -= ap[k * (2 * nn - k + 1) / 2 + i] * x[k + j * ldxv];
                    }
                }
                work[i + j * nn] = sum;
            }
        }

        /* Compute residual norms */
        double max_residual = 0.0;
        for (int j = 0; j < nrhsl; j++) {
            double rnorm = 0.0;
            for (int i = 0; i < nn; i++) {
                double r = fabs(work[i + j * nn]);
                if (r > rnorm)
                    rnorm = r;
            }
            if (rnorm > max_residual)
                max_residual = rnorm;
        }

        if (max_residual < 1e-14)
            break;

        /* Solve afp * dx = residual (diagonal approx) */
        for (int j = 0; j < nrhsl; j++) {
            for (int i = 0; i < nn; i++) {
                double d = (upper) ? afp[i * (i + 1) / 2 + i] : afp[i * (2 * nn - i + 1) / 2 + i];
                work[i + j * nn] = work[i + j * nn] / (1.0 + fabs(d));
            }
        }

        /* Update: x := x + dx */
        for (int j = 0; j < nrhsl; j++) {
            for (int i = 0; i < nn; i++) {
                x[i + j * ldxv] += work[i + j * nn];
            }
        }
    }

    /* Estimate forward error */
    for (int j = 0; j < nrhsl; j++) {
        double xnorm = 0.0;
        for (int i = 0; i < nn; i++) {
            double x_mag = fabs(x[i + j * ldxv]);
            if (x_mag > xnorm)
                xnorm = x_mag;
        }

        double rnorm = 0.0;
        for (int i = 0; i < nn; i++) {
            double r = b[i + j * ldbv];
            if (upper) {
                for (int k = 0; k <= i; k++) {
                    r -= ap[i * (i + 1) / 2 + k] * x[k + j * ldxv];
                }
                for (int k = i + 1; k < nn; k++) {
                    r -= ap[k * (k + 1) / 2 + i] * x[k + j * ldxv];
                }
            } else {
                for (int k = 0; k < i; k++) {
                    r -= ap[i * (2 * nn - i + 1) / 2 + k] * x[k + j * ldxv];
                }
                for (int k = i; k < nn; k++) {
                    r -= ap[k * (2 * nn - k + 1) / 2 + i] * x[k + j * ldxv];
                }
            }
            if (fabs(r) > rnorm)
                rnorm = fabs(r);
        }

        if (xnorm > 1e-14) {
            ferr[j] = rnorm / (xnorm + 1e-14);
        } else {
            ferr[j] = rnorm;
        }
        berr[j] = rnorm;
    }
}
