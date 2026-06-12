/**
 * @file zgtrfs.c
 * @brief Reference implementation of ZGTRFS (complex double general tridiagonal iterative refinement)
 */
#include <blas_reference.h>

extern void zgttrs_(const char *trans, const int *n, const int *nrhs, double _Complex *dl, double _Complex *d,
                    double _Complex *du, double _Complex *du2, const int *ipiv, double _Complex *B, const int *ldb,
                    int *info);

static double zgtrfs_abs(double _Complex value) {
    double re = __real__(value);
    double im = __imag__(value);
    return sqrt(re * re + im * im);
}

static double _Complex zgtrfs_conj(double _Complex value) {
    double _Complex result = value;
    __imag__(result) = -__imag__(result);
    return result;
}

LAPACK_KERNEL FBR_EXPORT void zgtrfs_(char *trans, int *n, int *nrhs,
    double _Complex *dl, double _Complex *d, double _Complex *du,
    double _Complex *dlf, double _Complex *df, double _Complex *duf, double _Complex *du2,
    int *ipiv,
    double _Complex *b, int *ldb, double _Complex *x, int *ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork, int *info)
{
    int correction_info;
    int conjtrans;
    int notrans;
    int nrhss = *nrhs;
    int nn = *n;
    int ldb_val = *ldb;
    int ldx_val = *ldx;
    int one = 1;
    int work_ldb;

    (void)rwork;
    *info = 0;

    if (!trans ||
        (*trans != 'N' && *trans != 'n' && *trans != 'T' && *trans != 't' && *trans != 'C' && *trans != 'c')) {
        *info = -1;
        return;
    }
    if (nn < 0) {
        *info = -2;
        return;
    }
    if (nrhss < 0) {
        *info = -3;
        return;
    }
    if (ldb_val < 1 || (nn > 0 && ldb_val < nn)) {
        *info = -13;
        return;
    }
    if (ldx_val < 1 || (nn > 0 && ldx_val < nn)) {
        *info = -15;
        return;
    }
    if (nn == 0 || nrhss == 0) {
        for (int j = 0; j < nrhss; j++) {
            ferr[j] = 0.0;
            berr[j] = 0.0;
        }
        return;
    }

    notrans = (*trans == 'N' || *trans == 'n');
    conjtrans = (*trans == 'C' || *trans == 'c');
    work_ldb = nn;

    for (int j = 0; j < nrhss; j++) {
        double _Complex *b_rhs = b + ((long)j * ldb_val);
        double _Complex *x_rhs = x + ((long)j * ldx_val);
        double berr_val = 0.0;
        double correction_norm = 0.0;
        double solution_norm = 0.0;

        for (int i = 0; i < nn; i++) {
            double _Complex op_d = conjtrans ? zgtrfs_conj(d[i]) : d[i];
            double _Complex ax = op_d * x_rhs[i];
            double denom = zgtrfs_abs(b_rhs[i]) + zgtrfs_abs(op_d) * zgtrfs_abs(x_rhs[i]);

            if (notrans) {
                if (i > 0) {
                    ax += dl[i - 1] * x_rhs[i - 1];
                    denom += zgtrfs_abs(dl[i - 1]) * zgtrfs_abs(x_rhs[i - 1]);
                }
                if (i + 1 < nn) {
                    ax += du[i] * x_rhs[i + 1];
                    denom += zgtrfs_abs(du[i]) * zgtrfs_abs(x_rhs[i + 1]);
                }
            } else {
                if (i > 0) {
                    double _Complex op_du = conjtrans ? zgtrfs_conj(du[i - 1]) : du[i - 1];
                    ax += op_du * x_rhs[i - 1];
                    denom += zgtrfs_abs(op_du) * zgtrfs_abs(x_rhs[i - 1]);
                }
                if (i + 1 < nn) {
                    double _Complex op_dl = conjtrans ? zgtrfs_conj(dl[i]) : dl[i];
                    ax += op_dl * x_rhs[i + 1];
                    denom += zgtrfs_abs(op_dl) * zgtrfs_abs(x_rhs[i + 1]);
                }
            }

            work[i] = b_rhs[i] - ax;
            if (denom > 0.0) {
                double ratio = zgtrfs_abs(work[i]) / denom;
                if (ratio > berr_val) {
                    berr_val = ratio;
                }
            } else if (zgtrfs_abs(work[i]) > 0.0) {
                berr_val = 1.0;
            }
        }

        correction_info = 0;
        zgttrs_(trans, n, &one, dlf, df, duf, du2, ipiv, work, &work_ldb, &correction_info);
        if (correction_info != 0) {
            *info = correction_info;
            return;
        }

        for (int i = 0; i < nn; i++) {
            double correction_abs = zgtrfs_abs(work[i]);
            x_rhs[i] += work[i];
            if (correction_abs > correction_norm) {
                correction_norm = correction_abs;
            }
            if (zgtrfs_abs(x_rhs[i]) > solution_norm) {
                solution_norm = zgtrfs_abs(x_rhs[i]);
            }
        }

        ferr[j] = (solution_norm > 0.0) ? (correction_norm / solution_norm) : correction_norm;
        berr[j] = berr_val;
    }
}

