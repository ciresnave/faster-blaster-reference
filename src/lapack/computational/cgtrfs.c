/**
 * @file cgtrfs.c
 * @brief Reference implementation of CGTRFS (complex float general tridiagonal iterative refinement)
 */
#include <blas_reference.h>

extern void cgttrs_(const char *trans, const int *n, const int *nrhs, float _Complex *dl, float _Complex *d,
                    float _Complex *du, float _Complex *du2, const int *ipiv, float _Complex *B, const int *ldb,
                    int *info);

static float cgtrfs_abs(float _Complex value) {
    float re = __real__(value);
    float im = __imag__(value);
    return sqrtf(re * re + im * im);
}

static float _Complex cgtrfs_conj(float _Complex value) {
    float _Complex result = value;
    __imag__(result) = -__imag__(result);
    return result;
}

LAPACK_KERNEL FBR_EXPORT void cgtrfs_(char *trans, int *n, int *nrhs,
    float _Complex *dl, float _Complex *d, float _Complex *du,
    float _Complex *dlf, float _Complex *df, float _Complex *duf, float _Complex *du2,
    int *ipiv,
    float _Complex *b, int *ldb, float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info)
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
            ferr[j] = 0.0F;
            berr[j] = 0.0F;
        }
        return;
    }

    notrans = (*trans == 'N' || *trans == 'n');
    conjtrans = (*trans == 'C' || *trans == 'c');
    work_ldb = nn;

    for (int j = 0; j < nrhss; j++) {
        float _Complex *b_rhs = b + ((long)j * ldb_val);
        float _Complex *x_rhs = x + ((long)j * ldx_val);
        float berr_val = 0.0F;
        float correction_norm = 0.0F;
        float solution_norm = 0.0F;

        for (int i = 0; i < nn; i++) {
            float _Complex op_d = conjtrans ? cgtrfs_conj(d[i]) : d[i];
            float _Complex ax = op_d * x_rhs[i];
            float denom = cgtrfs_abs(b_rhs[i]) + cgtrfs_abs(op_d) * cgtrfs_abs(x_rhs[i]);

            if (notrans) {
                if (i > 0) {
                    ax += dl[i - 1] * x_rhs[i - 1];
                    denom += cgtrfs_abs(dl[i - 1]) * cgtrfs_abs(x_rhs[i - 1]);
                }
                if (i + 1 < nn) {
                    ax += du[i] * x_rhs[i + 1];
                    denom += cgtrfs_abs(du[i]) * cgtrfs_abs(x_rhs[i + 1]);
                }
            } else {
                if (i > 0) {
                    float _Complex op_du = conjtrans ? cgtrfs_conj(du[i - 1]) : du[i - 1];
                    ax += op_du * x_rhs[i - 1];
                    denom += cgtrfs_abs(op_du) * cgtrfs_abs(x_rhs[i - 1]);
                }
                if (i + 1 < nn) {
                    float _Complex op_dl = conjtrans ? cgtrfs_conj(dl[i]) : dl[i];
                    ax += op_dl * x_rhs[i + 1];
                    denom += cgtrfs_abs(op_dl) * cgtrfs_abs(x_rhs[i + 1]);
                }
            }

            work[i] = b_rhs[i] - ax;
            if (denom > 0.0F) {
                float ratio = cgtrfs_abs(work[i]) / denom;
                if (ratio > berr_val) {
                    berr_val = ratio;
                }
            } else if (cgtrfs_abs(work[i]) > 0.0F) {
                berr_val = 1.0F;
            }
        }

        correction_info = 0;
        cgttrs_(trans, n, &one, dlf, df, duf, du2, ipiv, work, &work_ldb, &correction_info);
        if (correction_info != 0) {
            *info = correction_info;
            return;
        }

        for (int i = 0; i < nn; i++) {
            float correction_abs = cgtrfs_abs(work[i]);
            x_rhs[i] += work[i];
            if (correction_abs > correction_norm) {
                correction_norm = correction_abs;
            }
            if (cgtrfs_abs(x_rhs[i]) > solution_norm) {
                solution_norm = cgtrfs_abs(x_rhs[i]);
            }
        }

        ferr[j] = (solution_norm > 0.0F) ? (correction_norm / solution_norm) : correction_norm;
        berr[j] = berr_val;
    }
}

