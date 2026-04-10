#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>

static char clagtm_upper(char value) {
    if (value >= 'a' && value <= 'z') {
        return (char)(value - ('a' - 'A'));
    }
    return value;
}

LAPACK_AUX FBR_EXPORT void clagtm_(char *trans, int *n, int *nrhs, float *alpha, float _Complex *dl, float _Complex *d,
                                   float _Complex *du, float _Complex *x, int *ldx, float *beta, float _Complex *b,
                                   int *ldb) {
    int nn = *n;
    int nrhss = *nrhs;
    int ldxv = *ldx;
    int ldbv = *ldb;
    char op = clagtm_upper(*trans);
    float sign = 0.0F;

    if (nn == 0) {
        return;
    }

    if (*beta == 0.0F) {
        for (int j = 0; j < nrhss; ++j) {
            for (int i = 0; i < nn; ++i) {
                b[i + j * ldbv] = 0.0F + (0.0F * _Complex_I);
            }
        }
    } else if (*beta == -1.0F) {
        for (int j = 0; j < nrhss; ++j) {
            for (int i = 0; i < nn; ++i) {
                b[i + j * ldbv] = -b[i + j * ldbv];
            }
        }
    }

    if (*alpha == 1.0F) {
        sign = 1.0F;
    } else if (*alpha == -1.0F) {
        sign = -1.0F;
    } else {
        return;
    }

    if (op == 'N') {
        for (int j = 0; j < nrhss; ++j) {
            int x_col = j * ldxv;
            int b_col = j * ldbv;
            if (nn == 1) {
                b[b_col] += sign * d[0] * x[x_col];
            } else {
                b[b_col] += sign * (d[0] * x[x_col] + du[0] * x[1 + x_col]);
                b[(nn - 1) + b_col] += sign * (dl[nn - 2] * x[(nn - 2) + x_col] + d[nn - 1] * x[(nn - 1) + x_col]);
                for (int i = 1; i < nn - 1; ++i) {
                    b[i + b_col] +=
                        sign * (dl[i - 1] * x[(i - 1) + x_col] + d[i] * x[i + x_col] + du[i] * x[(i + 1) + x_col]);
                }
            }
        }
    } else if (op == 'T') {
        for (int j = 0; j < nrhss; ++j) {
            int x_col = j * ldxv;
            int b_col = j * ldbv;
            if (nn == 1) {
                b[b_col] += sign * d[0] * x[x_col];
            } else {
                b[b_col] += sign * (d[0] * x[x_col] + dl[0] * x[1 + x_col]);
                b[(nn - 1) + b_col] += sign * (du[nn - 2] * x[(nn - 2) + x_col] + d[nn - 1] * x[(nn - 1) + x_col]);
                for (int i = 1; i < nn - 1; ++i) {
                    b[i + b_col] +=
                        sign * (du[i - 1] * x[(i - 1) + x_col] + d[i] * x[i + x_col] + dl[i] * x[(i + 1) + x_col]);
                }
            }
        }
    } else if (op == 'C') {
        for (int j = 0; j < nrhss; ++j) {
            int x_col = j * ldxv;
            int b_col = j * ldbv;
            if (nn == 1) {
                b[b_col] += sign * (conjf(d[0]) * x[x_col]);
            } else {
                b[b_col] += sign * (conjf(d[0]) * x[x_col] + conjf(dl[0]) * x[1 + x_col]);
                b[(nn - 1) + b_col] +=
                    sign * (conjf(du[nn - 2]) * x[(nn - 2) + x_col] + conjf(d[nn - 1]) * x[(nn - 1) + x_col]);
                for (int i = 1; i < nn - 1; ++i) {
                    b[i + b_col] += sign * (conjf(du[i - 1]) * x[(i - 1) + x_col] + conjf(d[i]) * x[i + x_col] +
                                            conjf(dl[i]) * x[(i + 1) + x_col]);
                }
            }
        }
    }
}
