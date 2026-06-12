/* dlarzb - Apply the rowwise backward block reflector used by RZ factorization */
#include <blas_reference.h>

static int fb_dlarzb_is_char(const char *value, char expected) {
    char ch;

    if (value == NULL) {
        return 0;
    }

    ch = *value;
    if (ch >= 'a' && ch <= 'z') {
        ch = (char)(ch - ('a' - 'A'));
    }

    return ch == expected;
}

static void fb_dlarzb_right_lower(int rows, int cols, const double *t, int ldt, double *work, int ldwork, char op) {
    if (rows <= 0 || cols <= 0) {
        return;
    }

    if (op == 'N') {
        for (int j = 0; j < cols; ++j) {
            for (int row = 0; row < rows; ++row) {
                double sum = work[row + j * ldwork] * t[j + j * ldt];
                for (int i = j + 1; i < cols; ++i) {
                    sum += work[row + i * ldwork] * t[i + j * ldt];
                }
                work[row + j * ldwork] = sum;
            }
        }
    } else {
        for (int j = cols - 1; j >= 0; --j) {
            for (int row = 0; row < rows; ++row) {
                double sum = work[row + j * ldwork] * t[j + j * ldt];
                for (int i = 0; i < j; ++i) {
                    sum += work[row + i * ldwork] * t[j + i * ldt];
                }
                work[row + j * ldwork] = sum;
            }
        }
    }
}

LAPACK_AUX FBR_EXPORT void dlarzb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, int *l,
                                   double *v, int *ldv, double *t, int *ldt, double *c, int *ldc, double *work,
                                   int *ldwork) {
    if (side == NULL || trans == NULL || direct == NULL || storev == NULL || m == NULL || n == NULL || k == NULL ||
        l == NULL || v == NULL || ldv == NULL || t == NULL || ldt == NULL || c == NULL || ldc == NULL || work == NULL ||
        ldwork == NULL) {
        return;
    }

    const int mm = *m;
    const int nn = *n;
    const int kk = *k;
    const int ll = *l;
    const int ldvv = *ldv;
    const int ldtt = *ldt;
    const int ldcc = *ldc;
    const int ldww = *ldwork;

    if (mm <= 0 || nn <= 0) {
        return;
    }
    if (!fb_dlarzb_is_char(direct, 'B') || !fb_dlarzb_is_char(storev, 'R')) {
        return;
    }

    if (fb_dlarzb_is_char(side, 'L')) {
        for (int i = 0; i < kk; ++i) {
            for (int j = 0; j < nn; ++j) {
                double sum = c[i + j * ldcc];
                for (int p = 0; p < ll; ++p) {
                    sum += c[(mm - ll + p) + j * ldcc] * v[i + p * ldvv];
                }
                work[j + i * ldww] = sum;
            }
        }

        fb_dlarzb_right_lower(nn, kk, t, ldtt, work, ldww, fb_dlarzb_is_char(trans, 'N') ? 'T' : 'N');

        for (int i = 0; i < kk; ++i) {
            for (int j = 0; j < nn; ++j) {
                c[i + j * ldcc] -= work[j + i * ldww];
            }
        }

        for (int p = 0; p < ll; ++p) {
            for (int j = 0; j < nn; ++j) {
                double sum = 0.0;
                for (int i = 0; i < kk; ++i) {
                    sum += v[i + p * ldvv] * work[j + i * ldww];
                }
                c[(mm - ll + p) + j * ldcc] -= sum;
            }
        }
    } else if (fb_dlarzb_is_char(side, 'R')) {
        for (int i = 0; i < kk; ++i) {
            for (int row = 0; row < mm; ++row) {
                double sum = c[row + i * ldcc];
                for (int p = 0; p < ll; ++p) {
                    sum += c[row + (nn - ll + p) * ldcc] * v[i + p * ldvv];
                }
                work[row + i * ldww] = sum;
            }
        }

        fb_dlarzb_right_lower(mm, kk, t, ldtt, work, ldww, fb_dlarzb_is_char(trans, 'N') ? 'N' : 'T');

        for (int i = 0; i < kk; ++i) {
            for (int row = 0; row < mm; ++row) {
                c[row + i * ldcc] -= work[row + i * ldww];
            }
        }

        for (int p = 0; p < ll; ++p) {
            for (int row = 0; row < mm; ++row) {
                double sum = 0.0;
                for (int i = 0; i < kk; ++i) {
                    sum += work[row + i * ldww] * v[i + p * ldvv];
                }
                c[row + (nn - ll + p) * ldcc] -= sum;
            }
        }
    }
}
