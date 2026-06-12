#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>

static int fb_zlarzb_is_char(const char *value, char expected) {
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

static void fb_zlarzb_right_lower(int rows, int cols, const double _Complex *t, int ldt, double _Complex *work,
                                  int ldwork, char op) {
    if (rows <= 0 || cols <= 0) {
        return;
    }

    if (op == 'N' || op == 'J') {
        for (int j = 0; j < cols; ++j) {
            for (int row = 0; row < rows; ++row) {
                double _Complex sum = work[row + j * ldwork] * (op == 'J' ? conj(t[j + j * ldt]) : t[j + j * ldt]);
                for (int i = j + 1; i < cols; ++i) {
                    const double _Complex tij = (op == 'J') ? conj(t[i + j * ldt]) : t[i + j * ldt];
                    sum += work[row + i * ldwork] * tij;
                }
                work[row + j * ldwork] = sum;
            }
        }
    } else if (op == 'T') {
        for (int j = cols - 1; j >= 0; --j) {
            for (int row = 0; row < rows; ++row) {
                double _Complex sum = work[row + j * ldwork] * t[j + j * ldt];
                for (int i = 0; i < j; ++i) {
                    sum += work[row + i * ldwork] * t[j + i * ldt];
                }
                work[row + j * ldwork] = sum;
            }
        }
    } else {
        for (int j = cols - 1; j >= 0; --j) {
            for (int row = 0; row < rows; ++row) {
                double _Complex sum = work[row + j * ldwork] * conj(t[j + j * ldt]);
                for (int i = 0; i < j; ++i) {
                    sum += work[row + i * ldwork] * conj(t[j + i * ldt]);
                }
                work[row + j * ldwork] = sum;
            }
        }
    }
}

LAPACK_AUX FBR_EXPORT void zlarzb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, int *l,
                                   double _Complex *v, int *ldv, double _Complex *t, int *ldt, double _Complex *c,
                                   int *ldc, double _Complex *work, int *ldwork) {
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
    if (!fb_zlarzb_is_char(direct, 'B') || !fb_zlarzb_is_char(storev, 'R')) {
        return;
    }

    if (fb_zlarzb_is_char(side, 'L')) {
        for (int i = 0; i < kk; ++i) {
            for (int j = 0; j < nn; ++j) {
                double _Complex sum = c[i + j * ldcc];
                for (int p = 0; p < ll; ++p) {
                    sum += c[(mm - ll + p) + j * ldcc] * conj(v[i + p * ldvv]);
                }
                work[j + i * ldww] = sum;
            }
        }

        fb_zlarzb_right_lower(nn, kk, t, ldtt, work, ldww, fb_zlarzb_is_char(trans, 'N') ? 'C' : 'N');

        for (int i = 0; i < kk; ++i) {
            for (int j = 0; j < nn; ++j) {
                c[i + j * ldcc] -= work[j + i * ldww];
            }
        }

        for (int p = 0; p < ll; ++p) {
            for (int j = 0; j < nn; ++j) {
                double _Complex sum = 0.0;
                for (int i = 0; i < kk; ++i) {
                    sum += v[i + p * ldvv] * work[j + i * ldww];
                }
                c[(mm - ll + p) + j * ldcc] -= sum;
            }
        }
    } else if (fb_zlarzb_is_char(side, 'R')) {
        for (int i = 0; i < kk; ++i) {
            for (int row = 0; row < mm; ++row) {
                double _Complex sum = c[row + i * ldcc];
                for (int p = 0; p < ll; ++p) {
                    sum += c[row + (nn - ll + p) * ldcc] * v[i + p * ldvv];
                }
                work[row + i * ldww] = sum;
            }
        }

        fb_zlarzb_right_lower(mm, kk, t, ldtt, work, ldww, fb_zlarzb_is_char(trans, 'N') ? 'J' : 'T');

        for (int i = 0; i < kk; ++i) {
            for (int row = 0; row < mm; ++row) {
                c[row + i * ldcc] -= work[row + i * ldww];
            }
        }

        for (int p = 0; p < ll; ++p) {
            for (int row = 0; row < mm; ++row) {
                double _Complex sum = 0.0;
                for (int i = 0; i < kk; ++i) {
                    sum += work[row + i * ldww] * conj(v[i + p * ldvv]);
                }
                c[row + (nn - ll + p) * ldcc] -= sum;
            }
        }
    }
}
