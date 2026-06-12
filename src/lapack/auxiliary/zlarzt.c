#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>

static int fb_zlarzt_is_char(const char *value, char expected) {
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

LAPACK_AUX FBR_EXPORT void zlarzt_(char *direct, char *storev, int *n, int *k, double _Complex *v, int *ldv,
                                   double _Complex *tau, double _Complex *t, int *ldt) {
    if (direct == NULL || storev == NULL || n == NULL || k == NULL || v == NULL || ldv == NULL || tau == NULL ||
        t == NULL || ldt == NULL) {
        return;
    }

    const int nn = *n;
    const int kk = *k;
    const int ldvv = *ldv;
    const int ldtt = *ldt;

    if (kk <= 0 || nn < 0 || ldvv < kk || ldtt < kk) {
        return;
    }
    if (!fb_zlarzt_is_char(direct, 'B') || !fb_zlarzt_is_char(storev, 'R')) {
        return;
    }

    for (int col = 0; col < kk; ++col) {
        for (int row = 0; row < kk; ++row) {
            t[row + col * ldtt] = 0.0;
        }
    }

    for (int i = kk - 1; i >= 0; --i) {
        if (tau[i] == 0.0) {
            for (int row = i; row < kk; ++row) {
                t[row + i * ldtt] = 0.0;
            }
            continue;
        }

        if (i + 1 < kk) {
            for (int row = i + 1; row < kk; ++row) {
                double _Complex sum = 0.0;

                for (int col = 0; col < nn; ++col) {
                    sum += v[row + col * ldvv] * conj(v[i + col * ldvv]);
                }

                t[row + i * ldtt] = -tau[i] * sum;
            }

            for (int row = kk - 1; row > i; --row) {
                double _Complex sum = t[row + row * ldtt] * t[row + i * ldtt];

                for (int col = i + 1; col < row; ++col) {
                    sum += t[row + col * ldtt] * t[col + i * ldtt];
                }

                t[row + i * ldtt] = sum;
            }
        }

        t[i + i * ldtt] = tau[i];
    }
}
