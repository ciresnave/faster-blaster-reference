/* zlarfb - Apply block Householder reflector H = I - V*T*V^H to matrix C (complex double) */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void zlarfb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k,
                                   double _Complex *v, int *ldv, double _Complex *t, int *ldt, double _Complex *c,
                                   int *ldc, double _Complex *work, int *ldwork) {
    int mm = *m, nn = *n, kk = *k;
    int lv = *ldv, lt = *ldt, lc = *ldc, lw = *ldwork;
    if (kk == 0 || mm == 0 || nn == 0)
        return;
    int left = (*side == 'L' || *side == 'l');
    int notrans = (*trans == 'N' || *trans == 'n');
    int col_v = (*storev == 'C' || *storev == 'c');
    (void)direct;

    if (left && col_v) {
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i < kk; i++) {
                double _Complex s = c[i + j * lc];
                for (int l = i + 1; l < mm; l++)
                    s += conj(v[l + i * lv]) * c[l + j * lc];
                work[i + j * lw] = s;
            }
        }
        if (notrans) {
            for (int j = 0; j < nn; j++)
                for (int i = 0; i < kk; i++) {
                    double _Complex s = t[i + i * lt] * work[i + j * lw];
                    for (int l = i + 1; l < kk; l++)
                        s += t[i + l * lt] * work[l + j * lw];
                    work[i + j * lw] = s;
                }
        } else {
            for (int j = 0; j < nn; j++)
                for (int i = kk - 1; i >= 0; i--) {
                    double _Complex s = conj(t[i + i * lt]) * work[i + j * lw];
                    for (int l = 0; l < i; l++)
                        s += conj(t[l + i * lt]) * work[l + j * lw];
                    work[i + j * lw] = s;
                }
        }
        for (int j = 0; j < nn; j++)
            for (int i = 0; i < kk; i++) {
                double _Complex w = work[i + j * lw];
                c[i + j * lc] -= w;
                for (int l = i + 1; l < mm; l++)
                    c[l + j * lc] -= v[l + i * lv] * w;
            }

    } else if (left && !col_v) {
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i < kk; i++) {
                double _Complex s = c[i + j * lc];
                for (int l = i + 1; l < mm; l++)
                    s += v[i + l * lv] * c[l + j * lc];
                work[i + j * lw] = s;
            }
        }
        if (notrans) {
            for (int j = 0; j < nn; j++)
                for (int i = 0; i < kk; i++) {
                    double _Complex s = t[i + i * lt] * work[i + j * lw];
                    for (int l = i + 1; l < kk; l++)
                        s += t[i + l * lt] * work[l + j * lw];
                    work[i + j * lw] = s;
                }
        } else {
            for (int j = 0; j < nn; j++)
                for (int i = kk - 1; i >= 0; i--) {
                    double _Complex s = conj(t[i + i * lt]) * work[i + j * lw];
                    for (int l = 0; l < i; l++)
                        s += conj(t[l + i * lt]) * work[l + j * lw];
                    work[i + j * lw] = s;
                }
        }
        for (int j = 0; j < nn; j++)
            for (int i = 0; i < kk; i++) {
                double _Complex w = work[i + j * lw];
                c[i + j * lc] -= w;
                for (int l = i + 1; l < mm; l++)
                    c[l + j * lc] -= conj(v[i + l * lv]) * w;
            }

    } else if (!left && col_v) {
        for (int i = 0; i < mm; i++) {
            for (int j = 0; j < kk; j++) {
                double _Complex s = c[i + j * lc];
                for (int l = j + 1; l < nn; l++)
                    s += c[i + l * lc] * v[l + j * lv];
                work[i + j * lw] = s;
            }
        }
        if (notrans) {
            for (int i = 0; i < mm; i++)
                for (int j = kk - 1; j >= 0; j--) {
                    double _Complex s = 0;
                    for (int l = 0; l <= j; l++)
                        s += work[i + l * lw] * t[l + j * lt];
                    work[i + j * lw] = s;
                }
        } else {
            for (int i = 0; i < mm; i++)
                for (int j = 0; j < kk; j++) {
                    double _Complex s = 0;
                    for (int l = j; l < kk; l++)
                        s += work[i + l * lw] * conj(t[j + l * lt]);
                    work[i + j * lw] = s;
                }
        }
        for (int i = 0; i < mm; i++)
            for (int j = 0; j < nn; j++) {
                double _Complex s = j < kk ? work[i + j * lw] : 0.0;
                int lmax = (j < kk) ? j : kk - 1;
                for (int l = 0; l < lmax; l++)
                    s += work[i + l * lw] * conj(v[j + l * lv]);
                c[i + j * lc] -= s;
            }

    } else {
        for (int i = 0; i < mm; i++) {
            for (int j = 0; j < kk; j++) {
                double _Complex s = c[i + j * lc];
                for (int l = j + 1; l < nn; l++)
                    s += c[i + l * lc] * conj(v[j + l * lv]);
                work[i + j * lw] = s;
            }
        }
        if (notrans) {
            for (int i = 0; i < mm; i++)
                for (int j = kk - 1; j >= 0; j--) {
                    double _Complex s = 0;
                    for (int l = 0; l <= j; l++)
                        s += work[i + l * lw] * t[l + j * lt];
                    work[i + j * lw] = s;
                }
        } else {
            for (int i = 0; i < mm; i++)
                for (int j = 0; j < kk; j++) {
                    double _Complex s = 0;
                    for (int l = j; l < kk; l++)
                        s += work[i + l * lw] * conj(t[j + l * lt]);
                    work[i + j * lw] = s;
                }
        }
        for (int i = 0; i < mm; i++)
            for (int j = 0; j < nn; j++) {
                double _Complex s = j < kk ? work[i + j * lw] : 0.0;
                int lmax = (j < kk) ? j : kk - 1;
                for (int l = 0; l < lmax; l++)
                    s += work[i + l * lw] * v[l + j * lv];
                c[i + j * lc] -= s;
            }
    }
}

FBR_EXPORT void zlarfb(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, double _Complex *v,
                       int *ldv, double _Complex *t, int *ldt, double _Complex *c, int *ldc, double _Complex *work,
                       int *ldwork) {
    zlarfb_(side, trans, direct, storev, m, n, k, v, ldv, t, ldt, c, ldc, work, ldwork);
}
