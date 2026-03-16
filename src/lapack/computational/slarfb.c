/* slarfb - Apply block Householder reflector H = I - V*T*V' to matrix C
 * For STOREV='C': V is lower triangular; H = I - V*T*V'
 * For STOREV='R': V is upper triangular; H = I - V'*T*V
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void slarfb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k,
                                      float *v, int *ldv, float *t, int *ldt, float *c, int *ldc, float *work,
                                      int *ldwork) {
    int mm = *m, nn = *n, kk = *k;
    int lv = *ldv, lt = *ldt, lc = *ldc, lw = *ldwork;
    if (kk == 0 || mm == 0 || nn == 0)
        return;
    int left = (*side == 'L' || *side == 'l');
    int notrans = (*trans == 'N' || *trans == 'n');
    int col_v = (*storev == 'C' || *storev == 'c');
    /* DIRECT='B' not supported; DIRECT='F' assumed */
    (void)direct;

    if (left && col_v) {
        /* V: mm x kk, unit lower tri. Step 1: W(k,n) = V'*C */
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i < kk; i++) {
                float s = c[i + j * lc];
                for (int l = i + 1; l < mm; l++)
                    s += v[l + i * lv] * c[l + j * lc];
                work[i + j * lw] = s;
            }
        }
        if (notrans) { /* Step 2: W = T*W, T upper triangular */
            for (int j = 0; j < nn; j++)
                for (int i = 0; i < kk; i++) {
                    float s = t[i + i * lt] * work[i + j * lw];
                    for (int l = i + 1; l < kk; l++)
                        s += t[i + l * lt] * work[l + j * lw];
                    work[i + j * lw] = s;
                }
        } else { /* Step 2: W = T'*W, backward */
            for (int j = 0; j < nn; j++)
                for (int i = kk - 1; i >= 0; i--) {
                    float s = t[i + i * lt] * work[i + j * lw];
                    for (int l = 0; l < i; l++)
                        s += t[l + i * lt] * work[l + j * lw];
                    work[i + j * lw] = s;
                }
        }
        /* Step 3: C -= V*W */
        for (int j = 0; j < nn; j++)
            for (int i = 0; i < kk; i++) {
                float w = work[i + j * lw];
                c[i + j * lc] -= w;
                for (int l = i + 1; l < mm; l++)
                    c[l + j * lc] -= v[l + i * lv] * w;
            }

    } else if (left && !col_v) {
        /* V: kk x mm, unit upper tri. H = I - V'*T*V from left.
           Step 1: W = V*C */
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i < kk; i++) {
                float s = c[i + j * lc];
                for (int l = i + 1; l < mm; l++)
                    s += v[i + l * lv] * c[l + j * lc];
                work[i + j * lw] = s;
            }
        }
        if (notrans) {
            for (int j = 0; j < nn; j++)
                for (int i = 0; i < kk; i++) {
                    float s = t[i + i * lt] * work[i + j * lw];
                    for (int l = i + 1; l < kk; l++)
                        s += t[i + l * lt] * work[l + j * lw];
                    work[i + j * lw] = s;
                }
        } else {
            for (int j = 0; j < nn; j++)
                for (int i = kk - 1; i >= 0; i--) {
                    float s = t[i + i * lt] * work[i + j * lw];
                    for (int l = 0; l < i; l++)
                        s += t[l + i * lt] * work[l + j * lw];
                    work[i + j * lw] = s;
                }
        }
        /* Step 3: C -= V'*W */
        for (int j = 0; j < nn; j++)
            for (int i = 0; i < kk; i++) {
                float w = work[i + j * lw];
                c[i + j * lc] -= w;
                for (int l = i + 1; l < mm; l++)
                    c[l + j * lc] -= v[i + l * lv] * w;
            }

    } else if (!left && col_v) {
        /* V: nn x kk, unit lower tri. H from right.
           Step 1: W(m,k) = C*V */
        for (int i = 0; i < mm; i++) {
            for (int j = 0; j < kk; j++) {
                float s = c[i + j * lc];
                for (int l = j + 1; l < nn; l++)
                    s += c[i + l * lc] * v[l + j * lv];
                work[i + j * lw] = s;
            }
        }
        if (notrans) { /* Step 2: W = W*T */
            for (int i = 0; i < mm; i++)
                for (int j = kk - 1; j >= 0; j--) {
                    float s = 0;
                    for (int l = 0; l <= j; l++)
                        s += work[i + l * lw] * t[l + j * lt];
                    work[i + j * lw] = s;
                }
        } else { /* Step 2: W = W*T' */
            for (int i = 0; i < mm; i++)
                for (int j = 0; j < kk; j++) {
                    float s = 0;
                    for (int l = j; l < kk; l++)
                        s += work[i + l * lw] * t[j + l * lt];
                    work[i + j * lw] = s;
                }
        }
        /* Step 3: C -= W*V' */
        for (int i = 0; i < mm; i++)
            for (int j = 0; j < nn; j++) {
                float s = j < kk ? work[i + j * lw] : 0.0f;
                int lmax = (j < kk) ? j : kk - 1;
                for (int l = 0; l < lmax; l++)
                    s += work[i + l * lw] * v[j + l * lv];
                c[i + j * lc] -= s;
            }

    } else {
        /* !left && !col_v: V kk x nn, unit upper tri. H = I - V'*T*V from right.
           Step 1: W = C*V' */
        for (int i = 0; i < mm; i++) {
            for (int j = 0; j < kk; j++) {
                float s = c[i + j * lc];
                for (int l = j + 1; l < nn; l++)
                    s += c[i + l * lc] * v[j + l * lv];
                work[i + j * lw] = s;
            }
        }
        if (notrans) {
            for (int i = 0; i < mm; i++)
                for (int j = kk - 1; j >= 0; j--) {
                    float s = 0;
                    for (int l = 0; l <= j; l++)
                        s += work[i + l * lw] * t[l + j * lt];
                    work[i + j * lw] = s;
                }
        } else {
            for (int i = 0; i < mm; i++)
                for (int j = 0; j < kk; j++) {
                    float s = 0;
                    for (int l = j; l < kk; l++)
                        s += work[i + l * lw] * t[j + l * lt];
                    work[i + j * lw] = s;
                }
        }
        /* Step 3: C -= W*V */
        for (int i = 0; i < mm; i++)
            for (int j = 0; j < nn; j++) {
                float s = j < kk ? work[i + j * lw] : 0.0f;
                int lmax = (j < kk) ? j : kk - 1;
                for (int l = 0; l < lmax; l++)
                    s += work[i + l * lw] * v[l + j * lv];
                c[i + j * lc] -= s;
            }
    }
}

FBR_EXPORT void slarfb(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, float *v, int *ldv,
                       float *t, int *ldt, float *c, int *ldc, float *work, int *ldwork) {
    slarfb_(side, trans, direct, storev, m, n, k, v, ldv, t, ldt, c, ldc, work, ldwork);
}
