/* clabrd - Reduce first NB rows/columns of complex single matrix to bidiagonal form. */
#include <stdint.h>

#include <blas_reference.h>

extern void clarfg_(const int *n, float _Complex *alpha, float _Complex *x, const int *incx, float _Complex *tau);

FBR_EXPORT void clabrd_(int *m, int *n, int *nb, float _Complex *a, int *lda, float *d, float *e, float _Complex *tauq,
                        float _Complex *taup, float _Complex *x, int *ldx, float _Complex *y, int *ldy) {
    if (!m || !n || !nb || !a || !lda || !d || !e || !tauq || !taup || !x || !ldx || !y || !ldy)
        return;
    int mm = *m, nn = *n, nb_ = *nb, la = *lda, lxx = *ldx, lyy = *ldy;
    if (mm <= 0 || nn <= 0 || nb_ <= 0)
        return;
    if (la < ((mm > 0) ? mm : 1) || lxx < ((mm > 0) ? mm : 1) || lyy < ((nn > 0) ? nn : 1))
        return;
    if (nb_ > ((mm < nn) ? mm : nn))
        nb_ = (mm < nn) ? mm : nn;

    for (int i = 0; i < nb_; i++) {
        for (int l = 0; l < i; l++) {
            float _Complex yil = conjf(y[i + l * lyy]);
            for (int r = i; r < mm; r++)
                a[r + i * la] -= a[r + l * la] * yil;
        }
        for (int l = 0; l < i; l++) {
            float _Complex xil = conjf(x[i + l * lxx]);
            for (int r = i; r < mm; r++)
                a[r + i * la] -= x[r + l * lxx] * xil;
        }

        int nm_rem = mm - i;
        float _Complex alpha = a[i + i * la];
        int ione = 1;
        clarfg_(&nm_rem, &alpha, &a[i + 1 + i * la], &ione, &tauq[i]);
        a[i + i * la] = alpha;
        d[i] = crealf(alpha);

        if (i < nn - 1) {
            a[i + i * la] = 1.0f;
            for (int j = i + 1; j < nn; j++) {
                float _Complex dot = 0.0f;
                for (int r = i; r < mm; r++)
                    dot += conjf(a[r + i * la]) * a[r + j * la];
                y[j + i * lyy] = conjf(tauq[i]) * dot;
            }
            for (int l = 0; l < i; l++) {
                float _Complex dot = 0.0f;
                for (int r = i; r < mm; r++)
                    dot += conjf(x[r + l * lxx]) * a[r + i * la];
                for (int j = i + 1; j < nn; j++)
                    y[j + i * lyy] -= dot * y[j + l * lyy];
            }
            a[i + i * la] = (float _Complex)d[i];

            int nm2_rem = nn - i - 1;
            float _Complex alpha_r = a[i + (i + 1) * la];
            clarfg_(&nm2_rem, &alpha_r, &a[i + (i + 2) * la], &la, &taup[i]);
            a[i + (i + 1) * la] = alpha_r;
            e[i] = crealf(alpha_r);

            a[i + (i + 1) * la] = 1.0f;
            for (int r = i + 1; r < mm; r++) {
                float _Complex dot = 0.0f;
                for (int j = i + 1; j < nn; j++)
                    dot += a[r + j * la] * conjf(a[i + j * la]);
                x[r + i * lxx] = taup[i] * dot;
            }
            a[i + (i + 1) * la] = (float _Complex)e[i];
        } else {
            taup[i] = 0.0f;
        }
    }
}
