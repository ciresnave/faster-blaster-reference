/* dlabrd - Reduce first NB rows/columns of double matrix to bidiagonal form. */
#include <stdint.h>

#include <blas_reference.h>

extern void dlarfg_(const int *n, double *alpha, double *x, const int *incx, double *tau);

FBR_EXPORT void dlabrd_(int *m, int *n, int *nb, double *a, int *lda, double *d, double *e, double *tauq, double *taup,
                        double *x, int *ldx, double *y, int *ldy) {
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
            double yil = y[i + l * lyy];
            for (int r = i; r < mm; r++)
                a[r + i * la] -= a[r + l * la] * yil;
        }
        for (int l = 0; l < i; l++) {
            double xil = x[i + l * lxx];
            for (int r = i; r < mm; r++)
                a[r + i * la] -= x[r + l * lxx] * xil;
        }

        int nm_rem = mm - i;
        double alpha = a[i + i * la];
        int ione = 1;
        dlarfg_(&nm_rem, &alpha, &a[i + 1 + i * la], &ione, &tauq[i]);
        a[i + i * la] = alpha;
        d[i] = alpha;

        if (i < nn - 1) {
            a[i + i * la] = 1.0;
            for (int j = i + 1; j < nn; j++) {
                double dot = 0.0;
                for (int r = i; r < mm; r++)
                    dot += a[r + i * la] * a[r + j * la];
                y[j + i * lyy] = tauq[i] * dot;
            }
            for (int l = 0; l < i; l++) {
                double dot = 0.0;
                for (int r = i; r < mm; r++)
                    dot += x[r + l * lxx] * a[r + i * la];
                for (int j = i + 1; j < nn; j++)
                    y[j + i * lyy] -= dot * y[j + l * lyy];
            }
            a[i + i * la] = d[i];

            int nm2_rem = nn - i - 1;
            double alpha_r = a[i + (i + 1) * la];
            dlarfg_(&nm2_rem, &alpha_r, &a[i + (i + 2) * la], &la, &taup[i]);
            a[i + (i + 1) * la] = alpha_r;
            e[i] = alpha_r;

            a[i + (i + 1) * la] = 1.0;
            for (int r = i + 1; r < mm; r++) {
                double dot = 0.0;
                for (int j = i + 1; j < nn; j++)
                    dot += a[r + j * la] * a[i + j * la];
                x[r + i * lxx] = taup[i] * dot;
            }
            a[i + (i + 1) * la] = e[i];
        } else {
            taup[i] = 0.0;
        }
    }
}
