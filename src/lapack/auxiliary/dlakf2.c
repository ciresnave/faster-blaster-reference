/* dlakf2 - Form a Kronecker-structured block matrix */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void dlakf2_(int *m, int *n, double *a, int *lda, double *b, double *d, double *e, double *z,
                                   int *ldz) {
    if (!m || !n || !a || !lda || !b || !d || !e || !z || !ldz) {
        return;
    }

    const int mm = *m;
    const int nn = *n;
    const int mn = mm * nn;
    const int mn2 = 2 * mn;

    if (mm < 1 || nn < 1 || *ldz < mn2) {
        return;
    }

    for (int col = 0; col < mn2; col++) {
        for (int row = 0; row < mn2; row++) {
            z[row + col * (*ldz)] = 0.0;
        }
    }

    int ik = 0;
    for (int l = 0; l < nn; l++) {
        for (int i = 0; i < mm; i++) {
            for (int j = 0; j < mm; j++) {
                z[(ik + i) + (ik + j) * (*ldz)] = a[i + j * (*lda)];
                z[(ik + mn + i) + (ik + j) * (*ldz)] = d[i + j * (*lda)];
            }
        }
        ik += mm;
    }

    ik = 0;
    for (int l = 0; l < nn; l++) {
        int jk = mn;
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i < mm; i++) {
                z[(ik + i) + (jk + i) * (*ldz)] = -b[j + l * (*lda)];
                z[(ik + mn + i) + (jk + i) * (*ldz)] = -e[j + l * (*lda)];
            }
            jk += mm;
        }
        ik += mm;
    }
}
