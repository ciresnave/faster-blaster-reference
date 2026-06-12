#include <blas_reference.h>

extern void cbdsqr_(char *uplo, int *n, int *ncvt, int *nru, int *ncc, float *d, float *e, float _Complex *vt,
                    int *ldvt, float _Complex *u, int *ldu, float _Complex *c, int *ldc, float *rwork, int *info);

/* CBDSDC - Bidiagonal singular value decomposition (complex single wrapper). */
FBR_EXPORT void cbdsdc_(char *uplo, char *compq, int *n, float *d, float *e, float _Complex *u, int *ldu,
                        float _Complex *vt, int *ldvt, float *q, int *iq, float *work, int *iwork, int *info) {
    int nn;
    char mode;
    int ncvt = 0;
    int nru = 0;
    int ncc = 0;
    int one = 1;

    if (!n || !info) {
        return;
    }

    nn = *n;
    mode = '\0';
    if (compq) {
        mode = *compq;
        if (mode >= 'a' && mode <= 'z') {
            mode = (char)(mode - ('a' - 'A'));
        }
    }
    *info = 0;

    if (nn < 0) {
        *info = -3;
        return;
    }
    if (mode != 'N') {
        *info = -2;
        return;
    }

    if (nn == 0) {
        if (iq) {
            iq[0] = 0;
        }
        if (iwork) {
            iwork[0] = 0;
        }
        if (work) {
            work[0] = 0.0F;
        }
        return;
    }

    cbdsqr_(uplo, n, &ncvt, &nru, &ncc, d, e, vt, ldvt, u, ldu, NULL, &one, work, info);
    if (*info == 0) {
        for (int i = 0; i < nn - 1; i++) {
            for (int j = i + 1; j < nn; j++) {
                if (d[j] < d[i]) {
                    float temp = d[i];
                    d[i] = d[j];
                    d[j] = temp;
                }
            }
        }
    }
    if (iq) {
        iq[0] = 0;
    }
    if (iwork) {
        iwork[0] = 0;
    }
    if (work) {
        work[0] = 0.0F;
    }

    (void)q;
}
