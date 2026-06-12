#include <blas_reference.h>

extern void zbdsqr_(char *uplo, int *n, int *ncvt, int *nru, int *ncc, double *d, double *e, double _Complex *vt,
                    int *ldvt, double _Complex *u, int *ldu, double _Complex *c, int *ldc, double *rwork, int *info);

/* ZBDSDC - Bidiagonal singular value decomposition (complex double wrapper). */
FBR_EXPORT void zbdsdc_(char *uplo, char *compq, int *n, double *d, double *e, double _Complex *u, int *ldu,
                        double _Complex *vt, int *ldvt, double *q, int *iq, double *work, int *iwork, int *info) {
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
            work[0] = 0.0;
        }
        return;
    }

    zbdsqr_(uplo, n, &ncvt, &nru, &ncc, d, e, vt, ldvt, u, ldu, NULL, &one, work, info);
    if (*info == 0) {
        for (int i = 0; i < nn - 1; i++) {
            for (int j = i + 1; j < nn; j++) {
                if (d[j] < d[i]) {
                    double temp = d[i];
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
        work[0] = 0.0;
    }

    (void)q;
}
