/* zlagv2 - Compute eigenvalues/Schur rotations for a 2x2 double-complex
 * generalized eigenproblem (A, B) — double-precision analogue of clagv2_. */
#include <blas_reference.h>
#include <math.h>

extern void zlartg_(double _Complex *f, double _Complex *g, double *cs, double _Complex *sn, double _Complex *r);

FBR_EXPORT void zlagv2_(double _Complex *a, int *lda, double _Complex *b, int *ldb, double _Complex *alpha,
                        double *beta, double *csl, double _Complex *snl, double *csr, double _Complex *snr) {
    int lda_v = *lda;
    int ldb_v = *ldb;

    double _Complex a11 = a[0 + 0 * lda_v];
    double _Complex a21 = a[1 + 0 * lda_v];
    double _Complex a22 = a[1 + 1 * lda_v];
    double _Complex b11 = b[0 + 0 * ldb_v];
    double _Complex b12 = b[0 + 1 * ldb_v];
    double _Complex b22 = b[1 + 1 * ldb_v];

    double safmin = 2.2250738585072014e-308; /* DBL_MIN */

    *csl = 1.0;
    *snl = 0.0;
    *csr = 1.0;
    *snr = 0.0;

    /* Eigenvalues: alpha[i]/beta[i] */
    if (cabs(b11) < safmin) {
        alpha[0] = a11;
        beta[0] = 0.0;
    } else {
        alpha[0] = a11;
        beta[0] = cabs(b11);
    }

    if (cabs(b22) < safmin) {
        alpha[1] = a22;
        beta[1] = 0.0;
    } else {
        alpha[1] = a22;
        beta[1] = cabs(b22);
    }

    /* Right Givens rotation to handle b12. */
    double _Complex r;
    if (cabs(b11) > safmin) {
        zlartg_(&b11, &b12, csr, snr, &r);
        (void)r;
    }

    /* Left Givens rotation to handle a21. */
    if (cabs(a21) > safmin) {
        double _Complex f = a11, g = a21, sn_tmp;
        zlartg_(&f, &g, csl, &sn_tmp, &r);
        *snl = sn_tmp;
        (void)r;
    }
}
