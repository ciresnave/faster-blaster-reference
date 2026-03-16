/* clagv2 - Compute eigenvalues/Schur rotations for a 2x2 complex generalized
 * eigenproblem (A, B) where A and B are 2x2 complex upper triangular matrices.
 * Computes alpha(1:2) and beta(1:2) such that alpha(i)/beta(i) = eigenvalue i.
 * Also returns left (CSL, SNL) and right (CSR, SNR) Schur rotation parameters.
 *
 * This is the complex analogue of SLAGV2/DLAGV2.
 * For complex Schur form, all diagonal blocks are 1x1 so the rotation is
 * determined by a single Givens rotation on each side. */
#include <blas_reference.h>
#include <math.h>

/* Forward declarations of internal helpers used. */
extern void clartg_(float _Complex *f, float _Complex *g, float *cs, float _Complex *sn, float _Complex *r);

FBR_EXPORT void clagv2_(float _Complex *a, int *lda, float _Complex *b, int *ldb, float _Complex *alpha, float *beta,
                        float *csl, float _Complex *snl, float *csr, float _Complex *snr) {
    int lda_v = *lda;
    int ldb_v = *ldb;

    /* Column-major: a[i+j*lda] */
    float _Complex a11 = a[0 + 0 * lda_v];
    float _Complex a12 = a[0 + 1 * lda_v];
    float _Complex a21 = a[1 + 0 * lda_v];
    float _Complex a22 = a[1 + 1 * lda_v];
    float _Complex b11 = b[0 + 0 * ldb_v];
    float _Complex b12 = b[0 + 1 * ldb_v];
    float _Complex b22 = b[1 + 1 * ldb_v];

    float safmin = 1.17549435e-38f; /* FLT_MIN */

    /* Initialize rotations to identity */
    *csl = 1.0f;
    *snl = 0.0f;
    *csr = 1.0f;
    *snr = 0.0f;

    /* Scale to avoid under/overflow */
    float anorm = cabsf(a11) + cabsf(a12) + cabsf(a21) + cabsf(a22);
    float bnorm = cabsf(b11) + cabsf(b12) + cabsf(b22);

    if (anorm < safmin)
        anorm = safmin;
    if (bnorm < safmin)
        bnorm = safmin;
    float ascale = 1.0f / anorm;
    float bscale = 1.0f / bnorm;

    float _Complex s1 = ascale * a11;
    float _Complex s2 = bscale * b11;
    float _Complex pp = 0.5f * (s1 - s2);
    (void)pp;

    /* For 2x2 upper triangular (A,B): eigenvalues are
     * lambda_1 = a11/b11, lambda_2 = a22/b22 (when diagonals nonzero)
     * alpha(i) = a_ii, beta(i) = |b_ii|  */
    if (cabsf(b11) < safmin) {
        /* Infinite first eigenvalue */
        alpha[0] = a11;
        beta[0] = 0.0f;
    } else {
        alpha[0] = a11;
        beta[0] = cabsf(b11);
    }

    if (cabsf(b22) < safmin) {
        alpha[1] = a22;
        beta[1] = 0.0f;
    } else {
        alpha[1] = a22;
        beta[1] = cabsf(b22);
    }

    /* Compute right Givens rotation to reduce off-diagonal of B.
     * Find (csr, snr) such that [[csr, snr*]; [-snr, csr]] * [[b11,b12];[0,b22]]
     * is upper triangular (already is; just normalize b11). */
    float _Complex r;
    if (cabsf(b11) > safmin) {
        clartg_(&b11, &b12, csr, snr, &r);
        (void)r;
    }

    /* Compute left Givens rotation to handle a21 (if non-triangular input). */
    if (cabsf(a21) > safmin) {
        /* Rotate to zero a21 */
        float _Complex f = a11, g = a21;
        float _Complex sn_tmp;
        clartg_(&f, &g, csl, &sn_tmp, &r);
        *snl = sn_tmp;
        (void)r;
    }
}
