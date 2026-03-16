#include <blas_reference.h>
#include <math.h>

/*
 * DOPGTR - Generate the orthogonal matrix Q defined as product of n-1
 * Householder reflectors from DSPTRD (packed symmetric tridiagonalization).
 * Q = H(1)*H(2)*...*H(n-1) where each H(i) is stored in AP.
 *
 * Upper packed: AP[c*(c+1)/2 .. c*(c+3)/2-1] = A column c (rows 0..c).
 * H(j) has its vector in column j+1, rows 0..j with implicit 1 at row j.
 */
LAPACK_KERNEL FBR_EXPORT void dopgtr_(char *uplo, int *n, double *ap,
                                       double *tau, double *q, int *ldq,
                                       double *work, int *info) {
    const int nv    = *n;
    const int ldqv  = *ldq;
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');
    *info = 0;

    /* Initialize Q to identity */
    for (int j = 0; j < nv; j++) {
        for (int i = 0; i < nv; i++) {
            q[(size_t)j * (size_t)ldqv + (size_t)i] = (i == j ? 1.0 : 0.0);
        }
    }
    if (nv <= 1) return;

    if (upper) {
        /* H(j) for j=0..n-2: reflector vector v is in packed column j+1,
         * with v[0..j-1] = ap[(j+1)*(j+2)/2 .. (j+1)*(j+2)/2 + j - 1]
         * and implicit v[j] = 1. Apply in reverse: H(n-2),...,H(0). */
        for (int j = nv - 2; j >= 0; j--) {
            double tauj = tau[j];
            if (tauj == 0.0) continue;

            int col  = j + 1;
            int vlen = j + 1;  /* v has entries 0..j: length j+1 */
            double *v = ap + (size_t)col * (size_t)(col + 1) / 2;
            double saved = v[j];
            v[j] = 1.0;

            /* Apply H to Q[j:n-1, 0:n-1] from left (Q is (n-j)×n submatrix) */
            for (int c = 0; c < nv; c++) {
                double *qcol = q + (size_t)c * (size_t)ldqv;
                double w = 0.0;
                for (int l = 0; l < vlen; l++) w += v[l] * qcol[l];
                w *= tauj;
                for (int l = 0; l < vlen; l++) qcol[l] -= v[l] * w;
            }
            v[j] = saved;
        }
    } else {
        /* Lower packed: AP[j*(2n-j+1)/2 + (i-j)] = A[i,j] for 0<=j<=i<=n-1.
         * H(i) for i=0..n-2: vector in column i, rows i+1..n-1 with implicit
         * 1 at row i. Apply in order H(0), H(1), ..., H(n-2). */
        size_t base = 0;
        for (int i = 0; i < nv - 1; i++) {
            double taui = tau[i];
            int vlen    = nv - i;  /* v has entries i..n-1: length nv-i */
            double *v   = ap + base;
            double saved = v[0];
            v[0] = 1.0;

            if (taui != 0.0) {
                for (int c = 0; c < nv; c++) {
                    double *qcol = q + (size_t)c * (size_t)ldqv + (size_t)i;
                    double w = 0.0;
                    for (int l = 0; l < vlen; l++) w += v[l] * qcol[l];
                    w *= taui;
                    for (int l = 0; l < vlen; l++) qcol[l] -= v[l] * w;
                }
            }
            v[0] = saved;
            base += (size_t)vlen;
        }
    }
    (void)work;
}
