#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/**
 * Forward declarations of LARF and LARFT
 */
FBR_EXPORT void dlarf_ref(char side, char trans, int m, int n,
               const double *v, int incv, double tau,
               double *c, int ldc);

FBR_EXPORT int dlarft_ref(char direct, char storev, int n, int k,
               double *v, int ldv, const double *tau,
               double *t, int ldt);

/**
 * DORMQR - Apply orthogonal matrix Q to general matrix C (double precision)
 *
 * Overwrites the general m-by-n matrix C with:
 *   If side='L', trans='N': C := Q*C
 *   If side='L', trans='T': C := Q^T*C
 *   If side='R', trans='N': C := C*Q
 *   If side='R', trans='T': C := C*Q^T
 *
 * where Q is an orthogonal matrix obtained from a QR factorization computed by DGEQRF.
 * Q is represented in the form:
 *   Q = H(1) * H(2) * ... * H(k)
 * where each H(i) is a Householder reflection stored compactly in A and tau.
 *
 * Algorithm:
 * - Determine loop bounds and iteration direction based on side and trans
 * - For each Householder reflection H(i), apply it to C using LARF
 * - Handle workspace allocation
 */
FBR_EXPORT int dormqr_ref(char side, char trans, int m, int n, int k,
               const double *a, int lda, const double *tau,
               double *c, int ldc) {
    
    /* Input validation */
    if (side != 'L' && side != 'R') { return 1; }
    if (trans != 'N' && trans != 'T') { return 2; }
    if (m < 0) { return 3; }
    if (n < 0) { return 4; }
    if (k < 0) { return 5; }
    if (lda < (side == 'L' ? m : n)) { return 8; }
    if (ldc < m) { return 10; }
    
    if (m == 0 || n == 0 || k == 0) {
        return 0;  /* Nothing to do */
    }
    
    int info = 0;
    
    if (side == 'L') {
        /* Apply Q from the left */
        if (trans == 'N') {
            /* Apply H(0), H(1), ..., H(k-1) in forward order */
            for (int i = 0; i < k; i++) {
                if (tau[i] != 0.0) {
                    int nv = m - i;  /* Number of elements in v below the diagonal */
                    /* Apply H(i) to C[i:m, :] using v from A[i:m, i] */
                    dlarf_ref('L', 'N', nv, n, &a[i + (i*lda)], 1, tau[i],
                             &c[i + (0*ldc)], ldc);
                }
            }
        } else {
            /* Apply H(k-1)^T, H(k-2)^T, ..., H(0)^T in reverse order */
            for (int i = k - 1; i >= 0; i--) {
                if (tau[i] != 0.0) {
                    int nv = m - i;  /* Number of elements in v below the diagonal */
                    /* Apply H(i)^T to C[i:m, :] using v from A[i:m, i] */
                    dlarf_ref('L', 'T', nv, n, &a[i + (i*lda)], 1, tau[i],
                             &c[i + (0*ldc)], ldc);
                }
            }
        }
    } else {
        /* Apply Q from the right */
        if (trans == 'N') {
            /* Apply H(k-1), H(k-2), ..., H(0) in reverse order */
            for (int i = k - 1; i >= 0; i--) {
                if (tau[i] != 0.0) {
                    int nv = n - i;  /* Number of elements in v below the diagonal */
                    /* Apply H(i) to C[:, i:n] using v from A[i:n, i] */
                    dlarf_ref('R', 'N', m, nv, &a[i + (i*lda)], 1, tau[i],
                             &c[0 + (i*ldc)], ldc);
                }
            }
        } else {
            /* Apply H(0)^T, H(1)^T, ..., H(k-1)^T in forward order */
            for (int i = 0; i < k; i++) {
                if (tau[i] != 0.0) {
                    int nv = n - i;  /* Number of elements in v below the diagonal */
                    /* Apply H(i)^T to C[:, i:n] using v from A[i:n, i] */
                    dlarf_ref('R', 'T', m, nv, &a[i + (i*lda)], 1, tau[i],
                             &c[0 + (i*ldc)], ldc);
                }
            }
        }
    }
    
    return info;
}


