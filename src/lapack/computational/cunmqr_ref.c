#include <stddef.h>
#include <fbr_export.h>
#include <stdint.h>
#include "../../../include/complex_math_builtins.h"

/**
 * Forward declarations of LARF
 */
FBR_EXPORT void clarf_ref(char side, char trans, int m, int n,
               const float _Complex *v, int incv, float _Complex tau,
               float _Complex *c, int ldc);

/**
 * CUNMQR - Apply unitary matrix Q to general matrix C (complex single precision)
 *
 * Overwrites the general m-by-n matrix C with:
 *   If side='L', trans='N': C := Q*C
 *   If side='L', trans='C': C := Q^H*C (conjugate transpose)
 *   If side='R', trans='N': C := C*Q
 *   If side='R', trans='C': C := C*Q^H
 *
 * where Q is a unitary matrix obtained from a QR factorization computed by CGEQRF.
 * Q is represented in the form:
 *   Q = H(1) * H(2) * ... * H(k)
 * where each H(i) is a Householder reflection stored compactly in A and tau.
 *
 * Algorithm:
 * - Determine loop bounds and iteration direction based on side and trans
 * - For each Householder reflection H(i), apply it to C using LARF
 * - Handle workspace allocation
 */
FBR_EXPORT int cunmqr_ref(char side, char trans, int m, int n, int k,
               const float _Complex *a, int lda, const float _Complex *tau,
               float _Complex *c, int ldc) {
    
    /* Input validation */
    if (side != 'L' && side != 'R') { return 1; }
    if (trans != 'N' && trans != 'C') { return 2; }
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
                if (((__real__ tau[i]) != 0.0F) || ((__imag__ tau[i]) != 0.0F)) {
                    int nv = m - i;  /* Number of elements in v below the diagonal */
                    /* Apply H(i) to C[i:m, :] using v from A[i:m, i] */
                    clarf_ref('L', 'N', nv, n, &a[i + (i*lda)], 1, tau[i],
                             &c[i + (0*ldc)], ldc);
                }
            }
        } else {
            /* Apply H(k-1)^H, H(k-2)^H, ..., H(0)^H in reverse order */
            for (int i = k - 1; i >= 0; i--) {
                if (((__real__ tau[i]) != 0.0F) || ((__imag__ tau[i]) != 0.0F)) {
                    int nv = m - i;  /* Number of elements in v below the diagonal */
                    /* Apply H(i)^H to C[i:m, :] using v from A[i:m, i] */
                    clarf_ref('L', 'C', nv, n, &a[i + (i*lda)], 1, tau[i],
                             &c[i + (0*ldc)], ldc);
                }
            }
        }
    } else {
        /* Apply Q from the right */
        if (trans == 'N') {
            /* Apply H(k-1), H(k-2), ..., H(0) in reverse order */
            for (int i = k - 1; i >= 0; i--) {
                if (((__real__ tau[i]) != 0.0F) || ((__imag__ tau[i]) != 0.0F)) {
                    int nv = n - i;  /* Number of elements in v below the diagonal */
                    /* Apply H(i) to C[:, i:n] using v from A[i:n, i] */
                    clarf_ref('R', 'N', m, nv, &a[i + (i*lda)], 1, tau[i],
                             &c[0 + (i*ldc)], ldc);
                }
            }
        } else {
            /* Apply H(0)^H, H(1)^H, ..., H(k-1)^H in forward order */
            for (int i = 0; i < k; i++) {
                if (((__real__ tau[i]) != 0.0F) || ((__imag__ tau[i]) != 0.0F)) {
                    int nv = n - i;  /* Number of elements in v below the diagonal */
                    /* Apply H(i)^H to C[:, i:n] using v from A[i:n, i] */
                    clarf_ref('R', 'C', m, nv, &a[i + (i*lda)], 1, tau[i],
                             &c[0 + (i*ldc)], ldc);
                }
            }
        }
    }
    
    return info;
}

