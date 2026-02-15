/**
 * @file drotg.c
 * @brief Reference implementation of DROTG (Double precision Givens rotation generator)
 *
 * DROTG: Compute plane rotation (Givens rotation) parameters (double precision)
 *
 * Computes scalars c and s such that:
 *   [ c  s ] [ a ]   [ r ]
 *   [ -s c ] [ b ] = [ 0 ]
 *
 * Where r = sqrt(a^2 + b^2) and c^2 + s^2 = 1
 *
 * Algorithm: Double precision version of SROTG with magnitude scaling
 * for numerical stability and prevention of overflow/underflow.
 *
 * References:
 *   - BLAS reference implementation
 *   - LAPACK auxiliary routines (DLARTG pattern)
 */
#include <stddef.h>

#include <blas_reference.h>
#include <math.h>

/**
 * Double precision Givens rotation generator - reference implementation
 *
 * @param a [in/out] First element of rotation pair; on exit contains r (magnitude)
 * @param b [in/out] Second element of rotation pair; on exit contains z
 * @param c [out] Cosine parameter of rotation
 * @param s [out] Sine parameter of rotation
 */
BLAS_L1_KERNEL
void drotg_ref(double *a, double *b, double *c, double *s) {
    if (a == NULL || b == NULL || c == NULL || s == NULL)
        return;

    double f = *a;
    double g = *b;
    double r;
    double z;

    /* Compute magnitude: r = sqrt(f^2 + g^2) */
    double absf = fabs(f);
    double absg = fabs(g);

    if (absg == 0.0) {
        /* g is zero, rotation is identity or sign flip */
        *c = 1.0;
        *s = 0.0;
        r = absf;
        z = 0.0;
    } else if (absf == 0.0) {
        /* f is zero, pure rotation */
        *c = 0.0;
        *s = (g >= 0.0) ? 1.0 : -1.0;
        r = absg;
        z = 1.0;
    } else {
        /* Both f and g nonzero: compute rotation parameters */
        if (absf >= absg) {
            /* f dominates: scale by f to prevent overflow */
            double ratio = g / f;
            r = absf * sqrt(1.0 + ratio * ratio);
            *c = f / r;
            *s = g / r;
            z = (*s);
        } else {
            /* g dominates: scale by g to prevent overflow */
            double ratio = f / g;
            r = absg * sqrt(1.0 + ratio * ratio);
            *s = g / r;
            *c = f / r;
            z = (f >= 0.0) ? (*s) : (-(*s));
        }
    }

    *a = r;
    *b = z;
}

/**
 * Double precision Givens rotation generator - Fortran wrapper (with underscore)
 *
 * Fortran calling convention: all parameters by reference
 */
void drotg_(double *a, double *b, double *c, double *s) {
    drotg_ref(a, b, c, s);
}

/**
 * Double precision Givens rotation generator - Backward compatibility alias
 */
void drotg(double *a, double *b, double *c, double *s) {
    drotg_(a, b, c, s);
}

/**
 * Double precision Givens rotation generator - CBLAS wrapper
 *
 * CBLAS calling convention: scalar parameters by value
 */
void cblas_drotg(double *a, double *b, double *c, double *s) {
    drotg_ref(a, b, c, s);
}
