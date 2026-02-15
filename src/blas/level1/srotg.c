/**
 * @file srotg.c
 * @brief Reference implementation of SROTG (Single precision Givens rotation generator)
 *
 * SROTG: Compute plane rotation (Givens rotation) parameters
 *
 * Computes scalars c and s such that:
 *   [ c  s ] [ a ]   [ r ]
 *   [ -s c ] [ b ] = [ 0 ]
 *
 * Where r = sqrt(a^2 + b^2) and c^2 + s^2 = 1
 *
 * The rotation is applied to vectors as:
 *   x' = c*x + s*y
 *   y' = -s*x + c*y
 *
 * Algorithm: Standard Givens rotation construction with magnitude scaling
 * for numerical stability. Follows LAPACK's approach with special handling
 * for near-zero inputs.
 *
 * References:
 *   - BLAS reference implementation
 *   - LAPACK auxiliary routines (SLARTG pattern)
 */
#include <stddef.h>

#include <blas_reference.h>
#include <math.h>

/**
 * Single precision Givens rotation generator - reference implementation
 *
 * @param a [in/out] First element of rotation pair; on exit contains r (magnitude)
 * @param b [in/out] Second element of rotation pair; on exit contains z
 * @param c [out] Cosine parameter of rotation
 * @param s [out] Sine parameter of rotation
 */
BLAS_L1_KERNEL
void srotg_ref(float *a, float *b, float *c, float *s) {
    if (a == NULL || b == NULL || c == NULL || s == NULL)
        return;

    float f = *a;
    float g = *b;
    float r, z;

    /* Compute magnitude: r = sqrt(f^2 + g^2) */
    float absf = fabsf(f);
    float absg = fabsf(g);

    if (absg == 0.0f) {
        /* g is zero, rotation is identity or sign flip */
        *c = 1.0f;
        *s = 0.0f;
        r = absf;
        z = 0.0f;
    } else if (absf == 0.0f) {
        /* f is zero, pure rotation */
        *c = 0.0f;
        *s = (g >= 0.0f) ? 1.0f : -1.0f;
        r = absg;
        z = 1.0f;
    } else {
        /* Both f and g nonzero: compute rotation parameters */
        if (absf >= absg) {
            /* f dominates: scale by f to prevent overflow */
            float ratio = g / f;
            r = absf * sqrtf(1.0f + ratio * ratio);
            *c = f / r;
            *s = g / r;
            z = (*s);
        } else {
            /* g dominates: scale by g to prevent overflow */
            float ratio = f / g;
            r = absg * sqrtf(1.0f + ratio * ratio);
            *s = g / r;
            *c = f / r;
            z = (f >= 0.0f) ? (*s) : (-(*s));
        }
    }

    *a = r;
    *b = z;
}

/**
 * Single precision Givens rotation generator - Fortran wrapper (with underscore)
 *
 * Fortran calling convention: all parameters by reference
 */
void srotg_(float *a, float *b, float *c, float *s) {
    srotg_ref(a, b, c, s);
}

/**
 * Single precision Givens rotation generator - Backward compatibility alias
 */
void srotg(float *a, float *b, float *c, float *s) {
    srotg_(a, b, c, s);
}

/**
 * Single precision Givens rotation generator - CBLAS wrapper
 *
 * CBLAS calling convention: scalar parameters by value
 */
void cblas_srotg(float *a, float *b, float *c, float *s) {
    srotg_ref(a, b, c, s);
}
