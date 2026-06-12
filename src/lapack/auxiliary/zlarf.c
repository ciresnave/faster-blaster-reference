#include <stdlib.h>
#include <fbr_export.h>
#include "../../../include/complex_math_builtins.h"

/**
 * ZLARF - Apply an elementary reflector H to a general matrix C (complex double precision)
 *
 * Applies an elementary reflector H to a general m-by-n matrix C,
 * from either the left or the right. H is represented in the form:
 *   H = I - tau * v * v^H (for Hermitian reflector)
 *
 * Uses __builtin_complex() for complex construction (safe in clang-cl) and
 * __real__/__imag__ only for reading (rvalue), avoiding lvalue issues with
 * double _Complex in MSVC-compatible mode.
 */
void zlarf_ref(char side, char trans, int m, int n, const double _Complex *v, int incv,
               double _Complex tau, double _Complex *c, int ldc) {
    double _Complex tau_effective =
        (trans == 'C' || trans == 'c' || trans == 'T' || trans == 't') ? conj(tau) : tau;

    if (m <= 0 || n <= 0 || v == NULL || c == NULL) {
        return;
    }

    double tau_re = __real__(tau_effective), tau_im = __imag__(tau_effective);
    if (tau_re == 0.0 && tau_im == 0.0) return;

    if (side == 'L' || side == 'l') {
        /* w = v^H * C = conj(v)^T * C */
        double _Complex *w = (double _Complex *)malloc((size_t)n * sizeof(double _Complex));
        if (!w) return;
        for (int j = 0; j < n; j++) {
            double wr = 0.0, wi = 0.0;
            for (int i = 0; i < m; i++) {
                long iv = (long)i * incv;
                long ic = (long)j * ldc + i;
                double vr =  __real__(v[iv]), vim = -__imag__(v[iv]); /* conj(v) */
                double cr = __real__(c[ic]),  cim =  __imag__(c[ic]);
                wr += vr*cr - vim*cim;
                wi += vr*cim + vim*cr;
            }
            w[j] = __builtin_complex(wr, wi);
        }
        /* C = C - tau * v * w */
        for (int i = 0; i < m; i++) {
            long iv = (long)i * incv;
            double vr = __real__(v[iv]), vim = __imag__(v[iv]);
            /* t_vi = tau * v[i] */
            double tr = tau_re*vr - tau_im*vim;
            double ti = tau_re*vim + tau_im*vr;
            for (int j = 0; j < n; j++) {
                long ic = (long)j * ldc + i;
                double wr = __real__(w[j]), wi_j = __imag__(w[j]);
                double ur = tr*wr - ti*wi_j;
                double ui = tr*wi_j + ti*wr;
                c[ic] -= __builtin_complex(ur, ui);
            }
        }
        free(w);
    } else if (side == 'R' || side == 'r') {
        /* w = C * v (no conjugate for first pass) */
        double _Complex *w = (double _Complex *)malloc((size_t)m * sizeof(double _Complex));
        if (!w) return;
        for (int i = 0; i < m; i++) {
            double wr = 0.0, wi = 0.0;
            for (int j = 0; j < n; j++) {
                long iv = (long)j * incv;
                long ic = (long)j * ldc + i;
                double vr = __real__(v[iv]), vim = __imag__(v[iv]); /* no conj */
                double cr = __real__(c[ic]),  cim =  __imag__(c[ic]);
                wr += cr*vr - cim*vim;
                wi += cr*vim + cim*vr;
            }
            w[i] = __builtin_complex(wr, wi);
        }
        /* C = C - (tau * w) * v^H */
        for (int i = 0; i < m; i++) {
            double wir = __real__(w[i]), wii = __imag__(w[i]);
            /* t_wi = tau * w[i] */
            double tr = tau_re*wir - tau_im*wii;
            double ti = tau_re*wii + tau_im*wir;
            for (int j = 0; j < n; j++) {
                long iv = (long)j * incv;
                long ic = (long)j * ldc + i;
                double vr =  __real__(v[iv]), vim = -__imag__(v[iv]); /* conj(v) */
                double ur = tr*vr - ti*vim;
                double ui = tr*vim + ti*vr;
                c[ic] -= __builtin_complex(ur, ui);
            }
        }
        free(w);
    }
}


/* Fortran-compatible wrapper for ZLARF */
FBR_EXPORT void zlarf_(char *side, char *trans, int *m, int *n,
            double _Complex *v, int *incv,
            double _Complex *tau, double _Complex *c, int *ldc) {
    if (!side || !trans || !m || !n || !incv || !tau || !ldc) {
        return;
    }

    if (*m <= 0 || *n <= 0) {
        return;
    }

    if (!v || !c) {
        return;
    }

    zlarf_ref(*side, *trans, *m, *n, v, *incv, *tau, c, *ldc);
}

