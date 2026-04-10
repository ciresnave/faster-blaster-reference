#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void clarfx_(char *side, char *trans, int *m, int *n, int *k, float _Complex *v, int *incv,
                                   float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work) {
    float tau_re;
    float tau_im;

    if (side == NULL || trans == NULL || m == NULL || n == NULL || k == NULL || incv == NULL || tau == NULL ||
        ldc == NULL) {
        return;
    }

    if (*m <= 0 || *n <= 0 || *k <= 0 || v == NULL || c == NULL || work == NULL || *ldc < 1) {
        return;
    }

    if ((side[0] != 'L' && side[0] != 'l' && side[0] != 'R' && side[0] != 'r') ||
        (trans[0] != 'N' && trans[0] != 'n' && trans[0] != 'C' && trans[0] != 'c')) {
        return;
    }

    tau_re = __real__(*tau);
    tau_im = __imag__(*tau);
    if (trans[0] == 'C' || trans[0] == 'c') {
        tau_im = -tau_im;
    }

    if (tau_re == 0.0F && tau_im == 0.0F) {
        return;
    }

    if (side[0] == 'L' || side[0] == 'l') {
        for (int j = 0; j < *n; ++j) {
            float wr = 0.0F;
            float wi = 0.0F;

            for (int i = 0; i < *m; ++i) {
                long idx_v = (long)i * (long)(*incv);
                long idx_c = (long)i + ((long)j * (long)(*ldc));
                float vr = __real__(v[idx_v]);
                float vi = -__imag__(v[idx_v]);
                float cr = __real__(c[idx_c]);
                float ci = __imag__(c[idx_c]);

                wr += (vr * cr) - (vi * ci);
                wi += (vr * ci) + (vi * cr);
            }

            __real__(work[j]) = wr;
            __imag__(work[j]) = wi;
        }

        for (int j = 0; j < *n; ++j) {
            float wr = __real__(work[j]);
            float wi = __imag__(work[j]);

            for (int i = 0; i < *m; ++i) {
                long idx_v = (long)i * (long)(*incv);
                long idx_c = (long)i + ((long)j * (long)(*ldc));
                float vr = __real__(v[idx_v]);
                float vi = __imag__(v[idx_v]);
                float tr = (tau_re * vr) - (tau_im * vi);
                float ti = (tau_re * vi) + (tau_im * vr);
                float ur = (tr * wr) - (ti * wi);
                float ui = (tr * wi) + (ti * wr);

                __real__(c[idx_c]) -= ur;
                __imag__(c[idx_c]) -= ui;
            }
        }
    } else {
        for (int i = 0; i < *m; ++i) {
            float wr = 0.0F;
            float wi = 0.0F;

            for (int j = 0; j < *n; ++j) {
                long idx_v = (long)j * (long)(*incv);
                long idx_c = (long)i + ((long)j * (long)(*ldc));
                float vr = __real__(v[idx_v]);
                float vi = __imag__(v[idx_v]);
                float cr = __real__(c[idx_c]);
                float ci = __imag__(c[idx_c]);

                wr += (cr * vr) - (ci * vi);
                wi += (cr * vi) + (ci * vr);
            }

            __real__(work[i]) = wr;
            __imag__(work[i]) = wi;
        }

        for (int j = 0; j < *n; ++j) {
            long idx_v = (long)j * (long)(*incv);
            float vr = __real__(v[idx_v]);
            float vi = -__imag__(v[idx_v]);

            for (int i = 0; i < *m; ++i) {
                long idx_c = (long)i + ((long)j * (long)(*ldc));
                float wr = __real__(work[i]);
                float wi = __imag__(work[i]);
                float tr = (tau_re * wr) - (tau_im * wi);
                float ti = (tau_re * wi) + (tau_im * wr);
                float ur = (tr * vr) - (ti * vi);
                float ui = (tr * vi) + (ti * vr);

                __real__(c[idx_c]) -= ur;
                __imag__(c[idx_c]) -= ui;
            }
        }
    }
}
