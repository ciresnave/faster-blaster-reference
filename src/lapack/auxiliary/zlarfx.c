#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void zlarfx_(char *side, char *trans, int *m, int *n, int *k, double _Complex *v, int *incv,
                                   double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work) {
    double tau_re;
    double tau_im;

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

    if (tau_re == 0.0 && tau_im == 0.0) {
        return;
    }

    if (side[0] == 'L' || side[0] == 'l') {
        for (int j = 0; j < *n; ++j) {
            double wr = 0.0;
            double wi = 0.0;

            for (int i = 0; i < *m; ++i) {
                long idx_v = (long)i * (long)(*incv);
                long idx_c = (long)i + ((long)j * (long)(*ldc));
                double vr = __real__(v[idx_v]);
                double vi = -__imag__(v[idx_v]);
                double cr = __real__(c[idx_c]);
                double ci = __imag__(c[idx_c]);

                wr += (vr * cr) - (vi * ci);
                wi += (vr * ci) + (vi * cr);
            }

            __real__(work[j]) = wr;
            __imag__(work[j]) = wi;
        }

        for (int j = 0; j < *n; ++j) {
            double wr = __real__(work[j]);
            double wi = __imag__(work[j]);

            for (int i = 0; i < *m; ++i) {
                long idx_v = (long)i * (long)(*incv);
                long idx_c = (long)i + ((long)j * (long)(*ldc));
                double vr = __real__(v[idx_v]);
                double vi = __imag__(v[idx_v]);
                double tr = (tau_re * vr) - (tau_im * vi);
                double ti = (tau_re * vi) + (tau_im * vr);
                double ur = (tr * wr) - (ti * wi);
                double ui = (tr * wi) + (ti * wr);

                __real__(c[idx_c]) -= ur;
                __imag__(c[idx_c]) -= ui;
            }
        }
    } else {
        for (int i = 0; i < *m; ++i) {
            double wr = 0.0;
            double wi = 0.0;

            for (int j = 0; j < *n; ++j) {
                long idx_v = (long)j * (long)(*incv);
                long idx_c = (long)i + ((long)j * (long)(*ldc));
                double vr = __real__(v[idx_v]);
                double vi = __imag__(v[idx_v]);
                double cr = __real__(c[idx_c]);
                double ci = __imag__(c[idx_c]);

                wr += (cr * vr) - (ci * vi);
                wi += (cr * vi) + (ci * vr);
            }

            __real__(work[i]) = wr;
            __imag__(work[i]) = wi;
        }

        for (int j = 0; j < *n; ++j) {
            long idx_v = (long)j * (long)(*incv);
            double vr = __real__(v[idx_v]);
            double vi = -__imag__(v[idx_v]);

            for (int i = 0; i < *m; ++i) {
                long idx_c = (long)i + ((long)j * (long)(*ldc));
                double wr = __real__(work[i]);
                double wi = __imag__(work[i]);
                double tr = (tau_re * wr) - (tau_im * wi);
                double ti = (tau_re * wi) + (tau_im * wr);
                double ur = (tr * vr) - (ti * vi);
                double ui = (tr * vi) + (ti * vr);

                __real__(c[idx_c]) -= ur;
                __imag__(c[idx_c]) -= ui;
            }
        }
    }
}
