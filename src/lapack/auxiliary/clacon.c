/* lacon - Reverse-communication 1-norm estimator wrapper */
#include "blas_complex.h"
#include <blas_reference.h>

extern void clacn2_(int *n, float_complex *v, float_complex *x, float *est, int *kase, int *isave);

static int g_clacon_isave[3] = {0, 0, 0};

static void fb_clacon_reset_state(void) {
    g_clacon_isave[0] = 0;
    g_clacon_isave[1] = 0;
    g_clacon_isave[2] = 0;
}

LAPACK_AUX FBR_EXPORT void clacon_(int *n, float_complex *v, float_complex *x, float *est, int *kase) {
    const int nn = (n != NULL) ? *n : 0;

    if (!n || !est || !kase) {
        return;
    }
    if (nn <= 0) {
        *est = 0.0F;
        *kase = 0;
        fb_clacon_reset_state();
        return;
    }
    if (!v || !x) {
        return;
    }

    clacn2_(n, v, x, est, kase, g_clacon_isave);
}
