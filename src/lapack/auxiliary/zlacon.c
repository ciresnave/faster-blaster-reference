/* zlacon - Reverse-communication complex 1-norm estimator */
#include "blas_complex.h"
#include <blas_reference.h>
#include <stdint.h>

extern void zlacn2_(int *n, double_complex *v, double_complex *x, double *est, int *kase, int *isave);

static int g_zlacon_isave[3] = {0, 0, 0};

static void fb_zlacon_reset_state(void) {
    g_zlacon_isave[0] = 0;
    g_zlacon_isave[1] = 0;
    g_zlacon_isave[2] = 0;
}

LAPACK_AUX FBR_EXPORT void zlacon_(int *n, double_complex *v, double_complex *x, double *est, int *kase) {
    const int nn = (n != NULL) ? *n : 0;

    if (!n || !est || !kase) {
        return;
    }
    if (nn <= 0) {
        *est = 0.0;
        *kase = 0;
        fb_zlacon_reset_state();
        return;
    }
    if (!v || !x) {
        return;
    }

    zlacn2_(n, v, x, est, kase, g_zlacon_isave);
}
