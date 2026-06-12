/* lacon - Reverse-communication 1-norm estimator wrapper */
#include <blas_reference.h>
#include <stdlib.h>

extern void slacn2_(int *n, float *v, float *x, int *isgn, float *est, int *kase, int *isave);

static int *g_slacon_isgn = NULL;
static size_t g_slacon_capacity = 0;
static int g_slacon_isave[3] = {0, 0, 0};

static int fb_slacon_ensure_isgn_capacity(int n) {
    int *new_buffer;

    if (n <= 0) {
        return 1;
    }
    if ((size_t)n <= g_slacon_capacity) {
        return 1;
    }

    new_buffer = (int *)realloc(g_slacon_isgn, (size_t)n * sizeof(int));
    if (new_buffer == NULL) {
        return 0;
    }

    g_slacon_isgn = new_buffer;
    g_slacon_capacity = (size_t)n;
    return 1;
}

static void fb_slacon_reset_state(void) {
    g_slacon_isave[0] = 0;
    g_slacon_isave[1] = 0;
    g_slacon_isave[2] = 0;
}

LAPACK_AUX FBR_EXPORT void slacon_(int *n, float *v, float *x, float *est, int *kase) {
    const int nn = (n != NULL) ? *n : 0;

    if (!n || !est || !kase) {
        return;
    }
    if (nn <= 0) {
        *est = 0.0F;
        *kase = 0;
        fb_slacon_reset_state();
        return;
    }
    if (!v || !x) {
        return;
    }
    if (!fb_slacon_ensure_isgn_capacity(nn)) {
        *est = 0.0F;
        *kase = 0;
        fb_slacon_reset_state();
        return;
    }

    slacn2_(n, v, x, g_slacon_isgn, est, kase, g_slacon_isave);
}