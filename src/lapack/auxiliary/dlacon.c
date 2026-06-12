/* lacon - Reverse-communication 1-norm estimator wrapper */
#include <blas_reference.h>
#include <stdlib.h>

extern void dlacn2_(int *n, double *v, double *x, int *isgn, double *est, int *kase, int *isave);

static int *g_dlacon_isgn = NULL;
static size_t g_dlacon_capacity = 0;
static int g_dlacon_isave[3] = {0, 0, 0};

static int fb_dlacon_ensure_isgn_capacity(int n) {
    int *new_buffer;

    if (n <= 0) {
        return 1;
    }
    if ((size_t)n <= g_dlacon_capacity) {
        return 1;
    }

    new_buffer = (int *)realloc(g_dlacon_isgn, (size_t)n * sizeof(int));
    if (new_buffer == NULL) {
        return 0;
    }

    g_dlacon_isgn = new_buffer;
    g_dlacon_capacity = (size_t)n;
    return 1;
}

static void fb_dlacon_reset_state(void) {
    g_dlacon_isave[0] = 0;
    g_dlacon_isave[1] = 0;
    g_dlacon_isave[2] = 0;
}

LAPACK_AUX FBR_EXPORT void dlacon_(int *n, double *v, double *x, double *est, int *kase) {
    const int nn = (n != NULL) ? *n : 0;

    if (!n || !est || !kase) {
        return;
    }
    if (nn <= 0) {
        *est = 0.0;
        *kase = 0;
        fb_dlacon_reset_state();
        return;
    }
    if (!v || !x) {
        return;
    }
    if (!fb_dlacon_ensure_isgn_capacity(nn)) {
        *est = 0.0;
        *kase = 0;
        fb_dlacon_reset_state();
        return;
    }

    dlacn2_(n, v, x, g_dlacon_isgn, est, kase, g_dlacon_isave);
}