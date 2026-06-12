#include <blas_reference.h>

static int fb_dlaqr2_window_is_diagonal(int start0, int end0, const double *h, int ldh) {
    for (int row = start0 + 1; row <= end0; ++row) {
        if (h[row + (row - 1) * ldh] != 0.0) {
            return 0;
        }
    }
    return 1;
}

static void fb_dlaqr2_set_identity(double *v, int n, int ldv) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            v[row + col * ldv] = (row == col) ? 1.0 : 0.0;
        }
    }
}

static void fb_dlaqr2_copy_window(const double *h, int ldh, int start0, int size, double *dst, int lddst) {
    for (int col = 0; col < size; ++col) {
        for (int row = 0; row < size; ++row) {
            dst[row + col * lddst] = h[(start0 + row) + (start0 + col) * ldh];
        }
    }
}

LAPACK_AUX FBR_EXPORT void dlaqr2_(int *wantt, int *wantz, int *n, int *ktop, int *kbot, int *nw, double *h, int *ldh,
                                   int *iloz, int *ihiz, double *z, int *ldz, int *ns, int *nd, double *sr, double *si,
                                   double *v, int *ldv, int *nh, double *t, int *ldt, int *nv, double *wv, int *ldwv,
                                   double *work, int *lwork) {
    int active_start0;
    int active_end0;
    int jw;
    int start0;
    int diagonal_window;
    int recommended_lwork;

    (void)wantt;
    (void)wantz;
    (void)iloz;
    (void)ihiz;
    (void)z;
    (void)ldz;

    *ns = 0;
    *nd = 0;

    active_start0 = (*ktop > 1) ? (*ktop - 1) : 0;
    active_end0 = (*kbot < *n) ? (*kbot - 1) : (*n - 1);
    if (active_start0 > active_end0 || *n <= 0 || *nw < 1) {
        if (work != NULL) {
            work[0] = 1.0;
        }
        return;
    }

    jw = *nw;
    if (jw > active_end0 - active_start0 + 1) {
        jw = active_end0 - active_start0 + 1;
    }
    recommended_lwork = (jw > 1) ? jw : 1;
    if (work != NULL) {
        work[0] = (double)recommended_lwork;
    }
    if (*lwork == -1) {
        return;
    }

    start0 = active_end0 - jw + 1;
    for (int i = 0; i < jw; ++i) {
        sr[i] = h[(start0 + i) + (start0 + i) * *ldh];
        si[i] = 0.0;
    }

    if (v != NULL && *ldv >= jw) {
        fb_dlaqr2_set_identity(v, jw, *ldv);
    }
    if (t != NULL && *ldt >= jw && *nh >= jw) {
        fb_dlaqr2_copy_window(h, *ldh, start0, jw, t, *ldt);
    }
    if (wv != NULL && *ldwv >= jw && *nv >= jw) {
        fb_dlaqr2_copy_window(h, *ldh, start0, jw, wv, *ldwv);
    }

    diagonal_window = fb_dlaqr2_window_is_diagonal(start0, active_end0, h, *ldh);
    if (diagonal_window) {
        *ns = 0;
        *nd = jw;
    } else {
        *ns = jw;
        *nd = 0;
    }
}
