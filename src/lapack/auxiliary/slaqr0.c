#include <blas_reference.h>
#include <math.h>

static int fb_slaqr0_is_triangular(int ilo0, int ihi0, const float *h, int ldh) {
    for (int row = ilo0 + 1; row <= ihi0; ++row) {
        if (h[row + (row - 1) * ldh] != 0.0f) {
            return 0;
        }
    }
    return 1;
}

static void fb_slaqr0_set_identity(float *z, int n, int ldz) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            z[row + col * ldz] = (row == col) ? 1.0f : 0.0f;
        }
    }
}

static void fb_slaqr0_extract_diagonal(int n, const float *h, int ldh, float *wr, float *wi) {
    for (int i = 0; i < n; ++i) {
        wr[i] = h[i + i * ldh];
        wi[i] = 0.0f;
    }
}

LAPACK_AUX FBR_EXPORT void slaqr0_(int *wantt, int *wantz, int *n, int *ilo, int *ihi, float *h, int *ldh, float *wr,
                                   float *wi, int *iloz, int *ihiz, float *z, int *ldz, float *work, int *lwork,
                                   int *info) {
    int n_val = *n;
    int ldh_val = *ldh;
    int ldz_val = *ldz;
    int recommended_lwork = (n_val > 1) ? n_val : 1;
    int ilo_val;
    int ihi_val;

    (void)wantt;
    (void)iloz;
    (void)ihiz;

    *info = 0;
    if (work != NULL) {
        work[0] = (float)recommended_lwork;
    }
    if (*lwork == -1) {
        return;
    }
    if (n_val < 0) {
        *info = -3;
        return;
    }
    if (ldh_val < ((n_val > 0) ? n_val : 1)) {
        *info = -7;
        return;
    }
    if (*wantz != 0 && ldz_val < ((n_val > 0) ? n_val : 1)) {
        *info = -13;
        return;
    }
    if (n_val == 0) {
        return;
    }

    fb_slaqr0_extract_diagonal(n_val, h, ldh_val, wr, wi);

    ilo_val = *ilo;
    ihi_val = *ihi;
    if (ilo_val < 1) {
        ilo_val = 1;
    }
    if (ihi_val > n_val) {
        ihi_val = n_val;
    }
    if (ilo_val > ihi_val) {
        if (*wantz != 0 && z != NULL) {
            fb_slaqr0_set_identity(z, n_val, ldz_val);
        }
        return;
    }

    if (ihi_val - ilo_val + 1 == 2) {
        int i0 = ilo_val - 1;
        int i1 = i0 + 1;
        float a = h[i0 + i0 * ldh_val];
        float b = h[i0 + i1 * ldh_val];
        float c = h[i1 + i0 * ldh_val];
        float d = h[i1 + i1 * ldh_val];
        float trace = a + d;
        float det = a * d - b * c;
        float disc = trace * trace - 4.0f * det;

        if (disc >= 0.0f) {
            float root = sqrtf(disc);
            wr[i0] = 0.5f * (trace + root);
            wr[i1] = 0.5f * (trace - root);
            wi[i0] = 0.0f;
            wi[i1] = 0.0f;
        } else {
            float imag = 0.5f * sqrtf(-disc);
            float real = 0.5f * trace;
            wr[i0] = real;
            wr[i1] = real;
            wi[i0] = imag;
            wi[i1] = -imag;
        }
        return;
    }

    if (*wantz != 0 && z != NULL && fb_slaqr0_is_triangular(ilo_val - 1, ihi_val - 1, h, ldh_val)) {
        fb_slaqr0_set_identity(z, n_val, ldz_val);
    }
}
