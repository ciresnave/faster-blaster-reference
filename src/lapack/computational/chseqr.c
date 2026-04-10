#include <blas_reference.h>

#include <float.h>
#include <math.h>

static float fb_chseqr_abs1(float _Complex value) {
    return fabsf(crealf(value)) + fabsf(cimagf(value));
}

static void fb_chseqr_set_identity(float _Complex *z, int n, int ldz) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            z[row + col * ldz] = (row == col) ? 1.0f : 0.0f;
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void chseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, float _Complex *h, int *ldh,
                                      float _Complex *w, float _Complex *z, int *ldz, float _Complex *work, int *lwork,
                                      int *info) {
    int n_val;
    int ilo_val;
    int ihi_val;
    int ldh_val;
    int ldz_val;
    char job_val;
    char compz_val;

    if (!info) {
        return;
    }
    *info = 0;

    if (!job) {
        *info = -1;
        return;
    }
    if (!compz) {
        *info = -2;
        return;
    }
    if (!n || !ilo || !ihi || !ldh || !ldz || !lwork) {
        return;
    }

    n_val = *n;
    ilo_val = *ilo;
    ihi_val = *ihi;
    ldh_val = *ldh;
    ldz_val = *ldz;
    job_val = job[0];
    compz_val = compz[0];

    if (job_val != 'E' && job_val != 'S') {
        *info = -1;
        return;
    }
    if (compz_val != 'N' && compz_val != 'I' && compz_val != 'V') {
        *info = -2;
        return;
    }
    if (n_val < 0) {
        *info = -3;
        return;
    }
    if (n_val > 0 && (ilo_val < 1 || ilo_val > n_val)) {
        *info = -4;
        return;
    }
    if (n_val > 0 && (ihi_val < ilo_val || ihi_val > n_val)) {
        *info = -5;
        return;
    }
    if (ldh_val < ((n_val > 0) ? n_val : 1)) {
        *info = -7;
        return;
    }
    if (compz_val != 'N' && ldz_val < ((n_val > 0) ? n_val : 1)) {
        *info = -11;
        return;
    }
    if (*lwork != -1 && *lwork < ((n_val > 0) ? n_val : 1)) {
        *info = -13;
        return;
    }

    if (work) {
        work[0] = (float)((n_val > 0) ? n_val : 1);
    }
    if (*lwork == -1) {
        return;
    }
    if (n_val == 0) {
        return;
    }

    if (compz_val == 'I' && z) {
        fb_chseqr_set_identity(z, n_val, ldz_val);
    }

    for (int i = 0; i < n_val; ++i) {
        w[i] = h[i + i * ldh_val];
    }

    if (job_val == 'S') {
        for (int col = 0; col < n_val; ++col) {
            for (int row = col + 1; row < n_val; ++row) {
                if (row == col + 1 &&
                    fb_chseqr_abs1(h[row + col * ldh_val]) >
                        32.0f * FLT_EPSILON *
                            (fb_chseqr_abs1(h[col + col * ldh_val]) + fb_chseqr_abs1(h[row + row * ldh_val]) + 1.0f)) {
                    *info = row + 1;
                    return;
                }
                h[row + col * ldh_val] = 0.0f;
            }
        }
    } else {
        for (int i = ilo_val - 1; i < ihi_val - 1; ++i) {
            if (fb_chseqr_abs1(h[(i + 1) + i * ldh_val]) >
                32.0f * FLT_EPSILON *
                    (fb_chseqr_abs1(h[i + i * ldh_val]) + fb_chseqr_abs1(h[(i + 1) + (i + 1) * ldh_val]) + 1.0f)) {
                *info = i + 2;
                return;
            }
        }
    }
}
