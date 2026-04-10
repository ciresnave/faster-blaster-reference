#include <blas_reference.h>

#include <float.h>
#include <math.h>

static double fb_zhseqr_abs1(double _Complex value) {
    return fabs(creal(value)) + fabs(cimag(value));
}

static void fb_zhseqr_set_identity(double _Complex *z, int n, int ldz) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            z[row + col * ldz] = (row == col) ? 1.0 : 0.0;
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void zhseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, double _Complex *h, int *ldh,
                                      double _Complex *w, double _Complex *z, int *ldz, double _Complex *work,
                                      int *lwork, int *info) {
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
        work[0] = (double)((n_val > 0) ? n_val : 1);
    }
    if (*lwork == -1) {
        return;
    }
    if (n_val == 0) {
        return;
    }

    if (compz_val == 'I' && z) {
        fb_zhseqr_set_identity(z, n_val, ldz_val);
    }

    for (int i = 0; i < n_val; ++i) {
        w[i] = h[i + i * ldh_val];
    }

    if (job_val == 'S') {
        for (int col = 0; col < n_val; ++col) {
            for (int row = col + 1; row < n_val; ++row) {
                if (row == col + 1 &&
                    fb_zhseqr_abs1(h[row + col * ldh_val]) >
                        32.0 * DBL_EPSILON *
                            (fb_zhseqr_abs1(h[col + col * ldh_val]) + fb_zhseqr_abs1(h[row + row * ldh_val]) + 1.0)) {
                    *info = row + 1;
                    return;
                }
                h[row + col * ldh_val] = 0.0;
            }
        }
    } else {
        for (int i = ilo_val - 1; i < ihi_val - 1; ++i) {
            if (fb_zhseqr_abs1(h[(i + 1) + i * ldh_val]) >
                32.0 * DBL_EPSILON *
                    (fb_zhseqr_abs1(h[i + i * ldh_val]) + fb_zhseqr_abs1(h[(i + 1) + (i + 1) * ldh_val]) + 1.0)) {
                *info = i + 2;
                return;
            }
        }
    }
}
