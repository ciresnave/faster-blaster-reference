#include <blas_reference.h>
#include <math.h>

static int fb_zheevd_wants_vectors(char jobz) {
    return jobz == 'V' || jobz == 'v';
}

static int fb_zheevd_valid_jobz(char jobz) {
    return jobz == 'N' || jobz == 'n' || jobz == 'V' || jobz == 'v';
}

static int fb_zheevd_valid_uplo(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

static int fb_zheevd_min_lwork(int n, int want_vectors) {
    if (n <= 1) {
        return 1;
    }
    return want_vectors ? ((2 * n) + (n * n)) : (n + 1);
}

static int fb_zheevd_min_lrwork(int n, int want_vectors) {
    if (n <= 1) {
        return 1;
    }
    if (want_vectors) {
        return 1 + (5 * n) + (2 * n * n);
    }
    return n;
}

static int fb_zheevd_min_liwork(int n, int want_vectors) {
    if (n <= 1) {
        return 1;
    }
    return want_vectors ? (3 + (5 * n)) : 1;
}

static void fb_zheevd_make_full_matrix(char uplo, int n, double _Complex *a, int lda) {
    int i;

    for (i = 0; i < n; i++) {
        __imag__ a[i + (i * lda)] = 0.0;
    }

    if (uplo == 'L' || uplo == 'l') {
        int col;

        for (col = 0; col < n; col++) {
            int row;

            for (row = col + 1; row < n; row++) {
                double _Complex lower = a[row + (col * lda)];
                __real__ a[col + (row * lda)] = __real__ lower;
                __imag__ a[col + (row * lda)] = -(__imag__ lower);
            }
        }
    } else {
        int row;

        for (row = 0; row < n; row++) {
            int col;

            for (col = row + 1; col < n; col++) {
                double _Complex upper = a[row + (col * lda)];
                __real__ a[col + (row * lda)] = __real__ upper;
                __imag__ a[col + (row * lda)] = -(__imag__ upper);
            }
        }
    }
}

static void fb_zheevd_init_identity(double _Complex *z, int ldz, int n) {
    int col;

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row < n; row++) {
            z[row + (col * ldz)] = (row == col) ? (1.0 + (0.0 * _Complex_I)) : (0.0 + (0.0 * _Complex_I));
        }
    }
}

static void fb_zheevd_copy_matrix(double _Complex *dst, int ldd, const double _Complex *src, int lds, int n) {
    int col;

    for (col = 0; col < n; col++) {
        int row;

        for (row = 0; row < n; row++) {
            dst[row + (col * ldd)] = src[row + (col * lds)];
        }
    }
}

static void fb_zheevd_jacobi(int want_vectors, int n, double _Complex *a, int lda, double *w, double _Complex *z,
                             int ldz) {
    int iter;
    const int max_iter = 128;
    const double tol = 1.0E-12;

    if (want_vectors) {
        fb_zheevd_init_identity(z, ldz, n);
    }

    for (iter = 0; iter < max_iter; iter++) {
        double off_diag = 0.0;
        int p;

        for (p = 0; p < n; p++) {
            int q;

            for (q = p + 1; q < n; q++) {
                double _Complex apq = a[p + (q * lda)];
                off_diag += ((__real__ apq) * (__real__ apq)) + ((__imag__ apq) * (__imag__ apq));
            }
        }

        if (sqrt(off_diag) < tol) {
            break;
        }

        for (p = 0; p < n; p++) {
            int q;

            for (q = p + 1; q < n; q++) {
                double _Complex apq = a[p + (q * lda)];
                double mag_apq = sqrt(((__real__ apq) * (__real__ apq)) + ((__imag__ apq) * (__imag__ apq)));

                if (mag_apq < 1.0E-24) {
                    continue;
                }

                {
                    double app = __real__ a[p + (p * lda)];
                    double aqq = __real__ a[q + (q * lda)];
                    double diff = aqq - app;
                    double theta = 0.5 * atan2(2.0 * mag_apq, diff);
                    double c = cos(theta);
                    double s = sin(theta);
                    double phase_re = (__real__ apq) / mag_apq;
                    double phase_im = (__imag__ apq) / mag_apq;
                    int k;

                    for (k = 0; k < n; k++) {
                        if (k != p && k != q) {
                            double _Complex apk = a[p + (k * lda)];
                            double _Complex aqk = a[q + (k * lda)];
                            double new_apk_re = (c * (__real__ apk)) -
                                                (s * ((phase_re * (__real__ aqk)) + (phase_im * (__imag__ aqk))));
                            double new_apk_im = (c * (__imag__ apk)) -
                                                (s * ((phase_re * (__imag__ aqk)) - (phase_im * (__real__ aqk))));
                            double new_aqk_re = (s * ((phase_re * (__real__ apk)) - (phase_im * (__imag__ apk)))) +
                                                (c * (__real__ aqk));
                            double new_aqk_im = (s * ((phase_re * (__imag__ apk)) + (phase_im * (__real__ apk)))) +
                                                (c * (__imag__ aqk));

                            __real__ a[p + (k * lda)] = new_apk_re;
                            __imag__ a[p + (k * lda)] = new_apk_im;
                            __real__ a[k + (p * lda)] = new_apk_re;
                            __imag__ a[k + (p * lda)] = -new_apk_im;

                            __real__ a[q + (k * lda)] = new_aqk_re;
                            __imag__ a[q + (k * lda)] = new_aqk_im;
                            __real__ a[k + (q * lda)] = new_aqk_re;
                            __imag__ a[k + (q * lda)] = -new_aqk_im;
                        }
                    }

                    __real__ a[p + (p * lda)] = ((c * c * app) + (s * s * aqq)) - (2.0 * c * s * mag_apq);
                    __imag__ a[p + (p * lda)] = 0.0;
                    __real__ a[q + (q * lda)] = ((s * s * app) + (c * c * aqq)) + (2.0 * c * s * mag_apq);
                    __imag__ a[q + (q * lda)] = 0.0;
                    a[p + (q * lda)] = 0.0 + (0.0 * _Complex_I);
                    a[q + (p * lda)] = 0.0 + (0.0 * _Complex_I);

                    if (want_vectors) {
                        for (k = 0; k < n; k++) {
                            double _Complex zkp = z[k + (p * ldz)];
                            double _Complex zkq = z[k + (q * ldz)];
                            double new_zkp_re = (c * (__real__ zkp)) +
                                                (s * ((phase_re * (__real__ zkq)) - (phase_im * (__imag__ zkq))));
                            double new_zkp_im = (c * (__imag__ zkp)) +
                                                (s * ((phase_re * (__imag__ zkq)) + (phase_im * (__real__ zkq))));
                            double new_zkq_re = -(s * ((phase_re * (__real__ zkp)) + (phase_im * (__imag__ zkp)))) +
                                                (c * (__real__ zkq));
                            double new_zkq_im = -(s * ((phase_re * (__imag__ zkp)) - (phase_im * (__real__ zkp)))) +
                                                (c * (__imag__ zkq));

                            __real__ z[k + (p * ldz)] = new_zkp_re;
                            __imag__ z[k + (p * ldz)] = new_zkp_im;
                            __real__ z[k + (q * ldz)] = new_zkq_re;
                            __imag__ z[k + (q * ldz)] = new_zkq_im;
                        }
                    }
                }
            }
        }
    }

    for (iter = 0; iter < n; iter++) {
        w[iter] = __real__ a[iter + (iter * lda)];
    }
}

static void fb_zheevd_swap_columns(double _Complex *a, int lda, int n, int left, int right) {
    int row;

    for (row = 0; row < n; row++) {
        double _Complex tmp = a[row + (left * lda)];
        a[row + (left * lda)] = a[row + (right * lda)];
        a[row + (right * lda)] = tmp;
    }
}

static void fb_zheevd_sort_pairs(double *w, double _Complex *a, int lda, int n, int want_vectors) {
    int i;

    for (i = 0; i < n - 1; i++) {
        int j;
        int best = i;

        for (j = i + 1; j < n; j++) {
            if (w[j] < w[best]) {
                best = j;
            }
        }

        if (best != i) {
            double tmp = w[i];
            w[i] = w[best];
            w[best] = tmp;
            if (want_vectors) {
                fb_zheevd_swap_columns(a, lda, n, i, best);
            }
        }
    }
}

LAPACK_AUX FBR_EXPORT void zheevd_(const char *jobz, const char *uplo, int *n,
    double _Complex *a, int *lda, double *w,
    double _Complex *work, int *lwork,
    double *rwork, int *lrwork, int *iwork, int *liwork, int *info) {
    const int nn = *n;
    const int want_vectors = fb_zheevd_wants_vectors(*jobz);
    const int lwork_query = (*lwork == -1);
    const int lrwork_query = (*lrwork == -1);
    const int liwork_query = (*liwork == -1);
    const int query = lwork_query || lrwork_query || liwork_query;
    const int min_lwork = fb_zheevd_min_lwork((nn > 0) ? nn : 1, want_vectors);
    const int min_lrwork = fb_zheevd_min_lrwork((nn > 0) ? nn : 1, want_vectors);
    const int min_liwork = fb_zheevd_min_liwork((nn > 0) ? nn : 1, want_vectors);

    *info = 0;

    if (work != NULL) {
        work[0] = (double)min_lwork + (0.0 * _Complex_I);
    }
    if (rwork != NULL) {
        rwork[0] = (double)min_lrwork;
    }
    if (iwork != NULL) {
        iwork[0] = min_liwork;
    }

    if (!fb_zheevd_valid_jobz(*jobz)) {
        *info = -1;
        return;
    }
    if (!fb_zheevd_valid_uplo(*uplo)) {
        *info = -2;
        return;
    }
    if (nn < 0) {
        *info = -3;
        return;
    }
    if (*lda < ((nn > 1) ? nn : 1)) {
        *info = -5;
        return;
    }
    if (!query && *lwork < min_lwork) {
        *info = -8;
        return;
    }
    if (!query && *lrwork < min_lrwork) {
        *info = -10;
        return;
    }
    if (!query && *liwork < min_liwork) {
        *info = -12;
        return;
    }
    if (query) {
        return;
    }
    if (nn == 0) {
        return;
    }
    if (nn == 1) {
        w[0] = __real__ a[0];
        if (want_vectors) {
            a[0] = 1.0 + (0.0 * _Complex_I);
        }
        return;
    }

    fb_zheevd_make_full_matrix(*uplo, nn, a, *lda);
    if (want_vectors) {
        fb_zheevd_jacobi(1, nn, a, *lda, w, work, nn);
        fb_zheevd_sort_pairs(w, work, nn, nn, 1);
        fb_zheevd_copy_matrix(a, *lda, work, nn, nn);
    } else {
        fb_zheevd_jacobi(0, nn, a, *lda, w, NULL, 1);
        fb_zheevd_sort_pairs(w, NULL, 1, nn, 0);
    }
}

