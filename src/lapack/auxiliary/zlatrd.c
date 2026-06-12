#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void zlatrd_(char *uplo, int *n, int *nb, double _Complex *a, int *lda, double *e,
                                   double _Complex *tau, double _Complex *w, int *ldw) {
    const double _Complex zero = cset(0.0, 0.0);
    const double _Complex one = cset(1.0, 0.0);
    const double _Complex half = cset(0.5, 0.0);
    const double _Complex neg_one = cset(-1.0, 0.0);
    const int inc1 = 1;
    int n_val = *n;
    int nb_val = *nb;
    int lda_val = *lda;
    int ldw_val = *ldw;

    if (n_val <= 0 || nb_val <= 0) {
        return;
    }

    if (nb_val > n_val) {
        nb_val = n_val;
    }

#define A(row, col) (a[(row) + ((col) * lda_val)])
#define W(row, col) (w[(row) + ((col) * ldw_val)])

    if (*uplo == 'U' || *uplo == 'u') {
        for (int i = n_val - 1; i >= n_val - nb_val; --i) {
            int iw = i - n_val + nb_val;

            if (i < n_val - 1) {
                int tail_n = n_val - i - 1;
                int w_stride = ldw_val;
                int a_stride = lda_val;

                A(i, i) = cset(creal(A(i, i)), 0.0);
                zlacgv_(&tail_n, &W(i, iw + 1), &w_stride);
                zgemv_ref('N', i + 1, tail_n, neg_one, &A(0, i + 1), lda_val, &W(i, iw + 1), ldw_val, one, &A(0, i),
                          inc1);
                zlacgv_(&tail_n, &W(i, iw + 1), &w_stride);
                zlacgv_(&tail_n, &A(i, i + 1), &a_stride);
                zgemv_ref('N', i + 1, tail_n, neg_one, &W(0, iw + 1), ldw_val, &A(i, i + 1), lda_val, one, &A(0, i),
                          inc1);
                zlacgv_(&tail_n, &A(i, i + 1), &a_stride);
                A(i, i) = cset(creal(A(i, i)), 0.0);
            }

            if (i > 0) {
                int reflector_n = i;
                double _Complex alpha = A(i - 1, i);

                zlarfg_(&reflector_n, &alpha, &A(0, i), &inc1, &tau[i - 1]);
                e[i - 1] = creal(alpha);
                A(i - 1, i) = one;

                zhemv_ref('U', i, one, a, lda_val, &A(0, i), inc1, zero, &W(0, iw), inc1);
                if (i < n_val - 1) {
                    zgemv_ref('C', i, n_val - i - 1, one, &W(0, iw + 1), ldw_val, &A(0, i), inc1, zero, &W(i + 1, iw),
                              inc1);
                    zgemv_ref('N', i, n_val - i - 1, neg_one, &A(0, i + 1), lda_val, &W(i + 1, iw), inc1, one,
                              &W(0, iw), inc1);
                    zgemv_ref('C', i, n_val - i - 1, one, &A(0, i + 1), lda_val, &A(0, i), inc1, zero, &W(i + 1, iw),
                              inc1);
                    zgemv_ref('N', i, n_val - i - 1, neg_one, &W(0, iw + 1), ldw_val, &W(i + 1, iw), inc1, one,
                              &W(0, iw), inc1);
                }

                zscal_ref(i, tau[i - 1], &W(0, iw), inc1);

                double _Complex work_alpha = -half * tau[i - 1] * zdotc_ref(i, &W(0, iw), inc1, &A(0, i), inc1);
                zaxpy_ref(i, work_alpha, &A(0, i), inc1, &W(0, iw), inc1);
            }
        }
    } else {
        for (int i = 0; i < nb_val; ++i) {
            A(i, i) = cset(creal(A(i, i)), 0.0);

            if (i > 0) {
                int prev_n = i;
                int w_stride = ldw_val;
                int a_stride = lda_val;

                zlacgv_(&prev_n, &W(i, 0), &w_stride);
                zgemv_ref('N', n_val - i, i, neg_one, &A(i, 0), lda_val, &W(i, 0), ldw_val, one, &A(i, i), inc1);
                zlacgv_(&prev_n, &W(i, 0), &w_stride);
                zlacgv_(&prev_n, &A(i, 0), &a_stride);
                zgemv_ref('N', n_val - i, i, neg_one, &W(i, 0), ldw_val, &A(i, 0), lda_val, one, &A(i, i), inc1);
                zlacgv_(&prev_n, &A(i, 0), &a_stride);
            }

            A(i, i) = cset(creal(A(i, i)), 0.0);

            if (i < n_val - 1) {
                int reflector_n = n_val - i - 1;
                int tail_row = (i + 2 < n_val) ? (i + 2) : (i + 1);
                double _Complex alpha = A(i + 1, i);

                zlarfg_(&reflector_n, &alpha, &A(tail_row, i), &inc1, &tau[i]);
                e[i] = creal(alpha);
                A(i + 1, i) = one;

                zhemv_ref('L', n_val - i - 1, one, &A(i + 1, i + 1), lda_val, &A(i + 1, i), inc1, zero, &W(i + 1, i),
                          inc1);
                if (i > 0) {
                    zgemv_ref('C', n_val - i - 1, i, one, &W(i + 1, 0), ldw_val, &A(i + 1, i), inc1, zero, &W(0, i),
                              inc1);
                    zgemv_ref('N', n_val - i - 1, i, neg_one, &A(i + 1, 0), lda_val, &W(0, i), inc1, one, &W(i + 1, i),
                              inc1);
                    zgemv_ref('C', n_val - i - 1, i, one, &A(i + 1, 0), lda_val, &A(i + 1, i), inc1, zero, &W(0, i),
                              inc1);
                    zgemv_ref('N', n_val - i - 1, i, neg_one, &W(i + 1, 0), ldw_val, &W(0, i), inc1, one, &W(i + 1, i),
                              inc1);
                }

                zscal_ref(n_val - i - 1, tau[i], &W(i + 1, i), inc1);

                double _Complex work_alpha =
                    -half * tau[i] * zdotc_ref(n_val - i - 1, &W(i + 1, i), inc1, &A(i + 1, i), inc1);
                zaxpy_ref(n_val - i - 1, work_alpha, &A(i + 1, i), inc1, &W(i + 1, i), inc1);
            }
        }
    }

#undef A
#undef W
}
