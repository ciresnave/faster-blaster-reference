#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void slatrd_(char *uplo, int *n, int *nb, float *a, int *lda, float *e, float *tau, float *w,
                                   int *ldw) {
    const float one = 1.0F;
    const float zero = 0.0F;
    const float half = 0.5F;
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
                sgemv_ref('N', i + 1, n_val - i - 1, -one, &A(0, i + 1), lda_val, &W(i, iw + 1), ldw_val, one, &A(0, i),
                          inc1);
                sgemv_ref('N', i + 1, n_val - i - 1, -one, &W(0, iw + 1), ldw_val, &A(i, i + 1), lda_val, one, &A(0, i),
                          inc1);
            }

            if (i > 0) {
                int reflector_n = i;
                float alpha = A(i - 1, i);

                slarfg_(&reflector_n, &alpha, &A(0, i), &inc1, &tau[i - 1]);
                e[i - 1] = alpha;
                A(i - 1, i) = one;

                ssymv_ref('U', i, one, a, lda_val, &A(0, i), inc1, zero, &W(0, iw), inc1);
                if (i < n_val - 1) {
                    sgemv_ref('T', i, n_val - i - 1, one, &W(0, iw + 1), ldw_val, &A(0, i), inc1, zero, &W(i + 1, iw),
                              inc1);
                    sgemv_ref('N', i, n_val - i - 1, -one, &A(0, i + 1), lda_val, &W(i + 1, iw), inc1, one, &W(0, iw),
                              inc1);
                    sgemv_ref('T', i, n_val - i - 1, one, &A(0, i + 1), lda_val, &A(0, i), inc1, zero, &W(i + 1, iw),
                              inc1);
                    sgemv_ref('N', i, n_val - i - 1, -one, &W(0, iw + 1), ldw_val, &W(i + 1, iw), inc1, one, &W(0, iw),
                              inc1);
                }

                cblas_sscal(i, tau[i - 1], &W(0, iw), inc1);

                float work_alpha = -half * tau[i - 1] * cblas_sdot(i, &W(0, iw), inc1, &A(0, i), inc1);
                cblas_saxpy(i, work_alpha, &A(0, i), inc1, &W(0, iw), inc1);
            }
        }
    } else {
        for (int i = 0; i < nb_val; ++i) {
            if (i > 0) {
                sgemv_ref('N', n_val - i, i, -one, &A(i, 0), lda_val, &W(i, 0), ldw_val, one, &A(i, i), inc1);
                sgemv_ref('N', n_val - i, i, -one, &W(i, 0), ldw_val, &A(i, 0), lda_val, one, &A(i, i), inc1);
            }

            if (i < n_val - 1) {
                int reflector_n = n_val - i - 1;
                int tail_row = (i + 2 < n_val) ? (i + 2) : (i + 1);
                float alpha = A(i + 1, i);

                slarfg_(&reflector_n, &alpha, &A(tail_row, i), &inc1, &tau[i]);
                e[i] = alpha;
                A(i + 1, i) = one;

                ssymv_ref('L', n_val - i - 1, one, &A(i + 1, i + 1), lda_val, &A(i + 1, i), inc1, zero, &W(i + 1, i),
                          inc1);

                if (i > 0) {
                    sgemv_ref('T', n_val - i - 1, i, one, &W(i + 1, 0), ldw_val, &A(i + 1, i), inc1, zero, &W(0, i),
                              inc1);
                    sgemv_ref('N', n_val - i - 1, i, -one, &A(i + 1, 0), lda_val, &W(0, i), inc1, one, &W(i + 1, i),
                              inc1);
                    sgemv_ref('T', n_val - i - 1, i, one, &A(i + 1, 0), lda_val, &A(i + 1, i), inc1, zero, &W(0, i),
                              inc1);
                    sgemv_ref('N', n_val - i - 1, i, -one, &W(i + 1, 0), ldw_val, &W(0, i), inc1, one, &W(i + 1, i),
                              inc1);
                }

                cblas_sscal(n_val - i - 1, tau[i], &W(i + 1, i), inc1);

                float work_alpha = -half * tau[i] * cblas_sdot(n_val - i - 1, &W(i + 1, i), inc1, &A(i + 1, i), inc1);
                cblas_saxpy(n_val - i - 1, work_alpha, &A(i + 1, i), inc1, &W(i + 1, i), inc1);
            }
        }
    }

#undef A
#undef W
}
