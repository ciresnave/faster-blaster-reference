#include "../../../include/complex_math_builtins.h"
#include <string.h>

/**
 * CTRTRS - Solve triangular system T*X = B (single complex)
 */
int ctrtrs_ref(const char *uplo, const char *trans, const char *diag, int n, int nrhs, const float _Complex *a, int lda,
               float _Complex *b, int ldb) {
    if (n < 0 || nrhs < 0)
        return -4;
    if (lda < ((n > 1) ? n : 1))
        return -6;
    if (ldb < ((n > 1) ? n : 1))
        return -8;

    if (*diag == 'N') {
        for (int i = 0; i < n; i++) {
            float _Complex aii = a[(((long)i) * ((long)lda)) + ((long)i)];
            if (((__real__ aii) == 0.0f) && ((__imag__ aii) == 0.0f)) {
                return i + 1;
            }
        }
    }

    for (int k = 0; k < nrhs; k++) {
        if (*uplo == 'U') {
            if (*trans == 'N') {
                for (int i = n - 1; i >= 0; i--) {
                    float _Complex sum = b[(((long)i) * ((long)ldb)) + ((long)k)];
                    for (int j = i + 1; j < n; j++) {
                        float _Complex aij = a[(((long)i) * ((long)lda)) + ((long)j)];
                        float _Complex bj = b[(((long)j) * ((long)ldb)) + ((long)k)];
                        float _Complex prod_re = ((__real__ aij) * (__real__ bj)) - ((__imag__ aij) * (__imag__ bj));
                        float _Complex prod_im = ((__real__ aij) * (__imag__ bj)) + ((__imag__ aij) * (__real__ bj));
                        (__real__ sum) = (__real__ sum) - prod_re;
                        (__imag__ sum) = (__imag__ sum) - prod_im;
                    }

                    float _Complex aii = a[(((long)i) * ((long)lda)) + ((long)i)];
                    if (*diag == 'U') {
                        b[(((long)i) * ((long)ldb)) + ((long)k)] = sum;
                    } else {
                        float _Complex aii_inv_re =
                            (__real__ aii) / (((__real__ aii) * (__real__ aii)) + ((__imag__ aii) * (__imag__ aii)));
                        float _Complex aii_inv_im =
                            -(__imag__ aii) / (((__real__ aii) * (__real__ aii)) + ((__imag__ aii) * (__imag__ aii)));
                        float _Complex res_re = ((__real__ sum) * aii_inv_re) - ((__imag__ sum) * aii_inv_im);
                        float _Complex res_im = ((__real__ sum) * aii_inv_im) + ((__imag__ sum) * aii_inv_re);
                        (__real__ b[(((long)i) * ((long)ldb)) + ((long)k)]) = res_re;
                        (__imag__ b[(((long)i) * ((long)ldb)) + ((long)k)]) = res_im;
                    }
                }
            } else {
                for (int i = 0; i < n; i++) {
                    float _Complex sum = b[(((long)i) * ((long)ldb)) + ((long)k)];
                    for (int j = 0; j < i; j++) {
                        float _Complex aij = a[(((long)j) * ((long)lda)) + ((long)i)];
                        if (*trans == 'T') {
                            float _Complex bj = b[(((long)j) * ((long)ldb)) + ((long)k)];
                            float _Complex prod_re =
                                ((__real__ aij) * (__real__ bj)) - ((__imag__ aij) * (__imag__ bj));
                            float _Complex prod_im =
                                ((__real__ aij) * (__imag__ bj)) + ((__imag__ aij) * (__real__ bj));
                            (__real__ sum) = (__real__ sum) - prod_re;
                            (__imag__ sum) = (__imag__ sum) - prod_im;
                        } else {
                            float _Complex bj = b[(((long)j) * ((long)ldb)) + ((long)k)];
                            float _Complex conj_aij_re = (__real__ aij);
                            float _Complex conj_aij_im = -(__imag__ aij);
                            float _Complex prod_re = (conj_aij_re * (__real__ bj)) - (conj_aij_im * (__imag__ bj));
                            float _Complex prod_im = (conj_aij_re * (__imag__ bj)) + (conj_aij_im * (__real__ bj));
                            (__real__ sum) = (__real__ sum) - prod_re;
                            (__imag__ sum) = (__imag__ sum) - prod_im;
                        }
                    }

                    float _Complex aii = a[(((long)i) * ((long)lda)) + ((long)i)];
                    if (*diag == 'U') {
                        b[(((long)i) * ((long)ldb)) + ((long)k)] = sum;
                    } else {
                        float _Complex aii_conj_re = (__real__ aii);
                        float _Complex aii_conj_im = (*trans == 'C') ? -(__imag__ aii) : (__imag__ aii);
                        float _Complex aii_inv_re =
                            aii_conj_re / ((aii_conj_re * aii_conj_re) + (aii_conj_im * aii_conj_im));
                        float _Complex aii_inv_im =
                            -aii_conj_im / ((aii_conj_re * aii_conj_re) + (aii_conj_im * aii_conj_im));
                        float _Complex res_re = ((__real__ sum) * aii_inv_re) - ((__imag__ sum) * aii_inv_im);
                        float _Complex res_im = ((__real__ sum) * aii_inv_im) + ((__imag__ sum) * aii_inv_re);
                        (__real__ b[(((long)i) * ((long)ldb)) + ((long)k)]) = res_re;
                        (__imag__ b[(((long)i) * ((long)ldb)) + ((long)k)]) = res_im;
                    }
                }
            }
        } else {
            if (*trans == 'N') {
                for (int i = 0; i < n; i++) {
                    float _Complex sum = b[(((long)i) * ((long)ldb)) + ((long)k)];
                    for (int j = 0; j < i; j++) {
                        float _Complex aij = a[(((long)i) * ((long)lda)) + ((long)j)];
                        float _Complex bj = b[(((long)j) * ((long)ldb)) + ((long)k)];
                        float _Complex prod_re = ((__real__ aij) * (__real__ bj)) - ((__imag__ aij) * (__imag__ bj));
                        float _Complex prod_im = ((__real__ aij) * (__imag__ bj)) + ((__imag__ aij) * (__real__ bj));
                        (__real__ sum) = (__real__ sum) - prod_re;
                        (__imag__ sum) = (__imag__ sum) - prod_im;
                    }

                    float _Complex aii = a[(((long)i) * ((long)lda)) + ((long)i)];
                    if (*diag == 'U') {
                        b[(((long)i) * ((long)ldb)) + ((long)k)] = sum;
                    } else {
                        float _Complex aii_inv_re =
                            (__real__ aii) / (((__real__ aii) * (__real__ aii)) + ((__imag__ aii) * (__imag__ aii)));
                        float _Complex aii_inv_im =
                            -(__imag__ aii) / (((__real__ aii) * (__real__ aii)) + ((__imag__ aii) * (__imag__ aii)));
                        float _Complex res_re = ((__real__ sum) * aii_inv_re) - ((__imag__ sum) * aii_inv_im);
                        float _Complex res_im = ((__real__ sum) * aii_inv_im) + ((__imag__ sum) * aii_inv_re);
                        (__real__ b[(((long)i) * ((long)ldb)) + ((long)k)]) = res_re;
                        (__imag__ b[(((long)i) * ((long)ldb)) + ((long)k)]) = res_im;
                    }
                }
            } else {
                for (int i = n - 1; i >= 0; i--) {
                    float _Complex sum = b[(((long)i) * ((long)ldb)) + ((long)k)];
                    for (int j = i + 1; j < n; j++) {
                        float _Complex aij = a[(((long)j) * ((long)lda)) + ((long)i)];
                        if (*trans == 'T') {
                            float _Complex bj = b[(((long)j) * ((long)ldb)) + ((long)k)];
                            float _Complex prod_re =
                                ((__real__ aij) * (__real__ bj)) - ((__imag__ aij) * (__imag__ bj));
                            float _Complex prod_im =
                                ((__real__ aij) * (__imag__ bj)) + ((__imag__ aij) * (__real__ bj));
                            (__real__ sum) = (__real__ sum) - prod_re;
                            (__imag__ sum) = (__imag__ sum) - prod_im;
                        } else {
                            float _Complex bj = b[(((long)j) * ((long)ldb)) + ((long)k)];
                            float _Complex conj_aij_re = (__real__ aij);
                            float _Complex conj_aij_im = -(__imag__ aij);
                            float _Complex prod_re = (conj_aij_re * (__real__ bj)) - (conj_aij_im * (__imag__ bj));
                            float _Complex prod_im = (conj_aij_re * (__imag__ bj)) + (conj_aij_im * (__real__ bj));
                            (__real__ sum) = (__real__ sum) - prod_re;
                            (__imag__ sum) = (__imag__ sum) - prod_im;
                        }
                    }

                    float _Complex aii = a[(((long)i) * ((long)lda)) + ((long)i)];
                    if (*diag == 'U') {
                        b[(((long)i) * ((long)ldb)) + ((long)k)] = sum;
                    } else {
                        float _Complex aii_conj_re = (__real__ aii);
                        float _Complex aii_conj_im = (*trans == 'C') ? -(__imag__ aii) : (__imag__ aii);
                        float _Complex aii_inv_re =
                            aii_conj_re / ((aii_conj_re * aii_conj_re) + (aii_conj_im * aii_conj_im));
                        float _Complex aii_inv_im =
                            -aii_conj_im / ((aii_conj_re * aii_conj_re) + (aii_conj_im * aii_conj_im));
                        float _Complex res_re = ((__real__ sum) * aii_inv_re) - ((__imag__ sum) * aii_inv_im);
                        float _Complex res_im = ((__real__ sum) * aii_inv_im) + ((__imag__ sum) * aii_inv_re);
                        (__real__ b[(((long)i) * ((long)ldb)) + ((long)k)]) = res_re;
                        (__imag__ b[(((long)i) * ((long)ldb)) + ((long)k)]) = res_im;
                    }
                }
            }
        }
    }

    return 0;
}

