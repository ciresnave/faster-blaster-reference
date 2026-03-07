#include "../../../include/complex_math_builtins.h"
#include <string.h>

/**
 * ZTRTRS - Solve triangular system T*X = B (double complex)
 */
int ztrtrs_ref(const char *uplo, const char *trans, const char *diag, int n, int nrhs,
               const double _Complex *a, int lda, double _Complex *b, int ldb) {
    if (n < 0 || nrhs < 0) return -4;
    if (lda < ((n > 1) ? n : 1)) return -6;
    if (ldb < ((n > 1) ? n : 1)) return -8;
    
    if (*diag == 'N') {
        for (int i = 0; i < n; i++) {
            double _Complex aii = a[(((long)i) * ((long)lda)) + ((long)i)];
            if (((__real__ aii) == 0.0) && ((__imag__ aii) == 0.0)) {
                return i + 1;
            }
        }
    }
    
    for (int k = 0; k < nrhs; k++) {
        if (*uplo == 'U') {
            if (*trans == 'N') {
                for (int i = n - 1; i >= 0; i--) {
                    double _Complex sum = b[(((long)i) * ((long)ldb)) + ((long)k)];
                    for (int j = i + 1; j < n; j++) {
                        double _Complex aij = a[(((long)i) * ((long)lda)) + ((long)j)];
                        double _Complex bj = b[(((long)j) * ((long)ldb)) + ((long)k)];
                        double _Complex prod_re = ((__real__ aij) * (__real__ bj)) - ((__imag__ aij) * (__imag__ bj));
                        double _Complex prod_im = ((__real__ aij) * (__imag__ bj)) + ((__imag__ aij) * (__real__ bj));
                        (__real__ sum) = (__real__ sum) - prod_re;
                        (__imag__ sum) = (__imag__ sum) - prod_im;
                    }
                    
                    double _Complex aii = a[(((long)i) * ((long)lda)) + ((long)i)];
                    if (*diag == 'U') {
                        b[(((long)i) * ((long)ldb)) + ((long)k)] = sum;
                    } else {
                        double _Complex aii_inv_re = (__real__ aii) / (((__real__ aii) * (__real__ aii)) + ((__imag__ aii) * (__imag__ aii)));
                        double _Complex aii_inv_im = -(__imag__ aii) / (((__real__ aii) * (__real__ aii)) + ((__imag__ aii) * (__imag__ aii)));
                        double _Complex res_re = ((__real__ sum) * aii_inv_re) - ((__imag__ sum) * aii_inv_im);
                        double _Complex res_im = ((__real__ sum) * aii_inv_im) + ((__imag__ sum) * aii_inv_re);
                        (__real__ b[(((long)i) * ((long)ldb)) + ((long)k)]) = res_re;
                        (__imag__ b[(((long)i) * ((long)ldb)) + ((long)k)]) = res_im;
                    }
                }
            } else {
                for (int i = 0; i < n; i++) {
                    double _Complex sum = b[(((long)i) * ((long)ldb)) + ((long)k)];
                    for (int j = 0; j < i; j++) {
                        double _Complex aij = a[(((long)j) * ((long)lda)) + ((long)i)];
                        if (*trans == 'T') {
                            double _Complex bj = b[(((long)j) * ((long)ldb)) + ((long)k)];
                            double _Complex prod_re = ((__real__ aij) * (__real__ bj)) - ((__imag__ aij) * (__imag__ bj));
                            double _Complex prod_im = ((__real__ aij) * (__imag__ bj)) + ((__imag__ aij) * (__real__ bj));
                            (__real__ sum) = (__real__ sum) - prod_re;
                            (__imag__ sum) = (__imag__ sum) - prod_im;
                        } else {
                            double _Complex bj = b[(((long)j) * ((long)ldb)) + ((long)k)];
                            double _Complex conj_aij_re = (__real__ aij);
                            double _Complex conj_aij_im = -(__imag__ aij);
                            double _Complex prod_re = (conj_aij_re * (__real__ bj)) - (conj_aij_im * (__imag__ bj));
                            double _Complex prod_im = (conj_aij_re * (__imag__ bj)) + (conj_aij_im * (__real__ bj));
                            (__real__ sum) = (__real__ sum) - prod_re;
                            (__imag__ sum) = (__imag__ sum) - prod_im;
                        }
                    }
                    
                    double _Complex aii = a[(((long)i) * ((long)lda)) + ((long)i)];
                    if (*diag == 'U') {
                        b[(((long)i) * ((long)ldb)) + ((long)k)] = sum;
                    } else {
                        double _Complex aii_conj_re = (__real__ aii);
                        double _Complex aii_conj_im = (*trans == 'C') ? -(__imag__ aii) : (__imag__ aii);
                        double _Complex aii_inv_re = aii_conj_re / ((aii_conj_re * aii_conj_re) + (aii_conj_im * aii_conj_im));
                        double _Complex aii_inv_im = -aii_conj_im / ((aii_conj_re * aii_conj_re) + (aii_conj_im * aii_conj_im));
                        double _Complex res_re = ((__real__ sum) * aii_inv_re) - ((__imag__ sum) * aii_inv_im);
                        double _Complex res_im = ((__real__ sum) * aii_inv_im) + ((__imag__ sum) * aii_inv_re);
                        (__real__ b[(((long)i) * ((long)ldb)) + ((long)k)]) = res_re;
                        (__imag__ b[(((long)i) * ((long)ldb)) + ((long)k)]) = res_im;
                    }
                }
            }
        } else {
            if (*trans == 'N') {
                for (int i = 0; i < n; i++) {
                    double _Complex sum = b[(((long)i) * ((long)ldb)) + ((long)k)];
                    for (int j = 0; j < i; j++) {
                        double _Complex aij = a[(((long)i) * ((long)lda)) + ((long)j)];
                        double _Complex bj = b[(((long)j) * ((long)ldb)) + ((long)k)];
                        double _Complex prod_re = ((__real__ aij) * (__real__ bj)) - ((__imag__ aij) * (__imag__ bj));
                        double _Complex prod_im = ((__real__ aij) * (__imag__ bj)) + ((__imag__ aij) * (__real__ bj));
                        (__real__ sum) = (__real__ sum) - prod_re;
                        (__imag__ sum) = (__imag__ sum) - prod_im;
                    }
                    
                    double _Complex aii = a[(((long)i) * ((long)lda)) + ((long)i)];
                    if (*diag == 'U') {
                        b[(((long)i) * ((long)ldb)) + ((long)k)] = sum;
                    } else {
                        double _Complex aii_inv_re = (__real__ aii) / (((__real__ aii) * (__real__ aii)) + ((__imag__ aii) * (__imag__ aii)));
                        double _Complex aii_inv_im = -(__imag__ aii) / (((__real__ aii) * (__real__ aii)) + ((__imag__ aii) * (__imag__ aii)));
                        double _Complex res_re = ((__real__ sum) * aii_inv_re) - ((__imag__ sum) * aii_inv_im);
                        double _Complex res_im = ((__real__ sum) * aii_inv_im) + ((__imag__ sum) * aii_inv_re);
                        (__real__ b[(((long)i) * ((long)ldb)) + ((long)k)]) = res_re;
                        (__imag__ b[(((long)i) * ((long)ldb)) + ((long)k)]) = res_im;
                    }
                }
            } else {
                for (int i = n - 1; i >= 0; i--) {
                    double _Complex sum = b[(((long)i) * ((long)ldb)) + ((long)k)];
                    for (int j = i + 1; j < n; j++) {
                        double _Complex aij = a[(((long)j) * ((long)lda)) + ((long)i)];
                        if (*trans == 'T') {
                            double _Complex bj = b[(((long)j) * ((long)ldb)) + ((long)k)];
                            double _Complex prod_re = ((__real__ aij) * (__real__ bj)) - ((__imag__ aij) * (__imag__ bj));
                            double _Complex prod_im = ((__real__ aij) * (__imag__ bj)) + ((__imag__ aij) * (__real__ bj));
                            (__real__ sum) = (__real__ sum) - prod_re;
                            (__imag__ sum) = (__imag__ sum) - prod_im;
                        } else {
                            double _Complex bj = b[(((long)j) * ((long)ldb)) + ((long)k)];
                            double _Complex conj_aij_re = (__real__ aij);
                            double _Complex conj_aij_im = -(__imag__ aij);
                            double _Complex prod_re = (conj_aij_re * (__real__ bj)) - (conj_aij_im * (__imag__ bj));
                            double _Complex prod_im = (conj_aij_re * (__imag__ bj)) + (conj_aij_im * (__real__ bj));
                            (__real__ sum) = (__real__ sum) - prod_re;
                            (__imag__ sum) = (__imag__ sum) - prod_im;
                        }
                    }
                    
                    double _Complex aii = a[(((long)i) * ((long)lda)) + ((long)i)];
                    if (*diag == 'U') {
                        b[(((long)i) * ((long)ldb)) + ((long)k)] = sum;
                    } else {
                        double _Complex aii_conj_re = (__real__ aii);
                        double _Complex aii_conj_im = (*trans == 'C') ? -(__imag__ aii) : (__imag__ aii);
                        double _Complex aii_inv_re = aii_conj_re / ((aii_conj_re * aii_conj_re) + (aii_conj_im * aii_conj_im));
                        double _Complex aii_inv_im = -aii_conj_im / ((aii_conj_re * aii_conj_re) + (aii_conj_im * aii_conj_im));
                        double _Complex res_re = ((__real__ sum) * aii_inv_re) - ((__imag__ sum) * aii_inv_im);
                        double _Complex res_im = ((__real__ sum) * aii_inv_im) + ((__imag__ sum) * aii_inv_re);
                        (__real__ b[(((long)i) * ((long)ldb)) + ((long)k)]) = res_re;
                        (__imag__ b[(((long)i) * ((long)ldb)) + ((long)k)]) = res_im;
                    }
                }
            }
        }
    }
    
    return 0;
}

