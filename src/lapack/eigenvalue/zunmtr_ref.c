#include "../include/complex_math_builtins.h"
/* ZUNMTR - Apply unitary transformation from reduction (complex double precision) */
int zunmtr_ref(char side, char uplo, char trans, int m, int n, double _Complex *a, int lda, const double _Complex *tau,
               double _Complex *c, int ldc, double _Complex *work, int lwork, int *info)
{
    int i, j, k;
    double _Complex alpha, temp, tau_k;
    int nq, nc;

    *info = 0;

    if ((side != 'L' && side != 'R') || (uplo != 'U' && uplo != 'L') ||
        (trans != 'N' && trans != 'C')) {
        *info = -1;
        return *info;
    }

    nq = (side == 'L' || side == 'l') ? m : n;
    nc = (side == 'L' || side == 'l') ? n : m;

    if (lda < nq || ldc < m) {
        *info = -1;
        return *info;
    }

    if (m == 0 || n == 0) {
        return 0;
    }

    /* Apply transformations */
    if (side == 'L' || side == 'l') {
        if (uplo == 'U' || uplo == 'u') {
            for (k = nq - 2; k >= 0; k--) {
                alpha = a[k + (k+1)*lda];
                a[k + (k+1)*lda] = 1.0;

                if (tau[k] != 0.0) {
                    tau_k = (trans == 'C' || trans == 'c') ? conj(tau[k]) : tau[k];
                    for (j = 0; j < nc; j++) {
                        temp = 0.0;
                        for (i = k + 1; i < m; i++) {
                            double re_a = *(double *)&a[i + k*lda];
                            double im_a = *((double *)&a[i + k*lda] + 1);
                            double re_c = *(double *)&c[i + j*ldc];
                            double im_c = *((double *)&c[i + j*ldc] + 1);
                            
                            double prod_re = re_a * re_c + im_a * im_c;
                            double prod_im = re_a * im_c - im_a * re_c;

                            *(double *)&temp = *(double *)&temp + prod_re;
                            *((double *)&temp + 1) = *((double *)&temp + 1) + prod_im;
                        }
                        
                        {
                            double re_t = *(double *)&temp;
                            double im_t = *((double *)&temp + 1);
                            double re_tau = *(double *)&tau_k;
                            double im_tau = *((double *)&tau_k + 1);
                            double new_re = re_t * re_tau - im_t * im_tau;
                            double new_im = re_t * im_tau + im_t * re_tau;
                            *(double *)&temp = new_re;
                            *((double *)&temp + 1) = new_im;
                        }
                        
                        for (i = k + 1; i < m; i++) {
                            double re_a = *(double *)&a[i + k*lda];
                            double im_a = *((double *)&a[i + k*lda] + 1);
                            double re_t = *(double *)&temp;
                            double im_t = *((double *)&temp + 1);
                            double re_c = *(double *)&c[i + j*ldc];
                            double im_c = *((double *)&c[i + j*ldc] + 1);
                            
                            double prod_re = re_t * re_a - im_t * im_a;
                            double prod_im = re_t * im_a + im_t * re_a;
                            
                            *(double *)&c[i + j*ldc] = re_c - prod_re;
                            *((double *)&c[i + j*ldc] + 1) = im_c - prod_im;
                        }
                    }
                }
                a[k + (k+1)*lda] = alpha;
            }
        } else {
            for (k = 0; k < nq - 1; k++) {
                alpha = a[k + (k+1)*lda];
                a[k + (k+1)*lda] = 1.0;

                if (tau[k] != 0.0) {
                    tau_k = (trans == 'C' || trans == 'c') ? conj(tau[k]) : tau[k];
                    for (j = 0; j < nc; j++) {
                        temp = 0.0;
                        for (i = k; i < m; i++) {
                            double re_a = *(double *)&a[i + k*lda];
                            double im_a = *((double *)&a[i + k*lda] + 1);
                            double re_c = *(double *)&c[i + j*ldc];
                            double im_c = *((double *)&c[i + j*ldc] + 1);
                            
                            double prod_re = re_a * re_c + im_a * im_c;
                            double prod_im = re_a * im_c - im_a * re_c;

                            *(double *)&temp = *(double *)&temp + prod_re;
                            *((double *)&temp + 1) = *((double *)&temp + 1) + prod_im;
                        }
                        
                        {
                            double re_t = *(double *)&temp;
                            double im_t = *((double *)&temp + 1);
                            double re_tau = *(double *)&tau_k;
                            double im_tau = *((double *)&tau_k + 1);
                            double new_re = re_t * re_tau - im_t * im_tau;
                            double new_im = re_t * im_tau + im_t * re_tau;
                            *(double *)&temp = new_re;
                            *((double *)&temp + 1) = new_im;
                        }
                        
                        for (i = k; i < m; i++) {
                            double re_a = *(double *)&a[i + k*lda];
                            double im_a = *((double *)&a[i + k*lda] + 1);
                            double re_t = *(double *)&temp;
                            double im_t = *((double *)&temp + 1);
                            double re_c = *(double *)&c[i + j*ldc];
                            double im_c = *((double *)&c[i + j*ldc] + 1);
                            
                            double prod_re = re_t * re_a - im_t * im_a;
                            double prod_im = re_t * im_a + im_t * re_a;
                            
                            *(double *)&c[i + j*ldc] = re_c - prod_re;
                            *((double *)&c[i + j*ldc] + 1) = im_c - prod_im;
                        }
                    }
                }
                a[k + (k+1)*lda] = alpha;
            }
        }
    } else {
        if (uplo == 'U' || uplo == 'u') {
            for (k = 0; k < nq - 1; k++) {
                alpha = a[k + (k+1)*lda];
                a[k + (k+1)*lda] = 1.0;

                if (tau[k] != 0.0) {
                    tau_k = (trans == 'C' || trans == 'c') ? conj(tau[k]) : tau[k];
                    for (i = 0; i < m; i++) {
                        temp = 0.0;
                        for (j = k + 1; j < nq; j++) {
                            double re_a = *(double *)&a[j + k*lda];
                            double im_a = *((double *)&a[j + k*lda] + 1);
                            double re_c = *(double *)&c[i + j*ldc];
                            double im_c = *((double *)&c[i + j*ldc] + 1);

                            double prod_re = re_c * re_a - im_c * im_a;
                            double prod_im = re_c * im_a + im_c * re_a;

                            *(double *)&temp = *(double *)&temp + prod_re;
                            *((double *)&temp + 1) = *((double *)&temp + 1) + prod_im;
                        }
                        
                        {
                            double re_t = *(double *)&temp;
                            double im_t = *((double *)&temp + 1);
                            double re_tau = *(double *)&tau_k;
                            double im_tau = *((double *)&tau_k + 1);
                            double new_re = re_t * re_tau - im_t * im_tau;
                            double new_im = re_t * im_tau + im_t * re_tau;
                            *(double *)&temp = new_re;
                            *((double *)&temp + 1) = new_im;
                        }
                        
                        for (j = k + 1; j < nq; j++) {
                            double re_a = *(double *)&a[j + k*lda];
                            double im_a = *((double *)&a[j + k*lda] + 1);
                            double re_t = *(double *)&temp;
                            double im_t = *((double *)&temp + 1);
                            double re_c = *(double *)&c[i + j*ldc];
                            double im_c = *((double *)&c[i + j*ldc] + 1);

                            double prod_re = re_t * re_a + im_t * im_a;
                            double prod_im = -re_t * im_a + im_t * re_a;

                            *(double *)&c[i + j*ldc] = re_c - prod_re;
                            *((double *)&c[i + j*ldc] + 1) = im_c - prod_im;
                        }
                    }
                }
                a[k + (k+1)*lda] = alpha;
            }
        } else {
            for (k = nq - 2; k >= 0; k--) {
                alpha = a[k + (k+1)*lda];
                a[k + (k+1)*lda] = 1.0;

                if (tau[k] != 0.0) {
                    tau_k = (trans == 'C' || trans == 'c') ? conj(tau[k]) : tau[k];
                    for (i = 0; i < m; i++) {
                        temp = 0.0;
                        for (j = k; j < nq; j++) {
                            double re_a = *(double *)&a[j + k*lda];
                            double im_a = *((double *)&a[j + k*lda] + 1);
                            double re_c = *(double *)&c[i + j*ldc];
                            double im_c = *((double *)&c[i + j*ldc] + 1);

                            double prod_re = re_c * re_a - im_c * im_a;
                            double prod_im = re_c * im_a + im_c * re_a;

                            *(double *)&temp = *(double *)&temp + prod_re;
                            *((double *)&temp + 1) = *((double *)&temp + 1) + prod_im;
                        }
                        
                        {
                            double re_t = *(double *)&temp;
                            double im_t = *((double *)&temp + 1);
                            double re_tau = *(double *)&tau_k;
                            double im_tau = *((double *)&tau_k + 1);
                            double new_re = re_t * re_tau - im_t * im_tau;
                            double new_im = re_t * im_tau + im_t * re_tau;
                            *(double *)&temp = new_re;
                            *((double *)&temp + 1) = new_im;
                        }
                        
                        for (j = k; j < nq; j++) {
                            double re_a = *(double *)&a[j + k*lda];
                            double im_a = *((double *)&a[j + k*lda] + 1);
                            double re_t = *(double *)&temp;
                            double im_t = *((double *)&temp + 1);
                            double re_c = *(double *)&c[i + j*ldc];
                            double im_c = *((double *)&c[i + j*ldc] + 1);

                            double prod_re = re_t * re_a + im_t * im_a;
                            double prod_im = -re_t * im_a + im_t * re_a;

                            *(double *)&c[i + j*ldc] = re_c - prod_re;
                            *((double *)&c[i + j*ldc] + 1) = im_c - prod_im;
                        }
                    }
                }
                a[k + (k+1)*lda] = alpha;
            }
        }
    }

    return 0;
}
