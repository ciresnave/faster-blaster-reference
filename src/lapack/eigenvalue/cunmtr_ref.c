#include "../include/complex_math_builtins.h"
/* CUNMTR - Apply unitary transformation from reduction (complex single precision) */
int cunmtr_ref(char side, char uplo, char trans, int m, int n, float _Complex *a, int lda, const float _Complex *tau,
               float _Complex *c, int ldc, float _Complex *work, int lwork, int *info)
{
    int i, j, k;
    float _Complex alpha, temp, tau_k;
    int nq, nc;

    *info = 0;

    /* Validate inputs */
    if ((side != 'L' && side != 'R') || (uplo != 'U' && uplo != 'L') ||
        (trans != 'N' && trans != 'C')) {
        *info = -1;
        return *info;
    }

    if (lda < 1 || ldc < 1) {
        *info = -1;
        return *info;
    }

    /* Determine dimensions */
    nq = (side == 'L' || side == 'l') ? m : n;
    nc = (side == 'L' || side == 'l') ? n : m;

    if (lda < nq) {
        *info = -6;
        return *info;
    }

    if (ldc < m) {
        *info = -9;
        return *info;
    }

    /* Quick return */
    if (m == 0 || n == 0) {
        return 0;
    }

    /* Apply transformations for complex matrices */
    if (side == 'L' || side == 'l') {
        if (uplo == 'U' || uplo == 'u') {
            for (k = nq - 2; k >= 0; k--) {
                alpha = a[k + (k+1)*lda];
                a[k + (k+1)*lda] = 1.0f;

                if (tau[k] != 0.0f) {
                    tau_k = (trans == 'C' || trans == 'c') ? conjf(tau[k]) : tau[k];
                    for (j = 0; j < nc; j++) {
                        temp = 0.0f;
                        for (i = k + 1; i < m; i++) {
                            /* Conjugate for Hermitian: conj(a[i,k]) */
                            float re_a = *(float *)&a[i + k*lda];
                            float im_a = *((float *)&a[i + k*lda] + 1);
                            float re_c = *(float *)&c[i + j*ldc];
                            float im_c = *((float *)&c[i + j*ldc] + 1);
                            
                            float prod_re = re_a * re_c + im_a * im_c;
                            float prod_im = re_a * im_c - im_a * re_c;

                            *(float *)&temp = *(float *)&temp + prod_re;
                            *((float *)&temp + 1) = *((float *)&temp + 1) + prod_im;
                        }
                        
                        /* temp *= tau[k] */
                        {
                            float re_t = *(float *)&temp;
                            float im_t = *((float *)&temp + 1);
                            float re_tau = *(float *)&tau_k;
                            float im_tau = *((float *)&tau_k + 1);
                            float new_re = re_t * re_tau - im_t * im_tau;
                            float new_im = re_t * im_tau + im_t * re_tau;
                            *(float *)&temp = new_re;
                            *((float *)&temp + 1) = new_im;
                        }
                        
                        for (i = k + 1; i < m; i++) {
                            float re_a = *(float *)&a[i + k*lda];
                            float im_a = *((float *)&a[i + k*lda] + 1);
                            float re_t = *(float *)&temp;
                            float im_t = *((float *)&temp + 1);
                            float re_c = *(float *)&c[i + j*ldc];
                            float im_c = *((float *)&c[i + j*ldc] + 1);
                            
                            float prod_re = re_t * re_a - im_t * im_a;
                            float prod_im = re_t * im_a + im_t * re_a;
                            
                            *(float *)&c[i + j*ldc] = re_c - prod_re;
                            *((float *)&c[i + j*ldc] + 1) = im_c - prod_im;
                        }
                    }
                }
                a[k + (k+1)*lda] = alpha;
            }
        } else {
            for (k = 0; k < nq - 1; k++) {
                alpha = a[k + (k+1)*lda];
                a[k + (k+1)*lda] = 1.0f;

                if (tau[k] != 0.0f) {
                    tau_k = (trans == 'C' || trans == 'c') ? conjf(tau[k]) : tau[k];
                    for (j = 0; j < nc; j++) {
                        temp = 0.0f;
                        for (i = k; i < m; i++) {
                            float re_a = *(float *)&a[i + k*lda];
                            float im_a = *((float *)&a[i + k*lda] + 1);
                            float re_c = *(float *)&c[i + j*ldc];
                            float im_c = *((float *)&c[i + j*ldc] + 1);
                            
                            float prod_re = re_a * re_c + im_a * im_c;
                            float prod_im = re_a * im_c - im_a * re_c;

                            *(float *)&temp = *(float *)&temp + prod_re;
                            *((float *)&temp + 1) = *((float *)&temp + 1) + prod_im;
                        }
                        
                        {
                            float re_t = *(float *)&temp;
                            float im_t = *((float *)&temp + 1);
                            float re_tau = *(float *)&tau_k;
                            float im_tau = *((float *)&tau_k + 1);
                            float new_re = re_t * re_tau - im_t * im_tau;
                            float new_im = re_t * im_tau + im_t * re_tau;
                            *(float *)&temp = new_re;
                            *((float *)&temp + 1) = new_im;
                        }
                        
                        for (i = k; i < m; i++) {
                            float re_a = *(float *)&a[i + k*lda];
                            float im_a = *((float *)&a[i + k*lda] + 1);
                            float re_t = *(float *)&temp;
                            float im_t = *((float *)&temp + 1);
                            float re_c = *(float *)&c[i + j*ldc];
                            float im_c = *((float *)&c[i + j*ldc] + 1);
                            
                            float prod_re = re_t * re_a - im_t * im_a;
                            float prod_im = re_t * im_a + im_t * re_a;
                            
                            *(float *)&c[i + j*ldc] = re_c - prod_re;
                            *((float *)&c[i + j*ldc] + 1) = im_c - prod_im;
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
                a[k + (k+1)*lda] = 1.0f;

                if (tau[k] != 0.0f) {
                    tau_k = (trans == 'C' || trans == 'c') ? conjf(tau[k]) : tau[k];
                    for (i = 0; i < m; i++) {
                        temp = 0.0f;
                        for (j = k + 1; j < nq; j++) {
                            float re_a = *(float *)&a[j + k*lda];
                            float im_a = *((float *)&a[j + k*lda] + 1);
                            float re_c = *(float *)&c[i + j*ldc];
                            float im_c = *((float *)&c[i + j*ldc] + 1);

                            float prod_re = re_c * re_a - im_c * im_a;
                            float prod_im = re_c * im_a + im_c * re_a;

                            *(float *)&temp = *(float *)&temp + prod_re;
                            *((float *)&temp + 1) = *((float *)&temp + 1) + prod_im;
                        }
                        
                        {
                            float re_t = *(float *)&temp;
                            float im_t = *((float *)&temp + 1);
                            float re_tau = *(float *)&tau_k;
                            float im_tau = *((float *)&tau_k + 1);
                            float new_re = re_t * re_tau - im_t * im_tau;
                            float new_im = re_t * im_tau + im_t * re_tau;
                            *(float *)&temp = new_re;
                            *((float *)&temp + 1) = new_im;
                        }
                        
                        for (j = k + 1; j < nq; j++) {
                            float re_a = *(float *)&a[j + k*lda];
                            float im_a = *((float *)&a[j + k*lda] + 1);
                            float re_t = *(float *)&temp;
                            float im_t = *((float *)&temp + 1);
                            float re_c = *(float *)&c[i + j*ldc];
                            float im_c = *((float *)&c[i + j*ldc] + 1);

                            float prod_re = re_t * re_a + im_t * im_a;
                            float prod_im = -re_t * im_a + im_t * re_a;

                            *(float *)&c[i + j*ldc] = re_c - prod_re;
                            *((float *)&c[i + j*ldc] + 1) = im_c - prod_im;
                        }
                    }
                }
                a[k + (k+1)*lda] = alpha;
            }
        } else {
            for (k = nq - 2; k >= 0; k--) {
                alpha = a[k + (k+1)*lda];
                a[k + (k+1)*lda] = 1.0f;

                if (tau[k] != 0.0f) {
                    tau_k = (trans == 'C' || trans == 'c') ? conjf(tau[k]) : tau[k];
                    for (i = 0; i < m; i++) {
                        temp = 0.0f;
                        for (j = k; j < nq; j++) {
                            float re_a = *(float *)&a[j + k*lda];
                            float im_a = *((float *)&a[j + k*lda] + 1);
                            float re_c = *(float *)&c[i + j*ldc];
                            float im_c = *((float *)&c[i + j*ldc] + 1);

                            float prod_re = re_c * re_a - im_c * im_a;
                            float prod_im = re_c * im_a + im_c * re_a;

                            *(float *)&temp = *(float *)&temp + prod_re;
                            *((float *)&temp + 1) = *((float *)&temp + 1) + prod_im;
                        }
                        
                        {
                            float re_t = *(float *)&temp;
                            float im_t = *((float *)&temp + 1);
                            float re_tau = *(float *)&tau_k;
                            float im_tau = *((float *)&tau_k + 1);
                            float new_re = re_t * re_tau - im_t * im_tau;
                            float new_im = re_t * im_tau + im_t * re_tau;
                            *(float *)&temp = new_re;
                            *((float *)&temp + 1) = new_im;
                        }
                        
                        for (j = k; j < nq; j++) {
                            float re_a = *(float *)&a[j + k*lda];
                            float im_a = *((float *)&a[j + k*lda] + 1);
                            float re_t = *(float *)&temp;
                            float im_t = *((float *)&temp + 1);
                            float re_c = *(float *)&c[i + j*ldc];
                            float im_c = *((float *)&c[i + j*ldc] + 1);

                            float prod_re = re_t * re_a + im_t * im_a;
                            float prod_im = -re_t * im_a + im_t * re_a;

                            *(float *)&c[i + j*ldc] = re_c - prod_re;
                            *((float *)&c[i + j*ldc] + 1) = im_c - prod_im;
                        }
                    }
                }
                a[k + (k+1)*lda] = alpha;
            }
        }
    }

    return 0;
}
