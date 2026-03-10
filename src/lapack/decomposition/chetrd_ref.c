#include "../include/complex_math_builtins.h"
#include <string.h>

/* CHETRD - Reduce a complex Hermitian matrix to tridiagonal form */
void chetrd_ref(char uplo, int n, float _Complex *a, int lda, float *d, float *e, float _Complex *tau,
                float _Complex *work, int lwork, int *info) {
    int i, j, k;
    float _Complex alpha, taui;
    float beta;
    float zero = 0.0F, one = 1.0F;

    *info = 0;
    if (n <= 1) {
        /* n==1: matrix is already tridiagonal. Copy diagonal real part to d. */
        if (n == 1)
            d[0] = *(float *)&a[0];  /* real part of a[0,0] */
        return;
    }

    /* Reduce to tridiagonal form - upper triangle */
    if (uplo == 'U' || uplo == 'u') {
        for (i = n - 1; i > 0; i--) {
            /* Generate Householder vector to annihilate A(1:i-1,i) */
            alpha = a[i - 1 + i * lda];

            /* Norm calculation - use actual complex magnitude */
            beta = 0.0F;
            for (j = 0; j < i; j++) {
                float _Complex ajik = a[j + i * lda];
                float re = *(float *)&ajik;
                float im = *((float *)&ajik + 1);
                beta += re * re + im * im;
            }
            {
                float re_alpha = *(float *)&alpha;
                float im_alpha = *((float *)&alpha + 1);
                beta = sqrtf(beta + re_alpha * re_alpha + im_alpha * im_alpha);
            }

            if (beta > 1.0e-10F) {
                /* Compute beta with phase */
                float _Complex phase;
                {
                    float re_alpha = *(float *)&alpha;
                    float im_alpha = *((float *)&alpha + 1);
                    float mag = sqrtf(re_alpha * re_alpha + im_alpha * im_alpha);
                    if (mag > 1.0e-10F) {
                        phase = alpha / mag;
                    } else {
                        phase = one;
                    }
                }

                float beta_scaled = beta / fabs(*(float *)&phase);
                taui = phase * (beta_scaled - *(float *)&alpha) / beta_scaled;

                tau[i - 1] = taui;

                /* Scale vector */
                float _Complex inv_beta_complex = one / (alpha - beta);
                {
                    float re = *(float *)&inv_beta_complex;
                    float im = *((float *)&inv_beta_complex + 1);
                    for (j = 0; j < i; j++) {
                        float _Complex ajik = a[j + i * lda];
                        float re_a = *(float *)&ajik;
                        float im_a = *((float *)&ajik + 1);
                        float new_re = re_a * re - im_a * im;
                        float new_im = re_a * im + im_a * re;
                        *(float *)&a[j + i * lda] = new_re;
                        *((float *)&a[j + i * lda] + 1) = new_im;
                    }
                }
                a[i - 1 + i * lda] = one;

                /* Apply left transformation: A := (I - tau*v*v^H)*A */
                for (j = 0; j < i; j++) {
                    float _Complex sum = 0.0F;
                    for (k = 0; k < i; k++) {
                        /* Conjugate of a[k + i*lda] */
                        float _Complex v_conj;
                        {
                            float _Complex vjik = a[k + i * lda];
                            float rej = *(float *)&vjik;
                            float imj = *((float *)&vjik + 1);
                            *(float *)&v_conj = rej;
                            *((float *)&v_conj + 1) = -imj;
                        }
                        float _Complex akj = a[k + j * lda];
                        /* sum += v_conj * a[k + j*lda] */
                        {
                            float re_v = *(float *)&v_conj;
                            float im_v = *((float *)&v_conj + 1);
                            float re_a = *(float *)&akj;
                            float im_a = *((float *)&akj + 1);
                            float new_re = re_v * re_a - im_v * im_a;
                            float new_im = re_v * im_a + im_v * re_a;
                            *(float *)&sum = *(float *)&sum + new_re;
                            *((float *)&sum + 1) = *((float *)&sum + 1) + new_im;
                        }
                    }
                    for (k = 0; k < i; k++) {
                        /* a[k + j*lda] -= taui * sum * a[k + i*lda] */
                        float _Complex term;
                        {
                            float re_tau = *(float *)&taui;
                            float im_tau = *((float *)&taui + 1);
                            float re_sum = *(float *)&sum;
                            float im_sum = *((float *)&sum + 1);
                            float new_re = re_tau * re_sum - im_tau * im_sum;
                            float new_im = re_tau * im_sum + im_tau * re_sum;
                            *(float *)&term = new_re;
                            *((float *)&term + 1) = new_im;
                        }
                        float _Complex v_val = a[k + i * lda];
                        float _Complex prod;
                        {
                            float re_t = *(float *)&term;
                            float im_t = *((float *)&term + 1);
                            float re_v = *(float *)&v_val;
                            float im_v = *((float *)&v_val + 1);
                            float new_re = re_t * re_v - im_t * im_v;
                            float new_im = re_t * im_v + im_t * re_v;
                            *(float *)&prod = new_re;
                            *((float *)&prod + 1) = new_im;
                        }
                        float _Complex akj = a[k + j * lda];
                        float re_a = *(float *)&akj;
                        float im_a = *((float *)&akj + 1);
                        float re_p = *(float *)&prod;
                        float im_p = *((float *)&prod + 1);
                        *(float *)&a[k + j * lda] = re_a - re_p;
                        *((float *)&a[k + j * lda] + 1) = im_a - im_p;
                    }
                }

                /* Apply right transformation: A := A*(I - tau*v*v^H) */
                for (j = 0; j < i; j++) {
                    float _Complex sum = 0.0F;
                    for (k = 0; k < i; k++) {
                        float _Complex ajk = a[j + k * lda];
                        float _Complex v_conj;
                        {
                            float _Complex vjik = a[k + i * lda];
                            float rej = *(float *)&vjik;
                            float imj = *((float *)&vjik + 1);
                            *(float *)&v_conj = rej;
                            *((float *)&v_conj + 1) = -imj;
                        }
                        /* sum += a[j + k*lda] * v_conj */
                        {
                            float re_a = *(float *)&ajk;
                            float im_a = *((float *)&ajk + 1);
                            float re_v = *(float *)&v_conj;
                            float im_v = *((float *)&v_conj + 1);
                            float new_re = re_a * re_v - im_a * im_v;
                            float new_im = re_a * im_v + im_a * re_v;
                            *(float *)&sum = *(float *)&sum + new_re;
                            *((float *)&sum + 1) = *((float *)&sum + 1) + new_im;
                        }
                    }
                    for (k = 0; k < i; k++) {
                        float _Complex v_val = a[k + i * lda];
                        float _Complex term;
                        {
                            float re_tau = *(float *)&taui;
                            float im_tau = *((float *)&taui + 1);
                            float re_sum = *(float *)&sum;
                            float im_sum = *((float *)&sum + 1);
                            float new_re = re_tau * re_sum - im_tau * im_sum;
                            float new_im = re_tau * im_sum + im_tau * re_sum;
                            *(float *)&term = new_re;
                            *((float *)&term + 1) = new_im;
                        }
                        float _Complex prod;
                        {
                            float re_t = *(float *)&term;
                            float im_t = *((float *)&term + 1);
                            float re_v = *(float *)&v_val;
                            float im_v = *((float *)&v_val + 1);
                            float new_re = re_t * re_v - im_t * im_v;
                            float new_im = re_t * im_v + im_t * re_v;
                            *(float *)&prod = new_re;
                            *((float *)&prod + 1) = new_im;
                        }
                        float _Complex ajk = a[j + k * lda];
                        float re_a = *(float *)&ajk;
                        float im_a = *((float *)&ajk + 1);
                        float re_p = *(float *)&prod;
                        float im_p = *((float *)&prod + 1);
                        *(float *)&a[j + k * lda] = re_a - re_p;
                        *((float *)&a[j + k * lda] + 1) = im_a - im_p;
                    }
                }

                d[i] = *(float *)&a[i + i * lda];
                e[i] = beta;
            } else {
                tau[i - 1] = zero;
                d[i] = *(float *)&a[i + i * lda];
                e[i] = zero;
            }
        }
        d[0] = *(float *)&a[0];
    }
    /* Reduce to tridiagonal form - lower triangle */
    else {
        for (i = 0; i < n - 1; i++) {
            alpha = a[i + 1 + i * lda];

            beta = 0.0F;
            for (j = i + 1; j < n; j++) {
                float _Complex ajik = a[j + i * lda];
                float re = *(float *)&ajik;
                float im = *((float *)&ajik + 1);
                beta += re * re + im * im;
            }
            {
                float re_alpha = *(float *)&alpha;
                float im_alpha = *((float *)&alpha + 1);
                beta = sqrtf(beta + re_alpha * re_alpha + im_alpha * im_alpha);
            }

            if (beta > 1.0e-10F) {
                float _Complex phase;
                {
                    float re_alpha = *(float *)&alpha;
                    float im_alpha = *((float *)&alpha + 1);
                    float mag = sqrtf(re_alpha * re_alpha + im_alpha * im_alpha);
                    if (mag > 1.0e-10F) {
                        phase = alpha / mag;
                    } else {
                        phase = one;
                    }
                }

                float beta_scaled = beta / fabs(*(float *)&phase);
                taui = phase * (beta_scaled - *(float *)&alpha) / beta_scaled;
                tau[i] = taui;

                /* Scale vector */
                float _Complex inv_beta_complex = one / (alpha - beta);
                {
                    float re = *(float *)&inv_beta_complex;
                    float im = *((float *)&inv_beta_complex + 1);
                    for (j = i + 1; j < n; j++) {
                        float _Complex ajik = a[j + i * lda];
                        float re_a = *(float *)&ajik;
                        float im_a = *((float *)&ajik + 1);
                        float new_re = re_a * re - im_a * im;
                        float new_im = re_a * im + im_a * re;
                        *(float *)&a[j + i * lda] = new_re;
                        *((float *)&a[j + i * lda] + 1) = new_im;
                    }
                }
                a[i + 1 + i * lda] = one;

                /* Apply left and right transformations (simplified) */
                for (j = i + 1; j < n; j++) {
                    float _Complex sum = 0.0F;
                    for (k = i + 1; k < n; k++) {
                        float _Complex v_conj;
                        {
                            float _Complex vjik = a[k + i * lda];
                            float rej = *(float *)&vjik;
                            float imj = *((float *)&vjik + 1);
                            *(float *)&v_conj = rej;
                            *((float *)&v_conj + 1) = -imj;
                        }
                        float _Complex akj = a[k + j * lda];
                        {
                            float re_v = *(float *)&v_conj;
                            float im_v = *((float *)&v_conj + 1);
                            float re_a = *(float *)&akj;
                            float im_a = *((float *)&akj + 1);
                            float new_re = re_v * re_a - im_v * im_a;
                            float new_im = re_v * im_a + im_v * re_a;
                            *(float *)&sum = *(float *)&sum + new_re;
                            *((float *)&sum + 1) = *((float *)&sum + 1) + new_im;
                        }
                    }
                    for (k = i + 1; k < n; k++) {
                        float _Complex term;
                        {
                            float re_tau = *(float *)&taui;
                            float im_tau = *((float *)&taui + 1);
                            float re_sum = *(float *)&sum;
                            float im_sum = *((float *)&sum + 1);
                            float new_re = re_tau * re_sum - im_tau * im_sum;
                            float new_im = re_tau * im_sum + im_tau * re_sum;
                            *(float *)&term = new_re;
                            *((float *)&term + 1) = new_im;
                        }
                        float _Complex v_val = a[k + i * lda];
                        float _Complex prod;
                        {
                            float re_t = *(float *)&term;
                            float im_t = *((float *)&term + 1);
                            float re_v = *(float *)&v_val;
                            float im_v = *((float *)&v_val + 1);
                            float new_re = re_t * re_v - im_t * im_v;
                            float new_im = re_t * im_v + im_t * re_v;
                            *(float *)&prod = new_re;
                            *((float *)&prod + 1) = new_im;
                        }
                        float _Complex akj = a[k + j * lda];
                        float re_a = *(float *)&akj;
                        float im_a = *((float *)&akj + 1);
                        float re_p = *(float *)&prod;
                        float im_p = *((float *)&prod + 1);
                        *(float *)&a[k + j * lda] = re_a - re_p;
                        *((float *)&a[k + j * lda] + 1) = im_a - im_p;
                    }
                }

                d[i] = *(float *)&a[i + i * lda];
                e[i] = beta;
            } else {
                tau[i] = zero;
                d[i] = *(float *)&a[i + i * lda];
                e[i] = zero;
            }
        }
        d[n - 1] = *(float *)&a[n - 1 + (n - 1) * lda];
    }
}


