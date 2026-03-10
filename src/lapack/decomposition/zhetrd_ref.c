#include "../include/complex_math_builtins.h"
#include <string.h>

/* ZHETRD - Reduce a complex Hermitian matrix to tridiagonal form (double precision) */
void zhetrd_ref(char uplo, int n, double _Complex *a, int lda, double *d, double *e, double _Complex *tau,
                double _Complex *work, int lwork, int *info) {
    int i, j, k;
    double _Complex alpha, taui;
    double beta;
    double zero = 0.0, one = 1.0;

    *info = 0;
    if (n <= 1) {
        /* n==1: matrix is already tridiagonal. Copy diagonal real part to d. */
        if (n == 1)
            d[0] = *(double *)&a[0];  /* real part of a[0,0] */
        return;
    }

    /* Reduce to tridiagonal form - upper triangle */
    if (uplo == 'U' || uplo == 'u') {
        for (i = n - 1; i > 0; i--) {
            /* Generate Householder vector to annihilate A(1:i-1,i) */
            alpha = a[i - 1 + i * lda];

            /* Norm calculation - use actual complex magnitude */
            beta = 0.0;
            for (j = 0; j < i; j++) {
                double _Complex ajik = a[j + i * lda];
                double re = *(double *)&ajik;
                double im = *((double *)&ajik + 1);
                beta += re * re + im * im;
            }
            {
                double re_alpha = *(double *)&alpha;
                double im_alpha = *((double *)&alpha + 1);
                beta = sqrt(beta + re_alpha * re_alpha + im_alpha * im_alpha);
            }

            if (beta > 1.0e-15) {
                /* Compute beta with phase */
                double _Complex phase;
                {
                    double re_alpha = *(double *)&alpha;
                    double im_alpha = *((double *)&alpha + 1);
                    double mag = sqrt(re_alpha * re_alpha + im_alpha * im_alpha);
                    if (mag > 1.0e-15) {
                        phase = alpha / mag;
                    } else {
                        phase = one;
                    }
                }

                double beta_scaled = beta / fabs(*(double *)&phase);
                taui = phase * (beta_scaled - *(double *)&alpha) / beta_scaled;

                tau[i - 1] = taui;

                /* Scale vector */
                double _Complex inv_beta_complex = one / (alpha - beta);
                {
                    double re = *(double *)&inv_beta_complex;
                    double im = *((double *)&inv_beta_complex + 1);
                    for (j = 0; j < i; j++) {
                        double _Complex ajik = a[j + i * lda];
                        double re_a = *(double *)&ajik;
                        double im_a = *((double *)&ajik + 1);
                        double new_re = re_a * re - im_a * im;
                        double new_im = re_a * im + im_a * re;
                        *(double *)&a[j + i * lda] = new_re;
                        *((double *)&a[j + i * lda] + 1) = new_im;
                    }
                }
                a[i - 1 + i * lda] = one;

                /* Apply left transformation: A := (I - tau*v*v^H)*A */
                for (j = 0; j < i; j++) {
                    double _Complex sum = 0.0;
                    for (k = 0; k < i; k++) {
                        /* Conjugate of a[k + i*lda] */
                        double _Complex v_conj;
                        {
                            double _Complex vjik = a[k + i * lda];
                            double rej = *(double *)&vjik;
                            double imj = *((double *)&vjik + 1);
                            *(double *)&v_conj = rej;
                            *((double *)&v_conj + 1) = -imj;
                        }
                        double _Complex akj = a[k + j * lda];
                        /* sum += v_conj * a[k + j*lda] */
                        {
                            double re_v = *(double *)&v_conj;
                            double im_v = *((double *)&v_conj + 1);
                            double re_a = *(double *)&akj;
                            double im_a = *((double *)&akj + 1);
                            double new_re = re_v * re_a - im_v * im_a;
                            double new_im = re_v * im_a + im_v * re_a;
                            *(double *)&sum = *(double *)&sum + new_re;
                            *((double *)&sum + 1) = *((double *)&sum + 1) + new_im;
                        }
                    }
                    for (k = 0; k < i; k++) {
                        /* a[k + j*lda] -= taui * sum * a[k + i*lda] */
                        double _Complex term;
                        {
                            double re_tau = *(double *)&taui;
                            double im_tau = *((double *)&taui + 1);
                            double re_sum = *(double *)&sum;
                            double im_sum = *((double *)&sum + 1);
                            double new_re = re_tau * re_sum - im_tau * im_sum;
                            double new_im = re_tau * im_sum + im_tau * re_sum;
                            *(double *)&term = new_re;
                            *((double *)&term + 1) = new_im;
                        }
                        double _Complex v_val = a[k + i * lda];
                        double _Complex prod;
                        {
                            double re_t = *(double *)&term;
                            double im_t = *((double *)&term + 1);
                            double re_v = *(double *)&v_val;
                            double im_v = *((double *)&v_val + 1);
                            double new_re = re_t * re_v - im_t * im_v;
                            double new_im = re_t * im_v + im_t * re_v;
                            *(double *)&prod = new_re;
                            *((double *)&prod + 1) = new_im;
                        }
                        double _Complex akj = a[k + j * lda];
                        double re_a = *(double *)&akj;
                        double im_a = *((double *)&akj + 1);
                        double re_p = *(double *)&prod;
                        double im_p = *((double *)&prod + 1);
                        *(double *)&a[k + j * lda] = re_a - re_p;
                        *((double *)&a[k + j * lda] + 1) = im_a - im_p;
                    }
                }

                /* Apply right transformation: A := A*(I - tau*v*v^H) */
                for (j = 0; j < i; j++) {
                    double _Complex sum = 0.0;
                    for (k = 0; k < i; k++) {
                        double _Complex ajk = a[j + k * lda];
                        double _Complex v_conj;
                        {
                            double _Complex vjik = a[k + i * lda];
                            double rej = *(double *)&vjik;
                            double imj = *((double *)&vjik + 1);
                            *(double *)&v_conj = rej;
                            *((double *)&v_conj + 1) = -imj;
                        }
                        /* sum += a[j + k*lda] * v_conj */
                        {
                            double re_a = *(double *)&ajk;
                            double im_a = *((double *)&ajk + 1);
                            double re_v = *(double *)&v_conj;
                            double im_v = *((double *)&v_conj + 1);
                            double new_re = re_a * re_v - im_a * im_v;
                            double new_im = re_a * im_v + im_a * re_v;
                            *(double *)&sum = *(double *)&sum + new_re;
                            *((double *)&sum + 1) = *((double *)&sum + 1) + new_im;
                        }
                    }
                    for (k = 0; k < i; k++) {
                        double _Complex v_val = a[k + i * lda];
                        double _Complex term;
                        {
                            double re_tau = *(double *)&taui;
                            double im_tau = *((double *)&taui + 1);
                            double re_sum = *(double *)&sum;
                            double im_sum = *((double *)&sum + 1);
                            double new_re = re_tau * re_sum - im_tau * im_sum;
                            double new_im = re_tau * im_sum + im_tau * re_sum;
                            *(double *)&term = new_re;
                            *((double *)&term + 1) = new_im;
                        }
                        double _Complex prod;
                        {
                            double re_t = *(double *)&term;
                            double im_t = *((double *)&term + 1);
                            double re_v = *(double *)&v_val;
                            double im_v = *((double *)&v_val + 1);
                            double new_re = re_t * re_v - im_t * im_v;
                            double new_im = re_t * im_v + im_t * re_v;
                            *(double *)&prod = new_re;
                            *((double *)&prod + 1) = new_im;
                        }
                        double _Complex ajk = a[j + k * lda];
                        double re_a = *(double *)&ajk;
                        double im_a = *((double *)&ajk + 1);
                        double re_p = *(double *)&prod;
                        double im_p = *((double *)&prod + 1);
                        *(double *)&a[j + k * lda] = re_a - re_p;
                        *((double *)&a[j + k * lda] + 1) = im_a - im_p;
                    }
                }

                d[i] = *(double *)&a[i + i * lda];
                e[i] = beta;
            } else {
                tau[i - 1] = zero;
                d[i] = *(double *)&a[i + i * lda];
                e[i] = zero;
            }
        }
        d[0] = *(double *)&a[0];
    }
    /* Reduce to tridiagonal form - lower triangle */
    else {
        for (i = 0; i < n - 1; i++) {
            alpha = a[i + 1 + i * lda];

            beta = 0.0;
            for (j = i + 1; j < n; j++) {
                double _Complex ajik = a[j + i * lda];
                double re = *(double *)&ajik;
                double im = *((double *)&ajik + 1);
                beta += re * re + im * im;
            }
            {
                double re_alpha = *(double *)&alpha;
                double im_alpha = *((double *)&alpha + 1);
                beta = sqrt(beta + re_alpha * re_alpha + im_alpha * im_alpha);
            }

            if (beta > 1.0e-15) {
                double _Complex phase;
                {
                    double re_alpha = *(double *)&alpha;
                    double im_alpha = *((double *)&alpha + 1);
                    double mag = sqrt(re_alpha * re_alpha + im_alpha * im_alpha);
                    if (mag > 1.0e-15) {
                        phase = alpha / mag;
                    } else {
                        phase = one;
                    }
                }

                double beta_scaled = beta / fabs(*(double *)&phase);
                taui = phase * (beta_scaled - *(double *)&alpha) / beta_scaled;
                tau[i] = taui;

                /* Scale vector */
                double _Complex inv_beta_complex = one / (alpha - beta);
                {
                    double re = *(double *)&inv_beta_complex;
                    double im = *((double *)&inv_beta_complex + 1);
                    for (j = i + 1; j < n; j++) {
                        double _Complex ajik = a[j + i * lda];
                        double re_a = *(double *)&ajik;
                        double im_a = *((double *)&ajik + 1);
                        double new_re = re_a * re - im_a * im;
                        double new_im = re_a * im + im_a * re;
                        *(double *)&a[j + i * lda] = new_re;
                        *((double *)&a[j + i * lda] + 1) = new_im;
                    }
                }
                a[i + 1 + i * lda] = one;

                /* Apply left and right transformations (simplified) */
                for (j = i + 1; j < n; j++) {
                    double _Complex sum = 0.0;
                    for (k = i + 1; k < n; k++) {
                        double _Complex v_conj;
                        {
                            double _Complex vjik = a[k + i * lda];
                            double rej = *(double *)&vjik;
                            double imj = *((double *)&vjik + 1);
                            *(double *)&v_conj = rej;
                            *((double *)&v_conj + 1) = -imj;
                        }
                        double _Complex akj = a[k + j * lda];
                        {
                            double re_v = *(double *)&v_conj;
                            double im_v = *((double *)&v_conj + 1);
                            double re_a = *(double *)&akj;
                            double im_a = *((double *)&akj + 1);
                            double new_re = re_v * re_a - im_v * im_a;
                            double new_im = re_v * im_a + im_v * re_a;
                            *(double *)&sum = *(double *)&sum + new_re;
                            *((double *)&sum + 1) = *((double *)&sum + 1) + new_im;
                        }
                    }
                    for (k = i + 1; k < n; k++) {
                        double _Complex term;
                        {
                            double re_tau = *(double *)&taui;
                            double im_tau = *((double *)&taui + 1);
                            double re_sum = *(double *)&sum;
                            double im_sum = *((double *)&sum + 1);
                            double new_re = re_tau * re_sum - im_tau * im_sum;
                            double new_im = re_tau * im_sum + im_tau * re_sum;
                            *(double *)&term = new_re;
                            *((double *)&term + 1) = new_im;
                        }
                        double _Complex v_val = a[k + i * lda];
                        double _Complex prod;
                        {
                            double re_t = *(double *)&term;
                            double im_t = *((double *)&term + 1);
                            double re_v = *(double *)&v_val;
                            double im_v = *((double *)&v_val + 1);
                            double new_re = re_t * re_v - im_t * im_v;
                            double new_im = re_t * im_v + im_t * re_v;
                            *(double *)&prod = new_re;
                            *((double *)&prod + 1) = new_im;
                        }
                        double _Complex akj = a[k + j * lda];
                        double re_a = *(double *)&akj;
                        double im_a = *((double *)&akj + 1);
                        double re_p = *(double *)&prod;
                        double im_p = *((double *)&prod + 1);
                        *(double *)&a[k + j * lda] = re_a - re_p;
                        *((double *)&a[k + j * lda] + 1) = im_a - im_p;
                    }
                }

                d[i] = *(double *)&a[i + i * lda];
                e[i] = beta;
            } else {
                tau[i] = zero;
                d[i] = *(double *)&a[i + i * lda];
                e[i] = zero;
            }
        }
        d[n - 1] = *(double *)&a[n - 1 + (n - 1) * lda];
    }
}


