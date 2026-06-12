#include <stdint.h>

#include <blas_reference.h>

#include <math.h>
#include <stdlib.h>

static void slatdf_swap(float *lhs, float *rhs) {
    float tmp = *lhs;
    *lhs = *rhs;
    *rhs = tmp;
}

static void slatdf_apply_pivots_forward(int n, float *x, const int *piv) {
    for (int i = 0; i < n - 1; ++i) {
        int target = piv[i] - 1;

        if (target >= 0 && target < n && target != i) {
            slatdf_swap(&x[i], &x[target]);
        }
    }
}

static void slatdf_apply_pivots_reverse(int n, float *x, const int *piv) {
    for (int i = n - 2; i >= 0; --i) {
        int target = piv[i] - 1;

        if (target >= 0 && target < n && target != i) {
            slatdf_swap(&x[i], &x[target]);
        }
    }
}

static void slatdf_copy(int n, const float *src, float *dst) {
    for (int i = 0; i < n; ++i) {
        dst[i] = src[i];
    }
}

static void slatdf_axpy(int n, float alpha, const float *x, float *y) {
    for (int i = 0; i < n; ++i) {
        y[i] += alpha * x[i];
    }
}

static float slatdf_asum(int n, const float *x) {
    float sum = 0.0F;

    for (int i = 0; i < n; ++i) {
        sum += fabsf(x[i]);
    }

    return sum;
}

static float slatdf_nrm2(int n, const float *x) {
    float sum = 0.0F;

    for (int i = 0; i < n; ++i) {
        sum += x[i] * x[i];
    }

    return sqrtf(sum);
}

static void slatdf_update_sumsq(int n, const float *x, float *rdscal, float *rdsum) {
    for (int i = 0; i < n; ++i) {
        float abs_value = fabsf(x[i]);

        if (abs_value == 0.0F) {
            continue;
        }

        if (*rdscal < abs_value) {
            float ratio = (*rdscal == 0.0F) ? 0.0F : (*rdscal / abs_value);
            *rdsum = (*rdsum * ratio * ratio) + 1.0F;
            *rdscal = abs_value;
        } else {
            float ratio = abs_value / *rdscal;
            *rdsum += ratio * ratio;
        }
    }
}

static void slatdf_solve_factorized(int n, const float *z, int ldz, const int *ipiv, const int *jpiv, float *rhs) {
    slatdf_apply_pivots_forward(n, rhs, ipiv);

    for (int row = 0; row < n; ++row) {
        for (int col = 0; col < row; ++col) {
            rhs[row] -= z[row + (col * ldz)] * rhs[col];
        }
    }

    for (int row = n - 1; row >= 0; --row) {
        for (int col = row + 1; col < n; ++col) {
            rhs[row] -= z[row + (col * ldz)] * rhs[col];
        }

        if (z[row + (row * ldz)] != 0.0F) {
            rhs[row] /= z[row + (row * ldz)];
        }
    }

    slatdf_apply_pivots_reverse(n, rhs, jpiv);
}

LAPACK_AUX FBR_EXPORT void slatdf_(int *ijob, int *n, float *z, int *ldz, float *rhs, float *rdsum, float *rdscal,
                                   int *ipiv, int *jpiv) {
    int n_val;
    int ldz_val;
    float *xp;

    if (!ijob || !n || !z || !ldz || !rhs || !rdsum || !rdscal || !ipiv || !jpiv) {
        return;
    }

    n_val = *n;
    ldz_val = *ldz;

    if (n_val <= 0 || ldz_val <= 0) {
        return;
    }

    xp = (float *)malloc((size_t)n_val * sizeof(*xp));
    if (!xp) {
        return;
    }

    if (*ijob != 2) {
        float pmone = -1.0F;

        slatdf_apply_pivots_forward(n_val, rhs, ipiv);

        for (int j = 0; j < n_val - 1; ++j) {
            float bp = rhs[j] + 1.0F;
            float bm = rhs[j] - 1.0F;
            float splus = 1.0F;
            float sminu = 0.0F;

            for (int i = j + 1; i < n_val; ++i) {
                float entry = z[i + (j * ldz_val)];
                splus += entry * entry;
                sminu += entry * rhs[i];
            }
            splus *= rhs[j];

            if (splus > sminu) {
                rhs[j] = bp;
            } else if (sminu > splus) {
                rhs[j] = bm;
            } else {
                rhs[j] += pmone;
                pmone = 1.0F;
            }

            for (int i = j + 1; i < n_val; ++i) {
                rhs[i] += (-rhs[j]) * z[i + (j * ldz_val)];
            }
        }

        slatdf_copy(n_val, rhs, xp);
        xp[n_val - 1] += 1.0F;
        rhs[n_val - 1] -= 1.0F;

        {
            float splus = 0.0F;
            float sminu = 0.0F;

            for (int i = n_val - 1; i >= 0; --i) {
                float diagonal = z[i + (i * ldz_val)];
                float inv_diagonal = (diagonal != 0.0F) ? (1.0F / diagonal) : 0.0F;

                xp[i] *= inv_diagonal;
                rhs[i] *= inv_diagonal;
                for (int k = i + 1; k < n_val; ++k) {
                    float scaled = z[i + (k * ldz_val)] * inv_diagonal;
                    xp[i] -= xp[k] * scaled;
                    rhs[i] -= rhs[k] * scaled;
                }

                splus += fabsf(xp[i]);
                sminu += fabsf(rhs[i]);
            }

            if (splus > sminu) {
                slatdf_copy(n_val, xp, rhs);
            }
        }

        slatdf_apply_pivots_reverse(n_val, rhs, jpiv);
    } else {
        float *xm = (float *)malloc((size_t)n_val * sizeof(*xm));

        if (!xm) {
            free(xp);
            return;
        }

        {
            float best_norm = -1.0F;

            for (int column = 0; column < n_val; ++column) {
                for (int i = 0; i < n_val; ++i) {
                    xp[i] = (i == column) ? 1.0F : 0.0F;
                }

                slatdf_solve_factorized(n_val, z, ldz_val, ipiv, jpiv, xp);
                {
                    float norm = slatdf_nrm2(n_val, xp);

                    if (norm > best_norm) {
                        best_norm = norm;
                        slatdf_copy(n_val, xp, xm);
                    }
                }
            }
        }

        {
            float norm = slatdf_nrm2(n_val, xm);

            if (norm == 0.0F) {
                for (int i = 0; i < n_val; ++i) {
                    xm[i] = 0.0F;
                }
                xm[0] = 1.0F;
            } else {
                for (int i = 0; i < n_val; ++i) {
                    xm[i] /= norm;
                }
            }
        }

        slatdf_copy(n_val, rhs, xp);
        slatdf_axpy(n_val, 1.0F, xm, xp);
        slatdf_axpy(n_val, -1.0F, xm, rhs);
        slatdf_solve_factorized(n_val, z, ldz_val, ipiv, jpiv, rhs);
        slatdf_solve_factorized(n_val, z, ldz_val, ipiv, jpiv, xp);

        if (slatdf_asum(n_val, xp) > slatdf_asum(n_val, rhs)) {
            slatdf_copy(n_val, xp, rhs);
        }

        free(xm);
    }

    slatdf_update_sumsq(n_val, rhs, rdscal, rdsum);
    free(xp);
}
