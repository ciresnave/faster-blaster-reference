#include "../../../include/complex_math_builtins.h"
#include <stdint.h>

#include <blas_reference.h>

#include <math.h>
#include <stdlib.h>

static float clatdf_abs1(float _Complex value) {
    return fabsf(crealf(value)) + fabsf(cimagf(value));
}

static void clatdf_swap(float _Complex *lhs, float _Complex *rhs) {
    float _Complex tmp = *lhs;
    *lhs = *rhs;
    *rhs = tmp;
}

static void clatdf_apply_pivots_forward(int n, float _Complex *x, const int *piv) {
    for (int i = 0; i < n - 1; ++i) {
        int target = piv[i] - 1;

        if (target >= 0 && target < n && target != i) {
            clatdf_swap(&x[i], &x[target]);
        }
    }
}

static void clatdf_apply_pivots_reverse(int n, float _Complex *x, const int *piv) {
    for (int i = n - 2; i >= 0; --i) {
        int target = piv[i] - 1;

        if (target >= 0 && target < n && target != i) {
            clatdf_swap(&x[i], &x[target]);
        }
    }
}

static void clatdf_copy(int n, const float _Complex *src, float _Complex *dst) {
    for (int i = 0; i < n; ++i) {
        dst[i] = src[i];
    }
}

static void clatdf_axpy(int n, float _Complex alpha, const float _Complex *x, float _Complex *y) {
    for (int i = 0; i < n; ++i) {
        y[i] += alpha * x[i];
    }
}

static float clatdf_asum(int n, const float _Complex *x) {
    float sum = 0.0F;

    for (int i = 0; i < n; ++i) {
        sum += clatdf_abs1(x[i]);
    }

    return sum;
}

static float clatdf_nrm2(int n, const float _Complex *x) {
    float sum = 0.0F;

    for (int i = 0; i < n; ++i) {
        float magnitude = cabsf(x[i]);
        sum += magnitude * magnitude;
    }

    return sqrtf(sum);
}

static void clatdf_update_sumsq(int n, const float _Complex *x, float *rdscal, float *rdsum) {
    for (int i = 0; i < n; ++i) {
        float abs_value = cabsf(x[i]);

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

static void clatdf_solve_factorized(int n, const float _Complex *z, int ldz, const int *ipiv, const int *jpiv,
                                    float _Complex *rhs) {
    clatdf_apply_pivots_forward(n, rhs, ipiv);

    for (int row = 0; row < n; ++row) {
        for (int col = 0; col < row; ++col) {
            rhs[row] -= z[row + (col * ldz)] * rhs[col];
        }
    }

    for (int row = n - 1; row >= 0; --row) {
        for (int col = row + 1; col < n; ++col) {
            rhs[row] -= z[row + (col * ldz)] * rhs[col];
        }

        if (cabsf(z[row + (row * ldz)]) != 0.0F) {
            rhs[row] /= z[row + (row * ldz)];
        }
    }

    clatdf_apply_pivots_reverse(n, rhs, jpiv);
}

LAPACK_AUX FBR_EXPORT void clatdf_(int *ijob, int *n, float _Complex *z, int *ldz, float _Complex *rhs, float *rdsum,
                                   float *rdscal, int *ipiv, int *jpiv) {
    int n_val;
    int ldz_val;
    float _Complex *xp;

    if (!ijob || !n || !z || !ldz || !rhs || !rdsum || !rdscal || !ipiv || !jpiv) {
        return;
    }

    n_val = *n;
    ldz_val = *ldz;

    if (n_val <= 0 || ldz_val <= 0) {
        return;
    }

    xp = (float _Complex *)malloc((size_t)n_val * sizeof(*xp));
    if (!xp) {
        return;
    }

    if (*ijob != 2) {
        float _Complex pmone = csetf(-1.0F, 0.0F);

        clatdf_apply_pivots_forward(n_val, rhs, ipiv);

        for (int j = 0; j < n_val - 1; ++j) {
            float _Complex bp = rhs[j] + csetf(1.0F, 0.0F);
            float _Complex bm = rhs[j] - csetf(1.0F, 0.0F);
            float splus = 1.0F;
            float sminu = 0.0F;

            for (int i = j + 1; i < n_val; ++i) {
                float _Complex entry = z[i + (j * ldz_val)];
                splus += crealf(conjf(entry) * entry);
                sminu += crealf(conjf(entry) * rhs[i]);
            }
            splus *= crealf(rhs[j]);

            if (splus > sminu) {
                rhs[j] = bp;
            } else if (sminu > splus) {
                rhs[j] = bm;
            } else {
                rhs[j] += pmone;
                pmone = csetf(1.0F, 0.0F);
            }

            for (int i = j + 1; i < n_val; ++i) {
                rhs[i] += (-rhs[j]) * z[i + (j * ldz_val)];
            }
        }

        clatdf_copy(n_val, rhs, xp);
        xp[n_val - 1] += csetf(1.0F, 0.0F);
        rhs[n_val - 1] -= csetf(1.0F, 0.0F);

        {
            float splus = 0.0F;
            float sminu = 0.0F;

            for (int i = n_val - 1; i >= 0; --i) {
                float _Complex diagonal = z[i + (i * ldz_val)];
                float _Complex inv_diagonal =
                    (cabsf(diagonal) != 0.0F) ? (csetf(1.0F, 0.0F) / diagonal) : csetf(0.0F, 0.0F);

                xp[i] *= inv_diagonal;
                rhs[i] *= inv_diagonal;
                for (int k = i + 1; k < n_val; ++k) {
                    float _Complex scaled = z[i + (k * ldz_val)] * inv_diagonal;
                    xp[i] -= xp[k] * scaled;
                    rhs[i] -= rhs[k] * scaled;
                }

                splus += cabsf(xp[i]);
                sminu += cabsf(rhs[i]);
            }

            if (splus > sminu) {
                clatdf_copy(n_val, xp, rhs);
            }
        }

        clatdf_apply_pivots_reverse(n_val, rhs, jpiv);
    } else {
        float _Complex *xm = (float _Complex *)malloc((size_t)n_val * sizeof(*xm));

        if (!xm) {
            free(xp);
            return;
        }

        {
            float best_norm = -1.0F;

            for (int column = 0; column < n_val; ++column) {
                for (int i = 0; i < n_val; ++i) {
                    xp[i] = (i == column) ? csetf(1.0F, 0.0F) : csetf(0.0F, 0.0F);
                }

                clatdf_solve_factorized(n_val, z, ldz_val, ipiv, jpiv, xp);
                {
                    float norm = clatdf_nrm2(n_val, xp);

                    if (norm > best_norm) {
                        best_norm = norm;
                        clatdf_copy(n_val, xp, xm);
                    }
                }
            }
        }

        {
            float norm = clatdf_nrm2(n_val, xm);

            if (norm == 0.0F) {
                for (int i = 0; i < n_val; ++i) {
                    xm[i] = csetf(0.0F, 0.0F);
                }
                xm[0] = csetf(1.0F, 0.0F);
            } else {
                for (int i = 0; i < n_val; ++i) {
                    xm[i] /= norm;
                }
            }
        }

        clatdf_copy(n_val, rhs, xp);
        clatdf_axpy(n_val, csetf(1.0F, 0.0F), xm, xp);
        clatdf_axpy(n_val, csetf(-1.0F, 0.0F), xm, rhs);
        clatdf_solve_factorized(n_val, z, ldz_val, ipiv, jpiv, rhs);
        clatdf_solve_factorized(n_val, z, ldz_val, ipiv, jpiv, xp);

        if (clatdf_asum(n_val, xp) > clatdf_asum(n_val, rhs)) {
            clatdf_copy(n_val, xp, rhs);
        }

        free(xm);
    }

    clatdf_update_sumsq(n_val, rhs, rdscal, rdsum);
    free(xp);
}
