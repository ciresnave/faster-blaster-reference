#include <stdint.h>

#include <blas_reference.h>

#include <math.h>
#include <stdlib.h>

static void dlatdf_swap(double *lhs, double *rhs) {
    double tmp = *lhs;
    *lhs = *rhs;
    *rhs = tmp;
}

static void dlatdf_apply_pivots_forward(int n, double *x, const int *piv) {
    for (int i = 0; i < n - 1; ++i) {
        int target = piv[i] - 1;

        if (target >= 0 && target < n && target != i) {
            dlatdf_swap(&x[i], &x[target]);
        }
    }
}

static void dlatdf_apply_pivots_reverse(int n, double *x, const int *piv) {
    for (int i = n - 2; i >= 0; --i) {
        int target = piv[i] - 1;

        if (target >= 0 && target < n && target != i) {
            dlatdf_swap(&x[i], &x[target]);
        }
    }
}

static void dlatdf_copy(int n, const double *src, double *dst) {
    for (int i = 0; i < n; ++i) {
        dst[i] = src[i];
    }
}

static void dlatdf_axpy(int n, double alpha, const double *x, double *y) {
    for (int i = 0; i < n; ++i) {
        y[i] += alpha * x[i];
    }
}

static double dlatdf_asum(int n, const double *x) {
    double sum = 0.0;

    for (int i = 0; i < n; ++i) {
        sum += fabs(x[i]);
    }

    return sum;
}

static double dlatdf_nrm2(int n, const double *x) {
    double sum = 0.0;

    for (int i = 0; i < n; ++i) {
        sum += x[i] * x[i];
    }

    return sqrt(sum);
}

static void dlatdf_update_sumsq(int n, const double *x, double *rdscal, double *rdsum) {
    for (int i = 0; i < n; ++i) {
        double abs_value = fabs(x[i]);

        if (abs_value == 0.0) {
            continue;
        }

        if (*rdscal < abs_value) {
            double ratio = (*rdscal == 0.0) ? 0.0 : (*rdscal / abs_value);
            *rdsum = (*rdsum * ratio * ratio) + 1.0;
            *rdscal = abs_value;
        } else {
            double ratio = abs_value / *rdscal;
            *rdsum += ratio * ratio;
        }
    }
}

static void dlatdf_solve_factorized(int n, const double *z, int ldz, const int *ipiv, const int *jpiv, double *rhs) {
    dlatdf_apply_pivots_forward(n, rhs, ipiv);

    for (int row = 0; row < n; ++row) {
        for (int col = 0; col < row; ++col) {
            rhs[row] -= z[row + (col * ldz)] * rhs[col];
        }
    }

    for (int row = n - 1; row >= 0; --row) {
        for (int col = row + 1; col < n; ++col) {
            rhs[row] -= z[row + (col * ldz)] * rhs[col];
        }

        if (z[row + (row * ldz)] != 0.0) {
            rhs[row] /= z[row + (row * ldz)];
        }
    }

    dlatdf_apply_pivots_reverse(n, rhs, jpiv);
}

LAPACK_AUX FBR_EXPORT void dlatdf_(int *ijob, int *n, double *z, int *ldz, double *rhs, double *rdsum, double *rdscal,
                                   int *ipiv, int *jpiv) {
    int n_val;
    int ldz_val;
    double *xp;

    if (!ijob || !n || !z || !ldz || !rhs || !rdsum || !rdscal || !ipiv || !jpiv) {
        return;
    }

    n_val = *n;
    ldz_val = *ldz;

    if (n_val <= 0 || ldz_val <= 0) {
        return;
    }

    xp = (double *)malloc((size_t)n_val * sizeof(*xp));
    if (!xp) {
        return;
    }

    if (*ijob != 2) {
        double pmone = -1.0;

        dlatdf_apply_pivots_forward(n_val, rhs, ipiv);

        for (int j = 0; j < n_val - 1; ++j) {
            double bp = rhs[j] + 1.0;
            double bm = rhs[j] - 1.0;
            double splus = 1.0;
            double sminu = 0.0;

            for (int i = j + 1; i < n_val; ++i) {
                double entry = z[i + (j * ldz_val)];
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
                pmone = 1.0;
            }

            for (int i = j + 1; i < n_val; ++i) {
                rhs[i] += (-rhs[j]) * z[i + (j * ldz_val)];
            }
        }

        dlatdf_copy(n_val, rhs, xp);
        xp[n_val - 1] += 1.0;
        rhs[n_val - 1] -= 1.0;

        {
            double splus = 0.0;
            double sminu = 0.0;

            for (int i = n_val - 1; i >= 0; --i) {
                double diagonal = z[i + (i * ldz_val)];
                double inv_diagonal = (diagonal != 0.0) ? (1.0 / diagonal) : 0.0;

                xp[i] *= inv_diagonal;
                rhs[i] *= inv_diagonal;
                for (int k = i + 1; k < n_val; ++k) {
                    double scaled = z[i + (k * ldz_val)] * inv_diagonal;
                    xp[i] -= xp[k] * scaled;
                    rhs[i] -= rhs[k] * scaled;
                }

                splus += fabs(xp[i]);
                sminu += fabs(rhs[i]);
            }

            if (splus > sminu) {
                dlatdf_copy(n_val, xp, rhs);
            }
        }

        dlatdf_apply_pivots_reverse(n_val, rhs, jpiv);
    } else {
        double *xm = (double *)malloc((size_t)n_val * sizeof(*xm));

        if (!xm) {
            free(xp);
            return;
        }

        {
            double best_norm = -1.0;

            for (int column = 0; column < n_val; ++column) {
                for (int i = 0; i < n_val; ++i) {
                    xp[i] = (i == column) ? 1.0 : 0.0;
                }

                dlatdf_solve_factorized(n_val, z, ldz_val, ipiv, jpiv, xp);
                {
                    double norm = dlatdf_nrm2(n_val, xp);

                    if (norm > best_norm) {
                        best_norm = norm;
                        dlatdf_copy(n_val, xp, xm);
                    }
                }
            }
        }

        {
            double norm = dlatdf_nrm2(n_val, xm);

            if (norm == 0.0) {
                for (int i = 0; i < n_val; ++i) {
                    xm[i] = 0.0;
                }
                xm[0] = 1.0;
            } else {
                for (int i = 0; i < n_val; ++i) {
                    xm[i] /= norm;
                }
            }
        }

        dlatdf_copy(n_val, rhs, xp);
        dlatdf_axpy(n_val, 1.0, xm, xp);
        dlatdf_axpy(n_val, -1.0, xm, rhs);
        dlatdf_solve_factorized(n_val, z, ldz_val, ipiv, jpiv, rhs);
        dlatdf_solve_factorized(n_val, z, ldz_val, ipiv, jpiv, xp);

        if (dlatdf_asum(n_val, xp) > dlatdf_asum(n_val, rhs)) {
            dlatdf_copy(n_val, xp, rhs);
        }

        free(xm);
    }

    dlatdf_update_sumsq(n_val, rhs, rdscal, rdsum);
    free(xp);
}
