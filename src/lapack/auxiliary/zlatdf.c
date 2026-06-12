#include "../../../include/complex_math_builtins.h"
#include <stdint.h>

#include <blas_reference.h>

#include <math.h>
#include <stdlib.h>

static double zlatdf_abs1(double _Complex value) {
    return fabs(creal(value)) + fabs(cimag(value));
}

static void zlatdf_swap(double _Complex *lhs, double _Complex *rhs) {
    double _Complex tmp = *lhs;
    *lhs = *rhs;
    *rhs = tmp;
}

static void zlatdf_apply_pivots_forward(int n, double _Complex *x, const int *piv) {
    for (int i = 0; i < n - 1; ++i) {
        int target = piv[i] - 1;

        if (target >= 0 && target < n && target != i) {
            zlatdf_swap(&x[i], &x[target]);
        }
    }
}

static void zlatdf_apply_pivots_reverse(int n, double _Complex *x, const int *piv) {
    for (int i = n - 2; i >= 0; --i) {
        int target = piv[i] - 1;

        if (target >= 0 && target < n && target != i) {
            zlatdf_swap(&x[i], &x[target]);
        }
    }
}

static void zlatdf_copy(int n, const double _Complex *src, double _Complex *dst) {
    for (int i = 0; i < n; ++i) {
        dst[i] = src[i];
    }
}

static void zlatdf_axpy(int n, double _Complex alpha, const double _Complex *x, double _Complex *y) {
    for (int i = 0; i < n; ++i) {
        y[i] += alpha * x[i];
    }
}

static double zlatdf_asum(int n, const double _Complex *x) {
    double sum = 0.0;

    for (int i = 0; i < n; ++i) {
        sum += zlatdf_abs1(x[i]);
    }

    return sum;
}

static double zlatdf_nrm2(int n, const double _Complex *x) {
    double sum = 0.0;

    for (int i = 0; i < n; ++i) {
        double magnitude = cabs(x[i]);
        sum += magnitude * magnitude;
    }

    return sqrt(sum);
}

static void zlatdf_update_sumsq(int n, const double _Complex *x, double *rdscal, double *rdsum) {
    for (int i = 0; i < n; ++i) {
        double abs_value = cabs(x[i]);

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

static void zlatdf_solve_factorized(int n, const double _Complex *z, int ldz, const int *ipiv, const int *jpiv,
                                    double _Complex *rhs) {
    zlatdf_apply_pivots_forward(n, rhs, ipiv);

    for (int row = 0; row < n; ++row) {
        for (int col = 0; col < row; ++col) {
            rhs[row] -= z[row + (col * ldz)] * rhs[col];
        }
    }

    for (int row = n - 1; row >= 0; --row) {
        for (int col = row + 1; col < n; ++col) {
            rhs[row] -= z[row + (col * ldz)] * rhs[col];
        }

        if (cabs(z[row + (row * ldz)]) != 0.0) {
            rhs[row] /= z[row + (row * ldz)];
        }
    }

    zlatdf_apply_pivots_reverse(n, rhs, jpiv);
}

LAPACK_AUX FBR_EXPORT void zlatdf_(int *ijob, int *n, double _Complex *z, int *ldz, double _Complex *rhs, double *rdsum,
                                   double *rdscal, int *ipiv, int *jpiv) {
    int n_val;
    int ldz_val;
    double _Complex *xp;

    if (!ijob || !n || !z || !ldz || !rhs || !rdsum || !rdscal || !ipiv || !jpiv) {
        return;
    }

    n_val = *n;
    ldz_val = *ldz;

    if (n_val <= 0 || ldz_val <= 0) {
        return;
    }

    xp = (double _Complex *)malloc((size_t)n_val * sizeof(*xp));
    if (!xp) {
        return;
    }

    if (*ijob != 2) {
        double _Complex pmone = cset(-1.0, 0.0);

        zlatdf_apply_pivots_forward(n_val, rhs, ipiv);

        for (int j = 0; j < n_val - 1; ++j) {
            double _Complex bp = rhs[j] + cset(1.0, 0.0);
            double _Complex bm = rhs[j] - cset(1.0, 0.0);
            double splus = 1.0;
            double sminu = 0.0;

            for (int i = j + 1; i < n_val; ++i) {
                double _Complex entry = z[i + (j * ldz_val)];
                splus += creal(conj(entry) * entry);
                sminu += creal(conj(entry) * rhs[i]);
            }
            splus *= creal(rhs[j]);

            if (splus > sminu) {
                rhs[j] = bp;
            } else if (sminu > splus) {
                rhs[j] = bm;
            } else {
                rhs[j] += pmone;
                pmone = cset(1.0, 0.0);
            }

            for (int i = j + 1; i < n_val; ++i) {
                rhs[i] += (-rhs[j]) * z[i + (j * ldz_val)];
            }
        }

        zlatdf_copy(n_val, rhs, xp);
        xp[n_val - 1] += cset(1.0, 0.0);
        rhs[n_val - 1] -= cset(1.0, 0.0);

        {
            double splus = 0.0;
            double sminu = 0.0;

            for (int i = n_val - 1; i >= 0; --i) {
                double _Complex diagonal = z[i + (i * ldz_val)];
                double _Complex inv_diagonal = (cabs(diagonal) != 0.0) ? (cset(1.0, 0.0) / diagonal) : cset(0.0, 0.0);

                xp[i] *= inv_diagonal;
                rhs[i] *= inv_diagonal;
                for (int k = i + 1; k < n_val; ++k) {
                    double _Complex scaled = z[i + (k * ldz_val)] * inv_diagonal;
                    xp[i] -= xp[k] * scaled;
                    rhs[i] -= rhs[k] * scaled;
                }

                splus += cabs(xp[i]);
                sminu += cabs(rhs[i]);
            }

            if (splus > sminu) {
                zlatdf_copy(n_val, xp, rhs);
            }
        }

        zlatdf_apply_pivots_reverse(n_val, rhs, jpiv);
    } else {
        double _Complex *xm = (double _Complex *)malloc((size_t)n_val * sizeof(*xm));

        if (!xm) {
            free(xp);
            return;
        }

        {
            double best_norm = -1.0;

            for (int column = 0; column < n_val; ++column) {
                for (int i = 0; i < n_val; ++i) {
                    xp[i] = (i == column) ? cset(1.0, 0.0) : cset(0.0, 0.0);
                }

                zlatdf_solve_factorized(n_val, z, ldz_val, ipiv, jpiv, xp);
                {
                    double norm = zlatdf_nrm2(n_val, xp);

                    if (norm > best_norm) {
                        best_norm = norm;
                        zlatdf_copy(n_val, xp, xm);
                    }
                }
            }
        }

        {
            double norm = zlatdf_nrm2(n_val, xm);

            if (norm == 0.0) {
                for (int i = 0; i < n_val; ++i) {
                    xm[i] = cset(0.0, 0.0);
                }
                xm[0] = cset(1.0, 0.0);
            } else {
                for (int i = 0; i < n_val; ++i) {
                    xm[i] /= norm;
                }
            }
        }

        zlatdf_copy(n_val, rhs, xp);
        zlatdf_axpy(n_val, cset(1.0, 0.0), xm, xp);
        zlatdf_axpy(n_val, cset(-1.0, 0.0), xm, rhs);
        zlatdf_solve_factorized(n_val, z, ldz_val, ipiv, jpiv, rhs);
        zlatdf_solve_factorized(n_val, z, ldz_val, ipiv, jpiv, xp);

        if (zlatdf_asum(n_val, xp) > zlatdf_asum(n_val, rhs)) {
            zlatdf_copy(n_val, xp, rhs);
        }

        free(xm);
    }

    zlatdf_update_sumsq(n_val, rhs, rdscal, rdsum);
    free(xp);
}
