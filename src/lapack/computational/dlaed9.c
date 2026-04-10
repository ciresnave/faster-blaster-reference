/* dlaed9 - Solve the secular equation and form updated eigenvectors */
#include <blas_reference.h>

#include <float.h>
#include <math.h>
#include <stddef.h>


extern void dlaed4_(int *, int *, double *, double *, double *, double *, double *, int *);

static double fb_dlaed9_adjust(double value) {
    volatile double doubled = value + value;
    return doubled - value;
}

static void fb_dlaed9_copy(int count, const double *source, int source_stride, double *destination,
                           int destination_stride) {
    for (int index = 0; index < count; ++index) {
        size_t destination_offset = (size_t)index * (size_t)destination_stride;
        size_t source_offset = (size_t)index * (size_t)source_stride;
        destination[destination_offset] = source[source_offset];
    }
}

static double fb_dlaed9_norm(int count, const double *vector, int stride) {
    double sum = 0.0;

    for (int index = 0; index < count; ++index) {
        size_t offset = (size_t)index * (size_t)stride;
        double value = vector[offset];
        sum += value * value;
    }

    return sqrt(sum);
}

LAPACK_KERNEL FBR_EXPORT void dlaed9_(int *k, int *kstart, int *kstop, int *n, double *d, double *q, int *ldq,
                                      double *rho, double *dlamda, double *w, double *s, int *lds, int *info) {
    const int order = (*k > 1) ? *k : 1;

    *info = 0;

    if (*k < 0) {
        *info = -1;
        return;
    }
    if (*kstart < 1 || *kstart > order) {
        *info = -2;
        return;
    }
    if (((*kstop > 1) ? *kstop : 1) < *kstart || *kstop > order) {
        *info = -3;
        return;
    }
    if (*n < *k) {
        *info = -4;
        return;
    }
    if (*ldq < order) {
        *info = -7;
        return;
    }
    if (*lds < order) {
        *info = -12;
        return;
    }

    if (*k == 0) {
        return;
    }

    for (int index = 0; index < *n; ++index) {
        dlamda[index] = fb_dlaed9_adjust(dlamda[index]);
    }

    for (int column = *kstart - 1; column < *kstop; ++column) {
        int one_based_column = column + 1;
        size_t column_offset = (size_t)column * (size_t)(*ldq);
        dlaed4_(k, &one_based_column, dlamda, w, q + column_offset, rho, d + column, info);
        if (*info != 0) {
            return;
        }
    }

    if (*k == 1 || *k == 2) {
        for (int column = 0; column < *k; ++column) {
            for (int row = 0; row < *k; ++row) {
                s[row + (column * (*lds))] = q[row + (column * (*ldq))];
            }
        }
        return;
    }

    fb_dlaed9_copy(*k, w, 1, s, 1);
    for (int row = 0; row < *k; ++row) {
        w[row] = q[row + (row * (*ldq))];
    }

    for (int column = 0; column < *k; ++column) {
        for (int row = 0; row < column; ++row) {
            w[row] *= q[row + (column * (*ldq))] / (dlamda[row] - dlamda[column]);
        }
        for (int row = column + 1; row < *k; ++row) {
            w[row] *= q[row + (column * (*ldq))] / (dlamda[row] - dlamda[column]);
        }
    }

    for (int row = 0; row < *k; ++row) {
        double magnitude = sqrt(fmax(-w[row], 0.0));
        w[row] = copysign(magnitude, s[row]);
    }

    for (int column = 0; column < *k; ++column) {
        for (int row = 0; row < *k; ++row) {
            q[row + (column * (*ldq))] = w[row] / q[row + (column * (*ldq))];
        }

        size_t column_offset = (size_t)column * (size_t)(*ldq);
        double norm = fb_dlaed9_norm(*k, q + column_offset, 1);
        if (norm <= DBL_MIN) {
            for (int row = 0; row < *k; ++row) {
                s[row + (column * (*lds))] = 0.0;
            }
            continue;
        }

        for (int row = 0; row < *k; ++row) {
            s[row + (column * (*lds))] = q[row + (column * (*ldq))] / norm;
        }
    }
}
