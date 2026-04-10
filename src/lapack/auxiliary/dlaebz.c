/* dlaebz - Double precision interval bisection for tridiagonal eigenvalues */
#include <blas_reference.h>
#include <math.h>

static int fb_dlaebz_count_initial(int n, const double *d, const double *e2, double w, double pivmin) {
    double pivot = d[0] - w;
    int count = 0;

    if (fabs(pivot) < pivmin) {
        pivot = -pivmin;
    }
    if (pivot <= 0.0) {
        count = 1;
    }

    for (int index = 1; index < n; ++index) {
        pivot = d[index] - (e2[index - 1] / pivot) - w;
        if (fabs(pivot) < pivmin) {
            pivot = -pivmin;
        }
        if (pivot <= 0.0) {
            ++count;
        }
    }

    return count;
}

static int fb_dlaebz_count_iterative(int n, const double *d, const double *e2, double w, double pivmin) {
    double pivot = d[0] - w;
    int count = 0;

    if (pivot <= pivmin) {
        count = 1;
        pivot = fmin(pivot, -pivmin);
    }

    for (int index = 1; index < n; ++index) {
        pivot = d[index] - (e2[index - 1] / pivot) - w;
        if (pivot <= pivmin) {
            ++count;
            pivot = fmin(pivot, -pivmin);
        }
    }

    return count;
}

static void fb_dlaebz_swap_interval(double *ab, int *nab, int *nval, int mmax, int left, int right, int has_nval) {
    double left_low = ab[left];
    double left_high = ab[mmax + left];
    int left_nab_low = nab[left];
    int left_nab_high = nab[mmax + left];

    ab[left] = ab[right];
    ab[mmax + left] = ab[mmax + right];
    nab[left] = nab[right];
    nab[mmax + left] = nab[mmax + right];

    ab[right] = left_low;
    ab[mmax + right] = left_high;
    nab[right] = left_nab_low;
    nab[mmax + right] = left_nab_high;

    if (has_nval) {
        int left_nval = nval[left];
        nval[left] = nval[right];
        nval[right] = left_nval;
    }
}

LAPACK_AUX FBR_EXPORT void dlaebz_(int *ijob, int *nitmax, int *n, int *mmax, int *minp, int *nbmin, double *abstol,
                                   double *reltol, double *pivmin, double *d, double *e, double *e2, int *nval,
                                   double *ab, double *c, int *mout, int *nab, double *work, int *iwork, int *info) {
    const int job = *ijob;
    const int max_iterations = *nitmax;
    const int order = *n;
    const int max_intervals = *mmax;
    const int interval_count = *minp;
    const double absolute_tol = *abstol;
    const double relative_tol = *reltol;
    const double min_pivot = *pivmin;
    int first_unconverged;
    int last_unconverged;

    (void)e;
    (void)nbmin;
    (void)work;
    (void)iwork;

    *info = 0;
    if (job < 1 || job > 3) {
        *info = -1;
        return;
    }

    if (order <= 0 || interval_count <= 0 || max_intervals <= 0) {
        *mout = 0;
        return;
    }

    if (job == 1) {
        *mout = 0;
        for (int interval = 0; interval < interval_count; ++interval) {
            nab[interval] = fb_dlaebz_count_initial(order, d, e2, ab[interval], min_pivot);
            nab[max_intervals + interval] =
                fb_dlaebz_count_initial(order, d, e2, ab[max_intervals + interval], min_pivot);
            *mout += nab[max_intervals + interval] - nab[interval];
        }
        return;
    }

    first_unconverged = 0;
    last_unconverged = interval_count - 1;

    if (job == 2) {
        for (int interval = 0; interval < interval_count; ++interval) {
            c[interval] = 0.5 * (ab[interval] + ab[max_intervals + interval]);
        }
    }

    for (int iteration = 0; iteration < max_iterations; ++iteration) {
        int new_last = last_unconverged;

        for (int interval = first_unconverged; interval <= last_unconverged; ++interval) {
            const double midpoint = c[interval];
            int count = fb_dlaebz_count_iterative(order, d, e2, midpoint, min_pivot);

            if (job <= 2) {
                if (count < nab[interval]) {
                    count = nab[interval];
                }
                if (count > nab[max_intervals + interval]) {
                    count = nab[max_intervals + interval];
                }

                if (count == nab[max_intervals + interval]) {
                    ab[max_intervals + interval] = midpoint;
                } else if (count == nab[interval]) {
                    ab[interval] = midpoint;
                } else if (new_last < max_intervals - 1) {
                    ++new_last;
                    ab[new_last] = midpoint;
                    ab[max_intervals + new_last] = ab[max_intervals + interval];
                    nab[new_last] = count;
                    nab[max_intervals + new_last] = nab[max_intervals + interval];
                    ab[max_intervals + interval] = midpoint;
                    nab[max_intervals + interval] = count;
                } else {
                    *info = max_intervals + 1;
                    return;
                }
            } else {
                if (count <= nval[interval]) {
                    ab[interval] = midpoint;
                    nab[interval] = count;
                }
                if (count >= nval[interval]) {
                    ab[max_intervals + interval] = midpoint;
                    nab[max_intervals + interval] = count;
                }
            }
        }

        last_unconverged = new_last;

        int new_first = first_unconverged;
        for (int interval = first_unconverged; interval <= last_unconverged; ++interval) {
            const double width = fabs(ab[max_intervals + interval] - ab[interval]);
            const double scale = fmax(fabs(ab[max_intervals + interval]), fabs(ab[interval]));
            const double threshold = fmax(fmax(absolute_tol, min_pivot), relative_tol * scale);

            if (width < threshold || nab[interval] >= nab[max_intervals + interval]) {
                if (interval > new_first) {
                    fb_dlaebz_swap_interval(ab, nab, nval, max_intervals, new_first, interval, job == 3);
                }
                ++new_first;
            }
        }
        first_unconverged = new_first;

        for (int interval = first_unconverged; interval <= last_unconverged; ++interval) {
            c[interval] = 0.5 * (ab[interval] + ab[max_intervals + interval]);
        }

        if (first_unconverged > last_unconverged) {
            break;
        }
    }

    *info = (last_unconverged >= first_unconverged) ? (last_unconverged + 1 - first_unconverged) : 0;
    *mout = last_unconverged + 1;
}
