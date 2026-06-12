/* dlarrr - Test whether relative-accuracy preserving eigenvalue work is warranted */
#include <blas_reference.h>
#include <float.h>
#include <math.h>

LAPACK_AUX FBR_EXPORT void dlarrr_(int *n, double *d, double *e, int *info) {
    const int n_value = *n;
    const double relcond = 0.999;
    double offdig = 0.0;
    double tmp;

    if (n_value <= 0) {
        *info = 0;
        return;
    }

    *info = 1;
    e[n_value - 1] = 0.0;

    tmp = sqrt(fabs(d[0]));
    if (tmp < sqrt(DBL_MIN / DBL_EPSILON)) {
        return;
    }

    for (int index = 1; index < n_value; ++index) {
        const double tmp2 = sqrt(fabs(d[index]));
        const double offdig2 = fabs(e[index - 1]) / (tmp * tmp2);

        if (tmp2 < sqrt(DBL_MIN / DBL_EPSILON)) {
            return;
        }
        if (offdig + offdig2 >= relcond) {
            return;
        }
        tmp = tmp2;
        offdig = offdig2;
    }

    *info = 0;
}
