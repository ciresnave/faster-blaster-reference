/* zlannb - Compute norm of general double complex band matrix */
#include "../../../include/complex_math_builtins.h"
#include "blas_complex.h"
#include <blas_reference.h>

static char fb_ascii_upper(char ch) {
    if (ch >= 'a' && ch <= 'z') {
        return (char)(ch - ('a' - 'A'));
    }
    return ch;
}

LAPACK_AUX FBR_EXPORT double zlannb_(const char *norm, const int *n, const int *k, const double _Complex *ab,
                                     const int *ldab, const double *work) {
    if (!norm || !n || !k || !ab || !ldab) {
        return 0.0;
    }

    const int nn = *n;
    const int bandwidth = *k;
    const int ld = *ldab;
    const char ntype = fb_ascii_upper(*norm);
    double value = 0.0;

    (void)work;

    if (ntype == 'M') {
        for (int j = 0; j < nn; ++j) {
            for (int i = 0; i <= bandwidth; ++i) {
                const double mag = cabs(ab[i + (j * ld)]);
                if (mag > value) {
                    value = mag;
                }
            }
        }
    } else if (ntype == 'O' || ntype == '1' || ntype == 'I') {
        for (int j = 0; j < nn; ++j) {
            double sum = 0.0;
            for (int i = 0; i <= bandwidth; ++i) {
                sum += cabs(ab[i + (j * ld)]);
            }
            if (sum > value) {
                value = sum;
            }
        }
    } else if (ntype == 'F' || ntype == 'E') {
        for (int j = 0; j < nn; ++j) {
            for (int i = 0; i <= bandwidth; ++i) {
                const double mag = cabs(ab[i + (j * ld)]);
                value += mag * mag;
            }
        }
        value = sqrt(value);
    }

    return value;
}
