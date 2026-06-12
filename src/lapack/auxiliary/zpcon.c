/* zpcon - double complex packed storage condition number estimate */

#include "../../../include/complex_math_builtins.h"
#include "blas_complex.h"
#include <blas_reference.h>
#include <ctype.h>

/* ZPCON estimates the reciprocal of the condition number of a
   double complex Hermitian packed matrix A using the factorization
   A = U*D*U**H or A = L*D*L**H computed by ZHPTRF.
*/
LAPACK_AUX FBR_EXPORT void zpcon_(const char *uplo, const int *n, double _Complex *ap, const int *ipiv,
                                  const double *anorm, double *rcond, const double _Complex *work, const double *rwork,
                                  int *info) {
    const int nn = *n;
    const double anorm_val = *anorm;
    const char uplo_type = (char)toupper((unsigned char)*uplo);

    (void)ipiv;
    (void)work;
    (void)rwork;

    *info = 0;
    if (uplo_type != 'U' && uplo_type != 'L') {
        *info = -1;
        return;
    }
    if (nn < 0) {
        *info = -2;
        return;
    }
    if (anorm_val < 0.0) {
        *info = -5;
        return;
    }

    *rcond = 0.0;
    if (nn == 0) {
        *rcond = 1.0;
        return;
    }
    if (anorm_val == 0.0) {
        return;
    }

    double ainvnm = 0.0;
    for (int k = 0; k < nn; ++k) {
        const int diag_idx = (uplo_type == 'U') ? (((k * (k + 1)) / 2) + k) : (k + ((((2 * nn) - k - 1) * k) / 2));
        const double diag_abs = cabs(ap[diag_idx]);

        if (diag_abs <= 0.0) {
            *rcond = 0.0;
            return;
        }

        const double inv_diag = 1.0 / diag_abs;
        if (inv_diag > ainvnm) {
            ainvnm = inv_diag;
        }
    }

    *rcond = (1.0 / anorm_val) / ainvnm;
    if (*rcond > 1.0) {
        *rcond = 1.0;
    }
}
