/* zpcon - double complex packed storage condition number estimate */

#include "../../../include/complex_math_builtins.h"
#include "blas_complex.h"
#include <blas_reference.h>

/* ZPCON estimates the reciprocal of the condition number of a
   double complex Hermitian packed matrix A using the factorization
   A = U*D*U**H or A = L*D*L**H computed by ZHPTRF.

   This is a stub implementation returning rcond = 1.0 (perfectly conditioned).
*/
FBR_EXPORT void zpcon_(char *uplo, int *n, double _Complex *ap, int *ipiv, double *anorm, double *rcond, double _Complex *work,
            double *rwork, int *info) {
    *rcond = 1.0;
    *info = 0;
}
