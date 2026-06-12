/* zprec - Complex double-precision refinement estimate */
#include <blas_reference.h>
#include <float.h>


LAPACK_AUX FBR_EXPORT void zprec_(const double *anorm, const double *bnorm, const double *xnorm, double *prec) {
    double eps = DBL_EPSILON;

    if (!anorm || !bnorm || !xnorm || !prec) {
        return;
    }

    if (*anorm == 0.0 || *xnorm == 0.0) {
        *prec = eps;
        return;
    }

    if (*bnorm > 0.0) {
        double numerator = eps * ((*anorm * *xnorm) + *bnorm);
        *prec = numerator / *bnorm;
    } else {
        *prec = eps;
    }
}
