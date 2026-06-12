/* cprec - Complex single-precision refinement estimate */
#include <blas_reference.h>
#include <float.h>


LAPACK_AUX FBR_EXPORT void cprec_(const float *anorm, const float *bnorm, const float *xnorm, float *prec) {
    float eps = FLT_EPSILON;

    if (!anorm || !bnorm || !xnorm || !prec) {
        return;
    }

    if (*anorm == 0.0F || *xnorm == 0.0F) {
        *prec = eps;
        return;
    }

    if (*bnorm > 0.0F) {
        float numerator = eps * ((*anorm * *xnorm) + *bnorm);
        *prec = numerator / *bnorm;
    } else {
        *prec = eps;
    }
}
