/* dlatb4 - Generate matrix test data */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlatb4_(int *itype, int *n, int *kl, int *ku, int *norm,
                           int *kmode, double *cndnum, double *dist, int *iseed,
                           double *a, int *lda) {
  if (!cndnum || !dist || !iseed || !a)
    return;
}



