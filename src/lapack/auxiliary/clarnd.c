/* clarnd - Generate a random complex number from a uniform or normal distribution */
#include "blas_complex.h"
#include <blas_reference.h>

#include <math.h>

extern float slarnd_(int *idist, int *iseed);

LAPACK_AUX FBR_EXPORT float_complex clarnd_(int *idist, int *iseed) {
  int uniform_idist = 1;
  const float two_pi = 6.2831853071795864769F;

  if (!idist || !iseed) {
    return csetf(0.0F, 0.0F);
  }

  const float t1 = slarnd_(&uniform_idist, iseed);
  const float t2 = slarnd_(&uniform_idist, iseed);

  if (*idist == 1) {
    return csetf(t1, t2);
  }
  if (*idist == 2) {
    return csetf((2.0F * t1) - 1.0F, (2.0F * t2) - 1.0F);
  }
  if (*idist == 3) {
    const float radius = sqrtf(-2.0F * logf(t1));
    const float angle = two_pi * t2;
    return csetf(radius * cosf(angle), radius * sinf(angle));
  }
  if (*idist == 4) {
    const float radius = sqrtf(t1);
    const float angle = two_pi * t2;
    return csetf(radius * cosf(angle), radius * sinf(angle));
  }
  if (*idist == 5) {
    const float angle = two_pi * t2;
    return csetf(cosf(angle), sinf(angle));
  }
  return csetf(0.0F, 0.0F);
}