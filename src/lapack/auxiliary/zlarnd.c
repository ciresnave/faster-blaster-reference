/* zlarnd - Generate a random complex number from a uniform or normal distribution */
#include "blas_complex.h"
#include <blas_reference.h>

#include <math.h>

extern double dlarnd_(int *idist, int *iseed);

LAPACK_AUX FBR_EXPORT double_complex zlarnd_(int *idist, int *iseed) {
  int uniform_idist = 1;
  const double two_pi = 6.28318530717958647692528676655900576839;

  if (!idist || !iseed) {
    return cset(0.0, 0.0);
  }

  const double t1 = dlarnd_(&uniform_idist, iseed);
  const double t2 = dlarnd_(&uniform_idist, iseed);

  if (*idist == 1) {
    return cset(t1, t2);
  }
  if (*idist == 2) {
    return cset((2.0 * t1) - 1.0, (2.0 * t2) - 1.0);
  }
  if (*idist == 3) {
    const double radius = sqrt(-2.0 * log(t1));
    const double angle = two_pi * t2;
    return cset(radius * cos(angle), radius * sin(angle));
  }
  if (*idist == 4) {
    const double radius = sqrt(t1);
    const double angle = two_pi * t2;
    return cset(radius * cos(angle), radius * sin(angle));
  }
  if (*idist == 5) {
    const double angle = two_pi * t2;
    return cset(cos(angle), sin(angle));
  }
  return cset(0.0, 0.0);
}