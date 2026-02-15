/* slaru - Generate uniform random number in [0,1) using linear congruential
 * generator */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void slaru_(int *iseed, float *x) {
  if (!iseed || !x)
    return;

  // Linear congruential generator: seed = (a*seed) mod m
  // Using MINSTD: a=16807, m=2^31-1
  if (iseed[0] <= 0)
    iseed[0] = 1;

  long long seed = (long long)iseed[0];
  seed = (seed * 16807LL) % 2147483647LL;
  iseed[0] = (int)seed;

  *x = (float)seed / 2147483647.0f;
}


