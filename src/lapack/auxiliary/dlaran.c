/* dlaran - Generate a random real number from a uniform (0,1) distribution */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT double dlaran_(int *iseed) {
  const int m1 = 494;
  const int m2 = 322;
  const int m3 = 2508;
  const int m4 = 2549;
  const int ipw2 = 4096;
  const double r = 1.0 / (double)ipw2;

  if (!iseed) {
    return 0.0;
  }

  for (;;) {
    int it4 = iseed[3] * m4;
    int it3 = it4 / ipw2;
    it4 -= ipw2 * it3;
    it3 += (iseed[2] * m4) + (iseed[3] * m3);
    int it2 = it3 / ipw2;
    it3 -= ipw2 * it2;
    it2 += (iseed[1] * m4) + (iseed[2] * m3) + (iseed[3] * m2);
    int it1 = it2 / ipw2;
    it2 -= ipw2 * it1;
    it1 += (iseed[0] * m4) + (iseed[1] * m3) + (iseed[2] * m2) + (iseed[3] * m1);
    it1 %= ipw2;

    iseed[0] = it1;
    iseed[1] = it2;
    iseed[2] = it3;
    iseed[3] = it4;

    double rndout = r * ((double)it1 + r * ((double)it2 + r * ((double)it3 + r * (double)it4)));
    if (rndout != 1.0) {
      return rndout;
    }
  }
}