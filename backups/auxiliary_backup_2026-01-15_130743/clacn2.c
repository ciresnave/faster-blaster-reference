/* Accurate 1-norm conditioner */
#include "blas_complex.h"
#include <math.h>
#include <stdlib.h>

float magnitude_f(float_complex c) {
  return sqrtf(__real__(c) * __real__(c) + __imag__(c) * __imag__(c));
}
double magnitude_d(double_complex c) {
  return sqrt(__real__(c) * __real__(c) + __imag__(c) * __imag__(c));
}
LAPACK_AUX void clacn2_(int *n, float_complex *v, float_complex *x,
                           float *est, int *kase, int *iseed) {
  static int itry = 0;
  static int est_old = 0;

  if (*kase == 0) {
    for (int i = 0; i < *n; i++) {
      x[i] = (float_complex){1.0f / (float)*n, 0.0f};
    }
    *kase = 1;
    itry = 0;
  } else if (*kase == 1) {
    float nrmv = 0.0f;
    for (int i = 0; i < *n; i++) {
      nrmv += magnitude_f(v[i]);
    }

    if (nrmv > est_old || itry < 2) {
      *est = nrmv;
      est_old = (int)nrmv;
      for (int i = 0; i < *n; i++) {
        int sign = (rand() % 2) ? 1 : -1;
        x[i] = (float_complex){(float)sign / (float)*n, 0.0f};
      }
      *kase = 2;
      itry++;
    } else {
      *kase = 0;
    }
  } else {
    *kase = 0;
  }
}
LAPACK_AUX void zlacn2_(int *n, double_complex *v, double_complex *x,
                           double *est, int *kase, int *iseed) {
  static int itry = 0;
  static int est_old = 0;

  if (*kase == 0) {
    for (int i = 0; i < *n; i++) {
      x[i] = (double_complex){1.0 / (double)*n, 0.0};
    }
    *kase = 1;
    itry = 0;
  } else if (*kase == 1) {
    double nrmv = 0.0;
    for (int i = 0; i < *n; i++) {
      nrmv += magnitude_d(v[i]);
    }

    if (nrmv > est_old || itry < 2) {
      *est = nrmv;
      est_old = (int)nrmv;
      for (int i = 0; i < *n; i++) {
        int sign = (rand() % 2) ? 1 : -1;
        x[i] = (double_complex){(double)sign / (double)*n, 0.0};
      }
      *kase = 2;
      itry++;
    } else {
      *kase = 0;
    }
  } else {
    *kase = 0;
  }
}
LAPACK_AUX void slacn2_(int *n, float *v, float *x, float *est, int *kase,
                           int *iseed) {
  static int itry = 0;
  static int est_old = 0;

  if (*kase == 0) {
    for (int i = 0; i < *n; i++) {
      x[i] = 1.0f / (float)*n;
    }
    *kase = 1;
    itry = 0;
  } else if (*kase == 1) {
    float nrmv = 0.0f;
    for (int i = 0; i < *n; i++) {
      nrmv += fabsf(v[i]);
    }

    if (nrmv > est_old || itry < 2) {
      *est = nrmv;
      est_old = (int)nrmv;
      for (int i = 0; i < *n; i++) {
        int sign = (rand() % 2) ? 1 : -1;
        x[i] = (float)sign / (float)*n;
      }
      *kase = 2;
      itry++;
    } else {
      *kase = 0;
    }
  } else {
    *kase = 0;
  }
}
LAPACK_AUX void dlacn2_(int *n, double *v, double *x, double *est, int *kase,
                           int *iseed) {
  static int itry = 0;
  static int est_old = 0;

  if (*kase == 0) {
    for (int i = 0; i < *n; i++) {
      x[i] = 1.0 / (double)*n;
    }
    *kase = 1;
    itry = 0;
  } else if (*kase == 1) {
    double nrmv = 0.0;
    for (int i = 0; i < *n; i++) {
      nrmv += fabs(v[i]);
    }

    if (nrmv > est_old || itry < 2) {
      *est = nrmv;
      est_old = (int)nrmv;
      for (int i = 0; i < *n; i++) {
        int sign = (rand() % 2) ? 1 : -1;
        x[i] = (double)sign / (double)*n;
      }
      *kase = 2;
      itry++;
    } else {
      *kase = 0;
    }
  } else {
    *kase = 0;
  }
}


