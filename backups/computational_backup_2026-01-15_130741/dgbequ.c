#include <math.h>

/* Simple band equilibration: row/col max norms */
LAPACK_KERNEL void dgbequ_(const int *m, const int *n, const int *kl, const int *ku,
             const double *ab, const int *ldab, double *r, double *c,
             double *rowcnd, double *colcnd, double *amax, int *info) {
  int mm = *m, nn = *n, klv = *kl, kuv = *ku, ld = *ldab;
  *info = 0;
  *amax = 0.0;
  if (mm < 0) {
    *info = -1;
    return;
  }
  if (nn < 0) {
    *info = -2;
    return;
  }
  if (klv < 0) {
    *info = -3;
    return;
  }
  if (kuv < 0) {
    *info = -4;
    return;
  }
  if (ld < klv + kuv + 1) {
    *info = -6;
    return;
  }
  if (mm == 0 || nn == 0) {
    *rowcnd = 1.0;
    *colcnd = 1.0;
    return;
  }

  for (int i = 0; i < mm; i++)
    r[i] = 0.0;
  for (int j = 0; j < nn; j++)
    c[j] = 0.0;

  for (int j = 0; j < nn; j++) {
    int row_start = (j - kuv > 0) ? (j - kuv) : 0;
    int row_end = (j + klv < mm - 1) ? (j + klv) : (mm - 1);
    for (int i = row_start; i <= row_end; i++) {
      int band_row = kuv + i - j;
      double val = fabs(ab[band_row + j * ld]);
      if (val > r[i])
        r[i] = val;
      if (val > c[j])
        c[j] = val;
      if (val > *amax)
        *amax = val;
    }
  }

  for (int i = 0; i < mm; i++) {
    if (r[i] == 0.0) {
      *info = i + 1;
      return;
    }
  }
  for (int j = 0; j < nn; j++) {
    if (c[j] == 0.0) {
      *info = mm + j + 1;
      return;
    }
  }

  double rmin = r[0], rmax = r[0];
  for (int i = 1; i < mm; i++) {
    if (r[i] < rmin)
      rmin = r[i];
    if (r[i] > rmax)
      rmax = r[i];
  }
  double cmin = c[0], cmax = c[0];
  for (int j = 1; j < nn; j++) {
    if (c[j] < cmin)
      cmin = c[j];
    if (c[j] > cmax)
      cmax = c[j];
  }

  *rowcnd = rmin / rmax;
  *colcnd = cmin / cmax;
}

