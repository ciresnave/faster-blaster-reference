/* Find position of largest diagonal element in triangular matrix */
LAPACK_AUX void clarrl_(int *n, float *d, int *dld, int *index, float *wl,
                           float *wu, int *iblock, int *isplit, int *m,
                           float *w, float *werr, float *wgap, int *ienv,
                           float *pivmin, float *wiggle, float *mingap,
                           float *scale, float *atoli, int *ioff, int *gers,
                           float *sdiam) {
  // Simplified version - just find largest diagonal element
  int imax = 0;
  float amax = (d[0] > 0) ? d[0] : -d[0];

  for (int i = 1; i < *n; i++) {
    float mag = (d[i * (*dld)] > 0) ? d[i * (*dld)] : -d[i * (*dld)];
    if (mag > amax) {
      amax = mag;
      imax = i;
    }
  }

  *index = imax + 1; // FORTRAN indexing
}

LAPACK_AUX void zlarrl_(int *n, double *d, int *dld, int *index, double *wl,
                           double *wu, int *iblock, int *isplit, int *m,
                           double *w, double *werr, double *wgap, int *ienv,
                           double *pivmin, double *wiggle, double *mingap,
                           double *scale, double *atoli, int *ioff, int *gers,
                           double *sdiam) {
  int imax = 0;
  double amax = (d[0] > 0) ? d[0] : -d[0];

  for (int i = 1; i < *n; i++) {
    double mag = (d[i * (*dld)] > 0) ? d[i * (*dld)] : -d[i * (*dld)];
    if (mag > amax) {
      amax = mag;
      imax = i;
    }
  }

  *index = imax + 1;
}

LAPACK_AUX void slarrl_(int *n, float *d, int *dld, int *index, float *wl,
                           float *wu, int *iblock, int *isplit, int *m,
                           float *w, float *werr, float *wgap, int *ienv,
                           float *pivmin, float *wiggle, float *mingap,
                           float *scale, float *atoli, int *ioff, int *gers,
                           float *sdiam) {
  int imax = 0;
  float amax = (d[0] > 0) ? d[0] : -d[0];

  for (int i = 1; i < *n; i++) {
    float mag = (d[i * (*dld)] > 0) ? d[i * (*dld)] : -d[i * (*dld)];
    if (mag > amax) {
      amax = mag;
      imax = i;
    }
  }

  *index = imax + 1;
}

LAPACK_AUX void dlarrl_(int *n, double *d, int *dld, int *index, double *wl,
                           double *wu, int *iblock, int *isplit, int *m,
                           double *w, double *werr, double *wgap, int *ienv,
                           double *pivmin, double *wiggle, double *mingap,
                           double *scale, double *atoli, int *ioff, int *gers,
                           double *sdiam) {
  int imax = 0;
  double amax = (d[0] > 0) ? d[0] : -d[0];

  for (int i = 1; i < *n; i++) {
    double mag = (d[i * (*dld)] > 0) ? d[i * (*dld)] : -d[i * (*dld)];
    if (mag > amax) {
      amax = mag;
      imax = i;
    }
  }

  *index = imax + 1;
}



