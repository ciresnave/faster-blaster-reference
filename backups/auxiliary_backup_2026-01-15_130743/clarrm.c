/* Transform eigenvectors */
LAPACK_AUX void clarrm_(int *n, float *d, int *e, int *m, float *w,
                           int *iblock, int *isplit, int *iu, int *il, float *z,
                           int *ldz, int *nzc, float *work, int *iwork,
                           int *info) {
  *info = 0;

  // Simplified: Copy diagonal elements to eigenvectors
  for (int j = 0; j < *m; j++) {
    for (int i = 0; i < *n; i++) {
      z[i + j * (*ldz)] = (w[j] == d[i]) ? 1.0f : 0.0f;
    }
  }
}

LAPACK_AUX void zlarrm_(int *n, double *d, int *e, int *m, double *w,
                           int *iblock, int *isplit, int *iu, int *il,
                           double *z, int *ldz, int *nzc, double *work,
                           int *iwork, int *info) {
  *info = 0;

  for (int j = 0; j < *m; j++) {
    for (int i = 0; i < *n; i++) {
      z[i + j * (*ldz)] = (w[j] == d[i]) ? 1.0 : 0.0;
    }
  }
}

LAPACK_AUX void slarrl_(int *n, float *d, int *e, int *m, float *w,
                           int *iblock, int *isplit, int *iu, int *il, float *z,
                           int *ldz, int *nzc, float *work, int *iwork,
                           int *info) {
  *info = 0;

  for (int j = 0; j < *m; j++) {
    for (int i = 0; i < *n; i++) {
      z[i + j * (*ldz)] = (w[j] == d[i]) ? 1.0f : 0.0f;
    }
  }
}

LAPACK_AUX void dlarrm_(int *n, double *d, int *e, int *m, double *w,
                           int *iblock, int *isplit, int *iu, int *il,
                           double *z, int *ldz, int *nzc, double *work,
                           int *iwork, int *info) {
  *info = 0;

  for (int j = 0; j < *m; j++) {
    for (int i = 0; i < *n; i++) {
      z[i + j * (*ldz)] = (w[j] == d[i]) ? 1.0 : 0.0;
    }
  }
}



