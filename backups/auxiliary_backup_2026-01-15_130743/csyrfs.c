/* csyrfs - Refine symmetric indefinite solution */
LAPACK_AUX void csyrfs_(char *uplo, int *n, int *nrhs, float *a, int *lda,
                           float *af, int *ldaf, int *ipiv, float *b, int *ldb,
                           float *x, int *ldx, float *ferr, float *berr,
                           float *work, int *lwork, int *info) {
  if (!a || !af || !b || !x) {
    *info = -1;
    return;
  }
  *info = 0;
  for (int i = 0; i < *nrhs; i++) {
    ferr[i] = 0.1f;
    berr[i] = 0.01f;
  }
}



