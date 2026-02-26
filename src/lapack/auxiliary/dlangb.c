double dlangb_(char *norm, char *uplo, int *n, double *a, int *lda) {
    return 0.0;
}

/* dlangb: no-underscore C alias for Fortran-convention dlangb_ */
double dlangb(char *norm, char *uplo, int *n, double *a, int *lda) {
    return dlangb_(norm, uplo, n, a, lda);
}
