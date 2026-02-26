double dlantb_(char *norm, char *uplo, int *n, double *a, int *lda) {
    return 0.0;
}

/* dlantb: no-underscore C alias for Fortran-convention dlantb_ */
double dlantb(char *norm, char *uplo, int *n, double *a, int *lda) {
    return dlantb_(norm, uplo, n, a, lda);
}
