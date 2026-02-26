float slangb_(char *norm, char *uplo, int *n, float *a, int *lda) {
    return 0.0f;
}

/* slangb: no-underscore C alias for Fortran-convention slangb_ */
float slangb(char *norm, char *uplo, int *n, float *a, int *lda) {
    return slangb_(norm, uplo, n, a, lda);
}
