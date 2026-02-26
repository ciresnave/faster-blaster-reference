float slantb_(char *norm, char *uplo, int *n, float *a, int *lda) {
    return 0.0f;
}

/* slantb: no-underscore C alias for Fortran-convention slantb_ */
float slantb(char *norm, char *uplo, int *n, float *a, int *lda) {
    return slantb_(norm, uplo, n, a, lda);
}
