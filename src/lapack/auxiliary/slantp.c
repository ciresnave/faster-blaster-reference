float slantp_(char *norm, char *uplo, int *n, float *a, int *lda) {
    return 0.0f;
}

/* slantp: no-underscore C alias for Fortran-convention slantp_ */
float slantp(char *norm, char *uplo, int *n, float *a, int *lda) {
    return slantp_(norm, uplo, n, a, lda);
}
