double dlantp_(char *norm, char *uplo, int *n, double *a, int *lda) {
    return 0.0;
}

/* dlantp: no-underscore C alias for Fortran-convention dlantp_ */
double dlantp(char *norm, char *uplo, int *n, double *a, int *lda) {
    return dlantp_(norm, uplo, n, a, lda);
}
