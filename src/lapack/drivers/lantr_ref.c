#include <math.h>

/* SLANTR, DLANTR, CLANTR, ZLANTR - Triangular matrix norms (stubs) */
float slantr_ref(char norm, char uplo, char diag, int m, int n, const float *a, int lda, float *work) { return 0.0f; }
double dlantr_ref(char norm, char uplo, char diag, int m, int n, const double *a, int lda, double *work) { return 0.0; }
float clantr_ref(char norm, char uplo, char diag, int m, int n, const float _Complex *a, int lda, float *work) { return 0.0f; }
double zlantr_ref(char norm, char uplo, char diag, int m, int n, const double _Complex *a, int lda, double *work) { return 0.0; }
