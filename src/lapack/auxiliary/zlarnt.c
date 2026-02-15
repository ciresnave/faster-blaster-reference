#include "blas_complex.h"
#include <blas_reference.h>
/* zlarnt - Generate random double_complex triangular matrix */ #include <math.h>
#include <ctype.h> void                                             \
zlarnt_(char *uplo, char *diag, int *n, double *a, int *lda, int *iseed,       \
        double *work, int *info){                                              \
    if (!a){ *info = -1; return;} if (*n <= 0){ *info = -1; return;} *info =   \
        0;                                                                     \
    int nn = *n, ldaa = *lda; char up = toupper(*uplo);                        \
    char di = toupper(                                                         \
        *diag); // Simple LCG random number generator     unsigned int seed =
                // (iseed) ? (unsigned int)iseed[0] : 12345;          for (int j
                // = 0; j < nn; j++) {         if (up == 'U') {             //
                // Upper triangular             for (int i = 0; i <= j; i++) {
                // int idx = 2*(i + j*ldaa);                 if (i == j && di ==
                // 'U') {                     a[idx] = 1.0; a[idx+1] = 0.0; }
                // else {                     seed = seed * 1103515245 + 12345;
                // a[idx] = (double)((seed / 65536) % 32768) / 32768.0 - 0.5;
                // seed = seed * 1103515245 + 12345; a[idx+1] = (double)((seed /
                // 65536) % 32768) / 32768.0 - 0.5;                 } } for (int
                // i = j+1; i < nn; i++) {                 int idx = 2*(i +
                // j*ldaa);                 a[idx] = 0.0; a[idx+1] = 0.0; } }
                // else {             // Lower triangular             for (int i
                // = 0; i < j; i++) {                 int idx = 2*(i + j*ldaa);
                // a[idx] = 0.0;                 a[idx+1] = 0.0;             }
                // for (int i = j; i < nn; i++) {                 int idx = 2*(i
                // + j*ldaa);                 if (i == j && di == 'U') { a[idx]
                // = 1.0;                     a[idx+1] = 0.0;                 }
                // else {                     seed = seed * 1103515245 + 12345;
                // a[idx] = (double)((seed / 65536) % 32768) / 32768.0 - 0.5;
                // seed = seed * 1103515245 + 12345; a[idx+1] = (double)((seed /
                // 65536) % 32768) / 32768.0 - 0.5;                 } } }     }
                // }


