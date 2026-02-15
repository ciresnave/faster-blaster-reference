#include <complex.h>
#include <blas_reference.h>
#include <string.h>
LAPACK_AUX void clarft_(char *direct, char *storev, int *n, int *k, float _Complex *v, int *ldv, float _Complex *tau,
                        float _Complex *t, int *ldt) {
    int nn = *n, kk = *k, ldvv = *ldv, ldtt = *ldt;

    if (kk == 0)
        return;

    for (int i = 0; i < kk; i++) {
        for (int j = 0; j < kk; j++) {
            t[i + j * ldtt] = 0.0f;
        }
        t[i + i * ldtt] = tau[i];
    }
}
