#include "include/complex_math_builtins.h"
#include <stdio.h>
extern void chptrf_(char *uplo, int *n, float _Complex *ap, int *ipiv, int *info);
extern void chptri_(char *uplo, int *n, float _Complex *ap, int *ipiv, float _Complex *work, int *info);
static void print_cf(const char *label, float _Complex z) {
    printf("%s=%0.9f%+0.9fi\n", label, __real__ z, __imag__ z);
}
int main(void) {
    char uplo = 'U';
    int n = 2;
    int info = 0;
    int ipiv[2] = {0, 0};
    float _Complex ap[3] = {
        __builtin_complex(4.0f, 0.0f),
        __builtin_complex(0.25f, 0.25f),
        __builtin_complex(2.5f, 0.0f)
    };
    float _Complex work[2] = {__builtin_complex(0.0f, 0.0f), __builtin_complex(0.0f, 0.0f)};
    chptrf_(&uplo, &n, ap, ipiv, &info);
    printf("factor_info=%d ipiv=[%d,%d]\n", info, ipiv[0], ipiv[1]);
    print_cf("fac_ap0", ap[0]);
    print_cf("fac_ap1", ap[1]);
    print_cf("fac_ap2", ap[2]);
    chptri_(&uplo, &n, ap, ipiv, work, &info);
    printf("inv_info=%d\n", info);
    print_cf("inv_ap0", ap[0]);
    print_cf("inv_ap1", ap[1]);
    print_cf("inv_ap2", ap[2]);
    return 0;
}
