#include "../test_common.h"
extern int mkl_jit_create_zgemm(void **jitter, char transa, char transb, int m, int n, int k, double _Complex alpha,
                                int lda, int ldb, double _Complex beta, int ldc);
extern void *mkl_jit_get_zgemm_ptr(void *jitter);
extern void mkl_jit_destroy(void *jitter);

typedef void (*jit_zgemm_kernel_t)(void *jitter, const double _Complex *a, const double _Complex *b,
                                   double _Complex *c);

static double _Complex jit_create_make(double real, double imag) {
    double _Complex value = 0.0;
    __real__ value = real;
    __imag__ value = imag;
    return value;
}

#define JIT_CREATE_COMPLEX_FN mkl_jit_create_zgemm
#define JIT_CREATE_COMPLEX_GET_PTR_FN mkl_jit_get_zgemm_ptr
#define JIT_CREATE_COMPLEX_DESTROY_FN mkl_jit_destroy
#define JIT_CREATE_COMPLEX_LABEL "mkl_jit_create_zgemm"
#define JIT_CREATE_COMPLEX_TYPE double _Complex
#define JIT_CREATE_COMPLEX_KERNEL_TYPE jit_zgemm_kernel_t
#define JIT_CREATE_COMPLEX_MAKE(real, imag) jit_create_make((real), (imag))
#define JIT_CREATE_COMPLEX_REAL_PART(value) creal(value)
#define JIT_CREATE_COMPLEX_IMAG_PART(value) cimag(value)
#define JIT_CREATE_COMPLEX_ASSERT_PART(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define JIT_CREATE_COMPLEX_IEEE_COMPARE(actual, expected, count, label)                                                \
    ASSERT_TRUE(compare_complex_double_array_ieee((actual), (expected), (count), 0.0), (label))

#include "jit_create_complex_test_template.h"
