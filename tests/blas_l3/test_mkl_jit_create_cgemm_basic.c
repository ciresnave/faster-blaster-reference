#include "../test_common.h"
extern int mkl_jit_create_cgemm(void **jitter, char transa, char transb, int m, int n, int k, float _Complex alpha,
                                int lda, int ldb, float _Complex beta, int ldc);
extern void *mkl_jit_get_cgemm_ptr(void *jitter);
extern void mkl_jit_destroy(void *jitter);

typedef void (*jit_cgemm_kernel_t)(void *jitter, const float _Complex *a, const float _Complex *b, float _Complex *c);

static float _Complex jit_create_make(float real, float imag) {
    float _Complex value = 0.0F;
    __real__ value = real;
    __imag__ value = imag;
    return value;
}

#define JIT_CREATE_COMPLEX_FN mkl_jit_create_cgemm
#define JIT_CREATE_COMPLEX_GET_PTR_FN mkl_jit_get_cgemm_ptr
#define JIT_CREATE_COMPLEX_DESTROY_FN mkl_jit_destroy
#define JIT_CREATE_COMPLEX_LABEL "mkl_jit_create_cgemm"
#define JIT_CREATE_COMPLEX_TYPE float _Complex
#define JIT_CREATE_COMPLEX_KERNEL_TYPE jit_cgemm_kernel_t
#define JIT_CREATE_COMPLEX_MAKE(real, imag) jit_create_make((real), (imag))
#define JIT_CREATE_COMPLEX_REAL_PART(value) crealf(value)
#define JIT_CREATE_COMPLEX_IMAG_PART(value) cimagf(value)
#define JIT_CREATE_COMPLEX_ASSERT_PART(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))
#define JIT_CREATE_COMPLEX_IEEE_COMPARE(actual, expected, count, label)                                                \
    ASSERT_TRUE(compare_complex_float_array_ieee((actual), (expected), (count), 0.0F), (label))

#include "jit_create_complex_test_template.h"
