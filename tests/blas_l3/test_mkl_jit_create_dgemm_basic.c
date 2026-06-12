extern int mkl_jit_create_dgemm(void **jitter, char transa, char transb, int m, int n, int k, double alpha, int lda,
                                int ldb, double beta, int ldc);
extern void *mkl_jit_get_dgemm_ptr(void *jitter);
extern void mkl_jit_destroy(void *jitter);

typedef void (*jit_dgemm_kernel_t)(void *jitter, const double *a, const double *b, double *c);

#define JIT_CREATE_FN mkl_jit_create_dgemm
#define JIT_CREATE_GET_PTR_FN mkl_jit_get_dgemm_ptr
#define JIT_CREATE_DESTROY_FN mkl_jit_destroy
#define JIT_CREATE_LABEL "mkl_jit_create_dgemm"
#define JIT_CREATE_VALUE_TYPE double
#define JIT_CREATE_KERNEL_TYPE jit_dgemm_kernel_t
#define JIT_CREATE_ALPHA_ONE 1.0
#define JIT_CREATE_BETA_ZERO 0.0
#define JIT_CREATE_BETA_ONE 1.0
#define JIT_CREATE_TRUE_MIN DBL_TRUE_MIN
#define JIT_CREATE_COMPARE(actual, expected, count, label)                                                             \
    ASSERT_TRUE(compare_double_array((actual), (expected), (count), 1.0e-12), (label))
#define JIT_CREATE_IEEE_COMPARE(actual, expected, count, label)                                                        \
    ASSERT_TRUE(compare_double_array_ieee((actual), (expected), (count), 0.0), (label))

#include "jit_create_real_test_template.h"
