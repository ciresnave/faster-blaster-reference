extern int mkl_jit_create_sgemm(void **jitter, char transa, char transb, int m, int n, int k, float alpha, int lda,
                                int ldb, float beta, int ldc);
extern void *mkl_jit_get_sgemm_ptr(void *jitter);
extern void mkl_jit_destroy(void *jitter);

typedef void (*jit_sgemm_kernel_t)(void *jitter, const float *a, const float *b, float *c);

#define JIT_CREATE_FN mkl_jit_create_sgemm
#define JIT_CREATE_GET_PTR_FN mkl_jit_get_sgemm_ptr
#define JIT_CREATE_DESTROY_FN mkl_jit_destroy
#define JIT_CREATE_LABEL "mkl_jit_create_sgemm"
#define JIT_CREATE_VALUE_TYPE float
#define JIT_CREATE_KERNEL_TYPE jit_sgemm_kernel_t
#define JIT_CREATE_ALPHA_ONE 1.0F
#define JIT_CREATE_BETA_ZERO 0.0F
#define JIT_CREATE_BETA_ONE 1.0F
#define JIT_CREATE_TRUE_MIN FLT_TRUE_MIN
#define JIT_CREATE_COMPARE(actual, expected, count, label)                                                             \
    ASSERT_TRUE(compare_float_array((actual), (expected), (count), 1.0e-5F), (label))
#define JIT_CREATE_IEEE_COMPARE(actual, expected, count, label)                                                        \
    ASSERT_TRUE(compare_float_array_ieee((actual), (expected), (count), 0.0F), (label))

#include "jit_create_real_test_template.h"
