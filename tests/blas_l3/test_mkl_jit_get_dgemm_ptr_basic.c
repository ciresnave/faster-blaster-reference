extern int mkl_jit_create_dgemm(void **jitter, char transa, char transb, int m, int n, int k, double alpha, int lda,
                                int ldb, double beta, int ldc);
extern void *mkl_jit_get_dgemm_ptr(void *jitter);
extern void mkl_jit_destroy(void *jitter);

typedef void (*jit_dgemm_kernel_t)(void *jitter, const double *a, const double *b, double *c);

#define JIT_GET_PTR_CREATE_FN mkl_jit_create_dgemm
#define JIT_GET_PTR_FN mkl_jit_get_dgemm_ptr
#define JIT_GET_PTR_DESTROY_FN mkl_jit_destroy
#define JIT_GET_PTR_LABEL "mkl_jit_get_dgemm_ptr"
#define JIT_GET_PTR_VALUE_TYPE double
#define JIT_GET_PTR_KERNEL_TYPE jit_dgemm_kernel_t
#define JIT_GET_PTR_ALPHA_ONE 1.0
#define JIT_GET_PTR_BETA_ZERO 0.0
#define JIT_GET_PTR_BETA_ONE 1.0
#define JIT_GET_PTR_COMPARE(actual, expected, count, label)                                                            \
    ASSERT_TRUE(compare_double_array((actual), (expected), (count), 1.0e-12), (label))

#include "jit_get_ptr_real_test_template.h"
