extern void *sgemm_ptr(void);
extern void sgemm_compute(const char *transa, const char *transb, const int *m, const int *n, const int *k,
                          const float *a, const int *lda, const float *b, const int *ldb, const float *beta, float *c,
                          const int *ldc);

#define GEMM_PTR_FN sgemm_ptr
#define GEMM_DIRECT_FN sgemm_compute
#define GEMM_PTR_LABEL "sgemm_ptr"
#define GEMM_PTR_TYPE float
#define GEMM_PTR_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))
#define GEMM_PTR_ASSERT_IEEE_EQ(actual, expected, label)                                                               \
    ASSERT_TRUE(ieee_equal_float((actual), (expected), 1.0e-5F), (label))

#include "gemm_ptr_real_test_template.h"
