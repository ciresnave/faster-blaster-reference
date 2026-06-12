extern void cblas_sgemm_compute(int order, int transa, int transb, int m, int n, int k, const float *a, int lda,
                                const float *b, int ldb, float beta, float *c, int ldc);

#define CBLAS_GEMM_COMPUTE_FN cblas_sgemm_compute
#define CBLAS_GEMM_COMPUTE_LABEL "cblas_sgemm_compute"
#define CBLAS_GEMM_COMPUTE_TYPE float
#define CBLAS_GEMM_COMPUTE_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))
#define CBLAS_GEMM_COMPUTE_ASSERT_IEEE_EQ(actual, expected, label)                                                     \
    ASSERT_TRUE(ieee_equal_float((actual), (expected), 1.0e-5F), (label))

#include "cblas_gemm_compute_real_test_template.h"
