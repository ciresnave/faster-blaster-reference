extern void cblas_dgemm_compute(int order, int transa, int transb, int m, int n, int k, const double *a, int lda,
                                const double *b, int ldb, double beta, double *c, int ldc);

#define CBLAS_GEMM_COMPUTE_FN cblas_dgemm_compute
#define CBLAS_GEMM_COMPUTE_LABEL "cblas_dgemm_compute"
#define CBLAS_GEMM_COMPUTE_TYPE double
#define CBLAS_GEMM_COMPUTE_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define CBLAS_GEMM_COMPUTE_ASSERT_IEEE_EQ(actual, expected, label)                                                     \
    ASSERT_TRUE(ieee_equal_double((actual), (expected), 1.0e-12), (label))

#include "cblas_gemm_compute_real_test_template.h"
