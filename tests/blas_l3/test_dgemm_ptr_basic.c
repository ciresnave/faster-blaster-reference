extern void *dgemm_ptr(void);
extern void dgemm_compute(const char *transa, const char *transb, const int *m, const int *n, const int *k,
                          const double *a, const int *lda, const double *b, const int *ldb, const double *beta,
                          double *c, const int *ldc);

#define GEMM_PTR_FN dgemm_ptr
#define GEMM_DIRECT_FN dgemm_compute
#define GEMM_PTR_LABEL "dgemm_ptr"
#define GEMM_PTR_TYPE double
#define GEMM_PTR_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define GEMM_PTR_ASSERT_IEEE_EQ(actual, expected, label)                                                               \
    ASSERT_TRUE(ieee_equal_double((actual), (expected), 1.0e-12), (label))

#include "gemm_ptr_real_test_template.h"
