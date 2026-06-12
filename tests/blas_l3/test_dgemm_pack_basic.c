extern void dgemm_pack(const char *identifier, const char *trans, const int *mm, const int *nn, const int *kk,
                       const double *alpha, const double *src, const int *pld, double *dest);

#define GEMM_PACK_FN dgemm_pack
#define GEMM_PACK_LABEL "dgemm_pack"
#define GEMM_PACK_TYPE double
#define GEMM_PACK_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define GEMM_PACK_ASSERT_IEEE_EQ(actual, expected, label)                                                              \
    ASSERT_TRUE(ieee_equal_double((actual), (expected), 1.0e-12), (label))

#include "gemm_pack_real_test_template.h"
