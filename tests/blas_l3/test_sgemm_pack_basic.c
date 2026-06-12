extern void sgemm_pack(const char *identifier, const char *trans, const int *mm, const int *nn, const int *kk,
                       const float *alpha, const float *src, const int *pld, float *dest);

#define GEMM_PACK_FN sgemm_pack
#define GEMM_PACK_LABEL "sgemm_pack"
#define GEMM_PACK_TYPE float
#define GEMM_PACK_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))
#define GEMM_PACK_ASSERT_IEEE_EQ(actual, expected, label)                                                              \
    ASSERT_TRUE(ieee_equal_float((actual), (expected), 1.0e-5F), (label))

#include "gemm_pack_real_test_template.h"
