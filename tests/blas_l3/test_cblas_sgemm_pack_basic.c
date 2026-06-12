extern void cblas_sgemm_pack(int order, int identifier, int trans, int m, int n, int k, float alpha,
                             const float *src, int pld, float *dest);

#define CBLAS_GEMM_PACK_FN cblas_sgemm_pack
#define CBLAS_GEMM_PACK_LABEL "cblas_sgemm_pack"
#define CBLAS_GEMM_PACK_TYPE float
#define CBLAS_GEMM_PACK_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "cblas_gemm_pack_real_test_template.h"
