extern void cblas_dgemm_pack(int order, int identifier, int trans, int m, int n, int k, double alpha,
                             const double *src, int pld, double *dest);

#define CBLAS_GEMM_PACK_FN cblas_dgemm_pack
#define CBLAS_GEMM_PACK_LABEL "cblas_dgemm_pack"
#define CBLAS_GEMM_PACK_TYPE double
#define CBLAS_GEMM_PACK_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "cblas_gemm_pack_real_test_template.h"
