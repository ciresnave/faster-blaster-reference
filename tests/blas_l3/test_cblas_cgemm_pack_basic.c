extern void cblas_cgemm_pack(int order, int identifier, int trans, int m, int n, int k, float _Complex alpha,
                             const float _Complex *src, int pld, float _Complex *dest);

static float _Complex cblas_gemm_pack_make(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

#define CBLAS_GEMM_PACK_FN cblas_cgemm_pack
#define CBLAS_GEMM_PACK_LABEL "cblas_cgemm_pack"
#define CBLAS_GEMM_PACK_COMPLEX_TYPE float _Complex
#define CBLAS_GEMM_PACK_COMPLEX_MAKE(real, imag) cblas_gemm_pack_make((real), (imag))
#define CBLAS_GEMM_PACK_REAL_PART(value) (__real__(value))
#define CBLAS_GEMM_PACK_IMAG_PART(value) (__imag__(value))
#define CBLAS_GEMM_PACK_ASSERT_PART(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "cblas_gemm_pack_complex_test_template.h"
