extern void cblas_cgemm_compute(int order, int transa, int transb, int m, int n, int k, const float _Complex *a,
                                int lda, const float _Complex *b, int ldb, float _Complex beta, float _Complex *c,
                                int ldc);

static float _Complex compute_make(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

#define CBLAS_GEMM_COMPUTE_FN cblas_cgemm_compute
#define CBLAS_GEMM_COMPUTE_LABEL "cblas_cgemm_compute"
#define CBLAS_GEMM_COMPUTE_COMPLEX_TYPE float _Complex
#define CBLAS_GEMM_COMPUTE_MAKE(real, imag) compute_make((real), (imag))
#define CBLAS_GEMM_COMPUTE_REAL_PART(value) (__real__(value))
#define CBLAS_GEMM_COMPUTE_IMAG_PART(value) (__imag__(value))
#define CBLAS_GEMM_COMPUTE_ASSERT_PART(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))
#define CBLAS_GEMM_COMPUTE_ASSERT_COMPLEX_IEEE_EQ(actual, expected, label)                                             \
    ASSERT_TRUE(ieee_equal_complex_float((actual), (expected), 1.0e-5F), (label))

#include "cblas_gemm_compute_complex_test_template.h"
