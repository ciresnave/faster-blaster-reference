extern void cblas_zgemm_compute(int order, int transa, int transb, int m, int n, int k, const double _Complex *a,
                                int lda, const double _Complex *b, int ldb, double _Complex beta, double _Complex *c,
                                int ldc);

static double _Complex compute_make(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

#define CBLAS_GEMM_COMPUTE_FN cblas_zgemm_compute
#define CBLAS_GEMM_COMPUTE_LABEL "cblas_zgemm_compute"
#define CBLAS_GEMM_COMPUTE_COMPLEX_TYPE double _Complex
#define CBLAS_GEMM_COMPUTE_MAKE(real, imag) compute_make((real), (imag))
#define CBLAS_GEMM_COMPUTE_REAL_PART(value) (__real__(value))
#define CBLAS_GEMM_COMPUTE_IMAG_PART(value) (__imag__(value))
#define CBLAS_GEMM_COMPUTE_ASSERT_PART(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define CBLAS_GEMM_COMPUTE_ASSERT_COMPLEX_IEEE_EQ(actual, expected, label)                                             \
    ASSERT_TRUE(ieee_equal_complex_double((actual), (expected), 1.0e-12), (label))

#include "cblas_gemm_compute_complex_test_template.h"
