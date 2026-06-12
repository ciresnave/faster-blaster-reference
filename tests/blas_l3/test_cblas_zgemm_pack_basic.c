extern void cblas_zgemm_pack(int order, int identifier, int trans, int m, int n, int k, double _Complex alpha,
                             const double _Complex *src, int pld, double _Complex *dest);

static double _Complex cblas_gemm_pack_make(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

#define CBLAS_GEMM_PACK_FN cblas_zgemm_pack
#define CBLAS_GEMM_PACK_LABEL "cblas_zgemm_pack"
#define CBLAS_GEMM_PACK_COMPLEX_TYPE double _Complex
#define CBLAS_GEMM_PACK_COMPLEX_MAKE(real, imag) cblas_gemm_pack_make((real), (imag))
#define CBLAS_GEMM_PACK_REAL_PART(value) (__real__(value))
#define CBLAS_GEMM_PACK_IMAG_PART(value) (__imag__(value))
#define CBLAS_GEMM_PACK_ASSERT_PART(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "cblas_gemm_pack_complex_test_template.h"
