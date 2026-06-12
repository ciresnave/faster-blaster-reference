extern void zgemm_pack(const char *identifier, const char *trans, const int *mm, const int *nn, const int *kk,
                       const double _Complex *alpha, const double _Complex *src, const int *pld, double _Complex *dest);

static double _Complex gemm_pack_make(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

#define GEMM_PACK_FN zgemm_pack
#define GEMM_PACK_LABEL "zgemm_pack"
#define GEMM_PACK_COMPLEX_TYPE double _Complex
#define GEMM_PACK_COMPLEX_MAKE(real, imag) gemm_pack_make((real), (imag))
#define GEMM_PACK_REAL_PART(value) (__real__(value))
#define GEMM_PACK_IMAG_PART(value) (__imag__(value))
#define GEMM_PACK_ASSERT_PART(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define GEMM_PACK_ASSERT_COMPLEX_IEEE_EQ(actual, expected, label)                                                      \
    ASSERT_TRUE(ieee_equal_complex_double((actual), (expected), 1.0e-12), (label))

#include "gemm_pack_complex_test_template.h"
