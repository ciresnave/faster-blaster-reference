extern void cgemm_pack(const char *identifier, const char *trans, const int *mm, const int *nn, const int *kk,
                       const float _Complex *alpha, const float _Complex *src, const int *pld, float _Complex *dest);

static float _Complex gemm_pack_make(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

#define GEMM_PACK_FN cgemm_pack
#define GEMM_PACK_LABEL "cgemm_pack"
#define GEMM_PACK_COMPLEX_TYPE float _Complex
#define GEMM_PACK_COMPLEX_MAKE(real, imag) gemm_pack_make((real), (imag))
#define GEMM_PACK_REAL_PART(value) (__real__(value))
#define GEMM_PACK_IMAG_PART(value) (__imag__(value))
#define GEMM_PACK_ASSERT_PART(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))
#define GEMM_PACK_ASSERT_COMPLEX_IEEE_EQ(actual, expected, label)                                                      \
    ASSERT_TRUE(ieee_equal_complex_float((actual), (expected), 1.0e-5F), (label))

#include "gemm_pack_complex_test_template.h"
