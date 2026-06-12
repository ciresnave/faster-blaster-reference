extern void *cgemm_ptr(void);
extern void cgemm_compute(const char *transa, const char *transb, const int *m, const int *n, const int *k,
                          const float _Complex *a, const int *lda, const float _Complex *b, const int *ldb,
                          const float _Complex *beta, float _Complex *c, const int *ldc);

static float _Complex ptr_make(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

#define GEMM_PTR_FN cgemm_ptr
#define GEMM_DIRECT_FN cgemm_compute
#define GEMM_PTR_LABEL "cgemm_ptr"
#define GEMM_PTR_COMPLEX_TYPE float _Complex
#define GEMM_PTR_MAKE(real, imag) ptr_make((real), (imag))
#define GEMM_PTR_REAL_PART(value) (__real__(value))
#define GEMM_PTR_IMAG_PART(value) (__imag__(value))
#define GEMM_PTR_ASSERT_PART(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))
#define GEMM_PTR_ASSERT_COMPLEX_IEEE_EQ(actual, expected, label)                                                       \
    ASSERT_TRUE(ieee_equal_complex_float((actual), (expected), 1.0e-5F), (label))

#include "gemm_ptr_complex_test_template.h"
