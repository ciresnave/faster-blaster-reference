extern void *zgemm_ptr(void);
extern void zgemm_compute(const char *transa, const char *transb, const int *m, const int *n, const int *k,
                          const double _Complex *a, const int *lda, const double _Complex *b, const int *ldb,
                          const double _Complex *beta, double _Complex *c, const int *ldc);

static double _Complex ptr_make(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

#define GEMM_PTR_FN zgemm_ptr
#define GEMM_DIRECT_FN zgemm_compute
#define GEMM_PTR_LABEL "zgemm_ptr"
#define GEMM_PTR_COMPLEX_TYPE double _Complex
#define GEMM_PTR_MAKE(real, imag) ptr_make((real), (imag))
#define GEMM_PTR_REAL_PART(value) (__real__(value))
#define GEMM_PTR_IMAG_PART(value) (__imag__(value))
#define GEMM_PTR_ASSERT_PART(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define GEMM_PTR_ASSERT_COMPLEX_IEEE_EQ(actual, expected, label)                                                       \
    ASSERT_TRUE(ieee_equal_complex_double((actual), (expected), 1.0e-12), (label))

#include "gemm_ptr_complex_test_template.h"
