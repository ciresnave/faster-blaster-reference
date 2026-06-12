extern void mkl_comatadd(char ordering, char transa, char transb, int rows, int cols, float _Complex alpha,
                         const float _Complex *a, int lda, float _Complex beta, const float _Complex *b, int ldb,
                         float _Complex *c, int ldc);

static float _Complex mkl_omatadd_make(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

#define OMATADD_FN mkl_comatadd
#define OMATADD_LABEL "mkl_comatadd"
#define OMATADD_COMPLEX_TYPE float _Complex
#define OMATADD_MAKE(real, imag) mkl_omatadd_make((real), (imag))
#define OMATADD_REAL_PART(value) (__real__(value))
#define OMATADD_IMAG_PART(value) (__imag__(value))
#define OMATADD_ASSERT_PART(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "omatadd_complex_test_template.h"
