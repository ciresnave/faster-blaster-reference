extern void mkl_comatcopy2(char ordering, char trans, int rows, int cols, float _Complex alpha, const float _Complex *a,
                           int lda, int stridea, float _Complex *b, int ldb, int strideb);

static float _Complex mkl_omatcopy2_make(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

#define OMATCOPY2_FN mkl_comatcopy2
#define OMATCOPY2_LABEL "mkl_comatcopy2"
#define OMATCOPY2_COMPLEX_TYPE float _Complex
#define OMATCOPY2_MAKE(real, imag) mkl_omatcopy2_make((real), (imag))
#define OMATCOPY2_REAL_PART(value) (__real__(value))
#define OMATCOPY2_IMAG_PART(value) (__imag__(value))
#define OMATCOPY2_ASSERT_PART(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "omatcopy2_complex_test_template.h"
