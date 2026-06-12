extern void mkl_comatcopy(char ordering, char trans, int rows, int cols, float _Complex alpha, const float _Complex *a,
                          int lda, float _Complex *b, int ldb);

static float _Complex mkl_omatcopy_make(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

#define OMATCOPY_FN mkl_comatcopy
#define OMATCOPY_LABEL "mkl_comatcopy"
#define OMATCOPY_COMPLEX_TYPE float _Complex
#define OMATCOPY_MAKE(real, imag) mkl_omatcopy_make((real), (imag))
#define OMATCOPY_REAL_PART(value) (__real__(value))
#define OMATCOPY_IMAG_PART(value) (__imag__(value))
#define OMATCOPY_ASSERT_PART(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "omatcopy_complex_test_template.h"
