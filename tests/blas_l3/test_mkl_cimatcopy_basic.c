extern void mkl_cimatcopy(char ordering, char trans, int rows, int cols, float _Complex alpha, float _Complex *ab,
                          int lda, int ldb);

static float _Complex mkl_imatcopy_make(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

#define IMATCOPY_FN mkl_cimatcopy
#define IMATCOPY_LABEL "mkl_cimatcopy"
#define IMATCOPY_COMPLEX_TYPE float _Complex
#define IMATCOPY_MAKE(real, imag) mkl_imatcopy_make((real), (imag))
#define IMATCOPY_REAL_PART(value) (__real__(value))
#define IMATCOPY_IMAG_PART(value) (__imag__(value))
#define IMATCOPY_ASSERT_PART(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "imatcopy_complex_test_template.h"
