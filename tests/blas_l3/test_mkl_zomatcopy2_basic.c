extern void mkl_zomatcopy2(char ordering, char trans, int rows, int cols, double _Complex alpha,
                           const double _Complex *a, int lda, int stridea, double _Complex *b, int ldb, int strideb);

static double _Complex mkl_omatcopy2_make(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

#define OMATCOPY2_FN mkl_zomatcopy2
#define OMATCOPY2_LABEL "mkl_zomatcopy2"
#define OMATCOPY2_COMPLEX_TYPE double _Complex
#define OMATCOPY2_MAKE(real, imag) mkl_omatcopy2_make((real), (imag))
#define OMATCOPY2_REAL_PART(value) (__real__(value))
#define OMATCOPY2_IMAG_PART(value) (__imag__(value))
#define OMATCOPY2_ASSERT_PART(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "omatcopy2_complex_test_template.h"
