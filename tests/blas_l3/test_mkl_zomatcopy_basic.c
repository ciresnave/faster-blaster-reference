extern void mkl_zomatcopy(char ordering, char trans, int rows, int cols, double _Complex alpha,
                          const double _Complex *a, int lda, double _Complex *b, int ldb);

static double _Complex mkl_omatcopy_make(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

#define OMATCOPY_FN mkl_zomatcopy
#define OMATCOPY_LABEL "mkl_zomatcopy"
#define OMATCOPY_COMPLEX_TYPE double _Complex
#define OMATCOPY_MAKE(real, imag) mkl_omatcopy_make((real), (imag))
#define OMATCOPY_REAL_PART(value) (__real__(value))
#define OMATCOPY_IMAG_PART(value) (__imag__(value))
#define OMATCOPY_ASSERT_PART(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "omatcopy_complex_test_template.h"
