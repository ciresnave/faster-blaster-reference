extern void mkl_zomatadd(char ordering, char transa, char transb, int rows, int cols, double _Complex alpha,
                         const double _Complex *a, int lda, double _Complex beta, const double _Complex *b, int ldb,
                         double _Complex *c, int ldc);

static double _Complex mkl_omatadd_make(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

#define OMATADD_FN mkl_zomatadd
#define OMATADD_LABEL "mkl_zomatadd"
#define OMATADD_COMPLEX_TYPE double _Complex
#define OMATADD_MAKE(real, imag) mkl_omatadd_make((real), (imag))
#define OMATADD_REAL_PART(value) (__real__(value))
#define OMATADD_IMAG_PART(value) (__imag__(value))
#define OMATADD_ASSERT_PART(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "omatadd_complex_test_template.h"
