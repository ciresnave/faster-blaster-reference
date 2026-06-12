extern void mkl_zimatcopy(char ordering, char trans, int rows, int cols, double _Complex alpha, double _Complex *ab,
                          int lda, int ldb);

static double _Complex mkl_imatcopy_make(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

#define IMATCOPY_FN mkl_zimatcopy
#define IMATCOPY_LABEL "mkl_zimatcopy"
#define IMATCOPY_COMPLEX_TYPE double _Complex
#define IMATCOPY_MAKE(real, imag) mkl_imatcopy_make((real), (imag))
#define IMATCOPY_REAL_PART(value) (__real__(value))
#define IMATCOPY_IMAG_PART(value) (__imag__(value))
#define IMATCOPY_ASSERT_PART(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "imatcopy_complex_test_template.h"
