extern void mkl_zomatcopy_batch(char ordering, char trans, int rows, int cols, double _Complex alpha,
                                const double _Complex *a, int lda, double _Complex *b, int ldb, int batch_size);

static double _Complex mkl_omatcopy_batch_make(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

#define OMATCOPY_BATCH_FN mkl_zomatcopy_batch
#define OMATCOPY_BATCH_LABEL "mkl_zomatcopy_batch"
#define OMATCOPY_BATCH_COMPLEX_TYPE double _Complex
#define OMATCOPY_BATCH_MAKE(real, imag) mkl_omatcopy_batch_make((real), (imag))
#define OMATCOPY_BATCH_REAL_PART(value) (__real__(value))
#define OMATCOPY_BATCH_IMAG_PART(value) (__imag__(value))
#define OMATCOPY_BATCH_ASSERT_PART(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "omatcopy_batch_complex_test_template.h"
