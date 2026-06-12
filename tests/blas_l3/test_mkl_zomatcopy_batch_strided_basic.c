extern void mkl_zomatcopy_batch_strided(char ordering, char trans, int rows, int cols, double _Complex alpha,
                                        const double _Complex *a, int lda, long long stridea, double _Complex *b,
                                        int ldb, long long strideb, int batch_size);

static double _Complex mkl_omatcopy_batch_strided_make(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

#define OMATCOPY_BATCH_STRIDED_FN mkl_zomatcopy_batch_strided
#define OMATCOPY_BATCH_STRIDED_LABEL "mkl_zomatcopy_batch_strided"
#define OMATCOPY_BATCH_STRIDED_COMPLEX_TYPE double _Complex
#define OMATCOPY_BATCH_STRIDED_MAKE(real, imag) mkl_omatcopy_batch_strided_make((real), (imag))
#define OMATCOPY_BATCH_STRIDED_REAL_PART(value) (__real__(value))
#define OMATCOPY_BATCH_STRIDED_IMAG_PART(value) (__imag__(value))
#define OMATCOPY_BATCH_STRIDED_ASSERT_PART(actual, expected, label)                                                    \
    ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "omatcopy_batch_strided_complex_test_template.h"
