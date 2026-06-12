extern void mkl_zimatcopy_batch_strided(char ordering, char trans, int rows, int cols, double _Complex alpha,
                                        double _Complex *ab, int lda, int ldb, long long stride_ab, int batch_size);

static double _Complex mkl_imatcopy_batch_strided_make(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

#define IMATCOPY_BATCH_STRIDED_FN mkl_zimatcopy_batch_strided
#define IMATCOPY_BATCH_STRIDED_LABEL "mkl_zimatcopy_batch_strided"
#define IMATCOPY_BATCH_STRIDED_COMPLEX_TYPE double _Complex
#define IMATCOPY_BATCH_STRIDED_MAKE(real, imag) mkl_imatcopy_batch_strided_make((real), (imag))
#define IMATCOPY_BATCH_STRIDED_REAL_PART(value) (__real__(value))
#define IMATCOPY_BATCH_STRIDED_IMAG_PART(value) (__imag__(value))
#define IMATCOPY_BATCH_STRIDED_ASSERT_PART(actual, expected, label)                                                    \
    ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "imatcopy_batch_strided_complex_test_template.h"
