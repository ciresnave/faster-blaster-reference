extern void mkl_comatcopy_batch(char ordering, char trans, int rows, int cols, float _Complex alpha,
                                const float _Complex *a, int lda, float _Complex *b, int ldb, int batch_size);

static float _Complex mkl_omatcopy_batch_make(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

#define OMATCOPY_BATCH_FN mkl_comatcopy_batch
#define OMATCOPY_BATCH_LABEL "mkl_comatcopy_batch"
#define OMATCOPY_BATCH_COMPLEX_TYPE float _Complex
#define OMATCOPY_BATCH_MAKE(real, imag) mkl_omatcopy_batch_make((real), (imag))
#define OMATCOPY_BATCH_REAL_PART(value) (__real__(value))
#define OMATCOPY_BATCH_IMAG_PART(value) (__imag__(value))
#define OMATCOPY_BATCH_ASSERT_PART(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "omatcopy_batch_complex_test_template.h"
