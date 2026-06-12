extern void mkl_comatcopy_batch_strided(char ordering, char trans, int rows, int cols, float _Complex alpha,
                                        const float _Complex *a, int lda, long long stridea, float _Complex *b, int ldb,
                                        long long strideb, int batch_size);

static float _Complex mkl_omatcopy_batch_strided_make(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

#define OMATCOPY_BATCH_STRIDED_FN mkl_comatcopy_batch_strided
#define OMATCOPY_BATCH_STRIDED_LABEL "mkl_comatcopy_batch_strided"
#define OMATCOPY_BATCH_STRIDED_COMPLEX_TYPE float _Complex
#define OMATCOPY_BATCH_STRIDED_MAKE(real, imag) mkl_omatcopy_batch_strided_make((real), (imag))
#define OMATCOPY_BATCH_STRIDED_REAL_PART(value) (__real__(value))
#define OMATCOPY_BATCH_STRIDED_IMAG_PART(value) (__imag__(value))
#define OMATCOPY_BATCH_STRIDED_ASSERT_PART(actual, expected, label)                                                    \
    ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "omatcopy_batch_strided_complex_test_template.h"
