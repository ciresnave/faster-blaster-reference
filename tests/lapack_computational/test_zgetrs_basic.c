#include "../test_common.h"
#include <blas_reference.h>

static void assert_zgetrs_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define GETRS_LABEL "zgetrs_"
#define GETRS_TYPE double _Complex
#define GETRS_MAKE(real_part, imag_part) cset((double)(real_part), (double)(imag_part))
#define GETRS_ASSERT_EQ(actual, expected, label) assert_zgetrs_eq((actual), (expected), (label))
#define GETRS_ADJOINT(value) conj(value)
#define GETRS_ADJOINT_TRANS 'C'
#define GETRF_CALL(m, n, a, lda, ipiv, info) zgetrf_((m), (n), (a), (lda), (ipiv), (info))
#define GETRS_CALL(trans, n, nrhs, a, lda, ipiv, b, ldb, info)                                                         \
    zgetrs_((trans), (n), (nrhs), (a), (lda), (ipiv), (b), (ldb), (info))

#include "getrs_test_template.h"
