#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_zgelsd_value(double real_part, double imag_part) {
    double _Complex value = 0.0;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static double zgelsd_query_value(double _Complex value) {
    return __real__ value;
}

static void assert_zgelsd_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(__real__ actual, __real__ expected, 1.0e-12, label);
    ASSERT_EQ_DBL(__imag__ actual, __imag__ expected, 1.0e-12, label);
}

#define GELSD_LABEL "zgelsd"
#define GELSD_OP_ID 260
#define GELSD_DTYPE_ID 3
#define GELSD_TYPE double _Complex
#define GELSD_REAL_TYPE double
#define GELSD_VALUE(real_part, imag_part) make_zgelsd_value((double)(real_part), (double)(imag_part))
#define GELSD_ASSERT_EQ(actual, expected, label) assert_zgelsd_eq((actual), (expected), (label))
#define GELSD_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define GELSD_LWORK_FROM_QUERY(entry) ((int)ceil(zgelsd_query_value((entry))))
#define GELSD_RWORK_FROM_QUERY(entry) ((int)ceil((entry)))
#define GELSD_SVD_CALL(jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, rwork, info)                 \
    zgesvd_((jobu), (jobvt), (m), (n), (a), (lda), (s), (u), (ldu), (vt), (ldvt), (work), (lwork), (rwork), (info))
#define GELSD_CALL(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, work, lwork, rwork, iwork, info)                        \
    zgelsd_((m), (n), (nrhs), (a), (lda), (b), (ldb), (s), (rcond), (rank), (work), (lwork), (rwork), (iwork), (info))

#include "gelsd_complex_test_template.h"
