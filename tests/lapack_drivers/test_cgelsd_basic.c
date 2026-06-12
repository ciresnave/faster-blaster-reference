#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_cgelsd_value(float real_part, float imag_part) {
    float _Complex value = 0.0F;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static float cgelsd_query_value(float _Complex value) {
    return __real__ value;
}

static void assert_cgelsd_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(__real__ actual, __real__ expected, 1.0e-5F, label);
    ASSERT_EQ_FLT(__imag__ actual, __imag__ expected, 1.0e-5F, label);
}

#define GELSD_LABEL "cgelsd"
#define GELSD_OP_ID 259
#define GELSD_DTYPE_ID 2
#define GELSD_TYPE float _Complex
#define GELSD_REAL_TYPE float
#define GELSD_VALUE(real_part, imag_part) make_cgelsd_value((float)(real_part), (float)(imag_part))
#define GELSD_ASSERT_EQ(actual, expected, label) assert_cgelsd_eq((actual), (expected), (label))
#define GELSD_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))
#define GELSD_LWORK_FROM_QUERY(entry) ((int)ceilf(cgelsd_query_value((entry))))
#define GELSD_RWORK_FROM_QUERY(entry) ((int)ceilf((entry)))
#define GELSD_SVD_CALL(jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, rwork, info)                 \
    cgesvd_((jobu), (jobvt), (m), (n), (a), (lda), (s), (u), (ldu), (vt), (ldvt), (work), (lwork), (rwork), (info))
#define GELSD_CALL(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, work, lwork, rwork, iwork, info)                        \
    cgelsd_((m), (n), (nrhs), (a), (lda), (b), (ldb), (s), (rcond), (rank), (work), (lwork), (rwork), (iwork), (info))

#include "gelsd_complex_test_template.h"
