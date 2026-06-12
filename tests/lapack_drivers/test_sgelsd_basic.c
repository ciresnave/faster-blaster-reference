#include "../test_common.h"
#include <blas_reference.h>

#define GELSD_LABEL "sgelsd"
#define GELSD_TYPE float
#define GELSD_REAL_TYPE float
#define GELSD_VALUE(real_part, imag_part) ((float)(real_part))
#define GELSD_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))
#define GELSD_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))
#define GELSD_LWORK_FROM_QUERY(entry) ((int)ceilf((entry)))
#define GELSD_CALL(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, work, lwork, iwork, info)                               \
    sgelsd_((m), (n), (nrhs), (a), (lda), (b), (ldb), (s), (rcond), (rank), (work), (lwork), (iwork), (info))

#include "gelsd_real_test_template.h"
