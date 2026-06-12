#include "../test_common.h"
#include <blas_reference.h>

#define GELSD_LABEL "dgelsd"
#define GELSD_TYPE double
#define GELSD_REAL_TYPE double
#define GELSD_VALUE(real_part, imag_part) ((double)(real_part))
#define GELSD_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define GELSD_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define GELSD_LWORK_FROM_QUERY(entry) ((int)ceil((entry)))
#define GELSD_CALL(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, work, lwork, iwork, info)                               \
    dgelsd_((m), (n), (nrhs), (a), (lda), (b), (ldb), (s), (rcond), (rank), (work), (lwork), (iwork), (info))

#include "gelsd_real_test_template.h"
