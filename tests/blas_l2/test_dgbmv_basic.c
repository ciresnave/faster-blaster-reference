#define GBMV_REAL_TYPE double
#define GBMV_REAL_LITERAL(value) ((double)(value))
#define GBMV_REAL_ASSERT_EQ(actual, expected, tol, label) ASSERT_EQ_DBL(actual, expected, tol, label)
#define GBMV_REAL_ASSERT_IEEE_EQ(actual, expected, label) ASSERT_TRUE(ieee_equal_double(actual, expected, 0.0), label)
#define GBMV_REAL_TOL ((double)1.0e-12)
#define GBMV_REAL_CBLAS cblas_dgbmv
#define GBMV_REAL_SUITE_NAME "DGBMV basic"
#define GBMV_REAL_SUMMARY_NAME "dgbmv basic"
#define GBMV_REAL_LABEL "cblas_dgbmv"

/* analyzer anchor: cblas_dgbmv( */

#include "gbmv_real_test_template.h"
