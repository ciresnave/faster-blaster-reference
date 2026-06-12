#define SBMVB_REAL_TYPE double
#define SBMVB_REAL_LITERAL(value) ((double)(value))
#define SBMVB_REAL_ASSERT_EQ(actual, expected, tol, label) ASSERT_EQ_DBL(actual, expected, tol, label)
#define SBMVB_REAL_ASSERT_IEEE_EQ(actual, expected, label) ASSERT_TRUE(ieee_equal_double(actual, expected, 0.0), label)
#define SBMVB_REAL_TOL ((double)1.0e-12)
#define SBMVB_REAL_CBLAS cblas_dbmv
#define SBMVB_REAL_SUITE_NAME "DBMV basic"
#define SBMVB_REAL_SUMMARY_NAME "dbmv basic"
#define SBMVB_REAL_LABEL "cblas_dbmv"

/* analyzer anchor: cblas_dbmv( */

#include "sbmv_real_test_template.h"
