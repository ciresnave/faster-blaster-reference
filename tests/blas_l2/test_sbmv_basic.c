#define SBMVB_REAL_TYPE float
#define SBMVB_REAL_LITERAL(value) ((float)(value))
#define SBMVB_REAL_ASSERT_EQ(actual, expected, tol, label) ASSERT_EQ_FLT(actual, expected, tol, label)
#define SBMVB_REAL_ASSERT_IEEE_EQ(actual, expected, label) ASSERT_TRUE(ieee_equal_float(actual, expected, 0.0F), label)
#define SBMVB_REAL_TOL ((float)1.0e-6)
#define SBMVB_REAL_CBLAS cblas_sbmv
#define SBMVB_REAL_SUITE_NAME "SBMV basic"
#define SBMVB_REAL_SUMMARY_NAME "sbmv basic"
#define SBMVB_REAL_LABEL "cblas_sbmv"

/* analyzer anchor: cblas_sbmv( */

#include "sbmv_real_test_template.h"
