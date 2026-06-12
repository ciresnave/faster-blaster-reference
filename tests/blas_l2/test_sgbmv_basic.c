#define GBMV_REAL_TYPE float
#define GBMV_REAL_LITERAL(value) ((float)(value))
#define GBMV_REAL_ASSERT_EQ(actual, expected, tol, label) ASSERT_EQ_FLT(actual, expected, tol, label)
#define GBMV_REAL_ASSERT_IEEE_EQ(actual, expected, label) ASSERT_TRUE(ieee_equal_float(actual, expected, 0.0F), label)
#define GBMV_REAL_TOL ((float)1.0e-6)
#define GBMV_REAL_CBLAS cblas_sgbmv
#define GBMV_REAL_SUITE_NAME "SGBMV basic"
#define GBMV_REAL_SUMMARY_NAME "sgbmv basic"
#define GBMV_REAL_LABEL "cblas_sgbmv"

/* analyzer anchor: cblas_sgbmv( */

#include "gbmv_real_test_template.h"
