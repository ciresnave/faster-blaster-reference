#include "../../include/scalapack_reference.h"

#define SCALAPACK_TZRZF_LABEL "pstzrzf"
#define SCALAPACK_TZRZF_TYPE float
#define SCALAPACK_TZRZF_VALUE(real, imag) ((float)(real))
#define SCALAPACK_TZRZF_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))
#define SCALAPACK_TZRZF_CALL(...) pstzrzf_(__VA_ARGS__)

#include "scalapack_tzrzf_test_template.h"