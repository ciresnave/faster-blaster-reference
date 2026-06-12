#include "../../include/scalapack_reference.h"

#define SCALAPACK_TZRZF_LABEL "pdtzrzf"
#define SCALAPACK_TZRZF_TYPE double
#define SCALAPACK_TZRZF_VALUE(real, imag) ((double)(real))
#define SCALAPACK_TZRZF_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define SCALAPACK_TZRZF_CALL(...) pdtzrzf_(__VA_ARGS__)

#include "scalapack_tzrzf_test_template.h"