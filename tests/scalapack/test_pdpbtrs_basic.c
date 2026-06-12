#include "../test_common.h"
#include <scalapack_reference.h>

static void assert_pdpbtrs_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PPBTRS_FN pdpbtrs_
#define SCALAPACK_PPBTRS_LABEL "pdpbtrs"
#define SCALAPACK_PPBTRS_TYPE double
#define SCALAPACK_PPBTRS_VALUE(real_part, imag_part) (real_part)
#define SCALAPACK_PPBTRS_ASSERT_EQ(actual, expected, label) assert_pdpbtrs_eq((actual), (expected), (label))

#include "scalapack_ppbtrs_test_template.h"