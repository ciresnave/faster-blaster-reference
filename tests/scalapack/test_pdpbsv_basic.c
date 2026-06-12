#include "../test_common.h"
#include <scalapack_reference.h>

static void assert_pdpbsv_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PPBSV_FN pdpbsv_
#define SCALAPACK_PPBSV_LABEL "pdpbsv"
#define SCALAPACK_PPBSV_TYPE double
#define SCALAPACK_PPBSV_VALUE(real_part, imag_part) (real_part)
#define SCALAPACK_PPBSV_ASSERT_EQ(actual, expected, label) assert_pdpbsv_eq((actual), (expected), (label))

#include "scalapack_ppbsv_test_template.h"