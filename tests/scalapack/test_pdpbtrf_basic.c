#include "../test_common.h"
#include <scalapack_reference.h>

static void assert_pdpbtrf_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PPBTRF_FN pdpbtrf_
#define SCALAPACK_PPBTRF_LABEL "pdpbtrf"
#define SCALAPACK_PPBTRF_TYPE double
#define SCALAPACK_PPBTRF_VALUE(real_part, imag_part) (real_part)
#define SCALAPACK_PPBTRF_ASSERT_EQ(actual, expected, label) assert_pdpbtrf_eq((actual), (expected), (label))

#include "scalapack_ppbtrf_test_template.h"