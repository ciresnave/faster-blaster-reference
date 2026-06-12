#include "../../include/scalapack_reference.h"

#define SCALAPACK_TRCON_LABEL "pdtrcon"
#define SCALAPACK_TRCON_TYPE double
#define SCALAPACK_TRCON_WORK_TYPE double
#define SCALAPACK_TRCON_AUX_TYPE int
#define SCALAPACK_TRCON_RCOND_TYPE double
#define SCALAPACK_TRCON_VALUE(real, imag) ((double)(real))
#define SCALAPACK_TRCON_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define SCALAPACK_TRCON_ASSERT_RCOND(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define SCALAPACK_TRCON_CALL(...) pdtrcon_(__VA_ARGS__)

#include "scalapack_trcon_test_template.h"
