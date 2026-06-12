#include "../../include/scalapack_reference.h"

#define SCALAPACK_PPOTRI_LABEL "pdpotri"
#define SCALAPACK_PPOTRI_TYPE double
#define SCALAPACK_PPOTRI_VALUE(real, imag) ((double)(real))
#define SCALAPACK_PPOTRI_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define SCALAPACK_PPOTRI_CALL(...) pdpotri_(__VA_ARGS__)

#include "scalapack_ppotri_test_template.h"
