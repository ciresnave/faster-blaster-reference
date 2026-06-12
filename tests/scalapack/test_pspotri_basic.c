#include "../../include/scalapack_reference.h"

#define SCALAPACK_PPOTRI_LABEL "pspotri"
#define SCALAPACK_PPOTRI_TYPE float
#define SCALAPACK_PPOTRI_VALUE(real, imag) ((float)(real))
#define SCALAPACK_PPOTRI_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))
#define SCALAPACK_PPOTRI_CALL(...) pspotri_(__VA_ARGS__)

#include "scalapack_ppotri_test_template.h"
