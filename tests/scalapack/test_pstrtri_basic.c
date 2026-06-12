#include "../../include/scalapack_reference.h"

#define SCALAPACK_TRTRI_LABEL "pstrtri"
#define SCALAPACK_TRTRI_TYPE float
#define SCALAPACK_TRTRI_VALUE(real, imag) ((float)(real))
#define SCALAPACK_TRTRI_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))
#define SCALAPACK_TRTRI_CALL(...) pstrtri_(__VA_ARGS__)
#define SCALAPACK_TRTRI_INVERSE_INPUT \
    SCALAPACK_TRTRI_VALUE(2.0, 0.0), SCALAPACK_TRTRI_VALUE(0.0, 0.0), \
    SCALAPACK_TRTRI_VALUE(1.0, 0.0), SCALAPACK_TRTRI_VALUE(4.0, 0.0)
#define SCALAPACK_TRTRI_INVERSE_EXPECTED \
    SCALAPACK_TRTRI_VALUE(0.5, 0.0), SCALAPACK_TRTRI_VALUE(0.0, 0.0), \
    SCALAPACK_TRTRI_VALUE(-0.125, 0.0), SCALAPACK_TRTRI_VALUE(0.25, 0.0)

#include "scalapack_trtri_test_template.h"
