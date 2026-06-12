#include "../../include/scalapack_reference.h"

#define SCALAPACK_TRCON_LABEL "pstrcon"
#define SCALAPACK_TRCON_TYPE float
#define SCALAPACK_TRCON_WORK_TYPE float
#define SCALAPACK_TRCON_AUX_TYPE int
#define SCALAPACK_TRCON_RCOND_TYPE float
#define SCALAPACK_TRCON_VALUE(real, imag) ((float)(real))
#define SCALAPACK_TRCON_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))
#define SCALAPACK_TRCON_ASSERT_RCOND(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-6, (label))
#define SCALAPACK_TRCON_CALL(...) pstrcon_(__VA_ARGS__)

#include "scalapack_trcon_test_template.h"
