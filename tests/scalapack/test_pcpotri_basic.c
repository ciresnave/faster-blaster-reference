#include "../../include/scalapack_reference.h"

#define SCALAPACK_PPOTRI_LABEL "pcpotri"
#define SCALAPACK_PPOTRI_TYPE float _Complex
#define SCALAPACK_PPOTRI_VALUE(real, imag) (__builtin_complex((float)(real), (float)(imag)))
#define SCALAPACK_PPOTRI_ASSERT_EQ(actual, expected, label) ASSERT_TRUE(ieee_equal_complex_float((actual), (expected), 1.0e-6F), (label))
#define SCALAPACK_PPOTRI_CALL(...) pcpotri_(__VA_ARGS__)

#include "scalapack_ppotri_test_template.h"
