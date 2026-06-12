#include "../../include/scalapack_reference.h"

#define SCALAPACK_PPOTRI_LABEL "pzpotri"
#define SCALAPACK_PPOTRI_TYPE double _Complex
#define SCALAPACK_PPOTRI_VALUE(real, imag) (__builtin_complex((double)(real), (double)(imag)))
#define SCALAPACK_PPOTRI_ASSERT_EQ(actual, expected, label) ASSERT_TRUE(ieee_equal_complex_double((actual), (expected), 1.0e-12), (label))
#define SCALAPACK_PPOTRI_CALL(...) pzpotri_(__VA_ARGS__)

#include "scalapack_ppotri_test_template.h"
