#include "../../include/scalapack_reference.h"

#define SCALAPACK_PPORFS_LABEL "pzporfs"
#define SCALAPACK_PPORFS_TYPE double _Complex
#define SCALAPACK_PPORFS_REAL_TYPE double
#define SCALAPACK_PPORFS_WORK_TYPE double _Complex
#define SCALAPACK_PPORFS_AUX_TYPE double
#define SCALAPACK_PPORFS_VALUE(real, imag) (__builtin_complex((double)(real), (double)(imag)))
#define SCALAPACK_PPORFS_REAL_VALUE(value) ((double)(value))
#define SCALAPACK_PPORFS_ASSERT_EQ(actual, expected, label) ASSERT_TRUE(ieee_equal_complex_double((actual), (expected), 1.0e-12), (label))
#define SCALAPACK_PPORFS_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define SCALAPACK_PPORFS_CALL(...) pzporfs_(__VA_ARGS__)

#include "scalapack_pporfs_test_template.h"
