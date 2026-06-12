#include "../../include/scalapack_reference.h"

#define SCALAPACK_PPORFS_LABEL "pcporfs"
#define SCALAPACK_PPORFS_TYPE float _Complex
#define SCALAPACK_PPORFS_REAL_TYPE float
#define SCALAPACK_PPORFS_WORK_TYPE float _Complex
#define SCALAPACK_PPORFS_AUX_TYPE float
#define SCALAPACK_PPORFS_VALUE(real, imag) (__builtin_complex((float)(real), (float)(imag)))
#define SCALAPACK_PPORFS_REAL_VALUE(value) ((float)(value))
#define SCALAPACK_PPORFS_ASSERT_EQ(actual, expected, label) ASSERT_TRUE(ieee_equal_complex_float((actual), (expected), 1.0e-6F), (label))
#define SCALAPACK_PPORFS_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))
#define SCALAPACK_PPORFS_CALL(...) pcporfs_(__VA_ARGS__)

#include "scalapack_pporfs_test_template.h"
