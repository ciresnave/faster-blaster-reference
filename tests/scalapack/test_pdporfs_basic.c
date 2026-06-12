#include "../../include/scalapack_reference.h"

#define SCALAPACK_PPORFS_LABEL "pdporfs"
#define SCALAPACK_PPORFS_TYPE double
#define SCALAPACK_PPORFS_REAL_TYPE double
#define SCALAPACK_PPORFS_WORK_TYPE double
#define SCALAPACK_PPORFS_AUX_TYPE int
#define SCALAPACK_PPORFS_VALUE(real, imag) ((double)(real))
#define SCALAPACK_PPORFS_REAL_VALUE(value) ((double)(value))
#define SCALAPACK_PPORFS_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define SCALAPACK_PPORFS_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))
#define SCALAPACK_PPORFS_CALL(...) pdporfs_(__VA_ARGS__)

#include "scalapack_pporfs_test_template.h"
