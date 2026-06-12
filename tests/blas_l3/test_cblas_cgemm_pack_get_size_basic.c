extern int cblas_cgemm_pack_get_size(int identifier, int m, int n, int k);

#define CBLAS_GEMM_PACK_GET_SIZE_FN cblas_cgemm_pack_get_size
#define CBLAS_GEMM_PACK_GET_SIZE_LABEL "cblas_cgemm_pack_get_size"
#define CBLAS_GEMM_PACK_GET_SIZE_ELEM_SIZE ((int) sizeof(float _Complex))

#include "cblas_gemm_pack_get_size_test_template.h"
