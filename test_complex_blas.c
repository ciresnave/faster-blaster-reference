/* Test compilation of complex BLAS operations with C23 decorators */
#include <stdio.h>

/* Include all modified complex BLAS files */
#include "src/blas/level2/cgemv.c"
#include "src/blas/level2/chemv.c"
#include "src/blas/level2/csymv.c"
#include "src/blas/level2/ctrmv.c"
#include "src/blas/level2/ctrsv.c"
#include "src/blas/level2/zgemv.c"
#include "src/blas/level2/zhemv.c"
#include "src/blas/level2/zsymv.c"
#include "src/blas/level2/ztrmv.c"
#include "src/blas/level2/ztrsv.c"


#include "src/blas/level3/cgemm.c"
#include "src/blas/level3/chemm.c"
#include "src/blas/level3/csymm.c"
#include "src/blas/level3/ctrmm.c"
#include "src/blas/level3/ctrsm.c"
#include "src/blas/level3/zgemm.c"
#include "src/blas/level3/zhemm.c"
#include "src/blas/level3/zsymm.c"
#include "src/blas/level3/ztrmm.c"
#include "src/blas/level3/ztrsm.c"


int main(void) {
    printf("✅ All 20 complex BLAS operations compiled successfully!\n");
    return 0;
}

