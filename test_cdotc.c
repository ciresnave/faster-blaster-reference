#include <stdio.h>
#include "include/blas_l1_reference.h"

int main() {
    float _Complex x[2] = {1.0f + 2.0fI, 3.0f + 4.0fI};
    float _Complex y[2] = {5.0f + 6.0fI, 7.0f + 8.0fI};
    
    float _Complex result = cdotc_ref(2, x, 1, y, 1);
    printf("cdotc_ref works\n");
    
    int n = 2, incx = 1, incy = 1;
    float _Complex result2 = cdotc_(&n, x, &incx, y, &incy);
    printf("cdotc_ works\n");
    
    return 0;
}

