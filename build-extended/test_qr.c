#include <stdio.h>
#include <stdlib.h>
#include <math.h>

void zgeqrf_ref(int m, int n, double * restrict a, int lda, double * restrict tau);
int zungqr_ref(int m, int n, int k, double * restrict a, int lda, const double * restrict tau);

int main() {
    int m = 2, n = 2, lda = 2;
    double A[8] = {1,1, 0,2, 3,1, 4,1};  // 2x2 complex matrix: (1+i, 0+2i; 3+i, 4+i)
    double tau[4] = {0,0, 0,0};  // 2 complex tau values
    
    // Make a copy
    double A2[8];
    for (int i=0;i<8;i++) A2[i]=A[i];
    
    printf("Before zgeqrf:\n");
    printf("A[0]=%f %f, A[1]=%f %f\n", A[0], A[1], A[2], A[3]);
    printf("A[2]=%f %f, A[3]=%f %f\n", A[4], A[5], A[6], A[7]);
    
    zgeqrf_ref(m, n, (void*)A, lda, (void*)tau);
    printf("After zgeqrf: tau[0]=%f %f, tau[1]=%f %f\n", tau[0], tau[1], tau[2], tau[3]);
    
    int r = zungqr_ref(m, n, n, (void*)A, lda, (void*)tau);
    printf("zungqr_ref returned: %d\n", r);
    printf("Q[0]=%f %f, Q[1]=%f %f\n", A[0], A[1], A[2], A[3]);
    printf("Q[2]=%f %f, Q[3]=%f %f\n", A[4], A[5], A[6], A[7]);
    return r;
}
