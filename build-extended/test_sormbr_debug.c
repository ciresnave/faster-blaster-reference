#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int sormbr_ref(char vect, char side, char trans, int m, int n, int k,
               const float *a, int lda, const float *tau, float *c, int ldc,
               float *work, int lwork, int *info);

int sgebrd_ref(int m, int n, float *a, int lda, float *d, float *e,
               float *tauq, float *taup);

int main(void) {
    printf("Starting sormbr test\n"); fflush(stdout);
    
    int m=3, n=3, minmn=3;
    float a[9] = {3,1,4, 1,5,9, 2,6,5};  /* row-major */
    float d[3], e[3], tauq[3], taup[3];
    float u[9] = {1,0,0, 0,1,0, 0,0,1};  /* identity */
    float vt[9] = {1,0,0, 0,1,0, 0,0,1}; /* identity */
    float work[100];
    int info = 0;
    
    printf("Calling sgebrd_ref\n"); fflush(stdout);
    sgebrd_ref(m, n, a, n, d, e, tauq, taup);
    printf("sgebrd done, d=%f %f %f, tauq=%f %f %f\n", d[0],d[1],d[2],tauq[0],tauq[1],tauq[2]); fflush(stdout);
    
    printf("Calling sormbr Q,L,N\n"); fflush(stdout);
    sormbr_ref('Q','L','N', m, m, minmn, a, n, tauq, u, m, work, 100, &info);
    printf("sormbr Q done, info=%d, u[0]=%f\n", info, u[0]); fflush(stdout);
    
    printf("Calling sormbr P,R,T\n"); fflush(stdout);
    sormbr_ref('P','R','T', n, n, minmn, a, n, taup, vt, n, work, 100, &info);
    printf("sormbr P done, info=%d, vt[0]=%f\n", info, vt[0]); fflush(stdout);
    
    return 0;
}
