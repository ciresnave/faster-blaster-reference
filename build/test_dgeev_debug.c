#include <stdio.h>
#include <math.h>
extern void dgeev_(const char *jobvl, const char *jobvr, const int *n, double *A,
    const int *lda, double *wr, double *wi, double *VL, const int *ldvl,
    double *VR, const int *ldvr, double *work, const int *lwork, int *info);
int main(void) {
    int n=2, ldvl=2, ldvr=2, lwork=100, info=0;
    char jobvl='V', jobvr='V';
    double work[100];
    double a[] = {0.0, -1.0, 1.0, 0.0};
    double wr[2], wi[2], vl[4], vr[4];
    dgeev_(&jobvl, &jobvr, &n, a, &n, wr, wi, vl, &ldvl, vr, &ldvr, work, &lwork, &info);
    printf("info=%d wr[0]=%g wi[0]=%g\n", info, wr[0], wi[0]);
    printf("pass=%d\n", (int)(fabs(wi[0])>0.99 && fabs(wi[0])<1.01));
    return 0;
}
