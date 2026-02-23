#include <stdio.h>
extern void sgesvd_(char*,char*,int*,int*,float*,int*,float*,float*,int*,float*,int*,float*,int*,int*);
extern void dgels_(char*,int*,int*,int*,double*,int*,double*,int*,double*,int*,int*);
int main(void) {
    /* Test sgesvd */
    char jn='N'; int m=2,nn=2,lda=2,ldu=1,ldvt=1,lwork=100,info=999;
    float a[]={3.0f,0.0f,0.0f,1.0f};
    float s[2],work[100],u[1],vt[1];
    sgesvd_(&jn,&jn,&m,&nn,a,&lda,s,u,&ldu,vt,&ldvt,work,&lwork,&info);
    printf("SVD info=%d s=[%f,%f]\n",info,s[0],s[1]);
    /* Test dgels */
    char t='N'; int m2=3,n2=2,nrhs=1,lda2=3,ldb=3,lw=20,i2=0;
    double a2[]={1.0,1.0,1.0,1.0,2.0,3.0};
    double b[]={6.0,5.0,7.0,0.0};
    double w[20];
    dgels_(&t,&m2,&n2,&nrhs,a2,&lda2,b,&ldb,w,&lw,&i2);
    printf("GELS info=%d b=[%f,%f,%f]\n",i2,b[0],b[1],b[2]);
    return 0;
}
