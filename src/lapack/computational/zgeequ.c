/* ZGEEQU: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zgeequ_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zgeequ: no-underscore C alias for Fortran-convention zgeequ_ */
void zgeequ(int *info) {
    zgeequ_(info);
}
