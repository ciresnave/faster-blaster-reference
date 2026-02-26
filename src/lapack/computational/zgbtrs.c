/* ZGBTRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zgbtrs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zgbtrs: no-underscore C alias for Fortran-convention zgbtrs_ */
void zgbtrs(int *info) {
    zgbtrs_(info);
}
