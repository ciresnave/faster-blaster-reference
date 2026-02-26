/* CGBTRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cgbtrs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cgbtrs: no-underscore C alias for Fortran-convention cgbtrs_ */
void cgbtrs(int *info) {
    cgbtrs_(info);
}
