/* CSPTRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void csptrs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* csptrs: no-underscore C alias for Fortran-convention csptrs_ */
void csptrs(int *info) {
    csptrs_(info);
}
