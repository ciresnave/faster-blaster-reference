/* ZSPTRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zsptrs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zsptrs: no-underscore C alias for Fortran-convention zsptrs_ */
void zsptrs(int *info) {
    zsptrs_(info);
}
