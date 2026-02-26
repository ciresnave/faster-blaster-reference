/* CPTTRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cpttrs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cpttrs: no-underscore C alias for Fortran-convention cpttrs_ */
void cpttrs(int *info) {
    cpttrs_(info);
}
