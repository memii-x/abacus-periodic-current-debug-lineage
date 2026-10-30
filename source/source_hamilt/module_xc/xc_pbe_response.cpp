#include "xc_functional.h"

bool XC_Functional::is_builtin_pbe()
{
    return !use_libxc && func_type == 2 && !ked_flag && !need_laplacian
        && func_id.size() == 2 && func_id[0] == XC_GGA_X_PBE && func_id[1] == XC_GGA_C_PBE;
}
