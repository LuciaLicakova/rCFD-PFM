#include "udf.h"

enum            /* Species */
{
 SPEC1_ID,
 SPEC2_ID,
 NUM_OF_MY_SPECS
};

enum            /* USER FIELDS */
{
 alpha_b,
 alpha_b_new,
 cu_source,
 slag_source,
 gas_source,
 react1,
 react2,
 react1_dS,
 react2_dS,
 UDMI_NUM
};

enum            /* PARTICLE SCALARS */
{
  p_init,
  p_flowrate,
  p_my_drag,
  USER_NUM
};
