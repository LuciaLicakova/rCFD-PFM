#include "udf.h"
#include "rh_plant.h"
#include <time.h>
#include <stdio.h>

/* (C)  2016
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/

/*************************************************************************************/
DEFINE_ON_DEMAND(write_timestamp_now)
/*************************************************************************************/
{
#if RP_HOST
  FILE *fi=fopen("time_stamps.out","a");
  time_t mytime;

  time(&mytime);
  fprintf(fi,asctime(gmtime(&mytime)));

  fclose(fi);
#endif

  Message0("\n... timestamp written ...\n");
}
