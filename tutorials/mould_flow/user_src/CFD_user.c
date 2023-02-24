#include <udf.h>

/* (C)  2023
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/

#if RP_NODE // global vars, definitions and auxiliary functions

static  int _monitor_file_initialized = 0;

static  int _monitor_step = 0;

#define     _x_side         0.5
#define     _y_top          -0.15

#define     _SEN_radius     0.06

#define     _spec_new_id    0
#define     _spec_old_id    1

#define     _number_of_regions  4

#define     _monitor_file_name  "CFD_ref_monitor.out"

int get_region_id(double* x)
{

    int i_region = -1;

    if((x[0] > _x_side) && (x[1] <= _y_top)){

        i_region = 0;

    }
    if((x[0] < -(_x_side)) && (x[1] <= _y_top)){

        i_region = 1;

    }

    if((x[0] > _SEN_radius) && (x[1] > _y_top)){

        i_region = 2;

    }

    if((x[0] < -(_SEN_radius)) && (x[1] > _y_top)){

        i_region = 3;

    }

    return i_region;
}

int valid_region(int i_region){

    if(i_region >= 0){

        return 1;
    }
    else{

        return 0;
    }
}

#endif

/*************************************************************************************/
DEFINE_ON_DEMAND(CFD_patch_initial_conc)
/*************************************************************************************/
{
#if RP_NODE

#if 1   /* local vars */

    int     i_cell;

    double  radius, x[3];

    Domain  *d = Get_Domain(1);

    Thread  *t = NULL;

#endif

    // patch initial conc.
    {
        thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_cell, t){

            C_CENTROID(x, i_cell, t);

            radius = sqrt(x[0] * x[0] + x[2] * x[2]);

            if((radius < _SEN_radius) && (x[1] > _y_top)){

                C_YI(i_cell, t, _spec_new_id) = 1.0;

                C_YI(i_cell, t, _spec_old_id) = 0.0;
            }
            else{

                C_YI(i_cell, t, _spec_new_id) = 0.0;

                C_YI(i_cell, t, _spec_old_id) = 1.0;
            }

        }end_c_loop_int(i_cell, t)}}
    }

    Message0("\n\nCFD_patch_initial_conc\n");

#endif
}

/*************************************************************************************/
DEFINE_EXECUTE_AT_END(CFD_monitor)
/*************************************************************************************/
{
#if RP_NODE

#if 1   /* local vars */

    int     i_region, i_cell;

    double  mass[_number_of_regions], mean_conc[_number_of_regions];

    double  mean_conc_fluc[_number_of_regions], x[3];

    Domain  *d = Get_Domain(1);

    Thread  *t = NULL;

    FILE    *f_out = NULL;

#endif

    // 1. initialize local vars
    {
        for(i_region = 0; i_region < _number_of_regions; i_region++){

            mass[i_region] = 0.0;

            mean_conc[i_region] = 0.0;

            mean_conc_fluc[i_region] = 0.0;
        }
    }

    // 2. calculate mass, mean_conc per region
    {
        // accumulate mass, mean_conc
        thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_cell, t){

                C_CENTROID(x, i_cell, t);

                i_region = get_region_id(x);

                if(valid_region(i_region)){

                    mass[i_region] += C_R(i_cell, t) * C_VOLUME(i_cell, t);

                    mean_conc[i_region] += C_YI(i_cell, t, _spec_new_id) * C_R(i_cell, t) * C_VOLUME(i_cell, t);
                }

        }end_c_loop_int(i_cell, t)}}

        // global sum
        for(i_region = 0; i_region < _number_of_regions; i_region++){

            mass[i_region] = PRF_GRSUM1(mass[i_region]);

            mean_conc[i_region] = PRF_GRSUM1(mean_conc[i_region]);
        }

        // mean conc
        for(i_region = 0; i_region < _number_of_regions; i_region++){

            if(mass[i_region] >= 0.0){

                mean_conc[i_region] /= mass[i_region];
            }
        }

    }

    // 3. calculate mean_conc_fluc per region
    {
        // accumulate mean_conc_fluc
        thread_loop_c(t,d){if(FLUID_CELL_THREAD_P(t)){begin_c_loop_int(i_cell, t){

                C_CENTROID(x, i_cell, t);

                i_region = get_region_id(x);

                if(valid_region(i_region)){

                    mean_conc_fluc[i_region] += fabs(C_YI(i_cell, t, _spec_new_id) - mean_conc[i_region]) * C_R(i_cell, t) * C_VOLUME(i_cell, t);
                }

        }end_c_loop_int(i_cell, t)}}

        // global sum
        for(i_region = 0; i_region < _number_of_regions; i_region++){

            mean_conc_fluc[i_region] = PRF_GRSUM1(mean_conc_fluc[i_region]);
        }

        // mean conc_fluc
        for(i_region = 0; i_region < _number_of_regions; i_region++){

            if(mass[i_region] >= 0.0){

                mean_conc_fluc[i_region] /= mass[i_region];
            }
        }

    }

    // 4. node-0 writes monitor
    {
        if(myid == 0){

            if(_monitor_file_initialized == 0){

                f_out = fopen(_monitor_file_name, "w");

                _monitor_file_initialized = 1;
            }
            else{

                f_out = fopen(_monitor_file_name, "a");
            }

            if(!f_out){

                Message("\nERROR CFD_monitor: Could not open %s", _monitor_file_name);

                return;
            }

            fprintf(f_out, "%e ", CURRENT_TIME);

            for(i_region = 0; i_region < _number_of_regions; i_region++){

                fprintf(f_out, "%e %e ", mean_conc[i_region], mean_conc_fluc[i_region]);
            }

            fprintf(f_out, "\n");

            fclose(f_out);
        }
    }

    _monitor_step ++;

    Message0("\n\nCFD_monitor\n");
#endif
}
