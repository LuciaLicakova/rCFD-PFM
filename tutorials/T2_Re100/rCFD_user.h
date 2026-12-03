
/******************************************************************************
 * T2 Re100: cavity tracer wash-out
 *****************************************************************************/

#ifndef RCFD_USER
#define RCFD_USER

#include "rCFD_library.h"
#include <stdio.h>

enum { WATER, PHASE_COUNT };
enum { TRACER, DATA_COUNT };

#if RP_NODE
static int output_initialized = 0;
#endif

/******************************************************************************
 * user dictionaries
 *****************************************************************************/

void user_set_solver_dict(void *handle)
{
    rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "report_priority", RCFD_REPORT_INFO);
    rcfd_set_dict_property_r(handle, "Solver_Dict", -1, -1, -1, "global_time_step", 0.025);
    rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "time_steps_per_monitoring_interval", 5);
    rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_frames", 200);
    rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_runs", 200);
    rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "data_convection_on", 1);
    rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "face_swap_diffusion_on", 1);
    rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "local_diff_on", 1);
    rcfd_set_dict_property_s(handle, "Solver_Dict", -1, -1, -1, "local_diff_format", "viscosity_based");
    rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "balance_correction_on", 0);
    rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "control_conc_sum_on", 0);
}

void user_set_phase_dict(void *handle)
{
#if RP_NODE
    rcfd_set_dict_property_i(handle, "Phase_Dict", -1, WATER, -1, "number_of_data", 1);
    rcfd_set_dict_property_r(handle, "Phase_Dict", -1, WATER, -1, "density", 1000.0);
#endif
}

void user_set_rec_dict(void *handle)
{
    rcfd_set_dict_property_s(handle, "Rec_Dict", -1, -1, -1, "format", "replay");
}

void user_set_data_dict(void *handle)
{
#if RP_NODE
    rcfd_set_dict_property_s(handle, "Data_Dict", -1, WATER, TRACER, "type", "concentration");
    rcfd_set_dict_property_r(handle, "Data_Dict", -1, WATER, TRACER, "face_swap_diffusion", 0.0);
#endif
}

/******************************************************************************
 * initialise tracer: 1 in the cavity, 0 in both ducts (from the 30.11. slides)
 *****************************************************************************/

void user_init_data(void *handle, const short i_layer)
{
#if RP_NODE
    int i_cell, int_cell_count;
    double **cell_center = NULL, **cell_data = NULL;

    int_cell_count = rcfd_get_int_cell_count(handle, i_layer);
    cell_center = rcfd_get_cell_center(handle, i_layer);
    cell_data = rcfd_get_cell_data(handle, i_layer, WATER);

    if(cell_data == NULL || cell_center == NULL){
        rcfd_report0(handle, RCFD_REPORT_ERROR, "user_init_data: var == NULL");
        return;
    }

    for(i_cell = 0; i_cell < int_cell_count; i_cell++){
        double x = cell_center[i_cell][0];
        double y = cell_center[i_cell][1];
        double z = cell_center[i_cell][2];

        int in_inlet = (z > 0.05 && z <= 0.15 &&
            (x - 0.035)*(x - 0.035) + (y - 0.025)*(y - 0.025) <= 0.005*0.005);

        int in_outlet = (z > 0.05 && z <= 0.15 &&
            (x - 0.065)*(x - 0.065) + (y - 0.025)*(y - 0.025) <= 0.005*0.005);

        if(in_inlet || in_outlet){
            cell_data[i_cell][TRACER] = 0.0;
        }
        else{
            cell_data[i_cell][TRACER] = 1.0;
        }
    }

    output_initialized = 0;
    rcfd_report0(handle, RCFD_REPORT_INFO, "T2 tracer initialised");
#endif
}

/******************************************************************************
 * output volume-weighted mean tracer concentration in cavity
 *****************************************************************************/

void user_post(void *handle)
{
#if RP_NODE
    int i_layer, i_cell, int_cell_count;
    double density, current_time, cavity_mass = 0.0, tracer_mass = 0.0;
    double cavity_mean = 0.0;
    double *cell_volume = NULL;
    double **cell_center = NULL, **cell_data = NULL;
    FILE *f_out = NULL;

    i_layer = rcfd_get_current_layer(handle);
    int_cell_count = rcfd_get_int_cell_count(handle, i_layer);
    density = rcfd_get_phase_density(handle, WATER);
    current_time = rcfd_get_time(handle);
    cell_volume = rcfd_get_cell_volume(handle, i_layer);
    cell_center = rcfd_get_cell_center(handle, i_layer);
    cell_data = rcfd_get_cell_data(handle, i_layer, WATER);

    if(cell_volume == NULL || cell_center == NULL || cell_data == NULL){
        rcfd_report0(handle, RCFD_REPORT_ERROR, "user_post: data == NULL");
        return;
    }

    for(i_cell = 0; i_cell < int_cell_count; i_cell++){
        double x = cell_center[i_cell][0];
        double y = cell_center[i_cell][1];
        double z = cell_center[i_cell][2];

        /* Enforce zero tracer concentration in the inlet duct */
        if(z > 0.05 && z <= 0.15 &&
        (x - 0.035)*(x - 0.035) + (y - 0.025)*(y - 0.025) <= 0.005*0.005){
            cell_data[i_cell][TRACER] = 0.0;
        }

        /* Calculate tracer mass in the cavity only */
        if(x >= 0.0 && x <= 0.1 && y >= 0.0 && y <= 0.05 && z >= 0.0 && z <= 0.05){
            double cell_mass = density * cell_volume[i_cell];
            cavity_mass += cell_mass;
            tracer_mass += cell_mass * cell_data[i_cell][TRACER];
        }
    }

    cavity_mass = PRF_GRSUM1(cavity_mass);
    tracer_mass = PRF_GRSUM1(tracer_mass);

    if(cavity_mass > 0.0) cavity_mean = tracer_mass / cavity_mass;

    if(myid == 0){
        f_out = fopen("rCFD_cavity_mean.out", output_initialized ? "a" : "w");

        if(f_out == NULL){
            rcfd_report0(handle, RCFD_REPORT_ERROR, "Could not open rCFD_cavity_mean.out");
            return;
        }

        fprintf(f_out, "%.8e %.12e\n", current_time, cavity_mean);
        fclose(f_out);
        output_initialized = 1;
    }
#endif
}

/******************************************************************************
 * register callbacks
 *****************************************************************************/

void user_register_functions(void *handle)
{
    REGISTER_RCFD_UDF(user_set_solver_dict);
    REGISTER_RCFD_UDF(user_set_phase_dict);
    REGISTER_RCFD_UDF(user_set_rec_dict);
    REGISTER_RCFD_UDF(user_set_data_dict);
    REGISTER_RCFD_UDF(user_init_data);
    REGISTER_RCFD_UDF(user_post);
}

#endif