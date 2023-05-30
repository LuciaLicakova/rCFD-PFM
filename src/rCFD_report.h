#ifndef RCFD_REPORT
#define RCFD_REPORT

#include <stdint.h>
#include <time.h>
#include <malloc.h>
#include <string.h>
#include <stdio.h>
#include <stdarg.h>
#include "rCFD_types.h"
#include "rCFD_macros.h"
#include "rCFD_memory.h"
#include "rCFD_globals.h"

/* (C) 2022
 Daniel Queteschiner
 Particulate Flow Modelling
 Johannes Kepler University, Linz, Austria
 www.particulate-flow.at
*/

const char* Timer_Names[] =
{
    "(global) ",
    "(run)    ",
    "(user)   "
};

const char* Report_Category_Names[] =
{
    "(generic)",
    "(initialize)",
    "(analyse_cfd)",
    "(write_tracer_pos)",
    "(init_tracers)",
    "(write_c2c)",
    "(convection)",
    "(diffusion)",
    "(balance)",
    "(postprocess)",
    "(unknown)"
};

const char* Report_Priority_Names[] =
{
    "",
    "[debug]   ",
    "[info]    ",
    "[warning] ",
    "[error]   ",
    "[fatal]   ",
    "[unknown] "
};


Timer_type* unit_timer_create()
{
    Timer_type* new_timer = (Timer_type*)malloc(sizeof(Timer_type));
    if (new_timer == NULL) return NULL;
    new_timer->is_running = 0;
    new_timer->m_value = 0;
    new_timer->m_total_value = 0;
    return new_timer;
}
void unit_timer_destroy(Timer_type *t)  { free(t); }
void unit_timer_start(Timer_type *t)    { if (t && t->is_running == 0) { t->m_value =  CLOCKTIME();                                               t->is_running = 1;} }
void unit_timer_stop(Timer_type *t)     { if (t && t->is_running == 1) { t->m_value = (CLOCKTIME() - t->m_value); t->m_total_value += t->m_value; t->is_running = 0;} }
void unit_timer_restart(Timer_type *t)  { if (t)                       { t->m_value =  CLOCKTIME();               t->m_total_value = 0;           t->is_running = 1;} }
short unit_timer_is_running(Timer_type *t)  { return (t ? (t->is_running) : 0); }
ticks_t unit_timer_get_frame(Timer_type *t) { return (t ? ((t->is_running) ? (CLOCKTIME() - t->m_value) : (t->m_value)) : 0); }
ticks_t unit_timer_get_total(Timer_type *t) { return (t ? ((t->is_running) ? (t->m_total_value + CLOCKTIME() - t->m_value) : (t->m_total_value)) : 0); }


/*************************************************************************************/

void report_set_priority(int priority)
{
    Report.priority = priority;
}

void report_toggle_console_output(int on)
{
    Report.consol_output_on = on;
}

void report_toggle_file_output(int on)
{
    Report.file_output_on = on;
}

void report_toggle_timing(int on)
{
    Report.timing_on = on;
}

void report_set_time_unit(int unit)
{
    switch (unit){
    case TU_NANOSEC:
        Report.ticks_2_time_unit = 1e9;
         break;
    case TU_MICROSEC:
        Report.ticks_2_time_unit = 1e6;
        break;
    case TU_MILLISEC:
        Report.ticks_2_time_unit = 1e3;
        break;
    case TU_SEC:
    default:
        Report.ticks_2_time_unit = 1.0;
        break;
    }
    Report.ticks_2_time_unit /= CLOCKS_PER_SEC;
}

int report_set_file(const char *filename, const char *mode)
{
#if RP_NODE
    if (Report.file_is_open){
        fclose(Report.report_file);
        Report.file_is_open = 0;
    }

    if (filename){
        int numberpadding = 5;
        char *node_filename = (char*)malloc(strlen(filename) + 1 + numberpadding + 1);
        sprintf(node_filename, "%s_%d", filename, myid);

        Report.report_file = fopen(node_filename, mode);

        free(node_filename);

        if (Report.report_file){
            Report.file_is_open = 1;
            return 1;
        }
        else{
            Message("Failed to open report file!\n");
        }
    }
#endif
    return 0;
}

int report_set_file0(const char *filename, const char *mode)
{
#if RP_NODE
    if (myid != 0) return 1;

    if (Report.file0_is_open){
        fclose(Report.report_file0);
        Report.file0_is_open = 0;
    }

    if (filename){
        Report.report_file0 = fopen(filename, mode);

        if (Report.report_file0){
            Report.file0_is_open = 1;
            return 1;
        }
        else{
            Message0("Failed to open report file0!\n");
        }
    }
#endif
    return 0;
}

int report_is_open()
{
    return Report.file_is_open;
}

void report_reset_number_of_reports()
{
    int i, j;
    for (i = 0; i < RC_MAX; ++i)
        for (j = 0; j < RP_MAX; ++j)
            Report.number_of_reports[i][j] = 0;
}

/*************************************************************************************/

void report_start_timer(UNIT_TIMER unit)
{
    if (!Report.timing_on)
        return;
    if (Report.timers[unit] == NULL)
        Report.timers[unit] = unit_timer_create();
    unit_timer_start(Report.timers[unit]);
}

void report_stop_timer(UNIT_TIMER unit)
{
    if (!Report.timing_on)
        return;
    if (Report.timers[unit] == NULL)
        return;
    unit_timer_stop(Report.timers[unit]);
}

/*************************************************************************************/

const char* vform(const char *format, va_list args)
{
    static char buffer[REPORT_BUFFER_SIZE] = {0};
    vsnprintf(buffer, REPORT_BUFFER_SIZE, format, args);
    return buffer;
}

const char* report_get_priority_name(int priority)
{
    return Report_Priority_Names[(priority > RP_UNKNOWN || priority < 0) ? RP_UNKNOWN : priority];
}

void report_write_line(int priority, const char *message)
{
#if RP_NODE
    if (Report.file_output_on && Report.file_is_open)
        fprintf(Report.report_file, "%s%s\n", report_get_priority_name(priority), message);

    if (Report.consol_output_on)
        Message("%s%s\n", report_get_priority_name(priority), message);
#endif
}

void report_write_line0(int priority, const char *message)
{
#if RP_NODE
    if (myid != 0) return;

    if (Report.file_output_on && Report.file0_is_open)
        fprintf(Report.report_file0, "%s%s\n", report_get_priority_name(priority), message);

    if (Report.consol_output_on)
        Message0("%s%s\n", report_get_priority_name(priority), message);
#endif
}

/*************************************************************************************/

void report_log(int category, int priority, const char *format, ...)
{
    Report.number_of_reports[category][priority]++;
    if (Report.priority > priority) return;
    va_list args;
    va_start(args, format);
    report_write_line(priority, vform(format, args));
    va_end(args);
}

/*************************************************************************************/

void report_print0(const char *format, ...)
{
    if (myid != 0) return;
    Report.number_of_reports[RC_NOTSET][RP_NOTSET]++;
    va_list args;
    va_start(args, format);
    report_write_line0(RP_NOTSET, vform(format, args));
    va_end(args);
}

void report_print(const char *format, ...)
{
    Report.number_of_reports[RC_NOTSET][RP_NOTSET]++;
    va_list args;
    va_start(args, format);
    report_write_line(RP_NOTSET, vform(format, args));
    va_end(args);
}

void report_debug(int category, const char *format, ...)
{
    Report.number_of_reports[category][RP_DEBUG]++;
    if (Report.priority > RP_DEBUG) return;
    va_list args;
    va_start(args, format);
    report_write_line(RP_DEBUG, vform(format, args));
    va_end(args);
}

void report_info(int category, const char* format, ...)
{
    Report.number_of_reports[category][RP_INFO]++;
    if (Report.priority > RP_INFO) return;
    va_list args;
    va_start(args, format);
    report_write_line(RP_INFO, vform(format, args));
    va_end(args);
}

void report_warning(int category, const char* format,...)
{
    Report.number_of_reports[category][RP_WARNING]++;
    if (Report.priority > RP_WARNING) return;
    va_list args;
    va_start(args, format);
    report_write_line(RP_WARNING, vform(format, args));
    va_end(args);
}

void report_error(int category, const char* format,...)
{
    Report.number_of_reports[category][RP_ERROR]++;
    if (Report.priority > RP_ERROR) return;
    va_list args;
    va_start(args, format);
    report_write_line(RP_ERROR, vform(format, args));
    va_end(args);
}

void report_fatal(int category, const char* format,...)
{
    Report.number_of_reports[category][RP_FATAL]++;
    if (Report.priority > RP_FATAL) return;
    va_list args;
    va_start(args, format);
    report_write_line(RP_FATAL, vform(format, args));
    va_end(args);
}

/*************************************************************************************/

void report_timing(UNIT_TIMER unit)
{
    if (!Report.timing_on)
        return;
    if (Report.timers[unit] == NULL)
        return;

    double frame_time = unit_timer_get_frame(Report.timers[unit]) * Report.ticks_2_time_unit;
    double total_time = unit_timer_get_total(Report.timers[unit]) * Report.ticks_2_time_unit;
    report_print("[%d] (step %ld) %-10s CPU time %.3e (%.3e)", myid, N_TIME, Timer_Names[unit], frame_time, total_time);
}

/*************************************************************************************/

void report_summary()
{
#if RP_NODE
    int i,j;
    int **number_of_reports_all = malloc_i_2d(RC_MAX,RP_MAX);

    PRF_GISUM(&Report.number_of_reports[0][0], RC_MAX*RP_MAX, &number_of_reports_all[0][0]);

    report_print0("=== rCFD report summary ===");
    report_print0("category \\ priority | %-9s| %-9s| %-9s| %-9s| %-9s| %-9s| [generic]",
                  Report_Priority_Names[RP_UNKNOWN], Report_Priority_Names[RP_FATAL],
                  Report_Priority_Names[RP_ERROR],   Report_Priority_Names[RP_WARNING],
                  Report_Priority_Names[RP_DEBUG],   Report_Priority_Names[RP_INFO]);
    report_print0("--------------------+-----------+-----------+-----------+-----------+-----------+-----------+-----------");
    for (i = 0; i < RC_MAX; ++i){
        report_print0("%-19s | %9d | %9d | %9d | %9d | %9d | %9d | %9d",Report_Category_Names[ i],
                      number_of_reports_all[i][RP_UNKNOWN], number_of_reports_all[i][RP_FATAL],
                      number_of_reports_all[i][RP_ERROR],   number_of_reports_all[i][RP_DEBUG],
                      number_of_reports_all[i][RP_WARNING], number_of_reports_all[i][RP_INFO],
                      number_of_reports_all[i][RP_NOTSET]);
    }
    free_i_2d(number_of_reports_all);

    int64_t total_ticks[UT_MAX];
    int64_t total_ticks_min[UT_MAX];
    int64_t total_ticks_max[UT_MAX];
    int64_t total_ticks_ave[UT_MAX];
    int64_t *total_ticks_all[UT_MAX] = {0};

    for (i = 0; i < UT_MAX; ++i){
        total_ticks[i] = Report.timers[i] ? unit_timer_get_total(Report.timers[i]) : 0;
        total_ticks_min[i] = 0;
        total_ticks_max[i] = 0;
        total_ticks_ave[i] = 0;
        total_ticks_min[i] = PRF_GI64LOW1(total_ticks[i]);
        total_ticks_max[i] = PRF_GI64HIGH1(total_ticks[i]);
        total_ticks_ave[i] = PRF_GI64SUM1(total_ticks[i]);

        total_ticks_all[i] = (int64_t*)malloc(sizeof(int64_t)*compute_node_count);

        for (j = 0; j < compute_node_count; ++j)
            total_ticks_all[i][j] = 0;

        total_ticks_all[i][myid] = total_ticks[i];

        for (j = 0; j < compute_node_count; ++j)
            total_ticks_all[i][j] = PRF_GI64HIGH1(total_ticks_all[i][j]);
    }

    if (myid != 0) return;

    char buffer[REPORT_BUFFER_SIZE] = {0};
    int buffer_offset;

    report_print0("");
    report_print0("=== rCFD timing summary ===");

    buffer_offset = snprintf(buffer, REPORT_BUFFER_SIZE, "node \\ timer ");
    for (j = 0; j < UT_MAX && buffer_offset < REPORT_BUFFER_SIZE; ++j){
        buffer_offset += snprintf(buffer+buffer_offset, REPORT_BUFFER_SIZE-buffer_offset, "| %-9s ", Timer_Names[j]);
    }
    report_print0(buffer);

    buffer_offset = snprintf(buffer, REPORT_BUFFER_SIZE, "-------------");
    for (j = 0; j < UT_MAX && buffer_offset < REPORT_BUFFER_SIZE; ++j){
        buffer_offset += snprintf(buffer+buffer_offset, REPORT_BUFFER_SIZE-buffer_offset, "+-----------");
    }
    report_print0(buffer);

    // for each compute node write timings of all timing-units
    for ( i = 0; i < compute_node_count; ++i){
        buffer_offset = snprintf(buffer, REPORT_BUFFER_SIZE, "node %3d     ", i);
        for (j = 0; j < UT_MAX && buffer_offset < REPORT_BUFFER_SIZE; ++j){
            if (Report.timers[j])
                buffer_offset += snprintf(buffer+buffer_offset, REPORT_BUFFER_SIZE-buffer_offset, "| %.3e ", total_ticks_all[j][i]*Report.ticks_2_time_unit);
            else
                buffer_offset += snprintf(buffer+buffer_offset, REPORT_BUFFER_SIZE-buffer_offset, "|     -     ");
        }
        report_print0(buffer);
    }

    // write min timing for all timing units
    buffer_offset = snprintf(buffer, REPORT_BUFFER_SIZE, "node min     ");
    for (j = 0; j < UT_MAX && buffer_offset < REPORT_BUFFER_SIZE; ++j){
        if (Report.timers[j])
            buffer_offset += snprintf(buffer+buffer_offset, REPORT_BUFFER_SIZE-buffer_offset, "| %.3e ", total_ticks_min[j]*Report.ticks_2_time_unit);
        else
            buffer_offset += snprintf(buffer+buffer_offset, REPORT_BUFFER_SIZE-buffer_offset, "|     -     ");
    }
    report_print0(buffer);

    // write max timing for all timing units
    buffer_offset = snprintf(buffer, REPORT_BUFFER_SIZE, "node max     ");
    for (j = 0; j < UT_MAX && buffer_offset < REPORT_BUFFER_SIZE; ++j){
        if (Report.timers[j])
            buffer_offset += snprintf(buffer+buffer_offset, REPORT_BUFFER_SIZE-buffer_offset, "| %.3e ", total_ticks_max[j]*Report.ticks_2_time_unit);
        else
            buffer_offset += snprintf(buffer+buffer_offset, REPORT_BUFFER_SIZE-buffer_offset, "|     -     ");
    }
    report_print0(buffer);

    // write ave timing for all timing units
    buffer_offset = snprintf(buffer, REPORT_BUFFER_SIZE, "node ave     ");
    for (j = 0; j < UT_MAX && buffer_offset < REPORT_BUFFER_SIZE; ++j){
        if (Report.timers[j])
            buffer_offset += snprintf(buffer+buffer_offset, REPORT_BUFFER_SIZE-buffer_offset, "| %.3e ", total_ticks_ave[j]/compute_node_count*Report.ticks_2_time_unit);
        else
            buffer_offset += snprintf(buffer+buffer_offset, REPORT_BUFFER_SIZE-buffer_offset, "|     -     ");
    }
    report_print0(buffer);

    for (i = 0; i < UT_MAX; ++i){
        free(total_ticks_all[i]);
    }
#endif
}

/*************************************************************************************/

#define UNIT_TEST_REPORT

#ifdef UNIT_TEST_REPORT
int64_t test_reporting()
{
    int64_t value = 0;
#if RP_NODE
    int i;
    int64_t value_prev = 1;
    int64_t value_prev_prev = 0;
    int64_t niterations = 0;

    report_set_time_unit(TU_SEC);
    report_reset_number_of_reports();
    //report_set_time_unit(TU_MILLISEC);
    //report_set_time_unit(TU_MICROSEC);
    report_set_file("report_nodelog", "w");
    report_set_file0("report_summary", "w");
    report_toggle_file_output(1);
    report_toggle_timing(1);

    PRF_GSYNC();
    report_start_timer(UT_GLOBAL);
    report_start_timer(UT_RUN);

    do{
        value = 0;
        value_prev = 1;
        value_prev_prev = 0;
        ++niterations;

        for (i = 0; i < 200; ++i){
            value = value_prev + value_prev_prev;
            value_prev_prev = value_prev;
            value_prev = value;
        }
    }while(unit_timer_get_frame(Report.timers[UT_RUN]) < 100000*(myid+1));

    report_stop_timer(UT_RUN);
    report_timing(UT_RUN);

    Message("[%d] 1st loop: iterations %d\n", myid, niterations);

    value = 0;
    value_prev = 1;
    value_prev_prev = 0;
    niterations = 0;

    report_start_timer(UT_RUN);

    do{
        value = 0;
        value_prev = 1;
        value_prev_prev = 0;
        ++niterations;

        for (i = 0; i < 200; ++i){
            value = value_prev + value_prev_prev;
            value_prev_prev = value_prev;
            value_prev = value;
        }
    }while(unit_timer_get_frame(Report.timers[UT_RUN]) < 100000*(myid+1));

    report_stop_timer(UT_RUN);
    report_timing(UT_RUN);

    report_stop_timer(UT_GLOBAL);
    report_timing(UT_GLOBAL);

    PRF_GSYNC();

    Message("[%d] 2nd loop: iterations %d\n", myid, niterations);

    report_summary();
#endif
    return value;
}
#endif

#endif


