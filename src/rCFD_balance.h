#ifndef RCFD_BALANCE
#define RCFD_BALANCE

#include "rCFD_globals.h"
#include "rCFD_macros.h"
#include "rCFD_topo.h"

/* (C)  2023
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/

    void balance_update_mass(const int i_layer, const int i_phase)
    {
#if RP_NODE

#if 1   // local vars

        int     i_data, i_cell, i_frame;

#endif

        // init. Balance.mass_integral
        loop_data{

            Balance[_i_balance].mass_integral = 0.0;
        }

        // accumulate Balance.mass_integral
        loop_int_cells{

            i_frame = Rec.global_frame[_C.island_id[i_cell]];

            loop_data{

                switch (Data_Dict[i_phase][i_data].type){

                    case temperature_data:
                    {
                        Balance[_i_balance].mass_integral += _C.data[_i_data] *

                            _C.volume[i_cell] * _C.vof[_i_vof] * Phase_Dict[i_phase].density * Phase_Dict[i_phase].heat_capacity;

                        break;
                    }
                    
                    case concentration_data:
                    {
                        Balance[_i_balance].mass_integral += _C.data[_i_data] *

                            _C.volume[i_cell] * _C.vof[_i_vof] * Phase_Dict[i_phase].density;

                        break;
                    }
                    
                    case generic_data:
                    {
                        Balance[i_phase][i_data].mass_integral += _C.data[i_phase][i_cell][i_data];

                        break;
                    }
                    
                    default: break;
                }
            }
        }

        // calc. Balance.mass_integral_global
        loop_data{

            Balance[_i_balance].mass_integral_global = PRF_GRSUM1(Balance[_i_balance].mass_integral);
        }

#endif      
    }

    void balance_init_source(const int i_layer, const int i_phase)
    {
#if RP_NODE


#if 1   // local vars

        int     i_data;

#endif
        
        // reset Balance.mass_source
        loop_data{

            Balance[_i_balance].mass_source = 0.0;

            Balance[_i_balance].mass_source_global = 0.0;
        }

#endif      
    }

    void balance_update_source(const int i_layer, const int i_phase)
    {
#if RP_NODE

#if 1   // local vars

        int     i_data;

#endif
        
        // add sources to Balance.mass_integral_target
        loop_data{

            Balance[_i_balance].mass_integral_target += Balance[_i_balance].mass_source;

            Balance[_i_balance].mass_source_global = PRF_GRSUM1(Balance[_i_balance].mass_source);

            Balance[_i_balance].mass_integral_target_global += Balance[_i_balance].mass_source_global;
        }
        
#endif      
    }

    void balance_init_cross_partition_fluxes(const int i_layer, const int i_phase)
    {
#if RP_NODE

#if 1   // local vars

        int     i_data, i_node, i_node2;

#endif
    
        // init Balance.node2node_flux
        loop_data{

            if(Balance_Dict[i_phase][i_data].type == per_node_balancing){

                for(i_node = 0; i_node < (node_last + 1); i_node++){

                    for(i_node2 = 0; i_node2 < (node_last + 1); i_node2++){

                        Balance[i_phase][i_data].node2node_flux[i_node][i_node2] = 0.0;
                    }
                }
            }
        }

#endif      
    }

    void balance_update_cross_partition_fluxes(const int i_layer, const int i_phase)
    {
#if RP_NODE

#define _local_debug_flag   1

#if 1   // local vars

    //int     i_data;

#endif

#undef _local_debug_flag

#endif      
    }
    
    void balance_update_error(const int i_layer, const int i_phase)
    {
#if RP_NODE

#if 1   // local vars

    int     i_data;

#endif

        // calc. Balance.mass_error
        loop_data{

            Balance[_i_balance].mass_error =

                Balance[_i_balance].mass_integral_target - Balance[_i_balance].mass_integral;

            Balance[_i_balance].mass_error_global = PRF_GRSUM1(Balance[_i_balance].mass_error);
        }

#endif      
    }

    void balance_update(const int i_phase)
    {
#if RP_NODE
        int i_layer;
        
        i_layer = Solver.current_layer;
        
        balance_update_mass(i_layer, i_phase);
        
        balance_update_source(i_layer, i_phase);
        
        balance_update_cross_partition_fluxes(i_layer, i_phase);
        
        balance_update_error(i_layer, i_phase);
#endif      
    }

    void balance_correct(const int i_phase)
    {
#if RP_NODE

    // TODO: Avoid code duplications for different data types!!

#if 1   // local vars

    int     i_layer, i_data, i_while, i_frame, i_cell, i_face;
    
    int     balance_error_exists, c0, c1, c, i_frame_c0, i_frame_c1;
    
    double  available_exchange, vol_flip, exchange_ratio;

#endif

        i_layer = Solver.current_layer;
        
        if((Solver.global_run_counter % Solver_Dict.balance_correction_update) == 0){

            loop_data{

                switch (Data_Dict[i_phase][i_data].type){

                    case generic_data:
                    {
                        
                        i_while = 0;

                        balance_error_exists = 1;

                        while ((balance_error_exists) && (i_while < Balance_Dict[i_phase][i_data].max_correction_loops)){

                            loop_int_cells{

                                _C.data_swap[i_phase][i_cell][i_data] = 0.0;
                            }

                            available_exchange = 0.0;

                            loop_int_faces{

                                c0 = _F.c0[i_face];
                                c1 = _F.c1[i_face];

                                available_exchange += 0.5 * fabs(_C.data[i_phase][c1][i_data] - _C.data[i_phase][c0][i_data]) * Solver_Dict.face_swap_max_per_loop;
                            }

                            if(Balance_Dict[i_phase][i_data].type == global_balancing){

                                available_exchange = PRF_GRSUM1(available_exchange);
                            }

                            if(available_exchange > fabs(Balance[i_phase][i_data].mass_error_global)){

                                if(available_exchange > 0.0){

                                    exchange_ratio = fabs(Balance[i_phase][i_data].mass_error_global) / available_exchange;
                                }
                                else{
                                    exchange_ratio = 0.0;
                                }
                            }
                            else{

                                exchange_ratio = 1.0;
                            }

                            loop_int_faces{

                                c0 = _F.c0[i_face];
                                c1 = _F.c1[i_face];

                                if(_C.data[i_phase][c0][i_data] > _C.data[i_phase][c1][i_data]){

                                    c = c0, c1 = c0, c0 = c;
                                }

                                if(_C.data[i_phase][c0][i_data] < _C.data[i_phase][c1][i_data]){

                                    if(Balance[i_phase][i_data].mass_error_global > 0.0){

                                        _C.data_swap[i_phase][c0][i_data] += 0.5 * exchange_ratio *

                                            (_C.data[i_phase][c1][i_data] - _C.data[i_phase][c0][i_data]) * Solver_Dict.face_swap_max_per_loop;
                                    }

                                    if(Balance[i_phase][i_data].mass_error_global < 0.0){

                                        _C.data_swap[i_phase][c1][i_data] -= 0.5 * exchange_ratio *

                                            (_C.data[i_phase][c1][i_data] - _C.data[i_phase][c0][i_data]) * Solver_Dict.face_swap_max_per_loop;
                                    }
                                }
                            }

                            Balance[i_phase][i_data].mass_integral = 0.0;

                            loop_int_cells{

                                _C.data[i_phase][i_cell][i_data] += _C.data_swap[i_phase][i_cell][i_data];

                                Balance[i_phase][i_data].mass_integral += _C.data[i_phase][i_cell][i_data];
                            }

                            Balance[i_phase][i_data].mass_integral_global = PRF_GRSUM1(Balance[i_phase][i_data].mass_integral);

                            Balance[i_phase][i_data].mass_error_global = Balance[i_phase][i_data].mass_integral_target_global - Balance[i_phase][i_data].mass_integral_global;

                            if(fabs(Balance[i_phase][i_data].mass_error_global) < (Balance_Dict[i_phase][i_data].accuracy_level * Balance[i_phase][i_data].mass_integral_target_global)){

                                balance_error_exists = 0;
                            }

                            i_while++;
                        }

                        if(i_while == Balance_Dict[i_phase][i_data].max_correction_loops){

                            Message0("\nWARNING: Balance for i_phase %d i_data %d beyond accuracy level %f", i_phase, i_data, Balance_Dict[i_phase][i_data].accuracy_level);
                        }

                        break;
                    }

                    case concentration_data:
                    {
                        i_while = 0;

                        balance_error_exists = 1;

                        while ((balance_error_exists) && (i_while < Balance_Dict[i_phase][i_data].max_correction_loops)){

                            // init. _C.data_swap
                            loop_int_cells{

                                _C.data_swap[_i_data] = 0.0;
                            }

                            available_exchange = 0.0;

                            loop_int_faces{

                                c0 = _F.c0[i_face];
                                c1 = _F.c1[i_face];
                                
                                if(_C.data[_c0_data] > _C.data[_c1_data]){

                                    c = c0; c0 = c1; c1 = c;
                                }

                                if(_C.data[_c1_data] > _C.data[_c0_data]){

                                    i_frame_c0 = Rec.global_frame[_C.island_id[c0]];
                                    i_frame_c1 = Rec.global_frame[_C.island_id[c1]];

                                    if((_C.volume[c0] * _C.vof[i_frame_c0][c0][i_phase]) < (_C.volume[c1] * _C.vof[i_frame_c1][c1][i_phase])){

                                        vol_flip = _C.volume[c0] * _C.vof[i_frame_c0][c0][i_phase];
                                    }
                                    else{
                                        vol_flip = _C.volume[c1] * _C.vof[i_frame_c1][c1][i_phase];
                                    }

                                    available_exchange += 0.5 * (_C.data[_c1_data] - _C.data[_c0_data]) *

                                        vol_flip * Phase_Dict[i_phase].density * Solver_Dict.face_swap_max_per_loop;
                                }
                            }

                            if(Balance_Dict[i_phase][i_data].type == global_balancing){

                                available_exchange = PRF_GRSUM1(available_exchange);

                                if(available_exchange > fabs(Balance[i_phase][i_data].mass_error_global)){

                                    if(available_exchange > 0.0){

                                        exchange_ratio = fabs(Balance[i_phase][i_data].mass_error_global) /

                                            available_exchange;
                                    }
                                    else{
                                        exchange_ratio = 0.0;
                                    }
                                }
                                else{

                                    exchange_ratio = 1.0;
                                }
                            }
                            else{

                                exchange_ratio = 0.0;
                            }

                            loop_int_faces{

                                c0 = _F.c0[i_face];
                                c1 = _F.c1[i_face];

                                if(_C.data[_c0_data] > _C.data[_c1_data]){

                                    c = c0, c1 = c0, c0 = c;
                                }

                                if(_C.data[_c0_data] < _C.data[_c1_data]){

                                    i_frame_c0 = Rec.global_frame[_C.island_id[c0]];
                                    i_frame_c1 = Rec.global_frame[_C.island_id[c1]];

                                    if((_C.volume[c0] * _C.vof[i_frame_c0][c0][i_phase]) < (_C.volume[c1] * _C.vof[i_frame_c1][c1][i_phase])){

                                        vol_flip = _C.volume[c0] * _C.vof[i_frame_c0][c0][i_phase];
                                    }
                                    else{
                                        vol_flip = _C.volume[c1] * _C.vof[i_frame_c1][c1][i_phase];
                                    }

                                    if(Balance[_i_balance].mass_error_global > 0.0){

                                        _C.data_swap[_c0_data] += exchange_ratio * (_C.data[_c1_data] - _C.data[_c0_data]) *

                                            vol_flip * Phase_Dict[i_phase].density * Solver_Dict.face_swap_max_per_loop;
                                    }

                                    if(Balance[_i_balance].mass_error_global < 0.0){

                                        _C.data_swap[_c1_data] -= exchange_ratio * (_C.data[_c1_data] - _C.data[_c0_data]) *

                                            vol_flip * Phase_Dict[i_phase].density * Solver_Dict.face_swap_max_per_loop;
                                    }
                                }
                            }

                            Balance[_i_balance].mass_integral = 0.0;

                            loop_int_cells{

                                i_frame = Rec.global_frame[_C.island_id[i_cell]];

                                if((_C.volume[i_cell] * _C.vof[_i_vof] * Phase_Dict[i_phase].density) > 0.0){

                                    _C.data[_i_data] = (_C.data[_i_data] * _C.volume[i_cell] * _C.vof[_i_vof] * Phase_Dict[i_phase].density + _C.data_swap[_i_data]) /

                                        (_C.volume[i_cell] * _C.vof[_i_vof] * Phase_Dict[i_phase].density);
                                }

                                Balance[_i_balance].mass_integral += _C.data[_i_data] *

                                    _C.volume[i_cell] * _C.vof[_i_vof] * Phase_Dict[i_phase].density;
                            }

                            Balance[i_phase][i_data].mass_integral_global = PRF_GRSUM1(Balance[i_phase][i_data].mass_integral);

                            Balance[i_phase][i_data].mass_error_global = Balance[i_phase][i_data].mass_integral_target_global - Balance[i_phase][i_data].mass_integral_global;

                            if(fabs(Balance[i_phase][i_data].mass_error_global) <

                                (Balance_Dict[i_phase][i_data].accuracy_level * Balance[i_phase][i_data].mass_integral_target_global)){

                                balance_error_exists = 0;
                            }

                            i_while++;
                        }
                        
                        // i_while = PRF_GIHIGH1(i_while);
                        
                        if(i_while == Balance_Dict[i_phase][i_data].max_correction_loops){

                            Message0("\nWARNING: Balance for i_phase %d i_data %d beyond accuracy level %f", i_phase, i_data, Balance_Dict[i_phase][i_data].accuracy_level);
                        }

                        break;
                    }

                    case temperature_data:
                    {
                        
                        i_while = 0;

                        balance_error_exists = 1;

                        while ((balance_error_exists) && (i_while < Balance_Dict[i_phase][i_data].max_correction_loops)){

                            loop_int_cells{

                                _C.data_swap[_i_data] = 0.0;
                            }

                            available_exchange = 0.0;

                            loop_int_faces{

                                c0 = _F.c0[i_face];
                                c1 = _F.c1[i_face];

                                if(_C.data[_c0_data] > _C.data[_c1_data]){

                                    c = c0; c0 = c1; c1 = c;
                                }

                                if(_C.data[_c1_data] > _C.data[_c0_data]){

                                    i_frame_c0 = Rec.global_frame[_C.island_id[c0]];
                                    i_frame_c1 = Rec.global_frame[_C.island_id[c1]];

                                    if((_C.volume[c0] * _C.vof[i_frame_c0][c0][i_phase]) < (_C.volume[c1] * _C.vof[i_frame_c1][c1][i_phase])){

                                        vol_flip = _C.volume[c0] * _C.vof[i_frame_c0][c0][i_phase];
                                    }
                                    else{
                                        vol_flip = _C.volume[c1] * _C.vof[i_frame_c1][c1][i_phase];
                                    }

                                    available_exchange += 0.5 * (_C.data[_c1_data] - _C.data[_c0_data]) *

                                        vol_flip * Phase_Dict[i_phase].density * Phase_Dict[i_phase].heat_capacity *

                                        Solver_Dict.face_swap_max_per_loop;
                                }
                            }

                            if(Balance_Dict[i_phase][i_data].type == global_balancing){

                                available_exchange = PRF_GRSUM1(available_exchange);

                                if(available_exchange > fabs(Balance[i_phase][i_data].mass_error_global)){

                                    if(available_exchange > 0.0){

                                        exchange_ratio = fabs(Balance[i_phase][i_data].mass_error_global) /

                                            available_exchange;
                                    }
                                    else{
                                        exchange_ratio = 0.0;
                                    }
                                }
                                else{

                                    exchange_ratio = 1.0;
                                }
                            }
                            else{

                                exchange_ratio = 0.0;
                            }

                            loop_int_faces{

                                c0 = _F.c0[i_face];
                                c1 = _F.c1[i_face];

                                if(_C.data[_c0_data] > _C.data[_c1_data]){

                                    c = c0, c1 = c0, c0 = c;
                                }

                                if(_C.data[_c0_data] < _C.data[_c1_data]){

                                    i_frame_c0 = Rec.global_frame[_C.island_id[c0]];
                                    i_frame_c1 = Rec.global_frame[_C.island_id[c1]];

                                    if((_C.volume[c0] * _C.vof[i_frame_c0][c0][i_phase]) < (_C.volume[c1] * _C.vof[i_frame_c1][c1][i_phase])){

                                        vol_flip = _C.volume[c0] * _C.vof[i_frame_c0][c0][i_phase];
                                    }
                                    else{
                                        vol_flip = _C.volume[c1] * _C.vof[i_frame_c1][c1][i_phase];
                                    }

                                    if(Balance[i_phase][i_data].mass_error_global > 0.0){

                                        _C.data_swap[_c0_data] += exchange_ratio * (_C.data[_c1_data] - _C.data[_c0_data]) *

                                            vol_flip * Phase_Dict[i_phase].density * Phase_Dict[i_phase].heat_capacity *

                                            Solver_Dict.face_swap_max_per_loop;
                                    }

                                    if(Balance[i_phase][i_data].mass_error_global < 0.0){

                                        _C.data_swap[_c1_data] -= exchange_ratio * (_C.data[_c1_data] - _C.data[_c0_data]) *

                                            vol_flip * Phase_Dict[i_phase].density * Phase_Dict[i_phase].heat_capacity *

                                            Solver_Dict.face_swap_max_per_loop;
                                    }
                                }
                            }

                            Balance[i_phase][i_data].mass_integral = 0.0;

                            loop_int_cells{

                                i_frame = Rec.global_frame[_C.island_id[i_cell]];

                                if((_C.volume[i_cell] * _C.vof[_i_vof] * Phase_Dict[i_phase].density * Phase_Dict[i_phase].heat_capacity) > 0.0){

                                    _C.data[_i_data] = (_C.data[_i_data] * _C.volume[i_cell] * _C.vof[i_frame][i_cell][i_phase] *

                                        Phase_Dict[i_phase].density * Phase_Dict[i_phase].heat_capacity + _C.data_swap[_i_data]) /

                                        (_C.volume[i_cell] * _C.vof[_i_vof] * Phase_Dict[i_phase].density * Phase_Dict[i_phase].heat_capacity);
                                }

                                Balance[_i_balance].mass_integral += _C.data[_i_data] *

                                    _C.volume[i_cell] * _C.vof[_i_vof] * Phase_Dict[i_phase].density * Phase_Dict[i_phase].heat_capacity;
                            }

                            Balance[_i_balance].mass_integral_global = PRF_GRSUM1(Balance[_i_balance].mass_integral);

                            Balance[_i_balance].mass_error_global = Balance[_i_balance].mass_integral_target_global -

                                Balance[_i_balance].mass_integral_global;

                            if(fabs(Balance[_i_balance].mass_error_global) <

                                (Balance_Dict[_i_balance].accuracy_level * Balance[_i_balance].mass_integral_target_global)){

                                balance_error_exists = 0;
                            }

                            i_while++;
                        }

                        if(i_while == Balance_Dict[_i_balance].max_correction_loops){

                            Message0("\nWARNING: Balance for i_phase %d i_data %d beyond accuracy level %f",

                                i_phase, i_data, Balance_Dict[_i_balance].accuracy_level);
                        }

                        break;
                    }
                }
            }
        }

#endif      
    }

    void balance_control_conc_sum(const int i_phase)
    {
#if RP_NODE

#if 1   // local vars

        int     i_layer, i_data, i_cell;
        
        double  sum_of_conc;

#endif

        i_layer = Solver.current_layer;

        if(Solver_Dict.control_conc_sum_on){

            if(Phase_Dict[i_phase].number_of_concentration_data > 1){

                loop_cells{

                    sum_of_conc = 0.0;

                    // crop conc values to [0..1], calc sum_of_conc
                    loop_data{

                        if(Data_Dict[i_phase][i_data].type == concentration_data){
                            
                            if(_C.data[_i_data] < 0.0){
                                
                                _C.data[_i_data] = 0.0;
                            }
                            else if(_C.data[_i_data] > 1.0){
                                
                                _C.data[_i_data] = 1.0;
                            }

                            sum_of_conc += _C.data[_i_data];
                        }
                    }

                    // adapt conc values
                    loop_data{

                        if(Data_Dict[i_phase][i_data].type == concentration_data){

                            if(sum_of_conc > 0.0){

                                _C.data[_i_data] /= sum_of_conc;
                            }
                        }
                    }
                
                }
            }

        }

#endif      
    }
    
#endif
