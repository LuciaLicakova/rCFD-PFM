#ifndef RCFD_SWAP
#define RCFD_SWAP

#include "rCFD_globals.h"
#include "rCFD_macros.h"
#include "rCFD_topo.h"

/* (C)  2023
    Stefan Pirker
    Particulate Flow Modelling
    Johannes Kepler University, Linz, Austria
    www.particulate-flow.at
*/

    void swap_data(const int i_layer, const int i_phase, const int i_data)
    {
#if RP_NODE

#define _local_debug_flag   1

#if 1   // local vars

    int     i_while, i_diff, i_frame, i_frame_c0, i_frame_c1, i_face, i_cell;
    
    int     number_of_diff_loops, c, c0, c1, swap_exchange_active;
    
    int     *active_swap_face = NULL;
    
    double  swap_per_loop, data_exchange, average_local_diff, local_cell_distance, local_face_area, max_local_swap_exchange;
    
    double  vol_c0, vol_c1, vol_flip, max_vol_flip;
    
    double  *local_swap_exchange = NULL;

#endif

    if(Solver_Dict.local_diff_on){
        
        switch (Data_Dict[i_phase][i_data].type){

            case concentration_data:
            {
                
                // init swap_exchange_active, calc swap exchange per face[i_face], set active_swap_face[i_face]
                {
                    // while loop
                    swap_exchange_active = 1;
                    
                    i_while = 0;
                    
                    // swap_exchange_per_face, active_swap_face
                    local_swap_exchange = (double*)malloc(_Face_Dict.number_of_faces * sizeof(double));
                    
                    active_swap_face = (int*)malloc(_Face_Dict.number_of_faces * sizeof(int));
                    
                    max_local_swap_exchange = 0.0;
                    
                    loop_faces{

                        c0 = _F.c0[i_face];
                        c1 = _F.c1[i_face];

                        i_frame_c0 = Rec.global_frame[_C.island_id[c0]];
                        i_frame_c1 = Rec.global_frame[_C.island_id[c1]];
                        
                        average_local_diff = (_C.local_diff[i_frame_c0][i_phase][c0] + _C.local_diff[i_frame_c1][i_phase][c1]) / 2.0;
                        
                        local_cell_distance = _cell_distance(i_layer, c0, c1);
                        
                        local_face_area = _face_area(i_layer, i_face);
                        
                        local_swap_exchange[i_face] = average_local_diff * local_face_area / local_cell_distance * 
                        
                            Solver_Dict.global_time_step;   // (m3)
                        
                        if(local_swap_exchange[i_face] > max_local_swap_exchange){
                            
                            max_local_swap_exchange = local_swap_exchange[i_face];
                        }
                        
                        if(fabs(local_swap_exchange[i_face]) > 0.0){
                            
                            active_swap_face[i_face] = 1;
                        }
                        else{
                            
                            active_swap_face[i_face] = 0;
                        }
                    }
                    
                    max_local_swap_exchange = PRF_GRSUM1(max_local_swap_exchange);
                    
                    _local_debug0("\n\nDEBUG swap_data: max_local_swap_exchange = %e\n", max_local_swap_exchange);
                }
                
                while((swap_exchange_active) && (i_while < Solver_Dict.face_swap_max_loops)){
                    
                    // init loop vars, _C.data_swap
                    {
                        i_while ++;
                        
                        swap_exchange_active = 0;

                        loop_cells{

                            _C.data_swap[_i_data] = 0.0;
                        }   

                    }
                    
                    loop_faces{
                    
                        if (active_swap_face[i_face]){
                            
                            // get neighboring cells, vof's, max vol_flip
                            {
                                c0 = _F.c0[i_face];
                                c1 = _F.c1[i_face];

                                i_frame_c0 = Rec.global_frame[_C.island_id[c0]];
                                i_frame_c1 = Rec.global_frame[_C.island_id[c1]];
                                
                                vol_c0 = _C.volume[c0] * _C.vof[i_frame_c0][c0][i_phase];
                                vol_c1 = _C.volume[c1] * _C.vof[i_frame_c1][c1][i_phase];

                                if(vol_c0 < vol_c1){

                                    max_vol_flip = vol_c0 * Solver_Dict.face_swap_max_per_loop;
                                }
                                else{
                                    max_vol_flip = vol_c1 * Solver_Dict.face_swap_max_per_loop;
                                }
                            }
                            
                            // calc. vol_flip
                            {
                                if(local_swap_exchange[i_face] <= max_vol_flip){
                                    
                                    vol_flip = local_swap_exchange[i_face];
                                    
                                    local_swap_exchange[i_face] = 0.0;
                                    
                                    active_swap_face[i_face] = 0;
                                }
                                else{

                                    vol_flip = max_vol_flip;
                                    
                                    local_swap_exchange[i_face] -= max_vol_flip;
                                }
                            }                                       
                            
                            // calc. data_exchange
                            {
                                if(_C.data[_c0_data] > _C.data[_c1_data]){

                                    c = c0; c0 = c1; c1 = c;
                                }

                                data_exchange = (_C.data[i_phase][c1][i_data] - _C.data[i_phase][c0][i_data]) / 2.;
                            }
                        
                            // update _C.data_swap
                            {
                                _C.data_swap[i_phase][c1][i_data] -= data_exchange * vol_flip;

                                _C.data_swap[i_phase][c0][i_data] += data_exchange * vol_flip;
                            }
                            
                            // update active_swap_face, swap_exchange_active
                            {
                                if(local_swap_exchange[i_face] > 0.0){
                                    
                                    swap_exchange_active ++;
                                }
                                else{
                                    
                                    active_swap_face[i_face] = 0;
                                }                                   
                            }
                        
                        }   // if active face
                    }

                    // update _C.data
                    {
                        loop_cells{

                            i_frame = Rec.global_frame[_C.island_id[i_cell]];

                            if((_C.volume[i_cell] * _C.vof[_i_vof]) > 0.0){

                                _C.data[_i_data] += _C.data_swap[_i_data] / (_C.volume[i_cell] * _C.vof[_i_vof]);
                            }
                        }   
                    }
                    
                    // map host data to corona cells
                    if(Solver_Dict.parallel_diffusion_on){
                
                        MPI_corona_communication_data(i_layer, i_phase, i_data, map_host_format);

                    }

                    // local debug
                    if(_local_debug_flag){
                        
                        swap_exchange_active = PRF_GISUM1(swap_exchange_active);
                        
                        _local_debug0("\n\nDEBUG data_swap: i_while = %d, swap_exchange_active = %d", 
                        
                            i_while, swap_exchange_active);
                    }
                    
                }   // while loop
                
                // free local vars
                {
                    
                    free( local_swap_exchange);
                    
                    free( active_swap_face);
                }
                
                break;
            }
        
        }

    }
    
    else{   // global diff
        
        switch (Data_Dict[i_phase][i_data].type){

            case concentration_data:
            {                             
                
                // define global number_of_diff_loops, swap_per_loop
                {
                    if(fabs(Data_Dict[i_phase][i_data].face_swap_diffusion) > Solver_Dict.face_swap_max_per_loop){

                        number_of_diff_loops = (int)(fabs(Data_Dict[i_phase][i_data].face_swap_diffusion) / Solver_Dict.face_swap_max_per_loop);  // ( > 1)

                        swap_per_loop = Data_Dict[i_phase][i_data].face_swap_diffusion / (double)number_of_diff_loops;
                    }
                    else{

                        number_of_diff_loops = 1;

                        swap_per_loop = Data_Dict[i_phase][i_data].face_swap_diffusion;
                    }
                }

                // perform face swaps until global diffusive fluxes are achieved
                for(i_diff = 0; i_diff < number_of_diff_loops; i_diff++){

                    /* init. data_swap */
                    loop_int_cells{

                        _C.data_swap[_i_data] = 0.0;
                    }

                    /* define swap masses */
                    loop_faces{

                        c0 = _F.c0[i_face];
                        c1 = _F.c1[i_face];

                        if(_C.data[_c0_data] > _C.data[_c1_data]){

                            c = c0; c0 = c1; c1 = c;
                        }

                        if(_C.data[_c1_data] > _C.data[_c0_data]){

                            // flip volume
                            {
                                i_frame_c0 = Rec.global_frame[_C.island_id[c0]];
                                i_frame_c1 = Rec.global_frame[_C.island_id[c1]];

                                if((_C.volume[c0] * _C.vof[i_frame_c0][c0][i_phase]) < (_C.volume[c1] * _C.vof[i_frame_c1][c1][i_phase])){

                                    vol_flip = _C.volume[c0] * _C.vof[i_frame_c0][c0][i_phase];
                                }
                                else{
                                    vol_flip = _C.volume[c1] * _C.vof[i_frame_c1][c1][i_phase];
                                }
                            }

                            // data_exchange
                            {
                                data_exchange = (_C.data[i_phase][c1][i_data] - _C.data[i_phase][c0][i_data]) / 2.;

                                if(swap_per_loop < 0.0){    // neg. diff.

                                    if((1.0 - _C.data[i_phase][c1][i_data]) < _C.data[i_phase][c0][i_data]){

                                        data_exchange = 1.0 - _C.data[i_phase][c1][i_data];
                                    }
                                    else{

                                        data_exchange = _C.data[i_phase][c0][i_data];
                                    }
                                }
                            }

                            // _C.data_swap
                            {
                                _C.data_swap[i_phase][c1][i_data] -= vol_flip * data_exchange * swap_per_loop;

                                _C.data_swap[i_phase][c0][i_data] += vol_flip * data_exchange * swap_per_loop;
                            }
                        }
                    }

                    /* update data by data_swap */
                    loop_int_cells{

                        i_frame = Rec.global_frame[_C.island_id[i_cell]];

                        if((_C.volume[i_cell] * _C.vof[_i_vof]) > 0.0){

                            _C.data[_i_data] += _C.data_swap[_i_data] / (_C.volume[i_cell] * _C.vof[_i_vof]);
                        }
                    }
                    
                    /* parallel diffusion: map host data to other nodes' corona cells */
                    if(Solver_Dict.parallel_diffusion_on){

                        MPI_corona_communication_data(i_layer, i_phase, i_data, map_host_format);
                        
                    }

                }

                break;
            }

        }       
        
    }

#endif      
    }
#endif
