## Example of Program Structure {#example_program}

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~{.c}

    #include "rCFD_library.h"

    void my_set_solver_dict(void *handle)
    {
        rcfd_set_dict_property_r(handle, "Solver_Dict", -1, -1, -1, "global_time_step", 0.005);
        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_frames", 100);
        rcfd_set_dict_property_i(handle, "Solver_Dict", -1, -1, -1, "number_of_runs", 100);
    }

    void my_set_cell_dict(void *handle, const short i_layer)
    {
        int number_of_int_cells, number_of_ext_cells;

        // set internal and external cell count
        ...

        rcfd_set_dict_property_i(handle, "Cell_Dict", i_layer, -1, -1, "number_of_int_cells", number_of_int_cells);
        rcfd_set_dict_property_i(handle, "Cell_Dict", i_layer, -1, -1, "number_of_ext_cells", number_of_ext_cells);
    }

    void my_set_face_dict(void *handle, const short i_layer)
    {
        int number_of_int_faces, number_of_ext_faces;

        // set internal and external face count
        ...

        rcfd_set_dict_property_i(handle, "Face_Dict", i_layer, -1, -1, "number_of_int_faces", number_of_int_faces);
        rcfd_set_dict_property_i(handle, "Face_Dict", i_layer, -1, -1, "number_of_ext_faces", number_of_ext_faces);
    }

    void my_init_cells(void *handle, const short i_layer)
    {
        int i_cell;
        int cell_count      = rcfd_get_cell_count (handle, i_layer);
        double **cell_x     = rcfd_get_cell_center(handle, i_layer);
        double *cell_volume = rcfd_get_cell_volume(handle, i_layer);

        for (i_cell = 0; i_cell < cell_count; ++i_cell) {

            // set cell position and volume
            ...
        }
    }

    void my_init_faces(void *handle, const short i_layer)
    {
        int i_face;
        int face_count      = rcfd_get_face_count(handle, i_layer);
        int *face_c0        = rcfd_get_face_c0   (handle, i_layer);
        int *face_c1        = rcfd_get_face_c1   (handle, i_layer);
        double  **face_area = rcfd_get_face_area (handle, i_layer);

        for (i_face = 0; i_face < face_count; ++i_face) {

            // set c0, c1, face area vector
            ...
        }
    }

    void my_init_cell_hosts(void *handle, const short i_layer)
    {
        int i_cell;
        int cell_count = rcfd_get_cell_count(handle, i_layer);
        int *cell_host = rcfd_get_cell_host (handle, i_layer);

        for (i_cell = 0; i_cell < cell_count; ++i_cell) {

            // set cell host
            ...
        }
    }

    int main(int argc, char **argv)
    {
        void *myrcfd;

        rcfd_open_no_mpi(0, NULL, &myrcfd);

        rcfd_register_user_function(myrcfd, "user_set_solver_dict", (void(*)(void))my_set_solver_dict);
        rcfd_register_user_function(myrcfd, "user_set_cell_dict",   (void(*)(void))my_set_cell_dict);
        rcfd_register_user_function(myrcfd, "user_set_face_dict",   (void(*)(void))my_set_face_dict);
        rcfd_register_user_function(myrcfd, "user_init_cells",      (void(*)(void))my_init_cells);
        rcfd_register_user_function(myrcfd, "user_init_faces",      (void(*)(void))my_init_faces);
        rcfd_register_user_function(myrcfd, "user_init_cell_hosts", (void(*)(void))my_init_cell_hosts);

        rcfd_init(myrcfd, RCFD_MODE_RUN);

        rcfd_read_db(myrcfd);

        rcfd_run(myrcfd);

        rcfd_close(myrcfd);

        return 0;
    }

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

