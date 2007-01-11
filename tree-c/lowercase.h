/*
  Use flag -DDATABASE_INTERFACE_LOWERCASE in the correspondent
  makefile in makefiles.machine_specific/ in order to
  trunsform uppercase interface functions to lowercase
  (e.g. for the use with xlf compilers, instead of -U for the FORTRAN code)

  grep DB_ interface.h | \
  awk '/DB_/{sub(/^.*DB_/, "#define DB_"); print $1 " " $2 " " tolower($2)}' \
  | sort -u
*/
#ifndef DATABASE_INTERFACE_LOWERCASE_H
#define DATABASE_INTERFACE_LOWERCASE_H

#ifdef DATABASE_INTERFACE_LOWERCASE
#define DB_ADD_NODE db_add_node
#define DB_AMR_CGNS_WRITE db_amr_cgns_write
#define DB_AMR_PLOT3D_WRITE db_amr_plot3d_write
#define DB_AMR_SET_COORDINATES db_amr_set_coordinates
#define DB_AMR_SET_VARIABLE_NAME db_amr_set_variable_name
#define DB_AMR_VTK_WRITE db_amr_vtk_write
#define DB_DECLARE_GLOBALS db_declare_globals
#define DB_FINALIZE db_finalize
#define DB_GET_COORDINATES_BY_POINTER db_get_coordinates_by_pointer
#define DB_GET_FUNCTION_BY_POINTER db_get_function_by_pointer
#define DB_GET_ID_BY_POINTER db_get_id_by_pointer
#define DB_GET_IFUNCTION_BY_POINTER db_get_ifunction_by_pointer
#define DB_GET_INITIAL_TYPE_LEVEL_NODE db_get_initial_type_level_node
#define DB_GET_NEXT_TYPE_LEVEL_NODE db_get_next_type_level_node
#define DB_INTERPOLATE db_interpolate
#define DB_MAKE_AMR db_make_amr
#define DB_MAKE_AMR_NOADD db_make_amr_noadd
#define DB_MOVE_ZERO_SIG_TO_GHO db_move_zero_sig_to_gho
#define DB_READ_DB db_read_db
#define DB_SET_FUNCTION_BY_POINTER db_set_function_by_pointer
#define DB_SET_ID_BY_POINTER db_set_id_by_pointer
#define DB_SET_IFUNCTION_BY_POINTER db_set_ifunction_by_pointer
#define DB_TEST_NODE db_test_node
#define DB_UPDATE_DB db_update_db
#define DB_UPDATE_TYPE_LEVEL db_update_type_level
#define DB_WRITE_AMR_COMMENT db_write_amr_comment
#define DB_WRITE_DB db_write_db

#define RES_INIT res_init
#define RES_OPEN res_open
#define RES_WRITE res_write
#define RES_READ res_read
#define RES_CLOSE res_close
#define RES_FINALIZE res_finalize
#endif

#endif /* DATABASE_INTERFACE_LOWERCASE_H */
