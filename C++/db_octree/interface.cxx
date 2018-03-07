/*----------------------------------------------------------------*/
/*     Fortran-C Interface for a Tree Structured Database         */
/*                                                                */
/*     Developed by Alexei Vezolainen                             */
/*                                                                */
/*     Please respect all the time and work                       */
/*     that went into the development of the code.                */
/*                                                                */
/*----------------------------------------------------------------*/
#include <fstream>
#include <iostream>
#include <string.h>


#include "octree.h"
#include "../common_IDs.h"
#include "../interface.h"
#include "global_variables.h"
#include "data.h"
#include "forest.h"
#include "memory_management.h"


wlt_db::Memory_management *m;

namespace wlt_db {

// ---------------------------- global variables
Global_variables *g;
Forest *f;
  //Memory_management *m;
  //AMR *amr;
// ---------------------------- static members
Forest* Tree::f = 0;
Global_variables* Tree::g = 0;
Memory_management* Tree::m = 0;

int Tree::tsize = 0, Tree::tsize_pos = 0;




// // DEBUG only, does not need to be included into lowercase.h
// #define DB_PRINT_INFO db_print_info_
// extern "C" void DB_PRINT_INFO () {
// #ifdef EBUG_SAFE
//   f->print_info (true);
//   std::cout.flush ();
// #endif
// }
// extern "C" void db1_ (const P_SIZE* p_in) {
//   Node* n = (Node*) *p_in;
//   printf ("testing node [%d %d] at %d, tlp=%p, id=%d\n",
// 	  n->ii[0],n->ii[1],g->par_rank,n->get_tlp(),n->id);
//   if ( n->get_tlp() == & f->f_sig ) printf ("of SIG list\n");
//   if ( n->get_tlp() == & f->f_gho ) printf ("of GHO list\n");
// }


/*----------------------------------------------------------------------
  ---   MODE==1   ---
  Count/write boundary nodes for the requested trees
  tree_num      - array of (tree number, direction) pairs
  tree_num_size - size
  out_num       - returned array - number of nodes in each tree
  nodes         - returned array - 1D coordinates of the boundary nodes
  values        - returned array - function values of the boundary nodes
  ---   MODE==0   ---
  Count/write nodes for the requested trees
  tree_num      - array of tree numbers
  tree_num_size - size
  out_num       - returned array - number of nodes in each tree
  nodes         - returned array of (1D coordinate, ID) pairs of the boundary nodes
  values        - returned array - function values of the boundary nodes
  ----------------------------------------------------------------------*/
void DB_COUNT_TREE_NODES
(const int*const tree_num, const int*const tree_num_size, int* out_num, const int*const mode) {
  std::cout<<"in DB_COUNT_TREE_NODES"<<std::endl;
  exit(5);
  //f->count_tree_nodes (tree_num, *tree_num_size, out_num, 0, 0, *mode);           // count tree nodes
}
void DB_WRITE_TREE_NODES
(const int*const tree_num, const int*const tree_num_size, int* out_num, long* nodes, Value* values, const int*const mode) {  //!AR 2/27/2011!  int* nodes  changed to  long* nodes
  std::cout<<"in DB_WRITE_TREE_NODES"<<std::endl;
  exit(5);
  f->count_tree_nodes (tree_num, *tree_num_size, out_num, nodes, values, *mode);  // write 1D coordinate and values
}

/*----------------------------------------------------------------------
  Return 1 if node is in the list of significant/adjacent points,
  return 0 otherwise. This function to be used from db_tree
  indices subroutine to order wavelets similarly to db_wrk version.
  p_in       - pointer to the node
  out        - the returned output
  ----------------------------------------------------------------------*/
void DB_TEST_IF_IN_SIG_LIST_BY_POINTER( const P_SIZE* p_in, int* out ) {
  
  *out = 0;
  Node* n = (Node*) *p_in;
  if ( n->get_tlp() == & f->f_sig )
    *out = 1;
}




// /*----------------------------------------------------------------------
//   Extend the grid to an AMR grid by adding extra nodes
//   ----------------------------------------------------------------------*/
// void DB_MAKE_AMR () {
//   f->make_amr ();
// }
// /*----------------------------------------------------------------------
//   Write the comment line for AMR output file (less than 256 characters).
//   May be called once or any number of times.
//   ----------------------------------------------------------------------*/
// void DB_WRITE_AMR_COMMENT (const char* c, const int* const clen, const int* const ir, const int* const ii) {
//   // c - string from FORTRAN c(1:clen)
//   char* name=new char[*clen+1];
//   strncpy ( name, c, *clen );
//   name[*clen]='\0';
  
//   amr->set_string_header (name);
//   amr->set_number_of_vars_to_output (*ir, *ii);
//   delete [] name;
// }
// /*----------------------------------------------------------------------
//   Set variable names (to be used in VTK writing)
//   nvar - variable number   \in [1..n_var]
//   c    - variable name     TRIM(u_variable_names(i))
//   clen - name length       LEN(TRIM(u_variable_names(i)))
//   ----------------------------------------------------------------------*/
// void DB_AMR_SET_VARIABLE_NAME (const int* nvar, const char* c, const int* const clen)
// {
//   char* name=new char[*clen+1];
//   strncpy ( name, c, *clen );
//   name[*clen]='\0';
  
//   for (int i=0; i<*clen; ++i)  // substitute spaces inside the variable name
//     if (name[i]==' ')          // (VTK will not take spaces, for example)
//       name[i] = '_';
  
//   amr->set_point_data_names ( *nvar, name );
//   delete [] name;
// }

// /*----------------------------------------------------------------------
//   Set coordinate vector, similar to xx(0:MAXVAL(nxyz),1:dim)
//   for a fixed dimension dim <-> xx(0:len,dim)
//   c_i - 1(integer coordinates) 0(real)
//   ----------------------------------------------------------------------*/
// void DB_AMR_SET_COORDINATES (const int* c_i, const int* len, const int* dim, const Value* xx)
// {
//   amr->set_coord_integer (*c_i);
//   if ( ! *c_i )
//     amr->set_coord_vector ( *len, *dim, xx );
// }
// /*----------------------------------------------------------------------
//   Write the AMR grid into a file in VTK format
//   (readable by Paraview or VisIt) for 2 or 3 dimensional case,
//   and into a simple text file (readable by XMGR) for 1D.
//   DB_MAKE_AMR () assumed to be called before that function.
//   File type (ft) is 'b' or 'a' for binary and ASCI respectively.
//   Use tetrahedra if (u_t) is 1, use blocks if it is 0.
//   ----------------------------------------------------------------------*/
// void DB_AMR_VTK_WRITE (const char* c, const int* const clen,  const char* ft, const int* u_t)
// {
//   // ft  - assumed to be a single character
//   // c - string from FORTRAN c(1:clen)
//   char* name=new char[*clen+1];
//   strncpy ( name, c, *clen );
//   name[*clen]='\0';
  
//   amr->set_param (*u_t);
//   amr->write_amr (name, ft);
//   delete [] name;
// }
// /*----------------------------------------------------------------------
//   Write the AMR grid into a file in EnSight Gold format
//   (readable by Ensight) for 2 or 3 dimensional case,
//   and into a simple text file (readable by XMGR) for 1D.
//   DB_MAKE_AMR () assumed to be called before that function.
//   File type (ft) is 'b' or 'a' for binary and ASCI respectively.
//   Use tetrahedra if (u_t) is 1, use blocks if it is 0.
//   ----------------------------------------------------------------------*/
// void DB_AMR_ENSGHT_WRITE (const char* c, const int* const clen,  const char* ft, const int* u_t)
// {
//   // ft  - assumed to be a single character
//   // c - string from FORTRAN c(1:clen)
//   char* name=new char[*clen+1];
//   strncpy ( name, c, *clen );
//   name[*clen]='\0';
  
//   amr->set_param (*u_t);
//   amr->write_amr_ensght (name, ft);
//   delete [] name;
// }
// /*----------------------------------------------------------------------
//   Write the AMR grid into a file in plot3d format
//   (readable by Tecplot) for 2 or 3 dimensional case,
//   and into a simple text file (readable by XMGR) for 1D.
//   DB_MAKE_AMR () assumed to be called before that function.
//   File type (ft) is 'b' or 'a' for binary and ASCI respectively.
//   Use tetrahedra if (u_t) is 1, use blocks if it is 0.
//   ----------------------------------------------------------------------*/
// void DB_AMR_PLOT3D_WRITE (const char* c, const int* const clen, const char* ft, const int* u_t)
// {
//   // ft  - assumed to be a single character
//   // c - string from FORTRAN c(1:clen)
//   char* name=new char[*clen+1];
//   strncpy ( name, c, *clen );
//   name[*clen]='\0';

//   amr->set_param (*u_t);
//   amr->write_amr_plot3d (name, ft);
//   delete [] name;
// }

// /*----------------------------------------------------------------------
//   Write the AMR grid into a file in CGNS format
//   (readable by Tecplot) for 2 or 3 dimensional case,
//   and into a simple text file (readable by XMGR) for 1D.
//   ----------------------------------------------------------------------*/
// void DB_AMR_CGNS_WRITE (const char* c, const int* const clen, const char* ft, const int* u_t)
// {
//   char* name=new char[*clen+1];
//   strncpy ( name, c, *clen );
//   name[*clen]='\0';
  
//   amr->set_param (*u_t);
//   amr->write_amr_cgns (name);
//   delete [] name;
// }

/*----------------------------------------------------------------------
  Interpolate function values to the given locations
  u         - u(1:nwlt, 1:n_var) - use that array if avm==1
  nwlt      - ...
  n_var     - ...
  du        - du(1:n_var,1:nwlt,1:dim)
  avm       - 0-functions are stored in DB, 1-iwlt is stored in DB as integer
  x         - array of points, FORTRAN x(1:x_dim,1:x_size)
  f         - returned array of interpolated function values, FORTRAN f(1:vars_size,1:x_size)
  x_dim     - first size of x array
  x_size    - second size of x and f arrays
  vars      - array of numbers of variables to interpolate for, FORTRAN vars(1:vars_size)
  vars_size - length of the array of numbers of variables, first size of f array
  mode      - 0 - direct interpolation, good for small arrays of x ( general approach )
  ...       - 1 - use preprocessing, good for large arrays ( uniform coordinates only )
  ...       - 2 - use preprocessing, good for large arrays ( general approach )
  order     - order of interpolation (0-linear)
  vtr       - variable # to put into .ren file for the volume renderer
  vtn       - name of the .ren file
  vtl       - length of the .ren file
  ----------------------------------------------------------------------*/
void DB_INTERPOLATE (const Value*const u, const int*const nwlt, const int*const n_var,
		     const Value*const du, const int*const avm,
		     const Value*const x, Value *f, const int*const x_dim, const int* const x_size,
		     const int*const vars, const int*const vars_size,
		     const int* const mode, const int* const order,
		     const int* const vtr, const char*const vtn, const int* const vtl)
{
  fprintf (stderr, "Error: DB_interpolate ()\n");
  fprintf (stderr, "Not ready for that database\n");
  exit (1);
}

/*----------------------------------------------------------------------
  Delete nodes marked as if from other processors from link lists and db
  ----------------------------------------------------------------------*/
void DB_CLEAN_OTHER_PROC_NODES () {
  std::cout<<"in DB_CLEAN_OTHER_PROC_NODES"<<std::endl;
  exit(5);
  // f->delete_the_forest (f->get_proc());
}
// #define DB_CLEAN_ALL_PROC_NODES db_clean_all_proc_nodes_
// extern "C" void DB_CLEAN_ALL_PROC_NODES () {
//   f->delete_the_forest ();
// }
/*----------------------------------------------------------------------
  Clean the nodes marked by ID==to_be_deleted from link lists and db
  ----------------------------------------------------------------------*/
void DB_UPDATE_DB ()
{
  f->clean_the_forest ();
}



/*----------------------------------------------------------------------
  Write Nwlt_per_Tree array for the current processor (to be used in load balancing)
  Nwlt_per_Tree     - number of significant+adjacent nodes per tree
  number_of_trees   - number of trees
  err               - zero if no errors
  ----------------------------------------------------------------------*/
void DB_SET_NWLT_PER_TREE (int *Nwlt_per_Tree, const int* const number_of_trees, int* err)
{
  
  std::cout<<"in DB_SET_NWLT_PER_TREE"<<std::endl;
  exit(5);
  //  *err = f->set_nwlt_per_tree (Nwlt_per_Tree, *number_of_trees);
}

/*----------------------------------------------------------------------
  Update tree-proc info
  ----------------------------------------------------------------------*/
void DB_UPDATE_PROC_INFO (const int*const procs)
{
  std::cout<<"in DB_UPDATE_PROC_INFO"<<std::endl;
  exit(5);
  //  f->update_proc_info (procs);
}


/*----------------------------------------------------------------------
  Redistribute the nodes in type-level lists to make sure that all "significant"
  or "adjacent" are in one list (sig) and all "ghost" are in another (gho).
  The nodes which are none of the above will be deleted from the lists (not roots - in old version)
  ----------------------------------------------------------------------*/
void DB_UPDATE_TYPE_LEVEL ()
{
  short int vindex,                                         // 1D index in tlp array
    vindexmax = g->TYPES_NUM*g->J_MAX*f->f_sig.get_pow3()* g->par_size;
  
  for ( vindex=0; vindex < vindexmax; vindex ++) { // ---- cycle tlp vector ----
    // first elements in the lists before any amendments
    Node *current_in_sig_list = f->f_sig.tlp_begin [vindex];
    Node *current_in_gho_list = f->f_gho.tlp_begin [vindex];
    Node *next_current;
    
    // (1) sweep through all the nodes in sig_adj list
    while (0 != current_in_sig_list) {
      next_current = current_in_sig_list->next_tlp;
      
      if ((current_in_sig_list->id & significant_id)
	  || (current_in_sig_list->id & adjacent_id)) {
	// do nothing
      } else {
	if (current_in_sig_list->id & ghost_id) {
	  // put the node into gho list (front)
	  f->f_sig.tlp_node_exclude (current_in_sig_list);
	  f->f_gho.tlp_node_include_f (current_in_sig_list);
	} else {
	  // exclude it from all the lists
	  // put it into del list
	  //if (current_in_sig_list->level != 0)
	  f->f_sig.tlp_node_exclude (current_in_sig_list);
	  current_in_sig_list->zero_value_vector (g->VAL_NUM, g->VAL_NUM_I);
	}
      }
      current_in_sig_list = next_current;
    }
    
    
    // (2) sweep through the nodes of gho list
    while (0 != current_in_gho_list) {
      next_current = current_in_gho_list->next_tlp;
      
      if ((current_in_gho_list->id & significant_id)
	  || (current_in_gho_list->id & adjacent_id)) {
	// put it into sig_adj list (front)
	f->f_gho.tlp_node_exclude (current_in_gho_list);
	f->f_sig.tlp_node_include_f (current_in_gho_list);
      } else {
	if (current_in_gho_list->id & ghost_id) {
	  // do nothing
	} else {
	  // exclude it from all the lists
	  // put it into del list
	  //if (current_in_gho_list->level != 0)
	  f->f_gho.tlp_node_exclude (current_in_gho_list);
	  current_in_gho_list->zero_value_vector (g->VAL_NUM, g->VAL_NUM_I);
	}
      }
      current_in_gho_list = next_current;
    }
  } // ---- cycle tlp vector ----
  
  
// #ifdef EBUG_SAFE
//   {
//     std::cout << "leaving  db_update_type_level : \n";
//     int num_sigvt=0, num_ghovt=0, num_delvt=0;    
//     for ( facetype=0; facetype < f->f_sig_adj.size(); facetype++)
//       for ( type=0; type < g->TYPES_NUM; type ++)
// 	for ( level=1; level <= g->J_MAX; level++) {
// 	  int tlp_index = type + (level-1) * g->TYPES_NUM;
// 	  num_sigvt += f->f_sig_adj[facetype].tlp_number_of_elements [tlp_index];
// 	  num_ghovt += f->f_gho[facetype].    tlp_number_of_elements [tlp_index];
// 	  //num_delvt += f->f_del[facetype].    tlp_number_of_elements [tlp_index];
// 	}
//     std::cout << "all the nodes : (sig,gho,del)=("
// 	 << num_sigvt << "," << num_ghovt << "," << num_delvt
// 	 << ")\n";
//     std::cout.flush();
//   }
// #endif
// #ifdef monitor
//   access_file << "\n#\t db_update_type_level\n";
// #endif
}

/*----------------------------------------------------------------------
  Remove the node from its link-list
  ----------------------------------------------------------------------*/
void DB_REMOVE_FROM_LIST_BY_POINTER (P_SIZE* p_in) {
  Node* node = (Node*) *p_in;
  if (node->get_tlp()) {
    node->get_tlp()->tlp_node_exclude (node);
    node->zero_value_vector (g->VAL_NUM, g->VAL_NUM_I);
    node->id = intermediate_id;
  }
}

/*----------------------------------------------------------------------
  Move points with ZERO (or OLD) ID from sig list to gho
  (changed to remove nodes from the lists and the database completely)
  ----------------------------------------------------------------------*/
void DB_MOVE_ZERO_SIG_TO_GHO ()
{
  int vindexmax = g->TYPES_NUM*g->J_MAX*f->f_sig.get_pow3()* g->par_size;

  // int num = 0;
  for (int vindex=0; vindex < vindexmax; ++vindex) {  // ---- 1D index in tlp vector ----
    // first elements in the list before any amendments
    Node *current_in_sig_list = f->f_sig.tlp_begin [vindex];
    Node *next_current;
    
    while (0 != current_in_sig_list) {                         // sweep through all the nodes in sig_adj list
      next_current = current_in_sig_list->next_tlp;
      
      if (!(current_in_sig_list->id & (significant_id | adjacent_id))) {
	f->f_sig.tlp_node_exclude (current_in_sig_list);
	
	//Oleg 05.02.2011: For scalar code, n_update /= 0, thus ghost values are used in adapt grid
#ifdef MULTIPROC //NOTE: make sure that the conditonal compiler is active for parallel case
    current_in_sig_list->zero_value_vector (g->VAL_NUM, g->VAL_NUM_I);
    current_in_sig_list->id = intermediate_id;
    //f->f_gho.tlp_node_include_b (current_in_sig_list); 
    //printtfPARALLEL();   // This erroneous line is intentionally added. By uncommenting it, you can make sure whether "#ifdef MULTIPROC" is working properly.
#else  
    f->f_gho.tlp_node_include_b (current_in_sig_list);
    //printfSERIAL();      // This erroneous line is intentionally added. By uncommenting it, you can make sure whether "#ifdef MULTIPROC" is working properly.
#endif
      }
      current_in_sig_list = next_current;
    }
  }                                                               // ---- 1D index in tlp vector ----
  //  printf ("DB_move_zero_sig_to_gho: moved %d nodes\n",num);
}

/*----------------------------------------------------------------------
  Access to the nodes of the given type and level

  Returns: num, ptr
  [which is the number of nodes in the list]
  [the pointer to the first node]
  ----------------------------------------------------------------------*/
void DB_GET_INITIAL_TYPE_LEVEL_NODE (const int*const proc, const int*const type, const int*const level, const int*const facetype,
				     int* num, P_SIZE* ptr, const int*const marker)
{
  Node* first_node =
    f->get_initial_type_level_node (*proc, *type, *level, *facetype, num, *marker);
  *ptr = (P_SIZE) first_node;

// #ifdef monitor
//   access (first_node);
// #endif
}

/*----------------------------------------------------------------------
  Access to the nodes of the given type and level
  previous_element - previous node of that type and level
  
  Returns: next_element
  [which is the pointer to the next node from the list
  of the nodes of given type and level, or 0 for the last element]
  ----------------------------------------------------------------------*/
void DB_GET_NEXT_TYPE_LEVEL_NODE (const int*const proc, const int*const type, const int*const level, const int*const facetype,
				  const P_SIZE* previous_element, P_SIZE* next_element,
				  const int*const marker)
{
  Node *previous_node, *next_node;
  previous_node = (Node*) *previous_element;
  next_node = f->get_next_type_level_node (*proc, *type, *level, *facetype, previous_node, *marker);
  *next_element = (P_SIZE) next_node;


// #ifdef monitor
//   access (next_node);
// #endif
}

/*----------------------------------------------------------------------
  Set values for the part of the vector of function values [1:VAL_NUM]
  p_in    - pointer to the node
  i_low   - starting index for the output vector
  i_high  - ending index
  f_in    - input vector of function values of size (i_high-i_low+!)
  ----------------------------------------------------------------------*/
void DB_SET_FUNCTION_BY_POINTER (const P_SIZE*const p_in,
				 const int*const i_low, const int*const i_high,
				 const Value*const f_in)
{
  //Node* node = (Node*) *p_in;
  for (int i=*i_low-1; i<*i_high; i++) {
    ((Node*) *p_in)->set_element_of_value_vector(i,*(f_in + i - *i_low + 1));
    //printf ("%e ",*(f_in + i - *i_low + 1));
  }
  //printf ("\n");


  // #ifdef monitor
  //   access (node);
  // #endif
}
void DB_SET_IFUNCTION_BY_POINTER (const P_SIZE*const p_in,
				  const int*const i_low, const int*const i_high,
				  const int*const f_in)
{
  for (int i=*i_low-1; i<*i_high; i++)
    ((Node*) *p_in)->set_element_of_ivalue_vector (i,*(f_in + i - *i_low + 1));
  
  
  // #ifdef monitor
  //   access ((Node*) *p_in);
  // #endif
}

/*----------------------------------------------------------------------
  Get part of the vector of function values [1:VAL_NUM] for the node
  p_in    - pointer to the node
  i_low   - starting index for the output vector
  i_high  - ending index
  
  Returns: f_out
  [vector of function values of size (i_high-i_low+1) ]
  If p_in == 0, return 0 vector of function values (DEBUG_SAFE only)
  ----------------------------------------------------------------------*/
void DB_GET_FUNCTION_BY_POINTER (const P_SIZE*const p_in,
				 const int*const i_low, const int*const i_high,
				 Value* f_out)
{


#ifdef EBUG_SAFE
  if (*p_in == 0) {                                                 // return 0 vector if input pointer is 0
    for (int pos=*i_low-1; pos < *i_high; pos++)
      *(f_out + pos - *i_low + 1) = (Value) 0.0;
    printf ("WARNING: DB_get_function_by_pointer()\n");
    printf ("DEBUG_SAFE forces zeroes into the function values for a zero pointer\n");
  } else {                                                          // return function values
#endif
    // ----- normal operational mode ------
    Value* vals = ((Node*) *p_in)->get_values();
    for (int pos=*i_low-1; pos < *i_high; pos++)
      *(f_out + pos - *i_low + 1) = vals [pos];
#ifdef EBUG_SAFE
  }
#endif


// #ifdef monitor
//   access ((Node*) *p_in);
// #endif
}
void DB_GET_FUNCTION_BY_JMAX_COORDINATES (const int*const x,
					  const int*const i_low, const int*const i_high,
					  Value* f_out)
{
  f->get_function_by_jmax_coordinates (x, i_low, i_high, f_out);
}

void DB_GET_IFUNCTION_BY_POINTER (const P_SIZE*const p_in,
				  const int*const i_low, const int*const i_high,
				  int* f_out)
{
  if (*p_in == 0) {
    for (int pos=*i_low-1; pos < *i_high; pos++) {
      *(f_out + pos - *i_low + 1) = 0;
    }
    return;
  } else {
    Node* node = (Node*) *p_in;
    int* vals = node->get_ivalues();
    
    for (int pos=*i_low-1; pos < *i_high; pos++) {
      *(f_out + pos - *i_low + 1) = vals [pos];
    }
  }


// #ifdef monitor
//   access ((Node*) *p_in);
// #endif
}

/*------------------------------------------------------------------------
  Set node ID to be equal to the given new ID. If the new ID corresponds
  to sig/adj list then move the node into sig/adj list.
  
  p_in  - stored in FORTRAN pointer
  id_in - new ID for the node
  ------------------------------------------------------------------------*/
void DB_SET_ID_BY_POINTER (const P_SIZE*const p_in, const int*const id_in)
{
   Node* node = (Node*) *p_in;
   int id = *id_in;


  if ((id & adjacent_id) || (id & significant_id)) {        // if ID is changed to sig/adj
    Type_level *node_tlp = node->get_tlp(),                 // ...
      *sig_tlp = &f->f_sig;                                 // ...
    
    if ( node_tlp != sig_tlp ) {                            // and if node was not in sig_adj list
      if (node_tlp == 0) {
	
	printf ("ERROR: in DB_set_id_by_pointer()\nplease contact the developers\n");
	exit(1);
	//f->set_type_level (node); // - UNCOMMENT THIS !!!!!! --------------------



      } else {
	node_tlp->tlp_node_exclude (node);                  // than move it into 
      }
      sig_tlp->tlp_node_include_b (node);                   // sig_adj link-list
    }
  }
  

  node->id  = id;
  

// #ifdef monitor
//   access (node);
// #endif
}

/*--------------------------------------------------------------------------
  Get node ID
  p_in - stored in FORTRAN pointer
  
  Returns: id_out
  [node ID, integer]
  --------------------------------------------------------------------------*/
void DB_GET_ID_BY_POINTER (const P_SIZE*const p_in, int* id_out)
{
  *id_out = ((Node*) *p_in)->id;


// #ifdef monitor
//   access ((Node*) *p_in);
// #endif
}


/*----------------------------------------------------------------------
  Get node ID
  x[dim] - coordinates at j_max level
  
  Returns: id_out
  [which is -1 if node does not exist]
  ----------------------------------------------------------------------*/
void DB_GET_ID_BY_JMAX_COORD (const int*const x, int* id_out)
{
  *id_out = -1;
  P_SIZE ptr = f->test_by_coordinates (x, g->J_MAX);
  if (ptr)
    *id_out = ((Node*) ptr)->id;
}
void DB_GET_ID_BY_JMAX_COORD_OR_ZERO (const int*const x, int* id_out)
{
  *id_out = 0;
  P_SIZE ptr = f->test_by_coordinates (x, g->J_MAX);
  if (ptr)
    *id_out = ((Node*) ptr)->id;
}
/*--------------------------------------------------------------------------
  Get vector of coordinates
  p_in   -  stored in FORTRAN pointer
  
  Returns: x
  [the vector of coordinates, in the units of the finest level J_max]
  --------------------------------------------------------------------------*/
void DB_GET_COORDINATES_BY_POINTER (const P_SIZE*const p_in, int *x)
{
  for (int i=0; i<g->DIM_NUM; ++i)
    *(x+i) = ((Node*) *p_in)->ii [i];
  
// #ifdef monitor
//   access ((Node*) *p_in);
// #endif
}

/*----------------------------------------------------------------------
  Test the presence of a node
  x[dim] - coordinates, in the units corresponding to node's level
  level  - the level
  
  Returns: ptr
  [which is the pointer to the existing node, or 0]
  ----------------------------------------------------------------------*/
void DB_TEST_NODE (const int*const x, const int*const level,
		   P_SIZE* ptr)
{
  *ptr = f->test_by_coordinates (x, *level);
}


/*----------------------------------------------------------------------
  Add the node
  x[dim] - coordinates, in the units corresponding to node's level
  level  - the level
  id_in  - ID for the node created

  Returns: out, ptr
  [which is the number of nodes created, including all new intermediate nodes]
  [integer pointer to the node created, or existing already, or 0 if error]
  ----------------------------------------------------------------------*/
void DB_ADD_NODE (const int*const x, const int*const level,
		  int* out, P_SIZE* ptr, const int*const id_in, const int*const front)
{
  Node *a;
  *out = f->add_by_coordinates (x, *level, a, *id_in, (bool) *front);
  *ptr = (P_SIZE) a;

// #ifdef monitor
//   access (a);
// #endif
}


/*----------------------------------------------------------------------
  Return processor's rank the node belongs to.
  x[dim] - coordinates, in the units corresponding to node's level
  level  - the level
  
  Returns: proc
  ----------------------------------------------------------------------*/
void DB_GET_PROC_BY_COORDINATES (const int* const x, const int *const level, int* proc)
{
   *proc = f->get_proc_by_coordinates(x, *level);
}

/*----------------------------------------------------------------------
  Cleans the memory occupied by the database, completely
  ----------------------------------------------------------------------*/
void DB_FINALIZE ()
{
  if( f ) delete f;             // OK, tree roots are deleted through stack
  f = NULL;
  if( m ) delete m;             // OK
  m = NULL;
  if( g ) delete g;             // OK
  g = NULL;
}

/*----------------------------------------------------------------------
  Returns the value of the parameter VAL_NUM (number of values in DB) */
void DB_GET_N_VALUES (int* n_vals ) {
  *n_vals = g->VAL_NUM;
}

/*----------------------------------------------------------------------
  Initialization of the database.
  m[dim] - number of points at the coarsest level, which is level 1
  p[dim] - periodicity marker (1 - periodic)
  j_tree - tree roots are the nodes of that level
  j_max  - maximum level of the mesh
  dim    - space dimension of the mesh (1,2,3,etc)
  f_num  - the size of real function vector
  if_num - the size of integer function vector
  p_size - total number of processors
  p_rank - rank of the current processor
  proc   - which processor each tree belongs to
  ----------------------------------------------------------------------*/
void DB_DECLARE_GLOBALS (const int* m, const int* p,
			 const int* j_tree, const int* j_max,
			 const int* dim,
			 const int* f_num, const int* if_num,
			 const int* p_size, const int* p_rank, const int*const procs)
{


  g = new Global_variables( m, p, *j_tree, *j_max, *f_num, *if_num, *dim, *p_size, *p_rank );
  ::m = new Memory_management( *dim, *f_num, *if_num,   // system_MM
			       *j_tree, *j_max );       // childclustering_MM
  
  
  int *x = new int [*dim];                         // find grid dimensions
  for (int i=0; i<*dim; i++)                       // at the level of
    x[i] = m[i] << (*j_tree-1);                    // the tree roots

  f = new Forest(x,g,::m,procs);
  delete [] x;
}

// /*----------------------------------------------------------------------
//   Reshuffle functions
//   ----------------------------------------------------------------------*/
// extern "C" void BD_RESHUFFLE_1 ()
// {
// //   f->reshuffle();
// }





} // namespace wlt_db
