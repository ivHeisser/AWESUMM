/*----------------------------------------------------------------*/
/*     Forest for a Tree Structured Database                      */
/*                                                                */
/*     Developed by Alexei Vezolainen                             */
/*                                                                */
/*     Please respect all the time and work                       */
/*     that went into the development of the code.                */
/*                                                                */
/*----------------------------------------------------------------*/
#ifndef DATABASE_FOREST_H
#define DATABASE_FOREST_H

//#define MIN(a,b) (((a)<(b)) ? (a) : (b))

#include "../common_IDs.h"       // common variables and constants
#include "type_level.h"          // Type_level link list
#include "node.h"                // Node
#include "global_variables.h"
#include "tree.h"
#include "memory_management.h"


/* //#include <stdlib.h>  // JDR  */
/* #include <cstdlib> // JDR  */
/* #include <cstdio> // JDR  */

/* #ifdef EBUG_SAFE */
/* #include <iostream> */
/* #endif */

#include <vector>



namespace wlt_db {



using std::vector;
/* #include <bitset> */

/* #include <execinfo.h> */




#define IWLT_I_P 0              /// iwlt stored as ival[IWLT_I_P] for amr::interpolate




/*-----------------------------------------------------------------------------------------*/
/*  Various optimization parameters                                                        */
/*-----------------------------------------------------------------------------------------*/
#define DIM_MAX 4                                   // Maximum possible dimension
//#define FIX_COORD_DATABASE_TREE                   // Static coordinate array Node.ii[]
//#define FIX_FINEST_MESH_DATABASE_TREE             // Static Global_variables and Forest.FINEST_MESH
//#define FIX_OPT1_FACTOR_DATABASE_TREE             // Static Forest.opt1_factor
//#define FIX_INDEX_ON_FINEST_MESH_DATABASE_TREE    // Static Forest.index_on_finest_mesh
// //#define FIX_DIM_LOOPS_DATABASE_TREE          // Set loops limits to 0:DIM_MAX






class Tree;
class Memory_management;



/*-----------------------------------------------------------------------------------------*/
/*  Forest class                                                                           */
/*-----------------------------------------------------------------------------------------*/
class Forest
{
 public:
  Type_level f_sig, f_gho;        // Type-level information lists
  Value* zero_val;                // Array of zero values
  
  Forest (const int*const, Global_variables*, Memory_management*, const int*const);
  ~Forest ();


  // parallel related functions --------------
  inline int get_proc () const { return par_rank; }
  void count_tree_nodes (const int*const, const int, int*, long*, Value*, const int);       //!AR 2/27/2011!  int*  changed to  long*
  int get_proc_by_coordinates (const int[], const int) const;
  void update_proc_info (const int*const);
  inline bool get_processor_of_the_node (const Node* const n) const
    {
      // return the node's processor based on its tlp index,
      // assumes that tlp index has been set for the node by Node::set_type_level()
      return n->tlp_index / f_sig.get_pow5();
    }
  
  // -----------------------------------------

  int add_by_coordinates (const int[], const int, Node*&, const int&, const bool);
  P_SIZE test_by_coordinates (const int[], const int);
  Node* get_root_by_jmax_coordinates (const int []);
  Node* get_initial_type_level_node (const int&, const int&, const int&, const int&, int*, const int&);
  Node* get_next_type_level_node (const int&, const int&, const int&, const int&, const Node*, const int&);


  void get_function_by_jmax_coordinates (const int* const x,
					 const int*const i_low, const int*const i_high,
					 Value* f_out);

  //  void add_locally(const int[], Node*&, const int&, const int&, const bool);

  int calc_face_type_index (const int coord []) {
    //    non-periodic:      periodic for X:
    //
    //    Y   6  7  8          7 7 .
    //    |   3  4  5          4 4 .
    //    |   0  1  2          1 1 .
    //    |
    //    +------X
    int i,
      factor = 1,
      new_index = 0;
    for (i=0; i < DIM_NUM; ++i) {
      new_index += PERIODIC[i] * factor + (1-PERIODIC[i]) * factor *
	( MIN(1,coord[i]) + coord[i]/FINEST_MESH[i] );
      factor += factor<<1;
    }

    return new_index;  // from [0 .. 3^dim-1]
  }
  

  int set_nwlt_per_tree (int*, const int);
  void reshuffle ();
  void test_tlp (Type_level*);
  void clean_the_forest ();
  void delete_the_forest (int proc_to_exempt=-1);

  void print_info (bool verb=0, int print_tree_number=-1);

  inline int get_stat_nnodes () const { return stat_nnodes; }
  void count_nodes_to_visualize ();
  inline int get_number_of_trees () const { return number_of_trees; }
  inline Tree** get_trees () const { return trees; }
  inline int get_x_space () const { return x_space; }

  bool found_nonzero_child_link (const Node*, int&, const int&, int&);
  bool found_nonzero_child_link_bnd (const Node*, int&, const int&, int&);
  
#if TREE_VERSION == 1
  int find_node_tree_level (int*);  // 0 .. J_MAX-J_TREE
#endif
  

 private:
  const int DIM_NUM, J_MAX, J_TREE, VAL_NUM, VAL_NUM_I, 
    par_rank,
    par_size;
#if TREE_VERSION == 1
  const int QUAD;
#endif
  int *PERIODIC;
  

#ifndef FIX_INDEX_ON_FINEST_MESH_DATABASE_TREE
  int *index_on_finest_mesh;                               // ... local buffer for finest coordinates
#else
  int index_on_finest_mesh[DIM_MAX];
#endif
#ifndef FIX_OPT1_FACTOR_DATABASE_TREE
  int *opt1_factor;                                        // ... optimized factor array
#else
  int opt1_factor[DIM_MAX];
#endif
#ifndef FIX_FINEST_MESH_DATABASE_TREE
  int* FINEST_MESH;
#else
  int FINEST_MESH[DIM_MAX];
#endif
  
  
  int x_space_pos,                // ...
    x_space;                      // ... spacing in the grid of tree roots
  Global_variables *g;
  Memory_management *m;
  int number_of_trees;
  Tree **trees;                   // the trees of the forest be stored here
  int stat_nnodes;                // total number of nodes to visualize
  
  
  // ------ interpolation related -----------------
#if TREE_VERSION == 0
 private:
  void bisect_amr_cell
    (Node*, const int, const int);
  void add_central_amr_nodes
    ();
  void add_central_amr_nodes_aux
    (Node* node, int *coord, int *delta, vector <bool> &ch_typev, vector <bool> &mask);
  void join_sig_path_for_amr
    ();
  void get_coord_by_child_index
    (const Node*, const int, int[]);
  void make_amr_box
    (const int, Node**,
     const std::vector< int >&, const std::vector< int >&);
  bool search_smallest_amr
    (Node**, int&,
     const std::vector< float >&, const std::vector< std::vector<float> >&,
     const int);
#endif
  
 public:
  void make_amr
    ();
  void interpolate 
    (const Value*const, Value*, const int, const int*const, const int,
     const vector< vector<float> >&, const int);
  void interpolate_to_box
    (const Value*const u, const int nwlt, const int add_var_marker,
     Node**, float*,const int*const vars, const int vsize,
     const std::vector< float >& fxyz, const std::vector< std::vector<float> >&,
     int&, Value*);
  void interpolate_to_box_h
    (const Value*const u, const Value*const du, const int nwlt, const int add_var_marker,
     Node**, float*, float*,const int*const vars, const int vsize,
     const std::vector< float >&, const std::vector< std::vector<float> >&,
     int&, Value*);
  // ------ interpolation related -----------------
  
  
 public:
  /*!
   * Set tlp_index, i.e. level, wavelet type, and face type for the node
   * \param[in] node - the node
   * \param[in] proc - the processor the node belongs to
   */
  void set_type_level (Node* node, const int& proc);
  
  // change tlp_index according to the new owner processor of the node
  inline void update_type_level (Node* node, const int& old_p, const int& new_p) {
    node->tlp_index += f_sig.get_pow5()*(new_p-old_p);
  }
  
  
  
#ifdef EBUG
 private:
  void print_box (Node**);
 public:
  int test_amr_box (Node**,
		    const int,
		    const std::vector< float >&,
		    const std::vector< std::vector<float> >&,
		    const bool verb=0);
#endif
  
 private:
  // terminate the code with error "try using DB=db_tree instead"
  static void terminate (const char*);
};




} // namespace wlt_db



#endif /* DATABASE_FOREST_H */
