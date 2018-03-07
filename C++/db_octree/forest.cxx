/*----------------------------------------------------------------*/
/*     Forest for a Tree Structured Database                      */
/*                                                                */
/*     Developed by Alexei Vezolainen                             */
/*                                                                */
/*     Please respect all the time and work                       */
/*     that went into the development of the code.                */
/*                                                                */
/*----------------------------------------------------------------*/
#include "forest.h"

#include <vector>
#include <iostream>
#include <math.h>
#include <sstream>


#include "tree.h"
#include "type_level.h"
#include "global_variables.h"
#include "node.h"
#include "memory_management.h"



namespace wlt_db {


using std::endl;
using std::cout;
using std::vector;




/*--------------------------------------------------------------------------------------------*/
/* Templates                                                                                  */
/*--------------------------------------------------------------------------------------------*/
// #define DIMENSION 3
// template <int N>
// inline int templ_sum1 (int* opt1_factor, const int* x, int x_space_pos) {
//   return templ_sum1<N-1>(opt1_factor,x,x_space_pos) + opt1_factor [N-1] * ( x[N-1] >> x_space_pos );
// }
// template <>
// inline int templ_sum1<1> (int* opt1_factor, const int* x, int x_space_pos) {
//   return opt1_factor [0] * ( x[0] >> x_space_pos );
// }





/*--------------------------------------------------------------------------------------------*/
/* Debug                                                                                      */
/*--------------------------------------------------------------------------------------------*/
#ifdef EBUG_SAFE
/* vector output */
#include <iterator>
std::ostream& operator<< (std::ostream& out, const vector<bool>& v) {
  std::copy(v.begin(), v.end(), std::ostream_iterator<bool>(out," "));
  return out; }
std::ostream& operator<< (std::ostream& out, const vector<int>& v) {
  std::copy(v.begin(), v.end(), std::ostream_iterator<int>(out," "));
  return out; }
std::ostream& operator<< (std::ostream& out, const vector<Value>& v) {
  std::copy(v.begin(), v.end(), std::ostream_iterator<Value>(out," "));
  return out; }
std::ostream& operator<< (std::ostream& out, const vector<Node*>& v) {
  std::copy(v.begin(), v.end(), std::ostream_iterator<Node*>(out," "));
  return out; }
#endif






// call this function after the node's coordinates are known
// to calculate tlp_index for the node;
// proc is the processor's rank the node belongs to
void Forest::set_type_level( Node* node, const int& proc )
{
  // -------------- compute actual level of the node ------------------
  int lev = J_MAX;
  for (int test = 1; lev>1; --lev) {
    bool one_present = false;
    for (int dim=0; dim<DIM_NUM; ++dim)
      one_present |= test & node->ii[dim];
    
    if (one_present)
      break;
    test <<=1;
  }
  // -------------- compute wavelet type of the node ------------------
  //       (..., x, y, z)
  //	   odd == 1, even == 0
  //	   e.g. (odd X, odd Y, even Z) == (110)
  //
  int type = 0, factor = 1, space = 1<<(J_MAX-lev);
  if (lev > 1)
    for (int dim=DIM_NUM-1; dim >=0; --dim) {
      type += factor * ( (node->ii[dim]&(2*space-1)) / space);
      factor <<= 1;
    }
  // -------------- compute face type of the node ------------------
  //    non-periodic:      periodic for X:
  //
  //    Y   6  7  8          7 7 .
  //    |   3  4  5          4 4 .
  //    |   0  1  2          1 1 .
  //    |
  //    +------X
  // face_type is in the limits of [0 .. 3^dim-1]
  int i, face_type = 0;
  factor = 1;
  for (i=0; i < DIM_NUM; ++i) {
    face_type += PERIODIC[i] * factor + (1-PERIODIC[i]) * factor *
      ( MIN(1,node->ii[i]) + node->ii[i]/FINEST_MESH[i] );
    factor += factor<<1;
  }
  
  // -------------- set node's parameters ------------------
  node->tlp_index = f_sig.tlp_index (face_type, type, lev, proc);
  node->next_tlp = 0;
  node->prev_tlp = 0;
}







/*--------------------------------------------------------------------------------------------*/
/* Forest                                                                                     */
/*--------------------------------------------------------------------------------------------*/
// x[]+1 (non periodic), or x[] (periodic) gives the number of point on edge, from which trees will grow
// procs[number_of_trees] - to which processor each tree belong (not defined for single processor case)
Forest::Forest (const int* const x,
		Global_variables* gl,
		Memory_management* mm,
		const int*const procs )
  :  g(gl), m(mm),
     DIM_NUM(gl->DIM_NUM), J_MAX(gl->J_MAX),
     J_TREE(gl->J_TREE), VAL_NUM(gl->VAL_NUM), VAL_NUM_I(gl->VAL_NUM_I),
#if TREE_VERSION == 1
     QUAD(1<<DIM_NUM),
#endif //TREE_VERSION
     par_rank(gl->par_rank), par_size(gl->par_size),
     f_sig(gl), f_gho(gl)
{
  
  PERIODIC = new int [DIM_NUM];
#ifndef FIX_FINEST_MESH_DATABASE_TREE
  FINEST_MESH = new int [DIM_NUM];
#endif
  
  int dim;
  for ( dim=0; dim<DIM_NUM; ++dim) {
    PERIODIC [dim] = gl->PERIODIC [dim];
    FINEST_MESH [dim] = gl->FINEST_MESH [dim];
  }                                                      // ....................................

  
#ifndef FIX_INDEX_ON_FINEST_MESH_DATABASE_TREE
  index_on_finest_mesh = new int [DIM_NUM];              // ... local buffer for finest mesh coordinates
#endif  

  
  x_space = FINEST_MESH[0] / x[0];                       // ... coarse grid spacing
  x_space_pos = J_MAX - J_TREE;                          // ...
  
  
  this->number_of_trees = 1;
  for ( dim=0; dim<DIM_NUM; ++dim) {
#ifdef EBUG_SAFE
    if (x_space != FINEST_MESH[dim] / x[dim]) {
      std::cout << "ERROR in Forest initialization\n";
      exit (1);
    }
#endif
    number_of_trees *= (x[dim]+(1-PERIODIC[dim]));
  }
  
  
#ifndef FIX_OPT1_FACTOR_DATABASE_TREE
  opt1_factor = new int [DIM_NUM];                       // ... optimized array of factors
#endif
  opt1_factor [0] = 1;
  for ( dim=0; dim<DIM_NUM-1; ++dim)
    opt1_factor [dim+1] = opt1_factor [dim] * ((FINEST_MESH[dim] >> x_space_pos) + 1 - PERIODIC[dim]);
  //                                                     // ..............................
  

  int i, coord[DIM_MAX];                    // temporary coordinates
  for ( i=0; i<DIM_NUM; ++i) coord[i] = 0;
  
  trees = new Tree* [number_of_trees];               /* populate the forest */
  
  
  for (int si=0; si<number_of_trees; ++si)
    {  
#if TREE_VERSION == 0
      Node *a = new Node (intermediate_id, DIM_NUM, coord);  // tree root      
      int a_proc = par_rank;                                 // set processor number to
      if (par_size > 1) a_proc = procs[si];                  //  which the root belongs
      
      a->set_value_vector (VAL_NUM, VAL_NUM_I);
      
      //       if (!g->par_rank) {
      // 	printf ("### tree %d: [ ",si+1);
      // 	for ( i=0; i<DIM_NUM; ++i) printf ("%d ",coord[i]);
      // 	printf ("] \t-> proc %d\n",a_proc);
      //       }
      
#elif TREE_VERSION == 1
      
#ifdef EBUG_MM
      printf ("$ creating root\n");
#endif
      Node *a = m->allocate_node ();           // MM analog ---------
      a->data_ptr = 1;
      a->id = intermediate_id;
      int a_proc = par_rank;                                 // set processor number to
      if (par_size > 1) a_proc = procs[si];                  //  which the root belongs
      int dim = DIM_NUM;
      do {
	dim --;
	a->ii [dim] = coord [dim];
      } while (dim);                           // MM analog ---------
      
      
#endif //TREE_VERSION
      
      set_type_level (a, a_proc);
      trees[si] = new Tree (a,x_space,g,this,mm,a_proc);  // grow tree from that root
      
      coord[0] += x_space;                                        // lowest bit iteration step
      for ( i=0; i<DIM_NUM-1; i++) {                     // upgrade the highest bits
	if (coord[i] == x_space * (x[i]+1-PERIODIC[i]) ) {
	  coord[i] = 0;
	  coord[i+1] += x_space;
	}
      }
    }
  
  // allocate array of zero values
  zero_val = new Value [VAL_NUM];
  for (i=0; i<VAL_NUM; ++i)
    zero_val[i] = 0;

#ifdef EBUG_SAFE
  if (!g->par_rank) {
    int jjj;
    printf ("#  Forest has been initialized with %d trees on [ ",number_of_trees);
    for ( jjj=0; jjj<DIM_NUM; ++jjj) printf ("%d ", x[jjj]+1-PERIODIC[jjj]); printf ("] grid:\n");
    printf ("#  J_TREE = %d, J_MAX = %d\n", J_TREE, J_MAX);
    printf ("#  FINEST_MESH = [ ");
    for ( jjj=0; jjj<DIM_NUM; ++jjj) printf ("%d ", FINEST_MESH[jjj]); printf ("]\n");
    printf ("#  PERIODIC = [ ");
    for ( jjj=0; jjj<DIM_NUM; ++jjj) printf ("%d ", PERIODIC[jjj]); printf ("]\n");
  }
#endif
}





Forest::~Forest()
{
  
  delete_the_forest();     // delete as much nodes as possible
  //                       //  through depth first tree search
  
  for (int i=0; i<this->number_of_trees; ++i) {
    if ( trees[i] ) {
      delete trees[i];     // delete each tree separately
      trees[i] = 0;
    }
  }
  delete[] trees;          // delete array of pointers to trees
  delete[] PERIODIC;       //  and other arrays ...

#ifndef FIX_OPT1_FACTOR_DATABASE_TREE
  delete[] opt1_factor;
#endif
#ifndef FIX_FINEST_MESH_DATABASE_TREE
  delete[] FINEST_MESH;
#endif
#ifndef FIX_INDEX_ON_FINEST_MESH_DATABASE_TREE
  delete[] index_on_finest_mesh;
#endif
  delete[] zero_val;

}





//------------------------------------------------------------------------------------------------------
// Write Nwlt_per_Tree array for the current processor (sig+adj)
// (it may be different on another processor)
//------------------------------------------------------------------------------------------------------
int Forest::set_nwlt_per_tree (int*tree_LB_weight, const int number_of_trees) {
  
  std::cout<<"Forest::set_nwlt_per_tree()"<<std::endl;
  exit(5);
}



//------------------------------------------------------------------------------------------------------
// update tree-per-proc info:
// 1) tree->proc, 2) link-lists for each node
//------------------------------------------------------------------------------------------------------
void Forest::update_proc_info (const int*const new_procs) {
  
  std::cout<<"Forest::update_proc_info()"<<std::endl;
  exit(5);

}





int Forest::get_proc_by_coordinates (const int x[], const int xlevel) const
{
  int
    index_in_tree_array = 0,
    dim = DIM_NUM;
  while (dim--) {
    index_in_tree_array += opt1_factor [dim] * ( (x[dim]<<(J_MAX-xlevel)) >> x_space_pos );
  }
  
  //return index_in_tree_array;
  return trees[index_in_tree_array]->get_proc();
}

int Forest::add_by_coordinates (const int x[], const int xlevel,
				Node*& output_node,
				const int& id_in, const bool front)
  /* 1)  add new node to the correspondent tree, set its ID to (ID|id_in)                */
  /*     add all intermediate nodes if necessary, set their ID's to intermediate_id      */
  /*     return the pointer to the node and the total number of the nodes created        */
  /*     and insert it into sig_adj or gho TLP system (in front or back)                 */
  /* 2)  if a node with existing ID==intermediate_id has been found,                     */
  /*     amend it's ID, return 1, and insert the node into TLP                           */
  /* 3)  return 0, pointer to the node, and do nothing                                   */
  /*     if ID of the existing node != intermediate_id                                   */
{
  int
    front_tll_marker = -1,              // do not include into the list
    index_in_tree_array = 0,
    dim = DIM_NUM;
  while (dim--) {
    index_on_finest_mesh[dim] = x[dim]<<(J_MAX-xlevel);
    index_in_tree_array += opt1_factor [dim] * ( index_on_finest_mesh[dim] >> x_space_pos );
  }
  
  
  
  //  if (trees[index_in_tree_array]->get_proc() == par_rank) {
  front_tll_marker = 1;               // add to the back of the list
  if (front) front_tll_marker = 0;    // ... front ...
  //  }

  
#ifdef EBUG_SAFE
  int jjj;
  if ( (index_in_tree_array >= number_of_trees)||(index_in_tree_array < 0) ) {
    printf ("  DEBUG: error in Forest::add_by_coordinates([ ");
    for ( jjj=0; jjj<DIM_NUM; ++jjj) printf ("%d ",x[jjj]); printf ("], %d)\n", xlevel);
    printf ("  total number of trees: %d\n", number_of_trees);
    printf ("  tree number requested: %d\n",index_in_tree_array);
          void *array[10];
          size_t size;
          size = backtrace(array, 10);// get void*'s for all entries on the stack
          backtrace_symbols_fd(array, size, STDERR_FILENO);
    exit (1);
  }
#endif
  
  
  return trees[index_in_tree_array]->
    add_by_coordinates (index_on_finest_mesh, output_node, id_in, front_tll_marker);
  
}



P_SIZE Forest::test_by_coordinates (const int x[], const int xlevel)
  /* test the presence of the node                                           */
  /* return 1 and the pointer to it if the node is present,                  */
  /* 0 and NULL if not present (or intermediate)                             */
{
  int index_in_tree_array = 0;
  {
    int dim = DIM_NUM;
    while (dim--) {
      index_on_finest_mesh[dim] = x[dim]<<(J_MAX-xlevel);
      index_in_tree_array += opt1_factor [dim] * ( index_on_finest_mesh[dim] >> x_space_pos );
    }
  }

#ifdef EBUG_SAFE
  int jjj;
  if ( (index_in_tree_array >= number_of_trees)||(index_in_tree_array < 0) ) {
    printf ("  DEBUG: error in Forest::test_by_coordinates([ ");
    for ( jjj=0; jjj<DIM_NUM; ++jjj) printf ("%d ",x[jjj]); printf ("], %d)\n", xlevel);
    printf ("  total number of trees: %d\n", number_of_trees);
    printf ("  tree number requested: %d\n",index_in_tree_array);
    exit (1);
  }
#endif
  

  return
    trees[index_in_tree_array]->
    test_by_coordinates_1 (index_on_finest_mesh);
  
  //printf ("Forest::test_by_coordinates(): [%d %d] -> %d\n",x[0],x[1],bool(res));
  //return res;
}
Node* Forest::get_root_by_jmax_coordinates (const int x[]) {
  int index_in_tree_array = 0;
  int dim = DIM_NUM;
  while (dim--) {
    index_in_tree_array += opt1_factor [dim] * ( x[dim] >> x_space_pos );
  }
  return trees[index_in_tree_array]->get_root();
//    return trees[templ_sum1<DIMENSION>(opt1_factor,x,x_space_pos)]->get_root();
}



void Forest::get_function_by_jmax_coordinates (const int* const x,
					       const int*const i_low, const int*const i_high,
					       Value* f_out)
  /* test the presence of the node                                           */
  /* return function and the pointer to it if the node is present,                  */
  /* 0 and NULL if not present (or intermediate)                             */
{
  int index_in_tree_array = 0;
#ifndef FIX_DIM_LOOPS_DATABASE_TREE
  int dim = DIM_NUM;
  while (dim--) {
    index_in_tree_array += opt1_factor [dim] * ( x[dim] >> x_space_pos );
  }
#else
  for (int dim=0; dim<DIM_MAX; ++dim)
    index_in_tree_array += opt1_factor [dim] * ( x[dim] >> x_space_pos );
#endif
  
  
#ifdef EBUG_SAFE
  int jjj;
  if ( (index_in_tree_array >= number_of_trees)||(index_in_tree_array < 0) ) {
    printf ("  DEBUG: error in Forest::test_by_coordinates([ ");
    for ( jjj=0; jjj<DIM_NUM; ++jjj) printf ("%d ",x[jjj]); printf ("])\n");
    printf ("  total number of trees: %d\n", number_of_trees);
    printf ("  tree number requested: %d\n",index_in_tree_array);
    exit (1);
  }
#endif
  
  // the required function values are here
  Value* vals = trees[index_in_tree_array]->test_by_coordinates_nonzero (x);
//  Value* vals = trees[templ_sum1<DIMENSION>(opt1_factor,x,x_space_pos)]->test_by_coordinates_nonzero (x);

  for (int pos=*i_low-1; pos < *i_high; ++pos)
    *(f_out + pos - *i_low + 1) = vals [pos];
}





// Return the number of elements in the corresponding list
// and the first element of the list
Node* Forest::get_initial_type_level_node ( const int& proc,
					    const int& type,
					    const int& level,
					    const int& facetype,
					    int* number_of_elements,
					    const int& marker )
{
  Node *result=NULL;             // this one to be returned
  Type_level *the_list;
  switch (marker) {
  case 1:
    the_list = & f_sig;
    break;
  case 2:
    the_list = & f_gho;
    break;
  case 3:
    the_list = & f_sig;
    break;
#ifdef EBUG_SAFE
  default:
    cout << "ERROR: wrong marker=" << marker
	 << " in Forest::get_initial_type_level_node()" << endl;
    exit(1);
    break;
#endif
  }

  int ini = f_sig.tlp_index( facetype, type, level, proc ); // internal index in all tlp arrays
  
  *number_of_elements = the_list->get_tlp_number_of_elements( ini );
  result = the_list->tlp_begin [ini];

  if (marker == 3) {
    if (*number_of_elements == 0) // there are no elements in the first group
      result = f_gho.tlp_begin [ini];
    
    *number_of_elements += f_gho.get_tlp_number_of_elements( ini );
  }
  return result;
}


Node* Forest::get_next_type_level_node ( const int& proc,
					 const int& type,
					 const int& level,
					 const int& facetype,
					 const Node* node,
					 const int& marker )
{
  Node *return_result = 0;                  // this one to be returned
  Type_level *the_list;
  switch (marker) {
  case 1:
    the_list = & f_sig;
    break;
  case 2:
    the_list = & f_gho;
    break;
  case 3:
    the_list = & f_sig;
    break;
#ifdef EBUG_SAFE
  default:
    cout << "ERROR 3: wrong marker=" << marker
	 << " in Forest::get_next_type_level_node()" << endl;
    exit(1);
    break;
#endif
  }

  int ini = f_sig.tlp_index( facetype, type, level, proc ); // internal index in all tlp arrays
  
  if (node == the_list->tlp_end [ini]) {

    if (marker != 3) {                 // we're reaching the end of the first list
      return_result = 0;               // and we don't need to proceed further

    } else {                           // we have to proceed ...
      return_result = f_gho.tlp_begin [ini];
    }
  } else                                                           // we are somewhere in the middle
    return_result = node->next_tlp;
  
  return return_result;  
}








//------------------------------------------------------------------------------------------------------
// Interpolate function values to the given locations
//  x         - array of points, FORTRAN x(1:dim,1:xsize)
//  f         - returned array of interpolated function values, FORTRAN f(1:vsize,1:xsize)
//------------------------------------------------------------------------------------------------------
void Forest::interpolate (const Value*const x, Value* f, const int xsize, const int*const vars, const int vsize,
			  const std::vector< std::vector<float> >& xx, const int order)
{
  std::cout<<"Forest::interpolate"<<std::endl;
  exit(5);

}






//------------------------------------------------------------------------------------------------------
// depth first pass
// The nodes marked by ID==to_be_deleted or ID==intermediate_id
// will be deleted from tlp lists and be deleted completely, if possible.
// Tree roots will be deleted from tlp lists only.
//------------------------------------------------------------------------------------------------------
void Forest::clean_the_forest ()
{
  //print_info(1,0);
  if (trees==NULL) return;                                   // there are no trees -----------------
  
  int depth = g->J_MAX - g->J_TREE + 1;                      // max path length
  vector <Node*> path_node (depth, (Node*) 0);               // current path
  vector <int>   path_cindex (depth,  0);                    // current child index
  
  
  for (int si=0; si < number_of_trees; ++si ) {              // for each tree ----------------------
    
    //int main_index = 0;                                        // to which position path_...[] is filled
    path_node   [0] = trees[si]->get_root();                    // initialize path's beginning
    path_cindex [0] = 0;                                        // ...
    Node *node = path_node [0];
    if ( !(path_node[0]->id & (significant_id | adjacent_id | ghost_id))) { // treat tree roots
        //O+A+AR 04.23.2011: logical bug fixed
	//if ( (path_node[0]->id == zero_id) ||                 
	// (path_node[0]->id == intermediate_id) ||
	// (path_node[0]->id == old_id) ) {
      if (path_node[0]->tlp != 0)
	path_node[0]->tlp->tlp_node_exclude (path_node[0]);
      path_node[0]->id = intermediate_id;
      path_node[0]->zero_value_vector (g->VAL_NUM, g->VAL_NUM_I);
      
#ifdef EBUG_MM
      printf ("$ set to intermediate_id root node %d %d\n",node->ii[0],node->ii[1]);
#endif
    }
    
    
    //int buffer_size = 10000;
    //char* buffer = new char[buffer_size];
    //std::ostringstream s; //[buffer_size];;
    //s.resize(buffer_size);
    //trees[si]->o->writeBinary( s );

    //std::cout<<"OK"<<std::endl;
    //std::cout<< s.str() << " of size " << s.str().size() <<std::endl;

    trees[si]->o->actBinary();
    //   if ( !(node->id & (significant_id | adjacent_id | ghost_id)) ) {
    //     m->deallocate_node (node);
    
    
  }                                                          // for each tree ----------------------
}




// this subroutine is required by parallel res2vis and migrate
// count significant boundary nodes for the given tree numbers and return out_num (for out_nodes == 0)
// write out_nodes and out_vals (for out_nodes != 0)
// t_num - t_num_size pairs of (tree number, direction) - MODE1 // tree numbers - MODE0
// out_nodes in MODE 0 is pair (1D coord, ID)
// direction: 1,2,4, ... - which boundary, 0 - whole tree
void Forest::count_tree_nodes (const int*const t_num, const int t_num_size, int* out_num, long* out_nodes, Value* out_vals, const int mode) {  //!AR 2/27/2011!  int* out_nodes  changed to  long* out_nodes

  std::cout<<"Forest::count_tree_nodes" <<std::endl;
  
#if TREE_VERSION == 10
  
  int depth = g->J_MAX - g->J_TREE + 1;                      // max path length
  vector <Node*> path_node (depth, (Node*) 0);               // current path
  vector <int>   path_cindex (depth,  0);                    // current child index
//int out_count = 0, i_p[DIM_MAX+1], i, ii, iii;                                                                  //!AR 2/27/2011! commented by AR
  int out_count = 0,                 i, ii, iii;                                                                  //!AR 2/27/2011! added by AR
  long i_p[DIM_MAX+1];                                                                                            //!AR 2/27/2011! added by AR
  i_p[0] = 1;
  for ( i=1; i<=g->DIM_NUM; ++i )
    i_p[i] = i_p[i-1] * (g->FINEST_MESH[i-1] + 1);  // FINEST_MESH is mxyz*2**j_max
  //                                                // so it will be non-periodic Fortran's i_p(0:dim)
  
  
  for ( i=0; i<t_num_size; ++i ) {  // for each tree t_num[i] (Fortran's numbering)
    
    if (!out_nodes)           // reset in counting mode only
      out_num[i] = 0;
    
    
    int main_index = 0;                                        // to which position path_...[] is filled
    if (mode)
      path_node[0] = trees[t_num[2*i]-1]->get_root();         // initialize path's beginning
    else
      path_node[0] = trees[t_num[i]-1]->get_root();
    
    path_cindex [0] = 0;       // 0-x, 1-y, 3-z, i.e. direction-1
    Node *node = path_node [0];
    
    
    while (true) {                                  // the main cycle ===============================
      int ilow = path_cindex [main_index];
      int ci;
      int direction = 0;                    // mode 0 - take the whole tree
      if (mode)	direction = t_num[2*i+1];   // mode 1
      
      
      if (found_nonzero_child_link_bnd (node,ci,ilow,direction)) {
	main_index ++;
	path_node [main_index] = node->leaves [ci];
	path_cindex [main_index-1] = ci+1;
	path_cindex [main_index]   = 0;
	node = node->leaves [ci];
	
      } else {
 	if ( (mode && (node->id & significant_id)) ||                              // visualization mode
 	     (!mode && (node->id & (significant_id | adjacent_id | old_id))) ) {   // tree migration mode
	  //	if ( node->id & significant_id) {
	  
	  if (out_nodes) {               // writing mode
	    if (mode) {
	      out_nodes[out_count] = 1;
	      for ( ii=0; ii<g->DIM_NUM; ++ii )
          out_nodes[out_count] += node->ii[ii] * i_p[ii];
	    } else {
	      out_nodes[2*out_count] = 1;
	      for ( ii=0; ii<g->DIM_NUM; ++ii )
	        out_nodes[2*out_count] += node->ii[ii] * i_p[ii];
	      out_nodes[2*out_count+1] = node->id;
	    }
	    for ( ii=out_count*g->VAL_NUM, iii=0; iii<g->VAL_NUM; ++ii, ++iii )
	      out_vals[ii] = node->val[iii];
	    // if (verb) printf (" node [%d %d] <--> %d\n",node->ii[0],node->ii[1],out_nodes[out_count]);
	    out_count ++;
	  } else {                       // counting mode
	    ++out_num[i];
	  }

	}
	
	main_index --;
	if (main_index < 0) break;
	
	path_node   [main_index+1] = 0;
	path_cindex [main_index+1] = 0;
	node = path_node [main_index];
      }
    }                                               // the main cycle ===============================
    
    for ( ii=1; ii< depth; ii++) {                              // clear the path
      path_node   [ii] = 0;                                   // ...
      path_cindex [ii] = 0;                                      // ...
    }
  }                                    // for each tree t_num[i]
#else //TREE_VERSION
  terminate ("Forest::count_tree_nodes()");
#endif //TREE_VERSION
}




//------------------------------------------------------------------------------------------------------
// depth first pass
// All the nodes will be deleted from tlp lists and be deleted completely, if possible.
// Tree roots will be deleted from tlp lists only.
// The only tree to remain are the one belonging to proc_to_exempt (which is -1 by default)
//------------------------------------------------------------------------------------------------------
void Forest::delete_the_forest (int proc_to_exempt)
{
  std::cout<<"Forest::delete_the_forest()"<<std::endl;
  exit(5);
  /*

#if TREE_VERSION == 0
  
  int depth = g->J_MAX - g->J_TREE + 1;                      // max path length
  vector <Node*> path_node (depth, (Node*) 0);               // current path
  vector <int>   path_cindex (depth,  0);                    // current child index
  

  for (int si=0; si < number_of_trees; ++si )               // for each tree ----------------------
    if (trees[si]->get_proc() != proc_to_exempt) {
      //bool verb=1;
      //if (par_rank !=0 ) verb = false;
      //if (verb) printf ("# proc=%d, tree number %d, proc=%d, proc_to_exempt=%d\n",par_rank,si,trees[si]->get_proc(),proc_to_exempt);
      //if (si!=0) verb = 0;
      int main_index = 0;                                        // to which position path_...[] is filled
      path_node   [0] = trees[si]->get_root();                    // initialize path's beginning
      path_cindex [0] = 0;                                        // ...
      Node *node = path_node [0];
      
      
      while (true) {                                  // the main cycle ===============================
	int ilow = path_cindex [main_index];
	int ci;
	int totc = 0;
	if (true) { //to silence the compiler <-> if(found_nonzero_child_link (node,ci,ilow,totc)) {
	  main_index ++;
	  path_node [main_index] = node->leaves [ci];
// 	  path_node [main_index] = node->ptr + ci;
	  path_cindex [main_index-1] = ci+1;
	  path_cindex [main_index]   = 0;
	  node = node->leaves [ci];
// 	  node = node->ptr + ci;
	  //if (verb) printf ("$ path_node[%d] : %d %d\n",main_index,node->ii[0],node->ii[1]);
	} else {
	  //if (verb) printf ("here1: node=%x, totc=%d, main_index=%d\n", node,totc,main_index);
	  if (( totc == 0 )&&( main_index > 0 )) {
	    //if (verb) printf ("$ deallocate %x [%d %d], main_index=%d ",node,node->ii[0],node->ii[1],main_index);
	    //if (verb) printf ("of parent %x [%d %d]\n",path_node[main_index-1],path_node[main_index-1]->ii[0],path_node[main_index-1]->ii[1]);
	    m->deallocate_node (node);                                                  // delete node
	    path_node [main_index-1] -> leaves [path_cindex[main_index-1]-1] = NULL;    // inform parent
	    //
            // something to be done here instead of using leaves for db_tree1
	    // path_node [main_index-1] -> leaves [path_cindex[main_index-1]-1] = NULL;    // inform parent
	    //
	    //
	  }
	  //if (verb) printf ("here: main_index=%d\n",main_index);
	  main_index --;
	  if (main_index < 0) break;
	  
	  path_node   [main_index+1] = NULL;
	  path_cindex [main_index+1] = 0;
	  node = path_node [main_index];
	  //if (verb) printf ("here2: node=%x\n", node);
	}
      }                                               // the main cycle ===============================
      
      int i;
      for ( i=1; i< depth; i++) {                              // clear the path
	path_node   [i] = NULL;                                   // ...
	path_cindex [i] = 0;                                      // ...
      }
      
      if ( trees[si]->get_root()->get_tlp() )
	//if (verb) printf ("\texcluding node %x [%d %d]\n",trees[si]->get_root(),trees[si]->get_root()->ii[0],trees[si]->get_root()->ii[1]);
	trees[si]->get_root()->get_tlp()->tlp_node_exclude (trees[si]->get_root());
      trees[si]->get_root()->id = intermediate_id;
      trees[si]->get_root()->zero_value_vector (g->VAL_NUM, g->VAL_NUM_I);
    }
  //   for each tree ----------------------
#else //TREE_VERSION
  terminate ("Forest::delete_the_forest()");
#endif //TREE_VERSION
  */
}

















void Forest::terminate (const char* s) {
  printf ("%s\n",s);
  printf ("is not ready for that database, try using DB=db_tree instead\n");
  exit(1);
}




#if TREE_VERSION == 1
//
//  db_tree1 specific function, used in amr and print_info
//  returns node's level in the range of [0,J_MAX-J_TREE]
//
int Forest::find_node_tree_level (int* coord) {
  
  for (int lev = J_MAX-J_TREE, test = 1; lev>0; --lev) {
    bool one_present = 0;
    for (int dim=0; dim<DIM_NUM; ++dim)
      one_present |= test & coord[dim];
    if (one_present)
      return lev;
    test <<=1;
  }
  return 0;
}
#endif //TREE_VERSION




//---------------------------------------------------------------------------------//
// MEMORY
//---------------------------------------------------------------------------------//
void Forest::reshuffle () {
#ifdef system_MM
  return;
#endif
//   return;

//   for (int si=0; si<number_of_trees; ++si)
//     trees[si]->reshuffle(trees[si]->get_root());
}






} // namespace wlt_db
