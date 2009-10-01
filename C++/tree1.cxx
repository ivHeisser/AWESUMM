/*----------------------------------------------------------------*/
/*     Tree Structured Database                                   */
/*                                                                */
/*     Developed by Alexei Vezolainen                             */
/*                                                                */
/*     Please respect all the time and work                       */
/*     that went into the development of the code.                */
/*                                                                */
/*----------------------------------------------------------------*/
#include <vector>
#include <iostream>
#include <math.h>
#include "tree1.h"
#include <string.h>

using std::endl;
using std::cout;
using std::vector;

#ifdef EBUG_SAFE
#ifdef xgraphics
#include "xx.h"
extern Xgraphics *XG;
#endif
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



/*--------------------------------------------------------------------------------------------*/
/*  Node                                                                                      */
/*--------------------------------------------------------------------------------------------*/

// default empty node
Node::Node() :
#ifndef FIX_COORD_DATABASE_TREE
  ii(0), 
#endif
  val(0), ival(0), id(may_be_deleted_id), tlp(0), ptr(0), data_ptr(0) {}


Node::~Node()
{
  if ( tlp )
    tlp->tlp_node_exclude (this);
  
#ifndef FIX_COORD_DATABASE_TREE
  delete[] ii;
#endif
  delete[] val;
  delete[] ival;
  
}




// call this function after the node's coordinates are known
// to calculate tlp_index for the node
void Forest::set_type_level(Node* node, const int& proc)
{
  // -------------- compute actual level of the node ------------------
  int lev = J_MAX;
  for (int test = 1; lev>1; --lev) {
    bool one_present = 0;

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


// void Node::set_value_vector (const int& VAL_NUM, const int& VAL_NUM_I)
// {
//   val = new Value [VAL_NUM];                      // Value vector initialization
//   int i;
//   for ( i=0; i<VAL_NUM; i++)
//     val [i] = 0;
//   ival = new int [VAL_NUM_I];
//   for ( i=0; i<VAL_NUM_I; i++)
//     ival [i] = 0;
// }



/*--------------------------------------------------------------------------------------------*/
/* Forest                                                                                     */
/*--------------------------------------------------------------------------------------------*/
// x[]+1 (non periodic), or x[] (periodic) gives the number of point on edge, from which trees will grow
// procs[number_of_trees] - to which processor each tree belong (not defined for single processor case)
Forest::Forest(const int* const x,
	       Global_variables* gl,
	       Memory_management* mm,
	       const int*const procs) :
  g(gl), m(mm),
  DIM_NUM(gl->DIM_NUM), J_MAX(gl->J_MAX),
  J_TREE(gl->J_TREE), VAL_NUM(gl->VAL_NUM), VAL_NUM_I(gl->VAL_NUM_I), QUAD(1<<DIM_NUM),
  f_sig(gl), f_gho(gl), par_rank(gl->par_rank), par_size(gl->par_size)
{
  /*  x[]+1 (non periodic), or x[] (periodic)                         */
  /*  gives the number of point on edge, from which trees will grow   */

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
  

  int coord[DIM_MAX]; // temporary coordinates
  int i;
  for ( i=0; i<DIM_NUM; i++)
    coord[i] = 0;
  trees = new Tree* [number_of_trees];               /* populate the forest */
  
  for (int si=0; si<number_of_trees; si++) {
    
    // create root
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
    

    set_type_level (a, a_proc);
    //f_sig.tlp_node_include_b (a);                          // include it into tlp system
    
    trees[si] = new Tree (a,x_space,g,this,mm,a_proc);     // grow tree from that root
    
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
  int jjj;
  printf ("#  Forest has been initialized with %d trees on [ ",number_of_trees);
  for ( jjj=0; jjj<DIM_NUM; ++jjj) printf ("%d ", x[jjj]+1-PERIODIC[jjj]); printf ("] grid:\n");
  printf ("#  J_TREE = %d, J_MAX = %d\n", J_TREE, J_MAX);
  printf ("#  FINEST_MESH = [ ");
  for ( jjj=0; jjj<DIM_NUM; ++jjj) printf ("%d ", FINEST_MESH[jjj]); printf ("]\n");
  printf ("#  PERIODIC = [ ");
  for ( jjj=0; jjj<DIM_NUM; ++jjj) printf ("%d ", PERIODIC[jjj]); printf ("]\n");
#endif
}

Forest::~Forest()
{
  delete_the_forest();     // delete as much nodes as possible
  //                       //  through depth first tree search
  
  for (int i=0; i<this->number_of_trees; i++) {
    if ( trees[i] ) {
      delete trees[i];     // delete each tree separately
      trees[i] = 0;
    }
  }
  delete[] trees;          // delete array of pointers to trees

#ifndef FIX_OPT1_FACTOR_DATABASE_TREE
  delete[] opt1_factor;
#endif
  delete[] PERIODIC;
#ifndef FIX_FINEST_MESH_DATABASE_TREE
  delete[] FINEST_MESH;
#endif
#ifndef FIX_INDEX_ON_FINEST_MESH_DATABASE_TREE
  delete[] index_on_finest_mesh;
#endif
  delete[] zero_val;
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
  
  front_tll_marker = 1;               // add to the back of the list
  if (front) front_tll_marker = 0;    // ... front ...
  
#ifdef EBUG_SAFE
  int jjj;
  if ( (index_in_tree_array >= number_of_trees)||(index_in_tree_array < 0) ) {
    printf ("  DEBUG: error in Forest::add_by_coordinates([ ");
    for ( jjj=0; jjj<DIM_NUM; ++jjj) printf ("%d ",x[jjj]); printf ("], %d)\n", xlevel);
    printf ("  total number of trees: %d\n", number_of_trees);
    printf ("  tree number requested: %d\n",index_in_tree_array);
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
  for (int pos=*i_low-1; pos < *i_high; pos++)
    *(f_out + pos - *i_low + 1) = vals [pos];
//   Value* vals = trees[index_in_tree_array]->test_by_coordinates_nonzero (x) + *i_low - 1;
//   memcpy( f_out, vals, sizeof(Value)*(*i_high-*i_low+1) );
}



/* return the number of elements in the corresponding list                   */
/* and the first element of the list                                         */
Node* Forest::get_initial_type_level_node ( const int& proc,
					    const int& type,
					    const int& level,
					    const int& facetype,
					    int* number_of_elements,
					    const int& marker )
{
  Node *result = 0;             // this one to be returned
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
  
  int ini = f_sig.tlp_index(facetype,type,level, proc); // internal index in all tlp arrays
  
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
  int ini = f_sig.tlp_index(facetype,type,level, proc); // internal index in all tlp arrays
  
  if (node == the_list->tlp_end [ini]) {

    if (marker != 3) {                // we're reaching the end of the first list
      return_result = NULL;            // and we don't need to proceed further

    } else                             // we have to proceed ...
      return_result = f_gho.tlp_begin [ini];
    
  } else                                                           // we are somewhere in the middle
    return_result = node->next_tlp;
  
  return return_result;  
}

// Include the node into the correspondent type-level system at the end of the queue
void Type_level::tlp_node_include_b (Node* node)
{
#ifdef EBUG_SAFE
  if (node->get_tlp()) {
    printf ("tlp_node_include_b: [%d %d](%d) %s\n%",node->ii[0],node->ii[1],node->id,
	    "seems to be in some list already");
    exit(1);
  }
#endif
  int index = node->tlp_index;                       // index in Forest tlp arrays
  
  node->set_tlp (this);                              // inform the node about it
  if (tlp_number_of_elements [index] == 0)           // It's the first one,
    {                                                // so start a new sequence
      tlp_begin [index] = node;
      tlp_end [index] = node;
      node->prev_tlp = 0;
      node->next_tlp = 0;
    }
  else
    {                                                // There are some already
      Node *old_last_element = tlp_end [index];                 // old last element
      tlp_end [index] = node;                             // new last element
      
      old_last_element->next_tlp = node;       // links
      node->prev_tlp = old_last_element;       // ...
      node->next_tlp = 0;                      // ...
    }
  incr_tlp_number_of_elements( index );
}

// Include the node into the correspondent type-level system at the front of the queue
void Type_level::tlp_node_include_f (Node* node)
{
#ifdef EBUG_SAFE
  if (node->get_tlp()) {
    printf ("tlp_node_include_f: [%d %d](%d) %s\n%",node->ii[0],node->ii[1],node->id,
	    "seems to be in some list already");
    exit(1);
  }
#endif
  int index = node->tlp_index;                       // index in Forest tlp arrays
  
  node->set_tlp (this);                               // inform the node about it
  if (tlp_number_of_elements [index] == 0)           // It's the first one,
    {                                                // so start a new sequence
      tlp_begin [index] = node;
      tlp_end [index] = node;
      node->prev_tlp = 0;
      node->next_tlp = 0;
    }
  else
    {                                                // There are some already
      Node *old_first_element = tlp_begin [index];                 // old first element
      tlp_begin [index] = node;                             // new first element
      
      old_first_element->prev_tlp = node;    // links
      node->next_tlp = old_first_element;               // ...
      node->prev_tlp = 0;                               // ...
    }
  incr_tlp_number_of_elements( index );
}

// Exclude the node from the correspondent type-level system
void Type_level::tlp_node_exclude (Node* node)
{
  if (get_tlp_number_of_elements( node->tlp_index ) > 0)
    {
      /* -------------------------------------------------------- if there are some elements in the list */
      Node *prev_node = node->prev_tlp;
      Node *next_node = node->next_tlp;
      
      if (prev_node != NULL) {
	/* set the pointer to the new next node */
	prev_node->next_tlp = next_node;
      } else {
	/* this-> is the first node in the sequence            */
#ifdef DEBUG_SAFE
	if ( node != tlp_begin[node->tlp_index] ) {
	  cout <<"exclude ERROR" << endl; exit(1);
	}
#endif
	tlp_begin [node->tlp_index] = next_node;
      }
      
      if (next_node != NULL) {
	next_node->prev_tlp = prev_node;
      } else {
	/* this-> is the last element                           */
#ifdef DEBUG_SAFE
	if ( node != tlp_end[node->tlp_index] ) {
	  cout << "exclude ERROR 2" << endl; exit(1);
	}
#endif
	tlp_end [node->tlp_index] =
	  prev_node;
      }
      
      decr_tlp_number_of_elements( node->tlp_index );                                      // decrease the counter
      
      node->prev_tlp = 0;                                                            // nullify the pointers
      node->next_tlp = 0;
    } /* -------------------------------------------------------- if there are some elements in the list */  
  
  node->set_tlp ((Type_level*)0);
}



/*--------------------------------------------------------------------------------------------*/
/* Tree                                                                                       */
/*--------------------------------------------------------------------------------------------*/
Tree::Tree (Node* new_root,
	    const int s,                 // ... max number of points on edge in the finest_mesh system
	    Global_variables* gl,
	    Forest* forest,
	    Memory_management* mm, const int& proc_) :
  proc(proc_), root(new_root)
{
  // static members re-initialization
  f = forest;
  g = gl;
  m = mm;
  tsize = s;
  tsize_pos = 0;
  
  while ( tsize != 0 ) {
    tsize >>= 1;
    tsize_pos ++;
  }
  tsize = s;
  tsize_pos -= 2;
}

Tree::~Tree() { m->deallocate_node (root); }



/*   Returns 1 if some nodes were created or amended.                                               */
/*   Nodes with ID == significant_id or adjacent_id will be inserted into type-level link system.   */
/*   'the_node' will be returned as the node created or found .                                     */

/* 1)  add new node to the correspondent tree, set its ID to (ID|id_in)                */
/*     add all intermediate nodes if necessary, set their ID's to intermediate_id      */
/*     return the pointer to the node and the total number of the nodes created        */
/*     and insert it into sig_adj or gho TLP system (in front or back)                 */
/* 2)  if a node with existing ID==intermediate_id has been found,                     */
/*     amend it's ID, return 1, and insert the node into TLP                           */
/* 3)  return 0, pointer to the node, and do nothing                                   */
/*     if ID of the existing node != intermediate_id                                   */
int Tree::add_by_coordinates (const int index_on_finest_mesh [],
			      Node*& the_node, const int& id_in, const int front_tll_marker)
{
  unsigned int dim = g->DIM_NUM, summ_bin = 0;
  int opt_rel_coord [DIM_MAX];
  while (dim--) {
    opt_rel_coord [dim] = index_on_finest_mesh [dim] - root->ii [dim];
    summ_bin |= opt_rel_coord [dim];
  }
  if (summ_bin == 0) {   // --- this is a tree root, which might be in any list and might have any ID -------
    the_node = root;
    if (root->id == intermediate_id) {  // 'new' root to be added
      root->id = id_in;
      
      // f->set_type_level (root, proc);
      

      Type_level *the_list = & f->f_gho;
      if ((id_in & significant_id) || (id_in & adjacent_id))
	the_list = & f->f_sig;

      switch (front_tll_marker) {
      case 0:
	the_list -> tlp_node_include_f (root);
	break;
      case 1:
	the_list -> tlp_node_include_b (root);
	break;
      }
      
      return 1;
    } else {                            // roots are already in some list (or maybe not)
      root->id |= id_in;
      if ((root->id & adjacent_id) || (root->id & significant_id)) {        // if ID is changed to sig/adj
	Type_level *sig_tlp = &f->f_sig,                                              //  ...
	  *node_tlp = the_node->get_tlp();                                            //  ...
	if ( node_tlp != sig_tlp ) {                                                  //  and if node was not
	  if ( node_tlp )                                                             //  in sig/adj list
	    node_tlp->tlp_node_exclude (the_node);                                    //  then move it into

	  switch (front_tll_marker) {
	  case 0:
	    sig_tlp->tlp_node_include_f (the_node);
	    break;
	  case 1:
	    sig_tlp->tlp_node_include_b (the_node);
	    break;
	  }
	  
	}
      }
      return 0;
    }
  }                    // ---------- end of tree root handling ------------------------------------------------
  
  Node *current_root = root;
  int current_size = tsize >> 1,
    //data_nodes_created = 0,
    current_root_level = 0;
  
  // some subdivision exists, so, allocate children (with data_ptr==0)
#ifdef childclustering_MM
  if ( !current_root->ptr ) current_root->ptr = m->allocate_nodes (0,root);
#else
  if ( !current_root->ptr ) current_root->ptr = m->allocate_nodes ();
#endif
#ifdef EBUG_MM
  if ( !current_root->ptr ) printf ("$ tree root children allocated, root->ptr=%x\n",current_root->ptr);
  else printf ("$ tree root children already exist, root->ptr=%x\n",current_root->ptr);
#endif
  
  while (true)
    {
      int summ = 0;
      bool path [DIM_MAX];
      summ_bin = 0;
      dim = g->DIM_NUM;
      while (dim--) {
	path [dim] = (bool)(opt_rel_coord [dim] & current_size);
	summ  += path [dim] << dim;
	opt_rel_coord [dim] &= (current_size-1);
	summ_bin |= opt_rel_coord [dim];
      }
      
      Node* new_child =  current_root->ptr + summ;
#ifdef EBUG_MM
      printf ("$ new_clild = %x + %d = %x\n",current_root->ptr,summ,new_child);
#endif
      
      if (new_child->data_ptr == 0) {                                                  // add the new child data ------------
	
	//data_nodes_created ++;
	
	new_child->data_ptr = 1;	  
	//new_child->level = current_root_level + 1;                                   // set internal level
	
	dim = g->DIM_NUM;
	while (dim--)
	  new_child->ii [dim] = ( current_root->ii [dim] +
				  current_size * path [dim] );
	for ( dim=0; dim<g->VAL_NUM;   ++dim) new_child->val [dim] = 0.0;
        for ( dim=0; dim<g->VAL_NUM_I; ++dim) new_child->ival [dim] = 0;
	
	
	if (summ_bin == 0) {                              // it's the target node !!!
	  new_child->id = id_in;                                                     //  set ID, the new one
	  the_node = new_child;
	  f->set_type_level (new_child, proc);                                             //  tlp
//MM 	    new_child->set_value_vector (VAL_NUM,VAL_NUM_I);                           //  values

	  Type_level *the_list = & f->f_gho;
	  if ((id_in & significant_id) || (id_in & adjacent_id))
	    the_list = & f->f_sig;
	    
	    switch (front_tll_marker) {
	    case 0:
	      the_list -> tlp_node_include_f (new_child);
	      break;
	    case 1:
	      the_list -> tlp_node_include_b (new_child);
	      break;
	    }
	  
	  return 1; //data_nodes_created;//1  // totally new ID set, inclusion into the lists is appropriate
	}
      } else {                                                                        // do not add child data -------------
	if (summ_bin == 0) {                               // it's the target node !!!
	  if (new_child->id == intermediate_id) {                       // an intermediate
	    //
	    // TLP HAS BEEN PREVIOUSLY SET FOR ANY NODE
	    // f->set_type_level (new_child);                                    //  tlp
	    //
//MM 	      new_child->set_value_vector (VAL_NUM,VAL_NUM_I);                  //  values
	    new_child->id = id_in;                                            //  ID, the new one
	    
	    //data_nodes_created ++;
	    
	    Type_level *the_list = & f->f_gho;
	    if ((id_in & significant_id)                                             //  tlp
		|| (id_in & adjacent_id))
	      the_list = & f->f_sig;
	    
	    switch (front_tll_marker) {
	    case 0:
	      the_list -> tlp_node_include_f (new_child);
	      break;
	    case 1:
	      the_list -> tlp_node_include_b (new_child);
	      break;
	    }
	    
	    the_node = new_child;
	    return 1; //data_nodes_created;//1
	  }
	  the_node = new_child;
	  the_node->id |= id_in;                                                   // ID, set one bit only
	  if ((new_child->id & adjacent_id) || (new_child->id & significant_id)) {        // if ID is changed to sig/adj
	    Type_level *sig_tlp = &f->f_sig,                                              //  ...
	      *node_tlp = the_node->get_tlp();                                            //  ...
	    if ( node_tlp != sig_tlp ) {                                                  //  and if node was not
	      if ( node_tlp )                                                             //  in sig/adj list
		node_tlp->tlp_node_exclude (the_node);                                    //  then move it into

	      switch (front_tll_marker) {
	      case 0:
		sig_tlp->tlp_node_include_f (the_node);
		break;
	      case 1:
		sig_tlp->tlp_node_include_b (the_node);
		break;
	      }

	    }
	  }
	  return 0; //data_nodes_created;//0
	}
      }
      current_root_level ++;
      current_root = new_child;
      current_size >>= 1;
      
      // some subdivision exists, so, allocate children (with data_ptr==0)
#ifdef childclustering_MM
      if ( ! current_root->ptr )
	current_root->ptr = m->allocate_nodes
	  ( current_root_level, current_root,  // standard childclustering_MM call (level, node)
	    summ );                            // child index of the node itself,
      //                                       // will play if the next level has been already allocated
#else
      if ( ! current_root->ptr ) current_root->ptr = m->allocate_nodes ();
#endif
#ifdef EBUG_MM
      if ( !current_root->ptr ) printf ("$ %x children allocated, root->ptr=%x\n",current_root,current_root->ptr);
      else printf ("$ %x children already exist, root->ptr=%x\n",current_root,current_root->ptr);
#endif
    }
}


//------------------------------------------------------------------------------------------------------
// Interpolate function values to the given locations
//  x         - array of points, FORTRAN x(1:dim,1:xsize)
//  f         - returned array of interpolated function values, FORTRAN f(1:vsize,1:xsize)
//------------------------------------------------------------------------------------------------------
void Forest::interpolate (const Value*const x, Value* f, const int xsize, const int*const vars, const int vsize,
			  const std::vector< std::vector<float> >& xx, const int order)
{
  printf ("STOP: Forest::interpolate\n");
  printf ("not ready for that database, try using db_tree\n");
  exit(1);
}

// dim-3rd order interpolation inside the box
// assume that iwlt is stored in DB, i.e add_var_marker == 1
void Forest::interpolate_to_box_h (const Value*const u,   // u(1:nwlt, 1:n_var)
				   const Value*const du,  // du(1:n_var,1:nwlt,1:dim)
				   const int nwlt,
				   const int add_var_marker, // 0-functions, 1-iwlt stored in DB
				   Node**box,
				   float* f_tmp,                                   // [2^dim *vsize]
				   float* df_tmp,                                  // [2^dim *vsize*g->DIM_NUM]
				   const int*const vars,                           // vars(1:vsize)
				   const int vsize,
				   const std::vector< float >& fxyz,               // coordinate to interpolate into
				   const std::vector< std::vector<float> >& xx,    // xx[dim][nxyz]
				   int& iii,                                       // global index in f
				   Value* f) {                                     // output values f(1:vsize,1:xsize)

  printf ("STOP: Forest::interpolate_to_box_h\n");
  printf ("not ready for that database, try using db_tree\n");
  exit(1);

}

// dim-linear interpolation inside the box
// set output according to vars[vsize] into f_tmp[2^dim]
// add_var_marker: 0-functions stored in DB, 1-iwlt stored in DB
void Forest::interpolate_to_box (const Value*const u, const int nwlt, const int add_var_marker,
				 Node**box, float* f_tmp, const int*const vars, const int vsize,
				 const std::vector< float >& fxyz, const std::vector< std::vector<float> >& xx,
				 int& iii, Value* f) {

  printf ("STOP: Forest::interpolate_to_box_h\n");
  printf ("not ready for that database, try using db_tree\n");
  exit(1);
}


// print box integer coordinates
#ifdef EBUG
void Forest::print_box (Node** box) {
  printf ("STOP: Forest::print_box\n");
  printf ("not ready for that database, try using db_tree\n");
  exit(1);

}
#endif // EBUG


// return true if the box is corrupted
#ifdef EBUG
int Forest::test_amr_box (Node** box, const int side,
			   const std::vector< float >& fxyz,
			   const std::vector< std::vector<float> >& xx,
			  const bool verb) {
  printf ("STOP: Forest::test_amr_box\n");
  printf ("not ready for that database, try using db_tree\n");
  exit(1);


}
#endif // EBUG

// called from Forest::interpolate
// locate bounding box at maximum possible level
// return true if bisection was successful
bool Forest::search_smallest_amr (Node** box, int& side,
				  const std::vector< float >& fxyz,
				  const std::vector< std::vector<float> >& xx,
				  const int looking_for_level) {
  printf ("STOP: Forest::search_smallest_amr\n");
  printf ("not ready for that database, try using db_tree\n");
  exit(1);

}


// called from Forest::interpolate
// locate bounding box at level 0
void Forest::make_amr_box (const int tree_number, Node**box,
			   const std::vector< int > & i_p, const std::vector< int > & xyz) {
  printf ("STOP: Forest::make_amr_box\n");
  printf ("not ready for that database, try using db_tree\n");
  exit(1);

}


P_SIZE Tree::test_by_coordinates_1 (const int index_on_finest_mesh [])
{
  int dim = g->DIM_NUM,
    summ = 0;
  int opt_rel_coord [DIM_MAX];
  while (dim--) {
    opt_rel_coord [dim] = index_on_finest_mesh [dim] - root->ii [dim];               // relative coordinates
    summ |= opt_rel_coord [dim];
  }
  if (summ == 0) {               // --- it is the root -----------------
    if (root->id == intermediate_id)
      return (P_SIZE) 0;
    else
      return (P_SIZE) root;
  }                              // --- end of tree root handling ------
  
  int current_size = tsize >> 1;
  Node* current_root = root;

  while (true) {
    if ( !current_root->ptr ) return (P_SIZE) 0;
    dim = g->DIM_NUM;
    summ = 0;
    int summ_bin = 0;
    while (dim--) {
      summ  += ((bool)(opt_rel_coord [dim] & current_size)) << dim;              // i.e    ZYX bit ordering
      opt_rel_coord [dim] &= (current_size-1);
      summ_bin |= opt_rel_coord [dim];
    }
    
    current_root = current_root->ptr + summ;
    
//     if (summ_bin == 0)
//       if ( current_root->data_ptr )
// 	return (P_SIZE) current_root;
//       else
// 	return (P_SIZE) 0;
    
    if ( !current_root->data_ptr ) // data_ptr has been initialized for all intermediate nodes
      return (P_SIZE) 0;
    if (summ_bin == 0)
      return (P_SIZE) current_root;

    current_size >>= 1;                                                              // length of the step to the next root
  }
}


Value* Tree::test_by_coordinates_nonzero (const int * const index_on_finest_mesh)
{
  int summ = 0, opt_rel_coord [DIM_MAX];

#ifndef FIX_DIM_LOOPS_DATABASE_TREE
  int dim = g->DIM_NUM;
  while (dim--) {
    opt_rel_coord [dim] = index_on_finest_mesh [dim] - root->ii [dim];               // relative coordinates
    summ |= opt_rel_coord [dim];
  }
#else
  for (int dim=0; dim<g->DIM_MAX; ++dim) {
    opt_rel_coord [dim] = index_on_finest_mesh [dim] - root->ii [dim];
    summ |= opt_rel_coord [dim];
  }
#endif

  if (summ == 0) {               // --- it is the root -----------------
    if (root->id == intermediate_id)
      return f->zero_val;
    else
      return root->val;
  }                              // --- end of tree root handling ------
  
  int current_size = tsize >> 1;
  Node* current_root = root;

  while (true) {
    if ( !current_root->ptr ) return f->zero_val;
    summ = 0;
    int summ_bin = 0;

#ifndef FIX_DIM_LOOPS_DATABASE_TREE
    dim = g->DIM_NUM;
    while (dim--) {
      summ  += ((bool)(opt_rel_coord [dim] & current_size)) << dim;              // i.e    ZYX bit ordering
      opt_rel_coord [dim] &= (current_size-1);
      summ_bin |= opt_rel_coord [dim];
    }
#else
    for (int dim=0; dim<DIM_MAX; ++dim) {
      summ  += ((bool)(opt_rel_coord [dim] & current_size)) << dim;
      opt_rel_coord [dim] &= (current_size-1);
      summ_bin |= opt_rel_coord [dim];
    }
#endif

    current_root = current_root->ptr + summ;
    
    
    if ( !current_root->data_ptr ) // data_ptr has been initialized for all intermediate nodes
      return f->zero_val;
    if (summ_bin == 0)
      return current_root->val;

    current_size >>= 1;                                                              // length of the step to the next root
  }
}


//------------------------------------------------------------------------------------------------------
// depth first pass
// The nodes marked by ID==to_be_deleted or ID==intermediate_id
// will be deleted from tlp lists and be deleted completely, if possible.
// Tree roots will be deleted from tlp lists only.
//------------------------------------------------------------------------------------------------------
void Forest::clean_the_forest ()
{
  if (trees==NULL) return;                                   // there are no trees -----------------
  
  int depth = g->J_MAX - g->J_TREE + 1;                      // max path length
  vector <Node*> path_node (depth, (Node*) 0);               // current path
  vector <int>   path_cindex (depth,  0);                    // current child index
  
  for (int si=0; si < number_of_trees; si++ ) {              // for each tree ----------------------
    int main_index = 0;                                        // to which position path_...[] is filled
    path_node   [0] = trees[si]->get_root();                    // initialize path's beginning
    path_cindex [0] = 0;                                        // ...
    Node *node = path_node [0];
    if ( (path_node[0]->id == zero_id) ||                 // treat tree roots
	 (path_node[0]->id == intermediate_id) ||
	 (path_node[0]->id == old_id) ) {
      if (path_node[0]->tlp != 0)
	path_node[0]->tlp->tlp_node_exclude (path_node[0]);
      path_node[0]->id = intermediate_id;
#ifdef EBUG_MM
      printf ("$ set to intermediate_id root node %d %d\n",node->ii[0],node->ii[1]);
#endif
      int i;
      for ( i=0; i<g->VAL_NUM; ++i)
	path_node[0]->val[i] = 0.0;
      for ( i=0; i<g->VAL_NUM_I; ++i)
	path_node[0]->ival[i] = 0;
    }
  
    while (true) {                                  // the main cycle ===============================
      int ilow = path_cindex [main_index];
      int ci;
      int totc = 0;
      if (found_nonzero_child_link (node,ci,ilow,totc)) {
	main_index ++;
	path_node [main_index] = node->ptr + ci;
	path_cindex [main_index-1] = ci+1;
	path_cindex [main_index]   = 0;
	node = node->ptr + ci;
#ifdef EBUG_MM
	printf ("$ path_node[%d] : %d %d\n",main_index,node->ii[0],node->ii[1]);
#endif
      } else {
	if ( ( totc == 0 ) && ( main_index > 0 ) &&                                                                  // no children at all
	     ((node->id == zero_id)||(node->id == intermediate_id)||(node->id == old_id)) ) { //&& // right ID
	  //(main_index != 0) ) {           // not a tree root
	  // delete node
          // If QUAD of nodes to be deleted, they functions has to be zeroed.
          // Currently, we zero data_ptr, and zero functions afterwards
          // inside add_by_coordinates
/*	  int i;
	  for ( i=0; i<g->VAL_NUM; ++i)
	    node->val[i] = 0.0;
	  for ( i=0; i<g->VAL_NUM_I; ++i)
	    node->ival[i] = 0;
*/


#ifdef childclustering_MM
#ifdef EBUG_MM
	  printf ("$ deleting node [%d, %d] of internal level %d ",node->ii[0],node->ii[1],main_index);
	  printf ("of parent %x [%d %d]\n",path_node[main_index-1],path_node[main_index-1]->ii[0],path_node[main_index-1]->ii[1]);
	  //printf ("J_TREE=%d, J_MAX=%d,FINEST_MESH=%d %d\n",J_TREE,J_MAX,g->FINEST_MESH[0],g->FINEST_MESH[1]);
	  //exit(1);
#endif
	  m->deallocate_nodes (node, main_index);
#else
#ifdef EBUG_MM
	  printf ("$ deleting node %x [%d, %d] of internal level %d ",node,node->ii[0],node->ii[1],main_index);
	  printf ("of parent %x [%d %d]\n",path_node[main_index-1],path_node[main_index-1]->ii[0],path_node[main_index-1]->ii[1]);
#endif
	  m->deallocate_nodes (node);
	  
#endif
	}
	
	main_index --;
	if (main_index < 0) break;

	path_node   [main_index+1] = NULL;
	path_cindex [main_index+1] = 0;
	node = path_node [main_index];
	
      }
    }                                               // the main cycle ===============================
    
    for (int i=1; i< depth; i++) {                              // clear the path
      path_node   [i] = NULL;                                   // ...
      path_cindex [i] = 0;                                      // ...
    }
  }                                                          // for each tree ----------------------
}



// this subroutine is required by parallel res2vis
// count significant boundary nodes for the given tree numbers and return out_num (for out_nodes == 0)
// write out_nodes and out_vals (for out_nodes != 0)
// t_num - t_num_size pairs of (tree number, direction)
// direction: 1,2,4, ... - which boundary
void Forest::count_tree_nodes (const int*const t_num, const int t_num_size, int* out_num, int* out_nodes, Value* out_vals, const int mode) {
  
  printf ("Forest::count_tree_nodes is not ready\n");
  exit(1);

  int depth = g->J_MAX - g->J_TREE + 1;                      // max path length
  vector <Node*> path_node (depth, (Node*) 0);               // current path
  vector <int>   path_cindex (depth,  0);                    // current child index
  int out_count = 0, i_p[DIM_MAX+1], i, ii, iii;
  i_p[0] = 1;
  for ( i=1; i<=g->DIM_NUM; ++i ) {
    i_p[i] = i_p[i-1] * (g->FINEST_MESH[i-1] + 1);  // FINEST_MESH is mxyz*2**j_max
    //                                                // so it will be non-periodic Fortran's i_p(0:dim)
    //printf ("i_p[%d]=%d\n",i,i_p[i]);
  }

  
  for ( i=0; i<t_num_size; ++i ) {  // for each tree t_num[i] (Fortran's numbering)
    if (!out_nodes) out_num[i] = 0;    // reset in counting mode only
    // bool verb=1;
    // if (i!=-1) verb = 0;
    // if (verb) printf ("#  tree number %d, dir=%d\n",t_num[2*i],t_num[2*i+1]);
    
    int main_index = 0;                                        // to which position path_...[] is filled
    path_node   [0] = trees[t_num[2*i]-1]->get_root();         // initialize path's beginning


    path_cindex [0] = 0;       // 0-x, 1-y, 3-z, i.e. direction-1
    Node *node = path_node [0];
    
    
    while (true) {                                  // the main cycle ===============================
      int ilow = path_cindex [main_index];
      int ci;
      int direction = t_num[2*i+1];
      // if (verb) printf ("# node,ci,ilow,direction = %x, %d, %d, %d\n",node,ci,ilow,direction);
      if (found_nonzero_child_link_bnd (node,ci,ilow,direction)) {
	main_index ++;
	path_node [main_index] = node->ptr + ci;
	path_cindex [main_index-1] = ci+1;
	path_cindex [main_index]   = 0;
	node = node->ptr + ci;
	// if (verb) printf ("$ path_node[%d] : %d %d\n",main_index,node->ii[0],node->ii[1]);
      } else {
	if (node->id & significant_id) {
	  if (out_nodes) {               // writing mode	    
	    out_nodes[out_count] = 1;
	    for ( ii=0; ii<g->DIM_NUM; ++ii )
	      out_nodes[out_count] += node->ii[ii] * i_p[ii];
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
	
	path_node   [main_index+1] = NULL;
	path_cindex [main_index+1] = 0;
	node = path_node [main_index];
	// if (verb) printf ("here2: node=%x\n", node);
      }
    }                                               // the main cycle ===============================
    
    for ( ii=1; ii< depth; ii++) {                              // clear the path
      path_node   [ii] = NULL;                                   // ...
      path_cindex [ii] = 0;                                      // ...
    }
  }                                    // for each tree t_num[i]
}


//------------------------------------------------------------------------------------------------------
// depth first pass
// All the nodes will be deleted from tlp lists and be deleted completely, if possible.
// Tree roots will be deleted from tlp lists only.
// The only tree to remain are the one belonging to proc_to_exempt (which is -1 by default)
//------------------------------------------------------------------------------------------------------
void Forest::delete_the_forest (int proc_to_exempt)
{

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
	if (found_nonzero_child_link (node,ci,ilow,totc)) {
	  main_index ++;
	  path_node [main_index] = node->ptr + ci;
	  path_cindex [main_index-1] = ci+1;
	  path_cindex [main_index]   = 0;
	  node = node->ptr + ci;
	  //if (verb) printf ("$ path_node[%d] : %d %d\n",main_index,node->ii[0],node->ii[1]);
	} else {
	  //if (verb) printf ("here1: node=%x, totc=%d, main_index=%d\n", node,totc,main_index);
	  if (( totc == 0 )&&( main_index > 0 )) {
	    //if (verb) printf ("$ deallocate %x [%d %d], main_index=%d ",node,node->ii[0],node->ii[1],main_index);
	    //if (verb) printf ("of parent %x [%d %d]\n",path_node[main_index-1],path_node[main_index-1]->ii[0],path_node[main_index-1]->ii[1]);
	    m->deallocate_node (node);                                                  // delete node
            //
            //
            // something to be done here instead of using leaves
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
      for ( i=0; i<g->VAL_NUM; ++i)
	trees[si]->get_root()->val[i] = 0.0;
      for ( i=0; i<g->VAL_NUM_I; ++i)
	trees[si]->get_root()->ival[i] = 0;
      
    }                                                          // for each tree ----------------------
}




//------------------------------------------------------------------------------------------------------
// returns true if node has some children
// with a link number more or equal to the specified lower limit
//------------------------------------------------------------------------------------------------------
bool Forest::found_nonzero_child_link (const Node* node, int& link_index,
				       const int& lower_limit_index, int& total_children)
{
  if (node->ptr) {
    int i;
    for (i = 0; i < QUAD; ++i)
      total_children +=  (node->ptr+i)->data_ptr;

    for (i = lower_limit_index; i < QUAD; ++i) {        // leaves[0 ... num_leaves-1]
      if ((node->ptr+i)->data_ptr != 0) {
	link_index = i;
	return true;
      }
    }
    return false;
  }
  
  total_children = 0;
  return false;
}

// consider only boundary nodes
bool Forest::found_nonzero_child_link_bnd (const Node* node, int& link_index,
					   const int& lower_limit_index, int& direction)
{
  printf ("Forest::found_nonzero_child_link_bnd is not ready\n");
  exit(1);
/*
  // direction - 1,2,4 for x,y,z etc.
  int i;  
  for (i = lower_limit_index; i < node->num_leaves; ++i) {
    // pass array leaves[0 ... num_leaves-1] through positions:
    // 0,1,3, 7,8,10, etc for 3D
    //direction *= 2;
    //if (direction>=g->LEAVES+1) direction = 1;
    if ( !(direction & ((i%g->LEAVES)+1))                  // (2D) OK for dir=1,2, 3-gives root only
	 && (node->leaves[i] != 0) ) {
      link_index = i;
      //printf ("TRUE: ci=%d\n",i);
      return true;
    }
  }
  //printf ("FALSE\n");
  return false;
*/
}


//------------------------------------------------------------------------------------------------------
//------------------------------------------------------------------------------------------------------
void Forest::print_info (bool verb, int print_tree_number)
{
#ifdef EBUG_SAFE
  std::cout << "Database info: (tree)\n";
  if (trees==NULL) {                                         // there are no trees -----------------
    cout << " There are no trees\n";
    return;
  }

  int depth = g->J_MAX - g->J_TREE + 1;                      // max path length
  vector <Node*> path_node (depth, (Node*) 0);               // current path
  vector <int>   path_cindex (depth,  0);                    // current child index
  vector <int> num_nodes (depth, 0);           // total number of nodes
  vector <int> num_linked_nodes (depth, 0);    // ... without intermediate ones
  
  for (int si=0; si < number_of_trees; si++ ) {              // for each tree ----------------------
    if (verb) {
      printf ("num_nodes[0:%d] = [ ",depth-1);
      for (int j=0; j<depth; ++j)
	printf ("%d ",num_nodes[j]);
      printf ("]\n");
    }
    if (si==print_tree_number) verb = 1; else verb = 0;
    if (verb) printf ("#  tree number %d\n",si);
    
    int main_index = 0;                                        // to which position path_...[] is filled
    path_node   [0] = trees[si]->get_root();                    // initialize path's beginning
    path_cindex [0] = 0;                                        // ...
    Node *node = path_node [0];
    if (verb) {
      printf ("$ root_node[%d] : %d %d is %x\n",main_index,node->ii[0],node->ii[1],node);
      printf ("$  leaves: [ ");
      if (node->ptr)
	for(int i=0; i<g->TYPES_NUM; ++i)
	  printf ("%x ",node->ptr+i);
      printf ("]\n");
    }

    while (true) {                                  // the main cycle ===============================
      int ilow = path_cindex [main_index];
      int ci;
      int totc = 0;
      if (found_nonzero_child_link (node,ci,ilow,totc)) {
	main_index ++;
	path_node [main_index] = node->ptr + ci;
	path_cindex [main_index-1] = ci+1;
	path_cindex [main_index]   = 0;
	node = node->ptr + ci;
	if (verb) {
	  printf ("$ path_node[%d] : %d %d is %x\n",main_index,node->ii[0],node->ii[1],node);
	  printf ("$  leaves: [ ");
	  if (node->ptr)
	    for(int i=0; i<g->TYPES_NUM; ++i)
	      printf ("%x ",node->ptr+i);
	  printf ("]\n");
	}
      } else {

	int node_level = find_node_tree_level (node->ii);
	if (node_level == 0) {
	  printf ("node [%d %d] ",node->ii[0],node->ii[1]);
	}

	if (node_level == main_index)
	  num_nodes [ node_level ] ++;

	if (node->id != intermediate_id)
	  num_linked_nodes [ node_level ] ++;
	
	main_index --;
	if (main_index < 0) break;
	if (verb) printf ("$ node %x [%d %d], main_index=%d ",node,node->ii[0],node->ii[1],main_index+1);
	if (verb) printf ("of parent %x [%d %d]\n",path_node[main_index],
			  path_node[main_index]->ii[0],path_node[main_index]->ii[1]);	
	path_node   [main_index+1] = 0;
	path_cindex [main_index+1] = 0;
	node = path_node [main_index];
      }
    }                                               // the main cycle ===============================
    
    for (int i=1; i< depth; i++) {                              // clear the path
      path_node   [i] = 0;                                      // ...
      path_cindex [i] = 0;                                      // ...
    }
  }                                                          // for each tree ----------------------

  {
    cout << " "
	 << num_nodes;
    int sum = 0, i;
    for ( i=0; i<depth; i++) sum += num_nodes[i];
    cout << " : " << sum << " --- total number of nodes, for levels 1-" << g->J_TREE << " ... " << g->J_MAX <<"\n";
    cout << " "
	 << num_linked_nodes;
    sum = 0; for ( i=0; i<depth; i++) sum += num_linked_nodes[i];
    cout << " : " << sum << " --- total number of nodes to be linked ...\n";
    
    for (int proc_num=0; proc_num<par_size; ++ proc_num)
      {
	cout << "Database info: (link-lists) [processor #" << proc_num <<"] at "<<par_rank<<"\n";
	int num_sigvt = 0, num_ghovt = 0, num_delvt = 0,
	  facetype, type, level;
	for ( facetype=0; facetype < f_sig.get_pow3(); facetype++)
	  for ( type=0; type < g->TYPES_NUM; type ++)
	    for ( level=1; level <= g->J_MAX; level++)  {
	      int tlp_index = f_sig.tlp_index (facetype,type,level, proc_num);
	      num_sigvt += f_sig.tlp_number_of_elements [tlp_index];
	      num_ghovt += f_gho.tlp_number_of_elements [tlp_index];
	    }
	cout << " " << num_sigvt << "," << num_ghovt << "," << num_delvt << " : "
	     << num_sigvt+num_ghovt+num_delvt << " --- elements in sig,gho,del lists\n";
	
	cout << " get_next_ ... results:\n";
	for (int marker=1; marker < 4; marker++) {
	  cout << "sig/gho marker = " << marker << ". ";
	  int num_list = 0;
	  for ( facetype=0; facetype < f_sig.get_pow3(); facetype++)
	    for ( type=0; type < g->TYPES_NUM; type ++)
	      for ( level=1; level <= g->J_MAX; level++)  { // ---
		int num = 0, count = 0;
		Node* c_ptr = get_initial_type_level_node (proc_num, type, level, facetype, &num, marker);
		if (c_ptr) printf ("\n(%d,%d,%d):",type, level, facetype);
		while (c_ptr != 0) {
		  printf ("-[%d,%d](%d)",c_ptr->ii[0],c_ptr->ii[1],c_ptr->id);
		  fflush (stdout);
		  count ++;
		  Node *next_node = get_next_type_level_node (proc_num, type, level, facetype, c_ptr, marker);
		  c_ptr = next_node;
		}
		if (num != count) {
		  cout <<"\nERROR: num=" << num << " count=" << count
		       <<" for (type,level,facetype) = (" << type << "," << level << "," << facetype << ")\n";
		}
		num_list += count;
	      } //---
	  cout << "Number of elements in that list is " << num_list << "\n";
	}
      }
  }
#endif
}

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

// ------------------------------------------------------------------------------------------
// Add nodes to bisect the cell originated at the given node
//  assumed that number_of_leaves > 0
//   and the central node might not be present
void Forest::bisect_amr_cell (Node* origin_node, const int origin_halfsize, const int ch_level) {

  printf ("STOP: Forest::bisect_amr_cell\n");
  printf ("not ready for that database, try using db_tree\n");
  exit(1);

}


void Forest::add_central_amr_nodes_aux (Node* node, int *coord, int *delta, vector <bool> &ch_typev, vector <bool> &mask) {
  printf ("STOP Forest::add_central_amr_nodes_aux\n");
  printf ("not ready for that database, try using db_tree\n");
  exit(1);
}

// ------------------------------------------------------------------------------------------
//  Add central nodes to the cells which should be bisected during AMR creation
//   leaves will be bisected first
//  Set total number of tree nodes to be visualized: stat_nnodes
void Forest::add_central_amr_nodes () {
  printf ("STOP: Forest::add_central_amr_nodes\n");
  printf ("not ready for that database, try using db_tree\n");
  exit(1);
}



// ------------------------------------------------------------------------------------------
//  Add nodes and make the grid look like an AMR grid
//   using depth-first search and adding all the roots
void Forest::make_amr () {
  printf ("STOP: Forest::make_amr\n");
  printf ("not ready for that database, try using db_tree\n");
  exit(1);
}


// get coordinates for the given child of the given node
//  0 <= index < LEAVES*n
void Forest::get_coord_by_child_index (const Node* node, const int index, int coord[]) {
  printf ("STOP: Forest::get_coord_by_child_index\n");
  printf ("not ready for that database, try using db_tree\n");
  exit(1);

//   int ch_level = index / g->LEAVES;
//   int wlt_type = index % g->LEAVES;
//   int delta = x_space>>(node->level+1+ch_level);  //  halfsize = x_space>>(level+1);
//   int bittest = 1;
//   for (int i=0; i<DIM_NUM; ++i) {
//     coord[i] = node->ii[i];
//     if ( bittest & (wlt_type+1) )
//       coord[i] += delta;
//     bittest <<= 1;
//   }
}

// ------------------------------------------------------------------------------------------
//  Change node's ID to sig if it has at least one sig child of any generation,
//  add sig children of the same wlt_type for all coarser levels
//   If "MAKE_SIG_PATH" is defined  - ID is changed to sig and the node is added into sig list.
//   Otherwise, ID |= id_of_added_amr and the node is not in any lists.
#define MAKE_SIG_PATH
void Forest::join_sig_path_for_amr () {
  printf ("STOP: Forest::join_sig_path_for_amr\n");
  printf ("not ready for that database, try using db_tree\n");
  exit(1);
}
#ifdef MAKE_SIG_PATH
#undef MAKE_SIG_PATH
#endif

void Forest::count_nodes_to_visualize () {
  
  stat_nnodes = 0;          // total number of nodes to visualize
  Node *tmp;
  int *coord = new int [DIM_NUM];
  int *delta = new int [DIM_NUM];
  
  int depth = g->J_MAX - g->J_TREE + 1;                      // max path length
  vector <Node*> path_node (depth, (Node*) 0);               // current path
  vector <int>   path_cindex (depth,  0);                    // current child index
  
  for (int si=0; si < number_of_trees; si++ ) {              // for each tree ----------------------
    int main_index = 0;                                        // to which position path_...[] is filled
    path_node   [0] = trees[si]->get_root();                    // initialize path's beginning
    path_cindex [0] = 0;                                        // ...
    Node *node = path_node [0];
    stat_nnodes ++;
    
    //    printf ("root position, node = (");
    //     for (int i=0; i<DIM_NUM; ++i) printf (" %d ",node->ii[i]);
    //     printf (")\n");
    
    while (true) {                                  // the main cycle ===============================
      int ilow = path_cindex [main_index];
      int ci;
      int totc = 0;
      if (found_nonzero_child_link (node,ci,ilow,totc)) {
	
	// 	printf ("position 0, node = (");
	// 	for (int i=0; i<DIM_NUM; ++i) printf (" %d ",node->ii[i]);
	// 	printf (")\n");
	
	main_index ++;
	path_node [main_index] = node->ptr + ci;
	path_cindex [main_index-1] = ci+1;
	path_cindex [main_index]   = 0;
	node = node->ptr + ci;
	
	// 	printf ("position 1, node = (");
	// 	for (int i=0; i<DIM_NUM; ++i) printf (" %d ",node->ii[i]);
	// 	printf (")\n");
	
	if ( ( node->id & significant_id ) ||      // count all
	     ( node->id & id_of_added_amr ) )
	  stat_nnodes ++;
	
      } else {                                      // =============================================
	
	
	// 	if (totc>0) {
	// 	  printf ("position 2, node = (");
	// 	  for (int i=0; i<DIM_NUM; ++i) printf (" %d ",node->ii[i]);
	// 	  printf (")\n");
	// 	}
	
	main_index --;                              // =============================================
	if (main_index < 0) break;

	path_node   [main_index+1] = NULL;
	path_cindex [main_index+1] = 0;
	node = path_node [main_index];
	
	// 	if (totc>0) {
	// 	  printf ("position 3, node = (");
	// 	  for (int i=0; i<DIM_NUM; ++i) printf (" %d ",node->ii[i]);
	// 	  printf (")\n");
	// 	}
	
      }
    }                                               // the main cycle ===============================
    
    for (int i=1; i< depth; i++) {                              // clear the path
      path_node   [i] = NULL;                                   // ...
      path_cindex [i] = 0;                                      // ...
    }
  }                                                          // for each tree ----------------------
  delete [] coord;
  delete [] delta;
  //   printf ("stat_nnodes = %d\n",stat_nnodes);
}


//---------------------------------------------------------------------------------//
// MEMORY
//---------------------------------------------------------------------------------//
void Forest::reshuffle () {
#ifdef system_MM
  return;
#endif
  return;

  for (int si=0; si<number_of_trees; si++)
    trees[si]->reshuffle(trees[si]->get_root());
}

void Tree::reshuffle (Node* root) {
#ifdef system_MM
  return;
#endif
  printf ("STOP: Tree::reshuffle\n");
  exit(1);
}

void Node::move_node (Node* n_new, int* ii_new, Value* val_new, int* ival_new,
		      int VAL_NUM, int VAL_NUM_I, int DIM_NUM, Memory_management* m)
  /*  move this node to n_new  */
{

  printf("STOP: Node::move_node\n");
  exit(1);

// #ifdef system_MM
//   return;
// #endif
//   if ((val==0)||(ival==0)||(ii==0)) {
//     cout << " noninitialized array of val or ival or ii: " << val << " " << ival << " " << ii << endl;
//     exit(1);
//   }
  
//   n_new->val = val_new;                                      // copy separately allocated data
//   int i;
//   for ( i=0; i<VAL_NUM; i++) n_new->val[i] = val[i];
//   n_new->ival = ival_new;
//   for ( i=0; i<VAL_NUM_I; i++) n_new->ival[i] = ival[i];
//   n_new->ii = ii_new;
//   for ( i=0; i<DIM_NUM; i++) n_new->ii[i] = ii[i];        // ...
  
//   n_new->id = id;                                            // copy internal to node variables
//   n_new->level = level;
//   n_new->my_type = my_type;
//   n_new->my_level = my_level;

//   Type_level* old_node_tlp = tlp;
//   if (tlp != 0) {
//     tlp->tlp_node_exclude (this);             // exclude and set tlp=0
//     old_node_tlp->tlp_node_include_b (n_new); // include into required TLP
//   }

//   if (num_leaves) {
//     n_new->num_leaves = num_leaves;
//     n_new->leaves = new Node* [num_leaves];
//     int i = num_leaves;
//     do {
//       i --;
//       n_new->leaves[i] = leaves[i];
//     } while (i);
//   }                                                          // ...

//   //MM   delete this;                                               // ...
//   m->deallocate_node (this);
}


/*---------------------------------------------------------------------------------------------------*/
/*                                                                                                   */
/*  Global memory management class                                                                   */
/*                                                                                                   */
/*---------------------------------------------------------------------------------------------------*/
//=====================================================================================================
#ifdef childclustering_MM
//=====================================================================================================
Memory_management::Memory_management (const int& dim, const int& f_num, const int& if_num,
				      const int& jtree, const int& jmax) :
  DIM_NUM(dim), QUAD(1<<dim), VAL_NUM(f_num), VAL_NUM_I(if_num),
  IS_ODD((jmax - jtree + 1) & 1) { printf ("# MEMORY MANAGEMENT: childclustering_MM\n");
#ifdef EBUG_MM
  printf ("$\tsizeof(Node) = %d\n",sizeof(Node));
  Node *n = new Node[5];
  printf ("n - %x\n",n);
  printf ("n[0] - %x\n",&n[0]);
  printf ("n[1] - %x\n",&n[1]);
  Node* ptr = &n[0];
  printf ("ptr - %x\n",ptr);
  printf ("ptr+1 - %x\n",ptr+1);
  delete [] n;
//   exit(1);
#endif
}

Memory_management::~Memory_management () {}

// allocate tree root (Forest usage only!)
inline Node* Memory_management::allocate_node () {
  int num_of_nodes = 1;                            // allocate standalone tree root
  if (!IS_ODD)
    num_of_nodes += QUAD;                          // allocate tree root + QUAD first level nodes
  return allocate_group_of_nodes (num_of_nodes);
}

// internal function to allocate selected number of nodes
inline Node* Memory_management::allocate_group_of_nodes (const int& num_of_nodes) {
  Node* n = new Node [num_of_nodes];
  for (int ch=0; ch<num_of_nodes; ++ch) {
    n[ch].id = intermediate_id;
#ifndef FIX_COORD_DATABASE_TREE
    n[ch].ii = new int [DIM_NUM];
#endif
    n[ch].val = new Value [VAL_NUM];
    n[ch].ival = new int [VAL_NUM_I];
    int i;
    for ( i=0; i<VAL_NUM;   ++i) n[ch].val [i] = 0.0;
    for ( i=0; i<VAL_NUM_I; ++i) n[ch].ival [i] = 0;
  }
#ifdef EBUG_MM
  printf ("$\tallocated : Nodes[%d] at %x\n",num_of_nodes,n);
#endif
  return n;
}


inline Node* Memory_management::allocate_nodes () { return 0; } // dummy function for childclustering_MM

inline Node* Memory_management::allocate_nodes  // allocate regular group of the nodes
( const int& root_lev,                          // level of the root for the children to be allocated
  Node* & root,                                 // the root ...
  const int root_ch_index                       // the child index of the root itself
  )
{
  if (IS_ODD == (root_lev & 1)) {
#ifdef EBUG_MM
    printf ("$\tallocate_nodes () : storage for children of %x has been already reserved\n",root);


    if (!root_lev) printf ("$\tRET = root+1 = %x\n",root+1);
    else printf ("$\tRET = root+%d-%d = %d = %x\n",QUAD*(root_ch_index+1),root_ch_index,
		 QUAD*(root_ch_index+1) - root_ch_index,root + QUAD*(root_ch_index+1) - root_ch_index);
#endif
    // -----------------------------------------------------------------------------------------------------
    // IS_ODD == true : 0 12 34 56 : root_lev&1 == true <--> storage for children has been already reserved
    // IS_OLD == false : 01 23 45 : root_lev&1 == false ..........
    // -----------------------------------------------------------------------------------------------------
    if (!root_lev) // root is the tree root
      //              which is allocated as [root][ ][ ][ ][ ]
      //              so return pointer to the first node in QUAD array of the next level nodes
      return root + 1;
    //                root in a regular root (e.g. the marked one of level 4) : [01] [23] [45]
    //                which is allocated as [ |x| | ][ | | | ] [ | | | ][ | | | ][ | | | ]
    //                (child index of the marked root is root_ch_index == summ == 1 in this example)
    //                so return the position of the first node in the respective QUAD array
    return root + QUAD*(root_ch_index+1) - root_ch_index;
  } else {
#ifdef EBUG_MM
    printf ("$\tallocate_nodes () : children of %x has to be allocated as [%d]\n$\tRET = ...\n",
	    root,QUAD*QUAD+QUAD);
#endif
    // -----------------------------------------------------------------------------------------------------
    // children has to be allocated
    // -----------------------------------------------------------------------------------------------------
    if (!root_lev) // root is the tree root
      //              which is allocated as [root]
      //              so we need to reserve the next pair of levels : QUAD*(QUAD+1) nodes
      return allocate_group_of_nodes (QUAD*QUAD+QUAD);
    //                root in a regular root (e.g. of level 3) : [01] [23],
    //                so we need to reserve space for [45]
    //                as [4444][5555][5555][5555][5555]
    return allocate_group_of_nodes (QUAD*QUAD+QUAD);
  }
  return 0;
}

inline void Memory_management::deallocate_nodes   // delete regular nodes (clean_forest usage only!)
( Node* n,                                        // the main node to delete
  const int& n_lev                                // the level of the node to delete
  )
{
  if (IS_ODD == (n_lev & 1)) {
#ifdef EBUG_MM
    printf ("$\tdeallocate_nodes () : %x : remove it from link-lists only\n",n);
    printf ("$\tn->ptr = %x, n->data_ptr=%d\n",n->ptr, n->data_ptr);
#endif
    // -----------------------------------------------------------------------------------------------------
    // we are not allowed to delete that node with space reserved for its children
    // e.g. one of level 4, which was allocated as [44x4][5555][5555][5555][5555]
    // -----------------------------------------------------------------------------------------------------
    n->ptr = 0;                     // set flag, so it will be treated as newly created without children
    
    if ( n->tlp )                   // remove it from lists
      n->tlp->tlp_node_exclude (n);
    
    n->data_ptr = 0;  // set flag, so it will be treated as newly created, so
    //                   its coordinates will be redundantly rewritten in add_by_coordinates
  } else {
#ifdef EBUG_MM
    printf ("$\tdeallocate_nodes () : %x : delete children and remove it from link-lists\n",n);
    printf ("$\tn->ptr = %x, n->data_ptr=%d\n",n->ptr, n->data_ptr);
#endif
    // -----------------------------------------------------------------------------------------------------
    // it is a child attached to parent remove it from link-lists and remove space for its own children
    // e.g. one of level 5, which was allocated as [4444][5555][5555][5555][55x5]
    // -----------------------------------------------------------------------------------------------------
    if (n->ptr) {                   // delete node's own children
      delete [] n->ptr;
      n->ptr = 0;
    }
    
    if ( n->tlp )                   // remove it from lists
      n->tlp->tlp_node_exclude (n);
    
    n->data_ptr = 0;                // set flag, so it will be treated as newly created, so its
    //                                 coordinates will be redundantly rewritten in add_by_coordinates
  }
}

inline void Memory_management::deallocate_nodes (Node* n) {}  // dummy function for childclustering_MM
inline void Memory_management::deallocate_node (Node* n) { delete [] n; }  // delete tree root (~Tree usage only!)

//=====================================================================================================
#elif defined dynamicarray_MM
//=====================================================================================================
Memory_management::Memory_management (const int& dim, const int& f_num, const int& if_num,
				      const int& j_tree, const int& j_max) :
  DIM_NUM(dim), VAL_NUM(f_num), VAL_NUM_I(if_num), NODES_IN_CHUNK(20),
  running_edge_free(0), running_edge_filled(0)
{
  printf ("# MEMORY MANAGEMENT: dynamicarray_MM\n");
  // set maximum number of nodes in the internal storage
  // initialize running edges
  
  ival = new int [if_num<<NODES_IN_CHUNK];   // allocate internal storage
  val = new Value [f_num<<NODES_IN_CHUNK];
#ifndef FIX_COORD_DATABASE_TREE
  ii = new int      [dim<<NODES_IN_CHUNK];
#endif
  node = new Node     [1<<NODES_IN_CHUNK];
  free = new int      [1<<NODES_IN_CHUNK];   // allocate list of free elements

  int delta_test,
    delta = (int) ( (pointer_t) &node[1] - (pointer_t) &node[0] );
  for (int i=2; i<1<<NODES_IN_CHUNK; i++) {       // validate node array allignment
    delta_test = (pointer_t) &node[i] - (pointer_t) &node[i-1];
    if ((delta<0)||(delta_test != delta)) {
      std::cout << "WARNING! Alignment of node array look strange, "
		<< "deallocate_node () will work unproperly.\nProgram terminated\n";
      exit(1);
    }
  }
}
Memory_management::~Memory_management () {
  delete [] ival;
  delete [] val;
#ifndef FIX_COORD_DATABASE_TREE
  delete [] ii;
#endif
  delete [] node;
  delete [] free;
}
inline Node* Memory_management::allocate_node () {
  int index;
  if (running_edge_free) {                                               // take space from free list
    running_edge_free --;
    index = free [running_edge_free];                                    // index of an empty cell
  } else {                                                               // take space from filled list
    if (running_edge_filled==(1<<NODES_IN_CHUNK)) {                            // check overflow
      std::cout << "More than " << 1<<NODES_IN_CHUNK
		<< " nodes allocated.\nProgram terminated\n";
      exit(1);
    }
    index = running_edge_filled;
  }
  Node* n = &node[index];
  n->id = intermediate_id;
#ifndef FIX_COORD_DATABASE_TREE
  n->ii = &ii[index*DIM_NUM];
#endif
  n->val = &val[index*VAL_NUM];
  n->ival = &ival[index*VAL_NUM_I];
  running_edge_filled ++;
  int i;
  for ( i=0; i<VAL_NUM;   i++)  n->val [i] = 0;
  for ( i=0; i<VAL_NUM_I; i++) n->ival [i] = 0;
  return n;
}
inline void Memory_management::deallocate_node (Node* n) {
  int index = (int) ((pointer_t) n - (pointer_t) &node[0]);              // array index of the node
  free [running_edge_free] = index;                                      // store the index
  running_edge_free ++;
}
//=====================================================================================================
#elif defined system_MM
//=====================================================================================================
Memory_management::Memory_management (const int& dim, const int& f_num, const int& if_num,
				      const int& j_tree, const int& j_max) :
  DIM_NUM(dim), QUAD(1<<dim), VAL_NUM(f_num), VAL_NUM_I(if_num) {
  printf ("# MEMORY MANAGEMENT: system_MM\n"); }

Memory_management::~Memory_management () {}

inline Node* Memory_management::allocate_node () {   // used to allocate tree roots in Forest()
  Node* n = new Node;
  n->id = intermediate_id;
#ifndef FIX_COORD_DATABASE_TREE
  n->ii = new int [DIM_NUM];
#endif
  n->val = new Value [VAL_NUM];
  n->ival = new int [VAL_NUM_I];
  int i;
  for ( i=0; i<VAL_NUM;   i++)  n->val [i] = 0.0;
  for ( i=0; i<VAL_NUM_I; i++) n->ival [i] = 0;
  return n;
}

inline Node* Memory_management::allocate_nodes () {
  Node* n = new Node [QUAD];
  for (int ch=0; ch<QUAD; ++ch) {
    n[ch].id = intermediate_id;
#ifndef FIX_COORD_DATABASE_TREE
    n[ch].ii = new int [DIM_NUM];
#endif
    n[ch].val = new Value [VAL_NUM];
    n[ch].ival = new int [VAL_NUM_I];
    int i;
    for ( i=0; i<VAL_NUM;   ++i) n[ch].val [i] = 0.0;
    for ( i=0; i<VAL_NUM_I; ++i) n[ch].ival [i] = 0;
  }
  return n;
}

inline void Memory_management::deallocate_node (Node* n) { delete n; }
inline void Memory_management::deallocate_nodes (Node* n) {
  //printf ("n->ptr = %x, n->data_ptr=%d\n",n->ptr, n->data_ptr);
  if (n->ptr) {                      // delete QUAD children of the node
    delete [] n->ptr;
    n->ptr = 0;
  }
  
  n->data_ptr = 0;  // set flag, so it will be treated as newly created, so
  //                   its coordinates will be redundantly rewritten in add_by_coordinates
  //                   and its values be zeroed there.
  
  if ( n->tlp )                      // remove from lists
    n->tlp->tlp_node_exclude (n);
}
//=====================================================================================================
#else
#error "Please define memory management style"
#endif
//=====================================================================================================
