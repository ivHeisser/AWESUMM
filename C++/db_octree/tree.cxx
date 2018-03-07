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

#include "tree.h"
#include "type_level.h"
#include "global_variables.h"
#include "node.h"
#include "memory_management.h"
#include "forest.h"

#ifdef EBUG_SAFE
#include <iostream>
#endif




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





/*!-------------------------------------------------------------------------------------------*/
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


  // empty octree initialization
  o = new Octree<Node*,Octree_AS>(s,nullptr);

  // assign Octree root pointer to the given Tree new_root.
  int ii[DIM_MAX] = {0};
  int* pii = ii;
  o->set(pii,new_root);

}



Tree::~Tree()
{
  delete o;
#if TREE_VERSION == 0
  delete root;
#elif TREE_VERSION == 1
  m->deallocate_node (root);
#endif //TREE_VERSION 
}




/*!
 *   Returns the number of nodes created or amended.
 *   Nodes with ID == significant_id or adjacent_id will be inserted into type-level link system.
 *   'the_node' will be returned as the node created or found.
 *   front_tll_marker - add to back of the list (1), add to front(0), do nothing (other value).
 */
int Tree::add_by_coordinates (const int index_on_finest_mesh [],
			      Node*& the_node, const int& id_in, const int front_tll_marker)
{


  unsigned int dim = g->DIM_NUM, summ_bin = 0;
  int opt_rel_coord [DIM_MAX] = {0};
  while (dim--) {
    opt_rel_coord [dim] = index_on_finest_mesh [dim] - root->ii [dim];
    summ_bin |= opt_rel_coord [dim];
  }
  if (summ_bin == 0) {   // --- this is a tree root, which might be in any list and might have any ID -------
    the_node = root;
    //    if ( (root->id == intermediate_id) || (root->id == zero_id) ) {  // 'new' root to be added
    if (root->id == intermediate_id) {  // 'new' root to be added
      root->id = id_in;
      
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
  

  
  int* p_opt_rel_coord = opt_rel_coord;

  
  the_node = o->at(p_opt_rel_coord);

  if ( the_node == nullptr )
    {
      // a new Node to be created
      the_node =  m->allocate_node ();
      the_node->set_coordinates ( opt_rel_coord, g->DIM_NUM );
      // std::cout<<"the_node1="<<the_node<<std::endl;

      // assign Octree root pointer to the given Tree new_root.
      o->set(p_opt_rel_coord,the_node);
      // std::cout<<"the_node2="<<the_node<<std::endl;

      f->set_type_level (the_node, proc);
      for ( dim=0; dim<g->VAL_NUM;   ++dim) the_node->val [dim] = 0.0;
      for ( dim=0; dim<g->VAL_NUM_I; ++dim) the_node->ival [dim] = 0;
      the_node->id = id_in;
      Type_level *the_list = & f->f_gho;
      if ((id_in & significant_id) || (id_in & adjacent_id))
	the_list = & f->f_sig;
      
      switch (front_tll_marker) {
      case 0:
	the_list -> tlp_node_include_f (the_node);
	break;
      case 1:
	the_list -> tlp_node_include_b (the_node);
	break;
      }
      return 1;
    } 
  else
    {
      // an existing Node to be amended
      if (the_node->id == intermediate_id)
	{
	  //
	  // TLP HAS BEEN PREVIOUSLY SET FOR ANY NODE
	  //f->set_type_level (new_child, proc);                //  tlp
	  //
	  
	  the_node->id = id_in;
	  
	  Type_level *the_list = & f->f_gho;
	  if ((id_in & significant_id)                                             //  tlp
	      || (id_in & adjacent_id))
	    the_list = & f->f_sig;
	  
	  switch (front_tll_marker) {
	  case 0:
	    the_list -> tlp_node_include_f (the_node);
	    break;
	  case 1:
	    the_list -> tlp_node_include_b (the_node);
	    break;
	  }
	  
	  return 1;
	}
      else
	{
	  
	  the_node->id |= id_in;                                                   // ID, set one bit only
	  if ((the_node->id & adjacent_id) || (the_node->id & significant_id)) {        // if ID is changed to sig/adj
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
	}
    }
  return 1;
}
  








/*!
 *
 *  Return pointer to node or 0 if node does not exist
 *
 */
P_SIZE Tree::test_by_coordinates_1 (const int index_on_finest_mesh [])
{
  int dim = g->DIM_NUM,
    summ = 0;
  int opt_rel_coord [DIM_MAX] = {0};

  while (dim--) {
    opt_rel_coord [dim] = index_on_finest_mesh [dim] - root->ii [dim];               // relative coordinates
    summ |= opt_rel_coord [dim];
  }
  if (summ == 0) {               // --- it is the root -----------------
    //    if ((root->id == intermediate_id) || (root->id == zero_id))
    if (root->id == intermediate_id)
      return (P_SIZE) 0;
    else
      return (P_SIZE) root;
  }                              // --- end of tree root handling ------
  
  
  int* p_opt_rel_coord = opt_rel_coord;
  Node* current_root = o->at( p_opt_rel_coord );
  
  if ( current_root == nullptr )
    return (P_SIZE) 0;
  else
    return (P_SIZE) current_root;
}





/*!
 *
 *  Return function value or 0 if node does not exist
 *
 */
Value* Tree::test_by_coordinates_nonzero (const int * const index_on_finest_mesh)
{
  int dim = g->DIM_NUM, summ = 0, opt_rel_coord [DIM_MAX] = {0};
  while (dim--) {
    opt_rel_coord [dim] = index_on_finest_mesh [dim] - root->ii [dim];               // relative coordinates
    summ |= opt_rel_coord [dim];
  }

  if (summ == 0) {               // --- it is the root -----------------
    if (root->id == intermediate_id)
      return f->zero_val;
    else
      return root->val;
  }                              // --- end of tree root handling ------
  
  int* p_opt_rel_coord = opt_rel_coord;
  Node* current_root = o->at( p_opt_rel_coord );
  
  if ( current_root == nullptr )
    return f->zero_val;
  else
    return current_root->val;
}

















//---------------------------------------------------------------------------------//
// MEMORY
//---------------------------------------------------------------------------------//

void Tree::reshuffle (Node* root) {
#ifdef system_MM
  return;
#endif
  
//   int nl = 0;                               // number of children
//   for (int i=0; i< root->num_leaves; i++) {
//     nl += (bool) root->leaves[i];
// //     if (root->leaves[i]) {
// //       cout<<" leaf:"<<root->leaves[i]
// // 	  <<" "<< root->leaves[i]->id
// // 	  <<" "<<root->leaves[i]->ii[0]<<" "<<root->leaves[i]->ii[1]<<" "<<root->leaves[i]->ii[2]<<endl;
// //     }
//   }
  
//   if (nl < LEAVES) return;                  // no reshuffling

//   //   Node* n_ar = new Node [nl];               // allocate all children together
//   //   int* ii_ar = new int [nl*DIM_NUM];
//   //   Value* val_ar = new Value [nl*VAL_NUM];
//   //   int* ival_ar = new int [nl*VAL_NUM_I];
  
//   //   cout << "reshuffling " << nl << " leaves ...\n";
//   //   cout.flush();

//   int num = 0;
//   for (int i=0; i<root->num_leaves; i++) {  // copy the children
//     if ((bool)root->leaves[i]) {
//       //cout << " moving "<<root->leaves[i]<<" to "<<&n_ar[num]<<endl;

//       Node* n_ar = new Node;
//       int* ii_ar = new int [DIM_NUM];
//       Value* val_ar = new Value [VAL_NUM];
//       int* ival_ar = new int [VAL_NUM_I];
      
//       root->leaves[i]->move_node (&n_ar[num], &ii_ar[num*DIM_NUM], &val_ar[num*VAL_NUM], &ival_ar[num*VAL_NUM_I],
// 				  VAL_NUM, VAL_NUM_I, DIM_NUM, m);
//       root->leaves[i] = &n_ar[num];
//       //cout << " done for "<<root->leaves[i]<<" "<<root->leaves[i]->id
//       //	   <<" "<<root->leaves[i]->ii[0]<<" "<<root->leaves[i]->ii[1]<<" "<<root->leaves[i]->ii[2]<<endl;
//       //exit(1);
//       //num ++;
//     }
//   }
//   return;
}





} // namespace wlt_db
