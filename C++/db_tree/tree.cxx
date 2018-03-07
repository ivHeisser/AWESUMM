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

namespace wlt_db {

using std::endl;
using std::cout;
using std::vector;

#ifdef EBUG_SAFE
#include <iostream>
#endif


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

#if TREE_VERSION == 0
  root->level = 0;
#endif //TREE_VERSION
}



Tree::~Tree()
{
#if TREE_VERSION == 0
  delete root;
#elif TREE_VERSION == 1
  m->deallocate_node (root);
#endif //TREE_VERSION 
}





//   Returns the number of nodes created or amended.
//   Nodes with ID == significant_id or adjacent_id will be inserted into type-level link system.
//   'the_node' will be returned as the node created or found.
//   front_tll_marker - add to back of the list (1), add to front(0), do nothing (other value).
int Tree::add_by_coordinates (const int index_on_finest_mesh [],
			      Node*& the_node, const int& id_in, const int front_tll_marker)
{
//   bool verb = false;
//   if ((index_on_finest_mesh[0]==0)&&(index_on_finest_mesh[1]==15)) {
//     printf ("add_by_coordinates: node 0 15\n");
//     verb=true;
//   }


  unsigned int dim = g->DIM_NUM, summ_bin = 0;
  int opt_rel_coord [DIM_MAX];
  while (dim--) {
    opt_rel_coord [dim] = index_on_finest_mesh [dim] - root->ii [dim];
    summ_bin |= opt_rel_coord [dim];
  }
  if (summ_bin == 0) {   // --- this is a tree root, which might be in any list and might have any ID -------
    the_node = root;
    //    if ( (root->id == intermediate_id) || (root->id == zero_id) ) {  // 'new' root to be added
    if (root->id == intermediate_id) {  // 'new' root to be added
      root->id = id_in;
      
      //      if (root->get_tlp()) root->get_tlp()->tlp_node_exclude(root);
      //
      // WE DO NOT NEED THIS CALL
      //f->set_type_level (root, proc);
      //
      
      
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
  int current_size = tsize >> 1, current_root_level = 0;

#if TREE_VERSION == 0
  int nodes_created = 0, leaf_index = 0;
#elif TREE_VERSION == 1
  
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
  
#endif //TREE_VERSION
  
  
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
      
      
#if TREE_VERSION == 0
      
      if (summ == 0) {                                                        // it is a higher order leaf
	leaf_index += g->LEAVES;
	current_size >>= 1;
	current_root_level ++;
	continue;
      }
      if (current_root->num_leaves <= leaf_index)
	current_root->rearrange_leaves (g->LEAVES, leaf_index);
      leaf_index += summ - 1;
      
      Node* new_child =  current_root->leaves [leaf_index];
#elif TREE_VERSION == 1
      
      Node* new_child =  current_root->ptr + summ;
#ifdef EBUG_MM
      printf ("$ new_clild = %x + %d = %x\n",current_root->ptr,summ,new_child);
#endif
#endif //TREE_VERSION
      
      
      
      if (
#if TREE_VERSION == 0
	  new_child == 0
#elif TREE_VERSION == 1
	  new_child->data_ptr == 0
#endif //TREE_VERSION
	  ) {                         // add the new child ----------------
	
#if TREE_VERSION == 0
	new_child =  m->allocate_node ();
	nodes_created ++;
	current_root->leaves [leaf_index] = new_child;
	new_child->level = current_root_level + 1;          // set internal level
#elif TREE_VERSION == 1
	new_child->data_ptr = 1;
#endif //TREE_VERSION
	
	dim = g->DIM_NUM;
	while (dim--) {                                                                         // set coordinates
	  new_child->ii [dim] = ( current_root->ii [dim] +
				  current_size * path [dim] );
	}

#if TREE_VERSION == 0
	f->set_type_level (new_child, proc);              // set tlp (for intermediate also)
#elif TREE_VERSION == 1
	for ( dim=0; dim<g->VAL_NUM;   ++dim) new_child->val [dim] = 0.0;
        for ( dim=0; dim<g->VAL_NUM_I; ++dim) new_child->ival [dim] = 0;
#endif //TREE_VERSION
	
	if (summ_bin == 0) {                              // it's the target node !!!
	  new_child->id = id_in;                          //  set ID, the new one
	  the_node = new_child;
	  
#if TREE_VERSION == 1
	  f->set_type_level (new_child, proc);           //  tlp
#endif //TREE_VERSION
	  
	  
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
	  
	  
#if TREE_VERSION == 0
	  return nodes_created;  // totally new ID set, inclusion into the lists is appropriate
#elif TREE_VERSION == 1
	  return 1; //data_nodes_created;//1
#endif //TREE_VERSION
	  
	}
      } else {                        // do not add a child ----------------
	if (summ_bin == 0) {                               // it's the target node !!!
	  if (new_child->id == intermediate_id) {                 // an intermediate
	    //
	    // TLP HAS BEEN PREVIOUSLY SET FOR ANY NODE
	    //f->set_type_level (new_child, proc);                //  tlp
	    //
	    
	    new_child->id = id_in;                                //  ID, the new one
	    
#if TREE_VERSION == 0
	    nodes_created ++;
#endif //TREE_VERSION
	    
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
	    
#if TREE_VERSION == 0
	    return nodes_created;
#elif TREE_VERSION == 1
	    return 1;
#endif //TREE_VERSION
	    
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
	  // 	    if (verb) printf ("we are here, node tlp=%x\n",the_node->get_tlp());

#if TREE_VERSION == 0
	  return nodes_created;
#elif TREE_VERSION == 1
	  return 0;
#endif //TREE_VERSION
	  
	}
      }
      
      current_root_level ++;
      current_size >>= 1;
      current_root = new_child;
      
#if TREE_VERSION == 0
      leaf_index = 0;
#elif TREE_VERSION == 1
      
      // some subdivision exists, so, allocate children (with data_ptr==0)
#ifdef childclustering_MM
      if ( ! current_root->ptr )
	current_root->ptr = m->allocate_nodes
	  ( current_root_level, current_root,  // standard childclustering_MM call (level, node)
	    summ );                            // child index of the node itself,
      //                                       // will play if the next level has been already allocated
#else
      if ( ! current_root->ptr ) current_root->ptr = m->allocate_nodes ();
#endif //childclustering_MM
#ifdef EBUG_MM
      if ( !current_root->ptr ) printf ("$ %x children allocated, root->ptr=%x\n",current_root,current_root->ptr);
      else printf ("$ %x children already exist, root->ptr=%x\n",current_root,current_root->ptr);
#endif

#endif //TREE_VERSION
      
    }
}






// void Tree::calculate_path_2 (std::vector <int>& path,
// 			     const int aim_coord [])
// {
//   opt_path_size = 0;
//   for (int dim=0; dim<DIM_NUM; dim++) {
//     int index = dim;
//     std::bitset <32> rel_coord =  (aim_coord[dim] - root->ii [dim]); 
//     int b=tsize_pos;
//     do {
//       b--;
//       opt_path [index] = rel_coord [b];
//       index += DIM_NUM;
//       opt_path_size ++;
//     } while (b);
//   }
// }
// void Tree::calculate_path_1 (std::vector <bool>& path,
// 			     const int aim_coord [])
// {
//   int summ = 0,
//     dim = DIM_NUM,
//     opt_rel_coord [DIM_NUM];
//   do {
//     dim --;
//     opt_rel_coord [dim] = aim_coord [dim] - root->ii [dim];
//     summ |= opt_rel_coord [dim];
//   } while (dim);
//   if (summ == 0)
//     return;
//   int current_size = tsize;
//   while (summ) {
//     current_size >>= 1;
//     summ = 0;
//     for (int dim=0; dim<DIM_NUM; dim++) {
//       path.push_back ( (bool) (opt_rel_coord [dim] & current_size) );
//       opt_rel_coord [dim] &= (current_size-1);
//       summ |= opt_rel_coord [dim];
//     }
//   }
// }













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
    //    if ((root->id == intermediate_id) || (root->id == zero_id))
    if (root->id == intermediate_id)
      return (P_SIZE) 0;
    else
      return (P_SIZE) root;
  }                              // --- end of tree root handling ------
  
  int current_size = tsize >> 1;
  Node* current_root = root;
  
#if TREE_VERSION == 0
  int leaf_index = 0;  // leaf index, where the next root should be
  while (true) {
    if (current_root->num_leaves == 0) { return (P_SIZE) 0; }
    dim = g->DIM_NUM;
    summ = 0;
    int summ_bin = 0;
    while (dim--) {
      summ  += ((bool)(opt_rel_coord [dim] & current_size)) << dim;              // i.e    ZYX bit ordering
      opt_rel_coord [dim] &= (current_size-1);
      summ_bin |= opt_rel_coord [dim];
    }
    if (summ == 0) {
      leaf_index += g->LEAVES;
      current_size >>= 1;
      continue;
    }
    leaf_index += summ - 1;

    if (leaf_index >= current_root->num_leaves) { return (P_SIZE) 0; }
    if (summ_bin == 0) { return (P_SIZE) current_root->get_child( leaf_index ); }
    
    current_root = current_root->get_child( leaf_index );
    leaf_index = 0;
    if (current_root == 0) { return (P_SIZE) 0; }
    current_size >>= 1;                                                              // length of the step to the next root
  }
#elif TREE_VERSION == 1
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
    
    current_root = current_root->get_child( summ );
    
    if ( !current_root->data_ptr ) // data_ptr has been initialized for all intermediate nodes
      return (P_SIZE) 0;
    if (summ_bin == 0)
      return (P_SIZE) current_root;
    
    current_size >>= 1;                                                              // length of the step to the next root
  }
#endif //TREE_VERSION
}





Value* Tree::test_by_coordinates_nonzero (const int * const index_on_finest_mesh)
{
#if TREE_VERSION == 0
  int dim = g->DIM_NUM, summ = 0, opt_rel_coord [DIM_MAX];
  while (dim--) {
    opt_rel_coord [dim] = index_on_finest_mesh [dim] - root->ii [dim];               // relative coordinates
    summ |= opt_rel_coord [dim];
  }
//   {
//     opt_rel_coord [2] = index_on_finest_mesh [2] - root->ii [2];
//     summ |= opt_rel_coord [2];
//     opt_rel_coord [1] = index_on_finest_mesh [1] - root->ii [1];
//     summ |= opt_rel_coord [1];
//     opt_rel_coord [0] = index_on_finest_mesh [0] - root->ii [0];
//     summ |= opt_rel_coord [0];
//   }

  if (summ == 0) {               // --- it is the root -----------------
    if (root->id == intermediate_id)
      return f->zero_val;
    else
      return root->val;
  }                              // --- end of tree root handling ------
  
  int current_size = tsize >> 1;
  Node* current_root = root;
  int leaf_index = 0;                                                                // leaf index, where the next root should be

  while (true) {
    if (current_root->num_leaves == 0) return f->zero_val;
    dim = g->DIM_NUM;
    summ = 0;
    int summ_bin = 0;
    while (dim--) {
      summ  += ((bool)(opt_rel_coord [dim] & current_size)) << dim;              // i.e    ZYX bit ordering
      opt_rel_coord [dim] &= (current_size-1);
      summ_bin |= opt_rel_coord [dim];
    }
//     {
//       summ  += ((bool)(opt_rel_coord [2] & current_size)) << 2;
//       opt_rel_coord [2] &= (current_size-1);
//       summ_bin |= opt_rel_coord [2];
//       summ  += ((bool)(opt_rel_coord [1] & current_size)) << 1;
//       opt_rel_coord [1] &= (current_size-1);
//       summ_bin |= opt_rel_coord [1];
//       summ  += ((bool)(opt_rel_coord [0] & current_size)) << 0;
//       opt_rel_coord [0] &= (current_size-1);
//       summ_bin |= opt_rel_coord [0];
//     }
    if (summ == 0) {
      leaf_index += g->LEAVES;
      current_size >>= 1;
      continue;
    }
    leaf_index += summ - 1;
    
    if (leaf_index >= current_root->num_leaves) { return f->zero_val; }
    if (summ_bin == 0) {
      if (current_root->leaves [leaf_index])
	return current_root->leaves [leaf_index]->val;
      else
	return f->zero_val;
    }

    current_root = current_root->leaves [leaf_index];
    leaf_index = 0;
    if (current_root == 0) { return f->zero_val; }

    current_size >>= 1;                                                              // length of the step to the next root
  }

#elif TREE_VERSION == 1
  int summ = 0, opt_rel_coord [DIM_MAX];

#ifndef FIX_DIM_LOOPS_DATABASE_TREE
  int dim = g->DIM_NUM;
  while (dim--) {
    opt_rel_coord [dim] = index_on_finest_mesh [dim] - root->ii [dim];               // relative coordinates
    summ |= opt_rel_coord [dim];
  }
#else //FIX_DIM_LOOPS_DATABASE_TREE
  for (int dim=0; dim<g->DIM_MAX; ++dim) {
    opt_rel_coord [dim] = index_on_finest_mesh [dim] - root->ii [dim];
    summ |= opt_rel_coord [dim];
  }
#endif //FIX_DIM_LOOPS_DATABASE_TREE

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
#else //FIX_DIM_LOOPS_DATABASE_TREE
    for (int dim=0; dim<DIM_MAX; ++dim) {
      summ  += ((bool)(opt_rel_coord [dim] & current_size)) << dim;
      opt_rel_coord [dim] &= (current_size-1);
      summ_bin |= opt_rel_coord [dim];
    }
#endif //FIX_DIM_LOOPS_DATABASE_TREE

    current_root = current_root->ptr + summ;
    
    
    if ( !current_root->data_ptr ) // data_ptr has been initialized for all intermediate nodes
      return f->zero_val;
    if (summ_bin == 0)
      return current_root->val;

    current_size >>= 1;                                                              // length of the step to the next root
  }

#endif //TREE_VERSION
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


