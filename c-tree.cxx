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
#include "c-tree.h"

using std::endl;
using std::cout;
using std::vector;


// #ifdef xgraphics
// #include "xx.h"
// extern Xgraphics *XG;
// #endif

// /* vector output */
// #include <iterator>
// std::ostream& operator<< (std::ostream& out, const vector<bool>& v) {
//   std::copy(v.begin(), v.end(), std::ostream_iterator<bool>(out," "));
//   return out; }
// std::ostream& operator<< (std::ostream& out, const vector<int>& v) {
//   std::copy(v.begin(), v.end(), std::ostream_iterator<int>(out," "));
//   return out; }
// std::ostream& operator<< (std::ostream& out, const vector<Value>& v) {
//   std::copy(v.begin(), v.end(), std::ostream_iterator<Value>(out," "));
//   return out; }
// std::ostream& operator<< (std::ostream& out, const vector<Node*>& v) {
//   std::copy(v.begin(), v.end(), std::ostream_iterator<Node*>(out," "));
//   return out; }



/*--------------------------------------------------------------------------------------------*/
/* Global variables                                                                           */
/*--------------------------------------------------------------------------------------------*/
Global_variables::Global_variables (const int*& m, const int*& p,
				    const int& j_tree, const int& j_max,
				    const int& val, const int& ival,
				    const int& dim)
{
//   if (dim > DIM_MAX) {
//     std::cout << "Internal arrays were not designed for the given dimension " << dim
// 	      << "\nPlease set 'DIM_MAX " << dim << "' at line 13 of tree.h and recompile\n";
//     exit (1);
//   }
  J_TREE = j_tree;
  J_MAX = j_max;
  VAL_NUM = val;
  VAL_NUM_I = ival;
  DIM_NUM = dim;
  
  TYPES_NUM = 1 << dim;
  LEAVES = TYPES_NUM - 1;
  
  PERIODIC.resize (dim);
  FINEST_MESH.resize (dim);
  for (int i=0; i<dim; i++) {
    PERIODIC [i] = p[i];
    FINEST_MESH [i] =  m[i] << (j_max-1);
  }
}



/*--------------------------------------------------------------------------------------------*/
/* Node of the tree                                                                           */
/*--------------------------------------------------------------------------------------------*/
Node::Node()
{
  ii = NULL;
  val = NULL;
  ival = NULL;
  num_leaves = 0;
  level = 0;
  id = may_be_deleted_id;
  leaves = NULL;
  tlp = NULL;
}

Node::Node (const int DIM_NUM) {
  
  ii = new int [DIM_NUM];
  id = intermediate_id;
  val = 0;
  ival = 0;
  num_leaves = 0;
  level = 0;
  leaves = 0;
  tlp = 0;
}

Node::Node (const ID id_in, const int DIM_NUM, const int coord_in[]) {
  id = id_in;                                                       // ID
  ii = new int [DIM_NUM];                                           // coordinates
  int dim = DIM_NUM;
  do {
    dim --;
    ii [dim] = coord_in [dim];
  } while (dim);
  val = 0;
  ival = 0;
  num_leaves = 0;
  level = 0;
  leaves = 0;
  tlp = 0;
}

Node::~Node()
{
  if (tlp != NULL)
    tlp->tlp_node_exclude (this);
  
  delete[] ii;
  delete[] val;
  delete[] ival;
  
//   for (int i=0; i<num_leaves; i++)
//     if (leaves[i] != NULL) {          // NEWOPT
//       delete leaves[i];
//       leaves[i] = NULL;
//     }
  if (num_leaves>0)      /*   i.e. size_of( leaves[] ) > 0    */
    {
      delete[] leaves;
      leaves = NULL;
    }
}

void Node::rearrange_leaves (const int& LEAVES, const int& max_required) {
  if (this->num_leaves == 0) {
    num_leaves = LEAVES + max_required;
    leaves = new Node* [num_leaves];
    int i = num_leaves;
    do {
      i --;
      leaves[i] = 0;
    } while (i);
  } else {
    int new_num_leaves = LEAVES + max_required;
    Node **new_leaves = new Node* [new_num_leaves];
    int i = num_leaves;
    do {
      i --;
      new_leaves [i] = leaves [i];
    } while (i);
    for (i=num_leaves; i<new_num_leaves; i++)
      new_leaves[i] = 0;
    delete[] leaves;
    this->leaves = new_leaves;
    this->num_leaves = new_num_leaves;
  }
}


/* Creates tlp system inside the given node           */
/* call this function after the node's                */
/* coordinates and level are known                    */
/* to calculate the type for all the levels           */
void Node::set_type_level(const int& J_TREE, const int& J_MAX, const int& DIM_NUM)
{
  /*       (..., x, y, z)
	   odd == 1, even == 0
	   e.g. (odd X, odd Y, even Z) == (110)
  */
  
  int space;  // Spacing between the nodes of given level

  if (level) {                      // official level of non-root node
    my_level = J_TREE + level;
    space = 1 << (J_MAX - my_level);
  } else {
    // calculate levels for tree roots
    for (int lv=1; lv <= J_TREE; lv++) {  // which should be from [1:J_TREE]
      space = 1 << (J_MAX - lv);            // space between the nodes of that level
      int node_belongs = 0,                    // 0, if belongs to that level
	dim = DIM_NUM;
      do {
	dim --;
	node_belongs += ii[dim] & (space-1);         // all 0, if belongs
      } while (dim);
      if (node_belongs != 0) continue;               // try next level, if not
      my_level = lv;                                 // that is the node's level
      break;
    }
  }
  
  int factor = 1;
  my_type = 0;
  if (my_level != 1) {
    for (int dim=DIM_NUM-1; dim >=0; dim--)    // Calculate the type for the node's level ----
      {
        //my_type += factor * ( ((ii[dim]+2*space)%(2*space)) / space);
        my_type += factor * ( (ii[dim]&(2*space-1)) / space);
        factor <<= 1;
      }                                           // --------------------------------------------
  }

  //printf ("coord=%d %d\t, type-level= %d %d\n",ii[0],ii[1],my_type,my_level);
 
  next_tlp = 0;
  prev_tlp = 0;
}


void Node::set_value_vector (const int& VAL_NUM, const int& VAL_NUM_I)
{
  val = new Value [VAL_NUM];                      // Value vector initialization
  int i;
  for ( i=0; i<VAL_NUM; i++)
    val [i] = 0;
  ival = new int [VAL_NUM_I];
  for ( i=0; i<VAL_NUM_I; i++)
    ival [i] = 0;
}



/*--------------------------------------------------------------------------------------------*/
/* Forest                                                                                     */
/*--------------------------------------------------------------------------------------------*/
Forest::Forest(const int* x, const Global_variables* global)
{
  /*  x[]+1 (non periodic), or x[] (periodic)                         */
  /*  gives thr number of point on edge, from which trees will grow   */

  g = global;
  //x_space = new int [global->DIM_NUM];
    
  DIM_NUM = global->DIM_NUM;                             // ... local copies of Global variables
  J_MAX = global->J_MAX;
  J_TREE = global->J_TREE;
  VAL_NUM = global->VAL_NUM;
  VAL_NUM_I = global->VAL_NUM_I;
  PERIODIC = new int [DIM_NUM];
  FINEST_MESH = new int [DIM_NUM];
  int dim;
  for ( dim=0; dim<DIM_NUM; dim++) {
    PERIODIC [dim] = global->PERIODIC [dim];
    FINEST_MESH [dim] = global->FINEST_MESH [dim];
  }                                                      // ....................................
  index_on_finest_mesh = new int [DIM_NUM];              // ... local buffer for finest mesh coordinates
  
  f_sig_adj.resize ((int) pow(3,DIM_NUM), Type_level (g));
  f_gho.resize     ((int) pow(3,DIM_NUM), Type_level (g));
  f_del.resize     ((int) pow(3,DIM_NUM), Type_level (g));

  
  x_space = FINEST_MESH[0] / x[0];                       // ... coarse grid spacing
  x_space_pos = J_MAX - J_TREE;                          // ...


  
  this->number_of_trees = 1;
  for ( dim=0; dim<DIM_NUM; dim++) {
    if (x_space != FINEST_MESH[dim] / x[dim]) {
      std::cout << "ERROR in Forest initialization\n";
      exit (1);
    }
    number_of_trees *= (x[dim]+(1-PERIODIC[dim]));
  }

  opt1_factor = new int [DIM_NUM];                       // ... optimized array of factors
  opt1_factor [0] = 1;
  for ( dim=0; dim<DIM_NUM-1; dim++)
    opt1_factor [dim+1] = opt1_factor [dim] * ((FINEST_MESH[dim] >> x_space_pos) + 1 - PERIODIC[dim]);
  //                                                     // ..............................
  


  int *coord = new int [DIM_NUM];
  int i;
  for ( i=0; i<DIM_NUM; i++)
    coord[i] = 0;
  trees = new Tree* [number_of_trees];               /* populate the forest */
  
  for (int si=0; si<number_of_trees; si++) {
    
    Node *a = new Node (significant_id, DIM_NUM, coord);

    a->set_type_level (J_TREE, J_MAX, DIM_NUM);
    Type_level *sig_adj = & f_sig_adj
      [calc_face_type_index (a->ii)];
    sig_adj->tlp_node_include_b (a);             /*   include into tlp system             */
    a->set_value_vector (VAL_NUM, VAL_NUM_I);
    trees[si] = new Tree (a,x_space,g,this);

#ifdef xgraphics
    XG->xprint_node(a->ii, a->my_level);
#endif

    coord[0] += x_space;                                        // lowest bit iteration step
    for ( i=0; i<DIM_NUM-1; i++) {                     // upgrade the highest bits
      if (coord[i] == x_space * (x[i]+1-PERIODIC[i]) ) {
	coord[i] = 0;
	coord[i+1] += x_space;
      }
    }
  }
  delete [] coord;
}

Forest::~Forest()
{
  for (int i=0; i<this->number_of_trees; i++) {
    if (trees[i] != NULL) {
      delete trees[i];
      trees[i] = NULL;
    }
  }
  delete [] trees;
  delete [] PERIODIC;
  delete [] FINEST_MESH;
  delete [] index_on_finest_mesh;
}

int Forest::add_by_coordinates (const int x[], const int xlevel,
				Node*& output_node,
				const int& id_in, const bool front)
  /* 1)  add new node to the correspondent tree, set its ID to id_in                     */
  /*     add all intermediate nodes if necessary, set their ID's to intermediate_id      */
  /*     return the pointer to the node and the total number of the nodes created        */
  /*     and insert it into sig_adj or gho TLP system (in front or back)                 */
  /* 2)  if a node with existing ID==intermediate_id has been found,                     */
  /*     amend it's ID, return 1, and insert the node into TLP                           */
  /* 3)  return 0, pointer to the node, and do nothing                                   */
  /*   a)  if ID of the existing node != intermediate_id                                 */
  /*   b)  if we are trying to add a tree root                                           */
  /* 5)  stop in case of error                                                           */
{
  int index_in_tree_array = 0;
  {
    int dim = DIM_NUM;
    do {
      dim--;
      
      index_on_finest_mesh[dim] =
	(1 - PERIODIC[dim]) * ( x[dim]<<(J_MAX-xlevel) ) +
	PERIODIC[dim] * ( 
			 ((x[dim]<<(J_MAX-xlevel)) + FINEST_MESH[dim] )&(FINEST_MESH[dim]-1)
			 );
      index_in_tree_array += opt1_factor [dim] * ( index_on_finest_mesh[dim] >> x_space_pos );


//       if (index_on_finest_mesh[dim]!=x[dim]<<(J_MAX-xlevel)) { NEWOPT
// 	cout << x[0] << x[1] << x[2] << xlevel << endl;
// 	exit(1);
//       }
      

    } while (dim);
  }
  return trees[index_in_tree_array]->
    add_by_coordinates (index_on_finest_mesh, output_node, id_in, front);
}

P_SIZE Forest::test_by_coordinates (const int x[], const int xlevel)
  /* test the presence of the node                                                 */
  /* return 1 and the pointer to it if the node is present, 0 and NULL if not      */
{
  int index_in_tree_array = 0;
  {
    int dim = DIM_NUM;
    do {
      dim--;
      index_on_finest_mesh[dim] =    // NEWOPT
	(1 - PERIODIC[dim]) * ( x[dim]<<(J_MAX-xlevel) ) +
	PERIODIC[dim] * ( 
			 ((x[dim]<<(J_MAX-xlevel)) + FINEST_MESH[dim] )&(FINEST_MESH[dim]-1)
			 );
      index_in_tree_array += opt1_factor [dim] * ( index_on_finest_mesh[dim] >> x_space_pos );
    } while (dim);
  }
  return trees[index_in_tree_array]->
    test_by_coordinates_1 (index_on_finest_mesh);
}



/* return the number of elements in the corresponding list                   */
/* and the first element of the list                                         */
Node* Forest::get_initial_type_level_node (const int type, const int level,
					   const int facetype,
					   int* number_of_elements, const int marker)
{
  Node *result=NULL;             // this one to be returned
  Type_level *the_list;
  switch (marker) {
  case 1:
    the_list = & f_sig_adj [facetype];
    break;
  case 2:
    the_list = & f_gho [facetype];
    break;
  case 3:
    the_list = & f_sig_adj [facetype];
    break; 
  case 4:
    the_list = & f_del [facetype];
    break;
  default:
    cout << "ERROR: wrong marker=" << marker
	 << " in Forest::get_initial_type_level_node()" << endl;
    exit(1);
    break;
  }
  
  int ini = f_sig_adj[facetype].tlp_index(type,level); // internal index in all tlp arrays
  
  *number_of_elements = the_list->tlp_number_of_elements [ini];
  result = the_list->tlp_begin [ini];

  if (marker == 3) {
    if (*number_of_elements == 0) // there are no elements in the first group
      result = f_gho[facetype].tlp_begin [ini];
    
    *number_of_elements += f_gho[facetype].tlp_number_of_elements [ini];
  }
  return result;
}

Node* Forest::get_next_type_level_node (const int type, const int level,
					const int facetype,
					const Node* node, const int marker)
{
  Node *return_result = NULL;                  // this one to be returned
  Type_level *the_list;
  switch (marker) {
  case 1:
    the_list = & f_sig_adj [facetype];
    break;
  case 2:
    the_list = & f_gho [facetype];
    break;
  case 3:
    the_list = & f_sig_adj [facetype];
    break;
  case 4:
    the_list = & f_del [facetype];
    break;
  default:
    cout << "ERROR 3: wrong marker=" << marker
	 << " in Forest::get_next_type_level_node()" << endl;
    exit(1);
    break;
  }
  int ini = f_sig_adj[facetype].tlp_index(type,level); // internal index in all tlp arrays
  
  if (node == the_list->tlp_end [ini]) {

    if (marker != 3) {                // we're reaching the end of the first list
      return_result = NULL;            // and we don't need to proceed further

    } else {                           // we have to proceed ...
      return_result = f_gho[facetype].tlp_begin [ini];
    }
  } else {                                                          // we are somewhere in the middle
    {
      int ierror = 1;

      if (node->my_level == level) {
	return_result = node->next_tlp;
	ierror = 0;
      }
      
      if (ierror != 0) {
	cout << "ERROR 5" << endl;
	exit(1);
      } 
    }
  }
  
  return return_result;  
}

// Include the node into the correspondent type-level system at the end of the queue
void Type_level::tlp_node_include_b (Node* node)
{
  int index = tlp_index (node->my_type,               // index in Forest tlp arrays
			 node->my_level);
  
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
      Node *old_last_element = tlp_end [index];                 // old last element
      tlp_end [index] = node;                             // new last element
      
      old_last_element->next_tlp = node;       // links
      node->prev_tlp = old_last_element;       // ...
      node->next_tlp = 0;                      // ...
    }
  tlp_number_of_elements [index] ++;
}

// Include the node into the correspondent type-level system at the front of the queue
void Type_level::tlp_node_include_f (Node* node)
{
  int index = tlp_index (node->my_type,               // index in Forest tlp arrays
			 node->my_level);
  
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
  tlp_number_of_elements [index] ++;
}

// Exclude the node from the correspondent type-level system
void Type_level::tlp_node_exclude (Node* node)
{
  if (tlp_number_of_elements
      [tlp_index(node->my_type,node->my_level)] > 0)
    { /* -------------------------------------------------------- if there are some elements in the list */
      Node *prev_node = node->prev_tlp;
      Node *next_node = node->next_tlp;
      
      if (prev_node != NULL) {
	/* set the pointer to the new next node */
	prev_node->next_tlp = next_node;
      } else {
	/* this-> is the first node in the sequence            */
	if ( node != tlp_begin[tlp_index(node->my_type, node->my_level)] ) {
	  cout <<"exclude ERROR" << endl; exit(1);
	}
	tlp_begin [tlp_index(node->my_type, node->my_level)] = next_node;
      }
      
      if (next_node != NULL) {
	next_node->prev_tlp = prev_node;
      } else {
	/* this-> is the last element                           */
	if ( node != tlp_end[tlp_index(node->my_type, node->my_level)] ) {
	  cout << "exclude ERROR 2" << endl; exit(1);
	}
	tlp_end [tlp_index(node->my_type, node->my_level)] =
	  prev_node;
      }
      
      tlp_number_of_elements                                                               // decrease the counter
	[tlp_index(node->my_type, node->my_level)] --;
      
      node->prev_tlp = 0;                                                            // nullify the pointers
      node->next_tlp = 0;
    } /* -------------------------------------------------------- if there are some elements in the list */  
  
  node->set_tlp ((Type_level*)0);
}



/*--------------------------------------------------------------------------------------------*/
/* Tree                                                                                       */
/*--------------------------------------------------------------------------------------------*/
Tree::Tree (Node* new_root, const int s,
	    const Global_variables* global, Forest* forest)
{
  f = forest;
  g = global;
  DIM_NUM = global->DIM_NUM;
  LEAVES = global->LEAVES;
  J_MAX = global->J_MAX;
  J_TREE = global->J_TREE;
  VAL_NUM = global->VAL_NUM;
  VAL_NUM_I = global->VAL_NUM_I;
  
  tsize = s;                      // ... max number of points on edge in the finest_mesh system
  tsize_pos = 0;
  while ( tsize != 0 ) {
    tsize >>= 1;
    tsize_pos ++;
  }
  tsize = s;
  tsize_pos -= 2;

  root = new_root;
  root->level = 0;
}

/*   Returns the number of nodes created or amended.                                                */
/*   Nodes with ID == significant_id or adjacent_id will be inserted into type-level link system.   */
/*   'the_node' will be returned as the node created or found .                                     */
int Tree::add_by_coordinates (const int index_on_finest_mesh [],
			      Node*& the_node, const int& id_in, const bool front)
{
  unsigned int dim = DIM_NUM,
    summ_bin = 0;
  vector <int> opt_rel_coord (DIM_NUM);
  do {
    dim --;
    opt_rel_coord [dim] = index_on_finest_mesh [dim] - root->ii [dim];
    summ_bin |= opt_rel_coord [dim];
  } while (dim);
  if (summ_bin == 0) {
    the_node = root;
    root->id |= id_in;   // roots are already adjacent and in sig_adj list
    return 0;
  }


  Node *current_root = root;
  int current_size = tsize >> 1,
    nodes_created = 0,
    current_root_level = 0,
    leaf_index = 0;
  
  while (true)
    {
      int summ = 0;
      vector <bool> path (DIM_NUM);
      summ_bin = 0;
      dim = DIM_NUM;
      do {
	dim --;
	path [dim] = (bool)(opt_rel_coord [dim] & current_size);
	summ  += path [dim] << dim;
	opt_rel_coord [dim] &= (current_size-1);
	summ_bin |= opt_rel_coord [dim];
	
      } while (dim);
      
      if (summ == 0) {                                                        // it is a higher order leaf
	leaf_index += LEAVES;
	current_size >>= 1;
	current_root_level ++;
	continue;
      }
      if (current_root->num_leaves <= leaf_index)
	current_root->rearrange_leaves (LEAVES, leaf_index);
      leaf_index += summ - 1;
      
      Node* new_child =  current_root->leaves [leaf_index];
      if (new_child == 0) {                                                            // add the new child ----------------
	  new_child =  new Node (DIM_NUM);
	  nodes_created ++;
	  current_root->leaves [leaf_index] = new_child;
	  
	  new_child->level = current_root_level + 1;                                   // set internal level
	  
	  dim = DIM_NUM;
	  do {                                                                         // set coordinates
	    dim --;
	    new_child->ii [dim] = ( current_root->ii [dim] +
				    current_size * path [dim] );
	  } while (dim);
	  
	  
	  if (summ_bin == 0) {                              // it's the target node !!!
	    new_child->id = id_in;                                                     //  set ID, the new one
	    the_node = new_child;
	    new_child->set_type_level (J_TREE,J_MAX,DIM_NUM);                          //  tlp
	    new_child->set_value_vector (VAL_NUM,VAL_NUM_I);                           //  values
	    int ftindex = f->calc_face_type_index (new_child->ii);
	    Type_level *the_list = the_list = & f->f_gho [ftindex];
	    if ((id_in & significant_id) || (id_in & adjacent_id))
	      the_list = & f->f_sig_adj [ftindex];

	    if (front) the_list -> tlp_node_include_f (new_child);
	    else the_list -> tlp_node_include_b (new_child);

	    return nodes_created;  // totally new ID set, inclusion into the lists is appropriate
	  }
	} else {                                                                        // do not add a child ----------------
	  if (summ_bin == 0) {                               // it's the target node !!!
	    if (new_child->id == intermediate_id) {                       // an intermediate
	      new_child->set_type_level (J_TREE,J_MAX,DIM_NUM);                 //  tlp
	      new_child->set_value_vector (VAL_NUM,VAL_NUM_I);                  //  values
	      new_child->id = id_in;                                            //  ID, the new one
	      nodes_created ++;
	      int ftindex = f->
		calc_face_type_index (new_child->ii);
	      Type_level *the_list = & f->f_gho [ftindex];
	      if ((id_in & significant_id)                                             //  tlp
		  || (id_in & adjacent_id))
		the_list = & f->f_sig_adj [ftindex];

	      if (front) the_list -> tlp_node_include_f (new_child);
	      else the_list -> tlp_node_include_b (new_child);
	      
	      the_node = new_child;
	      return nodes_created;
 	    }
	    the_node = new_child;
	    the_node->id |= id_in;                                                   // ID, set one bit only
	    if ((new_child->id & adjacent_id) || (new_child->id & significant_id)) {        // if ID is changed to sig/adj
	      Type_level *sig_tlp = &f->f_sig_adj [f->calc_face_type_index (the_node->ii)], //  ...
		*node_tlp = the_node->get_tlp();                                            //  ...
	      if ( node_tlp != sig_tlp ) {                                                  //  and if node was not
		//if ( node_tlp == 0 ) {                                                      //  in sig_adj list
		//  exit(1);
		//  the_node->set_type_level (J_TREE, J_MAX, DIM_NUM);   // NEWOPT
		//} else {
		node_tlp->tlp_node_exclude (the_node);                                    //  than move it into
		//}                                                                           //  ...
		if (front) sig_tlp->tlp_node_include_f (the_node);                            //  sig_adj link-list
		else sig_tlp->tlp_node_include_b (the_node);
	      }
	    }
	    return nodes_created;
	  }
	}
      leaf_index = 0;
      current_root_level ++;
      current_root = new_child;
      current_size >>= 1;
    }
}





Tree::~Tree()
{
  delete root;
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
  int dim = DIM_NUM,
    summ = 0;
  vector <int> opt_rel_coord (DIM_NUM);
  do {
    dim --;
    opt_rel_coord [dim] = index_on_finest_mesh [dim] - root->ii [dim];               // relative coordinates
    summ |= opt_rel_coord [dim];
  } while (dim);
  if (summ == 0) { return (P_SIZE) root;}                                            // it is the root
  
  int current_size = tsize >> 1;
  Node* current_root = root;
  int leaf_index = 0;                                                                // leaf index, where the next root should be
  while (true) {
    if (current_root->num_leaves == 0) { return (P_SIZE) 0; }
    dim = DIM_NUM;
    summ = 0;
    int summ_bin = 0;
    do {
      dim --;
      summ  += ((bool)(opt_rel_coord [dim] & current_size)) << dim;
      opt_rel_coord [dim] &= (current_size-1);
      summ_bin |= opt_rel_coord [dim];
    } while (dim);
    if (summ == 0) {
      leaf_index += LEAVES;
      current_size >>= 1;
      continue;
    }
    leaf_index += summ - 1;

    if (leaf_index >= current_root->num_leaves) { return (P_SIZE) 0; }
    if (summ_bin == 0) { return (P_SIZE) current_root->leaves [leaf_index]; }

    current_root = current_root->leaves [leaf_index];
    leaf_index = 0;
    if (current_root == 0) { return (P_SIZE) 0; }
    current_size >>= 1;                                                              // length of the step to the next root
  }
}






//------------------------------------------------------------------------------------------------------
// depth first pass
// delete, if possible, the nodes marked by ID==to_be_deleted or ID==intermediate_id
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
    
    while (true) {                                  // the main cycle ===============================
      int ilow = path_cindex [main_index];
      int ci;
      int totc = 0;
      if (found_nonzero_child_link (node,ci,ilow,totc)) {
	main_index ++;
	path_node [main_index] = node->leaves [ci];
	path_cindex [main_index-1] = ci+1;
	path_cindex [main_index]   = 0;
	node = node->leaves [ci];
      } else {
	if ( (totc == 0) && ((node->id == may_be_deleted_id)
			     || (node->id == intermediate_id))
	     && (node->level != 0) ) {
#ifdef xgraphics
	  XG->xclear_node (node->ii, node->my_level);
#endif
	  delete node;
	  path_node [main_index-1] -> leaves [path_cindex[main_index-1]-1] = NULL;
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


//------------------------------------------------------------------------------------------------------
// returns true if node has some children
// with a link number more or equal to the specified lower limit
//------------------------------------------------------------------------------------------------------
bool Forest::found_nonzero_child_link (const Node* node, int& link_index,
				       const int& lower_limit_index, int& total_children)
{
  int i;
  for (i = 0; i < node->num_leaves; i++)
    total_children += (bool) node->leaves[i];

  for (i = lower_limit_index; i < node->num_leaves; i++) {        // leaves[0 ... num_leaves-1]
    if (node->leaves[i] != 0) {
      link_index = i;
      return true;
    }
  }
  return false;
}


//------------------------------------------------------------------------------------------------------
//------------------------------------------------------------------------------------------------------
void Forest::print_info ()
{
#ifdef foolproof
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
	path_node [main_index] = node->leaves [ci];
	path_cindex [main_index-1] = ci+1;
	path_cindex [main_index]   = 0;
	node = node->leaves [ci];
      } else {

	num_nodes [ node->level ] ++;
	if (node->get_id() != intermediate_id)
	  num_linked_nodes [ node->level ] ++;
	
	main_index --;
	if (main_index < 0) break;	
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
    
    cout << "Database info: (link-lists)\n";
    int num_sigvt = 0, num_ghovt = 0, num_delvt = 0,
      facetype, type, level;
    for ( facetype=0; facetype < f_sig_adj.size(); facetype++)
      for ( type=0; type < g->TYPES_NUM; type ++)
	for ( level=1; level <= g->J_MAX; level++)  {
	  int tlp_index = type + (level-1) * g->TYPES_NUM;
	  num_sigvt += f_sig_adj[facetype].tlp_number_of_elements [tlp_index];
	  num_ghovt += f_gho[facetype].    tlp_number_of_elements [tlp_index];
	  num_delvt += f_del[facetype].    tlp_number_of_elements [tlp_index];
	}
    cout << " " << num_sigvt << "," << num_ghovt << "," << num_delvt << " : "
	 << num_sigvt+num_ghovt+num_delvt << " --- elements in sig,gho,del lists\n";
    
    cout << " get_next_ ... results:\n";
    for (int marker=1; marker < 4; marker++) {
      cout << "sig/gho marker = " << marker << ". ";
      int num_list = 0;
      for ( facetype=0; facetype < f_sig_adj.size(); facetype++)
	for ( type=0; type < g->TYPES_NUM; type ++)
	  for ( level=1; level <= g->J_MAX; level++)  { // ---
	    int num = 0, count = 0;
	    Node* c_ptr = get_initial_type_level_node (type, level, facetype, &num, marker);
	    while (c_ptr != 0) {
	      count ++;
	      Node *next_node = get_next_type_level_node (type, level, facetype, c_ptr, marker);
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
#endif
}

//---------------------------------------------------------------------------------//
// MEMORY
//---------------------------------------------------------------------------------//
void Forest::reshuffle () {

  //return;

  for (int si=0; si<number_of_trees; si++)
    trees[si]->reshuffle(trees[si]->get_root());
}

void Tree::reshuffle (Node* root) {
  
  int nl = 0;                               // number of children
  int i;
  for ( i=0; i< root->num_leaves; i++) {
    nl += (bool) root->leaves[i];
//     if (root->leaves[i]) {
//       cout<<" leaf:"<<root->leaves[i]
// 	  <<" "<< root->leaves[i]->id
// 	  <<" "<<root->leaves[i]->ii[0]<<" "<<root->leaves[i]->ii[1]<<" "<<root->leaves[i]->ii[2]<<endl;
//     }
  }
  
  if (nl < LEAVES) return;                  // no reshuffling

  //   Node* n_ar = new Node [nl];               // allocate all children together
  //   int* ii_ar = new int [nl*DIM_NUM];
  //   Value* val_ar = new Value [nl*VAL_NUM];
  //   int* ival_ar = new int [nl*VAL_NUM_I];
  
  //   cout << "reshuffling " << nl << " leaves ...\n";
  //   cout.flush();

  int num = 0;
  for ( i=0; i<root->num_leaves; i++) {  // copy the children
    if ((bool)root->leaves[i]) {
      //cout << " moving "<<root->leaves[i]<<" to "<<&n_ar[num]<<endl;

      Node* n_ar = new Node;
      int* ii_ar = new int [DIM_NUM];
      Value* val_ar = new Value [VAL_NUM];
      int* ival_ar = new int [VAL_NUM_I];
      
      root->leaves[i]->move_node (&n_ar[num], &ii_ar[num*DIM_NUM], &val_ar[num*VAL_NUM], &ival_ar[num*VAL_NUM_I],
				  VAL_NUM, VAL_NUM_I, DIM_NUM);
      root->leaves[i] = &n_ar[num];
      //cout << " done for "<<root->leaves[i]<<" "<<root->leaves[i]->id
      //	   <<" "<<root->leaves[i]->ii[0]<<" "<<root->leaves[i]->ii[1]<<" "<<root->leaves[i]->ii[2]<<endl;
      //exit(1);
      //num ++;
    }
  }
  return;
}

void Node::move_node (Node* n_new, int* ii_new, Value* val_new, int* ival_new,
		      int VAL_NUM, int VAL_NUM_I, int DIM_NUM)
  /*  move this node to n_new  */
{
  if ((val==0)||(ival==0)||(ii==0)) {
    cout << " noninitialized array of val or ival or ii: " << val << " " << ival << " " << ii << endl;
    exit(1);
  }
  
  int i;
  n_new->val = val_new;                                      // copy separately allocated data
  for (i=0; i<VAL_NUM; i++) n_new->val[i] = val[i];
  n_new->ival = ival_new;
  for (i=0; i<VAL_NUM_I; i++) n_new->ival[i] = ival[i];
  n_new->ii = ii_new;
  for (i=0; i<DIM_NUM; i++) n_new->ii[i] = ii[i];        // ...
  
  n_new->id = id;                                            // copy internal to node variables
  n_new->level = level;
  n_new->my_type = my_type;
  n_new->my_level = my_level;

  Type_level* old_node_tlp = tlp;
  if (tlp != 0) {
    tlp->tlp_node_exclude (this);             // exclude and set tlp=0
    old_node_tlp->tlp_node_include_b (n_new); // include into required TLP
  }

  if (num_leaves) {
    n_new->num_leaves = num_leaves;
    n_new->leaves = new Node* [num_leaves];
    int i = num_leaves;
    do {
      i --;
      n_new->leaves[i] = leaves[i];
    } while (i);
  }                                                          // ...

//   delete[] ii;                                               // delete this node
//   delete[] val;
//   delete[] ival;
//   if (num_leaves) delete[] leaves;
  delete this;                                               // ...
}
