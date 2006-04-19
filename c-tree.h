/*----------------------------------------------------------------*/
/*     Tree Structured Database                                   */
/*                                                                */
/*     Developed by Alexei Vezolainen                             */
/*                                                                */
/*     Please respect all the time and work                       */
/*     that went into the development of the code.                */
/*                                                                */
/*----------------------------------------------------------------*/
#ifndef DATABASE_TREE_H
#define DATABASE_TREE_H

//#define DIM_MAX 4
#define MIN(a,b) (((a)<(b)) ? (a) : (b))

#ifdef bit64                                /* Fortran representation of pointers */
typedef unsigned long long int  P_SIZE;     /* integer*8 */
#else
typedef unsigned long int P_SIZE;           /* integer*4 */
#endif

#include <vector>
#include <bitset>
using std::vector;


/* Clean ID values: ghost, significant, additional, etc.   */
/* IDs also can be mixed, e.g. significant+adjacent, etc.  */
typedef int ID;
const ID may_be_deleted_id = 0;     /* 0000 0000 */
const ID significant_id = 1;        /* 0000 0001 */
const ID adjacent_id = 2;           /* 0000 0010 */
const ID ghost_id = 4;              /* 0000 0100 */

const ID intermediate_id = 8;       /* 0000 1000 */


// precision of function values
typedef double Value;


/*-----------------------------------------------------------------------------------------*/
/*  Global_variables class                                                                 */
/*-----------------------------------------------------------------------------------------*/
class Global_variables
{
 public:
  vector <int> FINEST_MESH;    // m_x * 2^{J_max-1}
  vector <int> PERIODIC;       // periodic boundary conditions marker
  int DIM_NUM;                 // number of space dimensions (1 or more)
  int LEAVES;                  // number of leaves of -1 level
  int VAL_NUM;                 // number of real function values
  int VAL_NUM_I;               // number of integer function values
  int J_MAX;                   // max level
  int J_TREE;                  // from that level trees are growing
  int TYPES_NUM;               // number of types (4,8,etc)
  
  Global_variables (const int*&, const int*&,
		    const int&, const int&,
		    const int&, const int&,
		    const int&);               // initialize
};



/*-----------------------------------------------------------------------------------------*/
/*  Node class                                                                             */
/*-----------------------------------------------------------------------------------------*/
class Type_level;
class Node
{
 private:
  Type_level* tlp;           // The type-level list the node belongs to
  Value *val;                // function values
  int *ival;                 // integer function values

 public:
  int *ii;                   // coordinates: ix, iy, iz
  ID id;                     // significance ID

  Node **leaves;             // array of pointers to node's children
  Node* next_tlp;            // type-level pointers to the previous list element
  Node* prev_tlp;            // type-level pointers to the next list element
  int level;                 // internal level (root internal level is 0)
  int num_leaves;            // maximum number of leaves
  int my_type;               // type of that node for the external node's level,
  int my_level;              // which is stored here
  

 public:
  Node ();
  Node (const ID id_in, const int DIM_NUM, const int coord_in[]);
  Node (const int DIM_NUM);
  ~Node ();

  void set_type_level (const int& J_TREE, const int& J_MAX, const int& DIM_NUM);
  void set_value_vector (const int& VAL_NUM, const int& VAL_NUM_I);
  void rearrange_leaves (const int&, const int&);
  
  inline void set_element_of_value_vector (const int& pos, const Value& val_in) { val [pos] = val_in; }
  inline void set_element_of_ivalue_vector (const int& pos, const int& val_in) { ival [pos] = val_in; }
  inline Value* get_values () { return val; }
  inline int* get_ivalues () { return ival; }
  inline void set_tlp (Type_level* q) { tlp=q; }
  inline Type_level* get_tlp () { return tlp; }

  void move_node (Node*, int*, Value*, int*, int, int, int);
};



/*-----------------------------------------------------------------------------------------*/
/*  Tree class                                                                             */
/*-----------------------------------------------------------------------------------------*/
class Forest;
class Tree
{
 private:
  int DIM_NUM, LEAVES, J_MAX, J_TREE, VAL_NUM, VAL_NUM_I;   // ... local copy of Global DIM_NUM, LEAVES
  
 public:
  int tsize,                                  // ... largest spacing (in finest_mesh system)
    tsize_pos;                                // ...
  
  Tree (Node*, const int, const Global_variables*, Forest*);
  ~Tree ();
  int add_by_coordinates (const int[], Node*&, const int&, const bool);
  P_SIZE test_by_coordinates_1 (const int[]);
  
  inline Node* get_root () { return root; }
  
  void reshuffle (Node*);

 private:
  Forest *f;
  const Global_variables *g;
  Node *root;                      // root of the tree
};


/*-----------------------------------------------------------------------------------------*/
/*  Forest class                                                                           */
/*-----------------------------------------------------------------------------------------*/
class Face_type_level;
class Forest
{
 public:
  vector <Type_level> f_sig_adj, f_gho, f_del;        // Type-level information lists
  
  Forest (const int*, const Global_variables*);
  ~Forest ();

  int add_by_coordinates (const int[], const int, Node*&, const int&, const bool);
  P_SIZE test_by_coordinates (const int[], const int);
  Node* get_initial_type_level_node (const int, const int, const int, int*, const int);
  Node* get_next_type_level_node (const int, const int, const int, const Node*, const int);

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
    for (i=0; i < DIM_NUM; i++) {
      new_index += PERIODIC[i] * factor + (1-PERIODIC[i]) * factor *
	( MIN(1,coord[i]) + coord[i]/FINEST_MESH[i] );
      factor += factor<<1;
    }

    return new_index;  // from [0 .. 3^dim-1]
  }

  void reshuffle ();
  void test_tlp (Type_level*);
  void clean_the_forest ();
  void print_info ();

  
 private:
  int DIM_NUM, J_MAX, J_TREE, VAL_NUM, VAL_NUM_I,
    *PERIODIC, *FINEST_MESH;                               // ... local copies of Global variables
  int *opt1_factor;                                        // ... optimized factor array
  int *index_on_finest_mesh;                               // ... local buffer for finest coordinates
  int x_space_pos;                // ...
  int x_space;                    // ... spacing in the grid of tree roots
  const Global_variables *g;
  int number_of_trees;
  Tree **trees;                   // the trees of the forest be stored here
  
  bool found_nonzero_child_link (const Node*, int&, const int&, int&);  
};


/*-----------------------------------------------------------------------------------------*/
/*  Type-level link system                                                                 */
/*-----------------------------------------------------------------------------------------*/
class Type_level
{
 public:
  char name;
  vector <Node*> tlp_begin;                     // first elements of type-level list
  vector <Node*> tlp_end;                       // current last element of the list
  vector <int> tlp_number_of_elements;          // number of elements in the list
  
  Type_level (const Global_variables* glob)
    {                                           // initialize the above vectors
      g = glob;
      tlp_begin.             resize (g->TYPES_NUM * g->J_MAX, (Node*) 0);
      tlp_end.               resize (g->TYPES_NUM * g->J_MAX, (Node*) 0);
      tlp_number_of_elements.resize (g->TYPES_NUM * g->J_MAX,         0);
    }
  void tlp_node_include_f (Node*);          // include node into tlp list (front)
  void tlp_node_include_b (Node*);          // include node into tlp list (back)
  void tlp_node_exclude (Node*);            // exclude node from tlp list
  
  inline int tlp_index (const int type, const int level)           // index <--> (type,level)
    {
#ifdef foolproof
      if ((level<1) || (level > g->J_MAX) || (type<0)) {
	std::cout << "ERROR: wrong level " << level << " in Type_level::tlp_index"
		  << std::endl;
	exit(1);
      }
#endif
      return type + (level-1) * g->TYPES_NUM;
    }
  
 private:
  const Global_variables* g;
};

#endif /* DATABASE_TREE_H */
