/*----------------------------------------------------------------*/
/*     Tree Structured Database                                   */
/*                                                                */
/*     Developed by Alexei Vezolainen                             */
/*                                                                */
/*     Please respect all the time and work                       */
/*     that went into the development of the code.                */
/*                                                                */
/*----------------------------------------------------------------*/
#ifndef DATABASE_INTERFACE_H
#define DATABASE_INTERFACE_H

#ifdef DATABASE_INTERFACE_LOWERCASE
#include "lowercase.h"
#endif

#include "tree.h"

extern "C" 
{
  /*----------------------------------------------------------------------*/
  /* general */
  /*----------------------------------------------------------------------
    Initialization of the database.
    m[dim] - number of points at the coarsest level, which is level 1
    p[dim] - periodicity marker (1 - periodic)
    j_tree - tree roots are the nodes of that level
    j_max  - maximum level of the mesh
    dim    - space dimension of the mesh (1,2,3,etc)
    f_num  - the size of function vector
    if_num - the size of integer function vector
    
    Returns: ierror,
    which should be 0 in case of normal initialization */
  void DB_DECLARE_GLOBALS (const int* m, const int* p,
			   const int* j_tree, const int* j_max,
			   const int* dim, const int* f_num, const int* if_num,
			   int *ierror);

  
  /*----------------------------------------------------------------------
    Cleans the memory occupied by database */
  void DB_FINALIZE ();
  
  
  /*----------------------------------------------------------------------
    Redistribute the nodes in type-level lists
    to make sure that all "significant" and "adjacent" are in one list 
    and all "ghost" are in another */
  void DB_UPDATE_TYPE_LEVEL ();

  /*----------------------------------------------------------------------
    Move nodes with 0 id from sig/adj type-level list to ghost list */
  void DB_MOVE_ZERO_SIG_TO_GHO ();

  /*----------------------------------------------------------------------
    Clean the nodes marked by ID==to_be_deleted */
  void DB_UPDATE_DB ();

  /*----------------------------------------------------------------------
    Write the database into the file */
  void DB_WRITE_DB ();
  /*----------------------------------------------------------------------
    Read the database from the file and initialize the database */
  void DB_READ_DB ();
  /*----------------------------------------------------------------------
    Extend the grid to an AMR grid by adding extra nodes
    ----------------------------------------------------------------------*/
  void DB_MAKE_AMR ();
  /*----------------------------------------------------------------------
    Write the AMR grid into a file in VTK format
    (readable by Paraview or VisIt) for 2 or 3 dimensional case,
    and into a simple text file (readable by XMGR) for 1D.
    DB_MAKE_AMR () assumed to be called before that function.
    File type (ft) is 'b' or 'a' for binary and ASCI respectively.
    Use tetrahedra if (u_t) is 1, use blocks if it is 0.
    ----------------------------------------------------------------------*/
  void DB_AMR_VTK_WRITE (const char* c, const int* const clen, const char* ft, const int* u_t);
  /*----------------------------------------------------------------------
    Write the comment line for AMR output file (less than 256 characters).
    May be called once or any number of times.
    ----------------------------------------------------------------------*/
  void DB_WRITE_AMR_COMMENT (const char* c, const int* const clen);
  /*----------------------------------------------------------------------
    Write the AMR grid into a file in plot3d format
    (readable by Tecplot) for 2 or 3 dimensional case,
    and into a simple text file (readable by XMGR) for 1D.
    DB_MAKE_AMR () assumed to be called before that function.
    File type (ft) is 'b' or 'a' for binary and ASCI respectively.
    Use tetrahedra if (u_t) is 1, use blocks if it is 0.
    ----------------------------------------------------------------------*/
  void DB_AMR_PLOT3D_WRITE (const char* c, const int* const clen, const char* ft, const int* u_t);
  /*----------------------------------------------------------------------
    Write the AMR grid into a file in CGNS format
    (readable by Tecplot) for 2 or 3 dimensional case,
    and into a simple text file (readable by XMGR) for 1D.
    File type (ft) is not used and set to binary.
    Use tetrahedra if (u_t) is 1, use blocks if it is 0.
    ----------------------------------------------------------------------*/
  void DB_AMR_CGNS_WRITE (const char* c, const int* const clen, const char* ft, const int* u_t);
  /*----------------------------------------------------------------------
    Set coordinate vector, similar to xx(0:MAXVAL(nxyz),1:dim)
    for a fixed dimension dim <-> xx(0:len,dim)
    c_i - 1(integer coordinates) 0(real)
    ----------------------------------------------------------------------*/
  void DB_AMR_SET_COORDINATES (const int* c_i, const int* len, const int* dim, const double* xx);
  /*----------------------------------------------------------------------
    Set variable names (to be used in VTK writing)
    nvar \in [1..n_var]
    ----------------------------------------------------------------------*/
  void DB_AMR_SET_VARIABLE_NAME (const int* nvar, const char* c, const int* const clen);
       
  
  
  /*----------------------------------------------------------------------*/
  /* access by coordinates */
  /*----------------------------------------------------------------------
    Add the node (or find a pointer to the existing node)
    set its ID to the given value
    and include into type-level link list system
    all the "significant" and "adjacent" nodes.
    x[dim]  - coordinates, in the units corresponding to node's level
    level   - the level
    id_in   - that bit will be "turned on" in ID of the created node
    front   - add the node to front (1) or back (0) of the link-list
    
    Returns: out, ptr
    [which is the number of nodes amended or created, including all new intermediate nodes]
    [integer pointer to the node created, or existing already, or NULL if error] */ 
  void DB_ADD_NODE (const int*const x, const int*const level, int* out, P_SIZE* ptr,
		    const int*const id_in, const int*const front);
  
  
  /*----------------------------------------------------------------------
    Delete the node
    x[dim] - coordinates, in the units corresponding to node's level
    level  - the level
    Will not delete: 1) tree root, 2) node with children,
    3) any node which ID != may_be_deleted_id.
    Returns: out
    [which is the number of nodes deleted] 
    void db_delete_node (const int *x, const int *level, int* out); */
  
  
  /*----------------------------------------------------------------------
    Test the presence of a node
    x[dim] - coordinates, in the units corresponding to node's level
    level  - the level
    
    Returns: ptr
    [which is the pointer to the existing node, or NULL] */
  void DB_TEST_NODE (const int*const x, const int*const level, P_SIZE* ptr);
  
  
  /*--------------------------------------------------------------------------
    Get vector of coordinates
    p_in   -  stored in FORTRAN pointer
    
    Returns: x, ierror
    [the vector of coordinates, in the units of the finest level J_max]
    [ierror=1 in case of success, -1 otherwise] */
  void DB_GET_COORDINATES_BY_POINTER (const P_SIZE*const p_in, int *x, int *ierror);
  
  
  /*--------------------------------------------------------------------------
    Get node ID
    p_in - stored in FORTRAN pointer
    
    Returns: id_out, ierror
    [node ID, integer]
    ["ierror=1" in case of success, -1 otherwise] */
  void DB_GET_ID_BY_POINTER (const P_SIZE*const p_in, int* id_out, int* ierror);
  
  
  /*------------------------------------------------------------------------
    Set node ID
    p_in  - stored in FORTRAN pointer
    id_in - new ID for the node
    
    Returns: ierror
    ["ierror=1" in case of success, -1 otherwise] */
  void DB_SET_ID_BY_POINTER (const P_SIZE*const p_in, const int*const id_in, int* ierror);
  
  
  /*----------------------------------------------------------------------
    Get part of the vector of (real or integer) function values for the node
    p_in    - pointer to the node
    i_low   - starting index for the output vector [1:VAL_NUM]
    i_high  - ending index [1:VAL_NUM]
    
    Returns: f_out, ierror
    [vector of function values of size (i_high-i_low+1) ]
    ["ierror=1" in case of success, -1 otherwise] */
  void DB_GET_FUNCTION_BY_POINTER (const P_SIZE*const p_in, const int*const i_low, const int*const i_high,
				   Value* f_out, int* ierror);
  void DB_GET_IFUNCTION_BY_POINTER (const P_SIZE*const p_in, const int*const i_low, const int*const i_high,
				    int* f_out, int* ierror);
  
  /*----------------------------------------------------------------------
    Set values for the part of the vector of function values [1:VAL_NUM]
    p_in    - pointer to the node
    i_low   - starting index for the output vector
    i_high  - ending index
    f_in    - input vector of function values of size (i_high-i_low+!)
    
    Returns: ierror
    ["ierror=1" in case of success, -1 otherwise] */
  void DB_SET_FUNCTION_BY_POINTER (const P_SIZE*const p_in, const int*const i_low, const int*const i_high,
				   const Value*const f_in, int* ierror);
  void DB_SET_IFUNCTION_BY_POINTER (const P_SIZE*const p_in, const int*const i_low, const int*const i_high,
				    const int*const f_in, int* ierror);
  
  
  /*----------------------------------------------------------------------*/
  /* access to level and type */
  /*----------------------------------------------------------------------
    Access to the nodes of the given type and level.
    marker  - indicates which type-level list to access
    1 (significant and adjacent nodes only)
    2 (ghost nodes only)
    3 (significant, adjacent, and ghost)
    4 (del only)
    
    Returns: num, ptr
    [which is the number of nodes in the list]
    [the pointer to the first node] */
  void DB_GET_INITIAL_TYPE_LEVEL_NODE (const int*const type, const int*const level, const int*const facetype,
				       int* num, P_SIZE* ptr, const int*const marker);
  
  
  /*----------------------------------------------------------------------
    Access to the nodes of the given type and level.
    previous_element - previous node of that type and level
    marker           - indicates which type-level list to access
    1 (significant and adjacent nodes only)
    2 (ghost nodes only)
    3 (significant, adjacent, and ghost)
    
    Returns: next_element
    [which is the pointer to the next node from the list
    of the nodes of given type and level, or NULL for the last element] */
  void DB_GET_NEXT_TYPE_LEVEL_NODE (const int*const type, const int*const level, const int*const facetype,
				    const P_SIZE* previous_element, P_SIZE* next_element,
				    const int*const marker);
  

}
#endif /* DATABASE_INTERFACE_H */
