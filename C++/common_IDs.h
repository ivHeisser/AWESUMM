/*----------------------------------------------------------------*/
/*     Common IDs and constants for a Database                    */
/*                                                                */
/*     Developed by Alexei Vezolainen                             */
/*                                                                */
/*     Please respect all the time and work                       */
/*     that went into the development of the code.                */
/*                                                                */
/*----------------------------------------------------------------*/
#ifndef DATABASE_COMMONIDS_H
#define DATABASE_COMMONIDS_H


#ifdef PTR_LONGLONG                         //  P_SIZE should be equal to pointer size
typedef unsigned long long int  P_SIZE;     //  integer*8
#else                                       //
typedef unsigned long int P_SIZE;           //  integer*4 on 32 bits, integer*8 on 64 bits
#endif                                      //



// Clean ID values: ghost, significant, additional, etc.
// IDs also can be mixed, e.g. significant+adjacent, etc.
// ID is intermediate for the nodes which are not in link lists
// and used only for mantaining the tree structure
typedef int ID;
const ID zero_id = 0;               /* 0000 0000 */
const ID significant_id = 1;        /* 0000 0001 */
const ID adjacent_id = 2;           /* 0000 0010 */
const ID ghost_id = 4;              /* 0000 0100 */
const ID old_id = 8;                /* 0000 1000 */
const ID msk_id = 16;               /* 0001 0000 */

const ID id_of_bisected_amr = 32;    /// ID of an AMR node, whose cell has been bisected
const ID intermediate_id = 64;       /// ID of internal to tree structure node
const ID id_of_added_amr = 128;      /// ID of additional AMR nodes, or added for parallel ghost addition
const bool front_of_added = false;   /// will add all AMR nodes like that

typedef double Value;           /// precision of function values (REAL*8)



// Initialize global parameters
const int GLOBAL_DIM = 2;
const int GLOBAL_VAL = 20;
const int GLOBAL_IVAL = 2;


#endif /* DATABASE_COMMONIDS_H */
