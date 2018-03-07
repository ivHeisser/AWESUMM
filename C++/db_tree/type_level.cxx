/*----------------------------------------------------------------*/
/*     Tree Structured Database                                   */
/*                                                                */
/*     Developed by Alexei Vezolainen                             */
/*                                                                */
/*     Please respect all the time and work                       */
/*     that went into the development of the code.                */
/*                                                                */
/*----------------------------------------------------------------*/

#ifdef EBUG_SAFE
#include <iostream>
#endif

#include "type_level.h"
#include "node.h"

namespace wlt_db {

using std::vector;


/*! Initialize storage for the type-level link lists
 *
 */
Type_level::Type_level (const Global_variables* const glob)
  : g(glob), pow3(1)
{
  for (int dim=0; dim<g->DIM_NUM; ++dim)
    pow3 *= 3;
  pow4 = pow3*g->TYPES_NUM;
  pow5 = pow4*g->J_MAX;
  tlp_begin.             resize (pow5 * g->par_size, (Node*) 0);
  tlp_end.               resize (pow5 * g->par_size, (Node*) 0);
  tlp_number_of_elements.resize (pow5 * g->par_size,         0);
  // hence the total number of link-lists is
  // J_MAX * TYPES_NUM * FACETYPES_NUM * PAR_SIZE
  //
}





// Include the node into the correspondent
// type-level system at the end of the queue
void Type_level::tlp_node_include_b (Node* node)
{
#ifdef EBUG_SAFE
  if (node->get_tlp()) {
    printf ("tlp_node_include_b: [%d %d](%d) %s\n%",node->ii[0],node->ii[1],node->id,
	    "seems to be in some list already");
    exit(1);
  }
#endif

  int index = node->tlp_index;     // index in Forest tlp arrays which has been
  //                               //  already set by set_type_level()

  node->set_tlp (this);                              // inform the node about it
  if (get_tlp_number_of_elements( index ) == 0)           // It's the first one,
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



// Include the node into the correspondent
// type-level system at the front of the queue
void Type_level::tlp_node_include_f (Node* node)
{
#ifdef EBUG_SAFE
  if (node->get_tlp()) {
    printf ("tlp_node_include_f: [%d %d](%d) %s\n%",node->ii[0],node->ii[1],node->id,
	    "seems to be in some list already");
    exit(1);
  }
#endif

  int index = node->tlp_index;     // index in Forest tlp arrays
  //                               //  already set by set_type_level()
  
  node->set_tlp (this);                              // inform the node about it
  if (get_tlp_number_of_elements( index ) == 0)           // It's the first one,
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
  //printf ("tlp_node_exclude \t%d\t%d\n%",node->ii[0],node->ii[1]);
  //printf ("tlp_index=%d\n",node->tlp_index);

  if (get_tlp_number_of_elements( node->tlp_index ) > 0)
    {
      /* -------------------------------------------------------- if there are some elements in the list */
      Node *prev_node = node->prev_tlp;
      Node *next_node = node->next_tlp;
      
      if (prev_node != 0) {
	/* set the pointer to the new next node */
	prev_node->next_tlp = next_node;
      } else {
	/* this-> is the first node in the sequence            */
#ifdef EBUG_SAFE
	if ( node != tlp_begin[node->tlp_index] ) {
	  cout <<"exclude ERROR" << endl; exit(1);
	}
#endif
	tlp_begin [node->tlp_index] = next_node;
      }
      
      if (next_node != 0) {
	next_node->prev_tlp = prev_node;
      } else {
	/* this-> is the last element                           */
#ifdef EBUG_SAFE
	if ( node != tlp_end[node->tlp_index] ) {
	  cout << "exclude ERROR 2" << endl; exit(1);
	}
#endif
	tlp_end [node->tlp_index] =
	  prev_node;
      }
      
      decr_tlp_number_of_elements( node->tlp_index );                                // decrease the counter
      
      node->prev_tlp = 0;                                                            // nullify the pointers
      node->next_tlp = 0;
    } /* -------------------------------------------------------- if there are some elements in the list */  
  
  node->set_tlp ((Type_level*)0);
}





} // namespace wlt_db


